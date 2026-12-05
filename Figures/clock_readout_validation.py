"""Reproduce the clock-readout validation figure and its Monte Carlo data.
Panel A also supplies the data for supplementary Fig. S1.

Run from the repository root: python Figures/clock_readout_validation.py
Dependencies: NumPy, SciPy, Matplotlib. The default run simulates 40,000
stationary two-state receptor trajectories at each of five concentrations.
Use --plot-only to redraw the saved results without rerunning simulations.

Panel A follows the original figure's local error-propagation convention:
Var(T_state / T_v) / [p(1-p)]**2. The denominator is the ideal response slope
with respect to ln(c), as in the small-clock-noise linearization. It is not
the exact mean slope E[T/T_v]*p(1-p). Exact Erlang moments are used only for
the numerical validation and are not substituted for the plotted theory.
Panel B is the asymptotic FI integral, not a Monte Carlo capacity estimate.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime, timezone

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator

N_TRAJECTORIES = 40_000
MASTER_SEED = 20261204
CONCENTRATIONS = np.array([0.1, 1., 10., 100., 1000.])
T, K_MINUS, KD, CLOCK_M = 200., 1., 1., 25
BLUE, ORANGE, GRAY = '#1f5fa8', '#d9822b', '#555555'


def simulate_receptor(c, rng):
    """Direct Gillespie trajectories, exact clipping at a fixed window T.

    At either state there is one outgoing reaction, so its Gillespie wait
    is exponential at rate k_- (bound) or k_+ c (unbound). Initialize at
    stationarity; memorylessness gives the correct initial residual dwell.
    Accumulate both state times separately to avoid cancellation at high c.
    """
    p = c / (c + KD)
    bound = rng.random(N_TRAJECTORIES) < p
    initial_bound = bound.copy()
    elapsed = np.zeros(N_TRAJECTORIES)
    tb = np.zeros(N_TRAJECTORIES)
    tu = np.zeros(N_TRAJECTORIES)
    switches = np.zeros(N_TRAJECTORIES, dtype=np.int32)
    active = np.arange(N_TRAJECTORIES)
    while active.size:
        state = bound[active]
        rates = np.where(state, K_MINUS, K_MINUS * c / KD)
        wait = rng.exponential(1. / rates)
        remaining = T - elapsed[active]
        dt = np.minimum(wait, remaining)
        tb[active] += np.where(state, dt, 0.)
        tu[active] += np.where(state, 0., dt)
        elapsed[active] += dt
        continuing = wait < remaining
        active = active[continuing]
        bound[active] = ~bound[active]
        switches[active] += 1
    assert np.allclose(tb + tu, T, rtol=0., atol=2e-10)
    return tb, tu, initial_bound, switches


def moment_check(values, exact_mean, exact_variance):
    """Compare sample moments with theory in Monte Carlo standard errors.

    The sample-variance SE uses the empirical fourth central moment and
    the standard iid variance-of-variance expression; it is diagnostic.
    """
    n = len(values)
    mean = float(np.mean(values))
    variance = float(np.var(values, ddof=1))
    fourth = float(np.mean((values - mean)**4))
    variance_se = np.sqrt(max(0., fourth - (n-3)/(n-1)*variance**2) / n)
    return {
        'sample_mean': mean, 'exact_mean': float(exact_mean),
        'sample_variance': variance, 'exact_variance': float(exact_variance),
        'variance_mc_se': float(variance_se),
        'mean_z': float((mean-exact_mean)/np.sqrt(exact_variance/n)),
        'variance_z': float((variance-exact_variance)/variance_se),
    }


def linear_errors(x, kt, s):
    p, q = x/(1+x), 1/(1+x)
    ideal = 2/(kt*p)
    return ideal, ideal+s*s/(q*q), ideal+s*s/(p*p)


def write_csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run_simulations(out):
    streams = np.random.SeedSequence(MASTER_SEED).spawn(2*len(CONCENTRATIONS))
    raw = {name: [] for name in ('bound_time', 'unbound_time', 'clock_readout',
                                'initial_bound', 'switch_count')}
    checks, rows = [], []
    ez = CLOCK_M/(CLOCK_M-1)
    ez2 = CLOCK_M**2/((CLOCK_M-1)*(CLOCK_M-2))
    varz = ez2-ez**2
    for i, c in enumerate(CONCENTRATIONS):
        rng = np.random.Generator(np.random.PCG64(streams[2*i]))
        clock_rng = np.random.Generator(np.random.PCG64(streams[2*i+1]))
        tb, tu, initial, switches = simulate_receptor(c, rng)
        tv = clock_rng.gamma(CLOCK_M, T/CLOCK_M, N_TRAJECTORIES)
        for key, values in zip(raw, (tb, tu, tv, initial, switches)):
            raw[key].append(values)
        p, q = c/(c+KD), KD/(c+KD)
        at = K_MINUS*T/q
        v = 2*p*q/at * (1 + np.expm1(-at)/at)
        yb, yu = tb/tv, tu/tv
        assert np.allclose(yb/(yb+yu), tb/T, rtol=0., atol=2e-12)
        point = {
            'c_over_Kd': float(c/KD),
            'occupancy': moment_check(tb/T, p, v),
            'clock_readout': moment_check(tv, T, T*T/CLOCK_M),
            'bound_readout': moment_check(yb, p*ez, v*ez2+p*p*varz),
            'unbound_readout': moment_check(yu, q*ez, v*ez2+q*q*varz),
        }
        for key in ('occupancy', 'clock_readout', 'bound_readout', 'unbound_readout'):
            assert abs(point[key]['mean_z']) < 6, (c, key, point[key])
            assert abs(point[key]['variance_z']) < 6, (c, key, point[key])
        checks.append(point)
        ideal, linb, linu = linear_errors(c/KD, K_MINUS*T, 1/np.sqrt(CLOCK_M))
        slope2 = (p*q)**2
        b, u = point['bound_readout'], point['unbound_readout']
        rows.append({
            'c_over_Kd': float(c/KD), 'trajectories': N_TRAJECTORIES,
            'p': float(p), 'bound_mc_error': b['sample_variance']/slope2,
            'unbound_mc_error': u['sample_variance']/slope2,
            'bound_mc_se': b['variance_mc_se']/slope2,
            'unbound_mc_se': u['variance_mc_se']/slope2,
            'ideal_linearized_error': float(ideal),
            'bound_linearized_error': float(linb),
            'unbound_linearized_error': float(linu),
            'bound_exact_moment_error': b['exact_variance']/slope2,
            'unbound_exact_moment_error': u['exact_variance']/slope2,
            'bound_relative_difference_from_linearized': b['sample_variance']/slope2/linb-1,
            'unbound_relative_difference_from_linearized': u['sample_variance']/slope2/linu-1,
        })
        print(f'c/Kd={c:g}: completed {N_TRAJECTORIES:,} trajectories', flush=True)
    np.savez_compressed(out/'clock_readout_validation_trajectories.npz',
                        concentration_over_Kd=CONCENTRATIONS,
                        **{key: np.stack(values) for key, values in raw.items()})
    write_csv(out/'clock_readout_validation_simulation_results.csv', rows)
    return checks, rows, [list(s.spawn_key) for s in streams]


def capacity(xmax, model, s):
    """Single-receptor asymptotic FI offset, integrated in log(c/Kd)."""
    def weight(t):
        p, q = expit(t), expit(-t)
        error = .2/p  # k_-T=10 in panel B.
        if model == 'bound': error += s*s/(q*q)
        elif model == 'unbound': error += s*s/(p*p)
        return 1/np.sqrt(error)
    volume = quad(weight, np.log(1e-3), np.log(xmax),
                  epsabs=2e-10, epsrel=2e-10, limit=200)[0]
    return np.log2(volume/np.sqrt(2*np.pi*np.e))


def plot_results(out, rows):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5,
                         'axes.labelsize': 10, 'axes.titlesize': 9.3,
                         'legend.fontsize': 7.7, 'axes.spines.top': False,
                         'axes.spines.right': False, 'pdf.fonttype': 42,
                         'ps.fonttype': 42, 'savefig.dpi': 240})
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.05))
    fig.subplots_adjust(left=.085, right=.985, bottom=.19, top=.88, wspace=.28)
    ax = axes[0]
    xs = np.logspace(-1.3, 3.3, 400)
    ideal, eb, eu = linear_errors(xs, K_MINUS*T, 1/np.sqrt(CLOCK_M))
    ax.loglog(xs, ideal, '--', color=GRAY, lw=1.35)
    ax.loglog(xs, eb, color=BLUE, lw=1.8)
    ax.loglog(xs, eu, color=ORANGE, lw=1.8)
    ax.plot(CONCENTRATIONS, [r['bound_mc_error'] for r in rows], 'o',
            mfc='white', mec=BLUE, mew=1.4, ms=4.4, zorder=5)
    ax.plot(CONCENTRATIONS, [r['unbound_mc_error'] for r in rows], 's',
            mfc='white', mec=ORANGE, mew=1.3, ms=4.2, zorder=5)
    ax.set(xlabel=r'concentration $c/K_d$', ylabel=r'$(\delta c/c)^2$',
           xlim=(.033, 3000), ylim=(.002, 3e5))
    ax.set_title('Clock noise affects opposite ends of the range', pad=9)
    ax.yaxis.set_major_locator(FixedLocator(10.**np.arange(-2, 6)))
    ax.text(.32, .72, r'bound time $T_B/T_v$', transform=ax.transAxes, color=BLUE, fontsize=8.5)
    ax.text(.57, .22, r'unbound time $T_U/T_v$', transform=ax.transAxes, color=ORANGE, fontsize=8.5)
    ax.text(.74, .025, 'ideal clock', transform=ax.transAxes, color=GRAY, fontsize=8.1)
    write_csv(out/'clock_readout_validation_panel_a_theory.csv', [
        {'c_over_Kd': x, 'ideal': a, 'bound_linearized': b, 'unbound_linearized': u}
        for x, a, b, u in zip(xs, ideal, eb, eu)])
    ax = axes[1]
    xmax = np.logspace(-.3, 12, 180)
    curves = {'ideal': np.array([capacity(x, 'ideal', 0.) for x in xmax])}
    ax.semilogx(xmax, curves['ideal'], '--', color=GRAY, lw=1.35)
    for s, style in ((.1, '-'), (.3, ':')):
        for model, color in (('bound', BLUE), ('unbound', ORANGE)):
            key = f'{model}_s_{s:g}'
            curves[key] = np.array([capacity(x, model, s) for x in xmax])
            ax.semilogx(xmax, curves[key], style, color=color, lw=1.8)
    # Independent analytic ideal integral verifies the log-coordinate quadrature.
    analytical = np.log2(np.sqrt(10/2)*2*(np.arcsinh(np.sqrt(xmax))-
                        np.arcsinh(np.sqrt(1e-3)))/np.sqrt(2*np.pi*np.e))
    assert np.max(np.abs(curves['ideal']-analytical)) < 1e-9
    ax.set(xlabel=r'upper concentration $c_{\max}/K_d$',
           ylabel=r'asymptotic capacity $C_A^*$ (bits)',
           xlim=(.2, 4e12), ylim=(-2.7, 4.35))
    ax.set_xticks([1, 1e3, 1e6, 1e9, 1e12])
    ax.set_title('Only the bound-time readout saturates', pad=9)
    ax.legend(handles=[
        Line2D([], [], color=GRAY, ls='--', label='ideal clock (either readout)'),
        Line2D([], [], color=ORANGE, label='unbound time'),
        Line2D([], [], color=BLUE, label='bound time'),
        Line2D([], [], color='black', ls='-', label=r'$\sigma_T/T=0.1$'),
        Line2D([], [], color='black', ls=':', label=r'$\sigma_T/T=0.3$'),
    ], loc='upper left', bbox_to_anchor=(0, 1.015), frameon=False,
       fontsize=7.2, handlelength=2.2, borderpad=.1, labelspacing=.25)
    for letter, ax in zip('AB', axes):
        ax.text(-.18, 1.055, letter, transform=ax.transAxes,
                weight='bold', fontsize=11, va='center')
        ax.tick_params(direction='out', length=3, width=.75)
    write_csv(out/'clock_readout_validation_panel_b_capacity.csv', [
        {'cmax_over_Kd': x, **{key: values[i] for key, values in curves.items()}}
        for i, x in enumerate(xmax)])
    figure_dir = out.parent if out.name == 'Figures' else out
    fig.savefig(figure_dir/'Clock_readout_validation.pdf', bbox_inches='tight', pad_inches=.06)
    fig.savefig(figure_dir/'Clock_readout_validation.png', bbox_inches='tight', pad_inches=.06)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument('--plot-only', action='store_true')
    args = parser.parse_args()
    out = args.output_dir.resolve()
    if not out.is_dir(): parser.error('Output directory must already exist.')
    record_path = out/'clock_readout_validation_run.json'
    if args.plot_only:
        record = json.loads(record_path.read_text())
        with (out/'clock_readout_validation_simulation_results.csv').open() as f:
            rows = [{key: float(value) for key, value in r.items()}
                    for r in csv.DictReader(f)]
    else:
        checks, rows, spawn_keys = run_simulations(out)
        record = {
            'run_utc': datetime.now(timezone.utc).isoformat(),
            'trajectories_per_concentration': N_TRAJECTORIES,
            'total_trajectories': N_TRAJECTORIES*len(CONCENTRATIONS),
            'concentration_over_Kd': CONCENTRATIONS.tolist(),
            'T': T, 'k_minus': K_MINUS, 'Kd': KD, 'clock_m': CLOCK_M,
            'clock_distribution': 'Gamma(shape=m, scale=T/m), independent of receptor',
            'initial_state': 'stationary Bernoulli(p)',
            'master_seed': MASTER_SEED, 'bit_generator': 'PCG64',
            'spawn_keys_receptor_then_clock_per_point': spawn_keys,
            'estimator': 'unbiased sample variance of T_state/T_v divided by [p(1-p)]^2',
            'mean_calibration': 'none; ideal response slope retained',
            'python': platform.python_version(), 'numpy': np.__version__,
            'scipy': scipy.__version__, 'matplotlib': matplotlib.__version__,
            'exact_moment_validation': checks,
            'validation_threshold': 'absolute mean and variance z scores < 6',
        }
    plot_results(out, rows)
    record['script_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    record['files_sha256'] = {name: hashlib.sha256((out/name).read_bytes()).hexdigest()
        for name in ('clock_readout_validation_trajectories.npz', 'clock_readout_validation_simulation_results.csv',
                     'clock_readout_validation_panel_a_theory.csv', 'clock_readout_validation_panel_b_capacity.csv')}
    record_path.write_text(json.dumps(record, indent=2)+'\n')
    print('Saved figure, raw trajectories, summaries, theory curves and run record.', flush=True)


if __name__ == '__main__':
    main()
