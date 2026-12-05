"""Draw supplementary Fig. S1 from the saved clock-readout validation panel-A data.

Run from the repository root: python Figures/supplement_fig_s1.py
No simulations or capacity calculations are rerun. The full validation figure
and its inputs are left unchanged.
"""
from pathlib import Path
import csv
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

OUT = Path(__file__).resolve().parent
BLUE, ORANGE, GRAY = '#1f5fa8', '#d9822b', '#555555'


def read_rows(name):
    with (OUT / name).open() as stream:
        return [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]


def main():
    theory_name = 'clock_readout_validation_panel_a_theory.csv'
    simulation_name = 'clock_readout_validation_simulation_results.csv'
    theory = read_rows(theory_name)
    simulations = read_rows(simulation_name)
    assert len(simulations) == 5
    assert all(row['trajectories'] == 40_000 for row in simulations)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5,
                         'axes.labelsize': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'pdf.fonttype': 42,
                         'ps.fonttype': 42, 'savefig.dpi': 240})
    fig, ax = plt.subplots(figsize=(3.8, 2.85))
    fig.subplots_adjust(left=.18, right=.985, bottom=.19, top=.97)
    xs = [row['c_over_Kd'] for row in theory]
    ax.loglog(xs, [row['ideal'] for row in theory], '--', color=GRAY, lw=1.35)
    ax.loglog(xs, [row['bound_linearized'] for row in theory], color=BLUE, lw=1.8)
    ax.loglog(xs, [row['unbound_linearized'] for row in theory], color=ORANGE, lw=1.8)
    concentrations = [row['c_over_Kd'] for row in simulations]
    ax.plot(concentrations, [row['bound_mc_error'] for row in simulations], 'o',
            mfc='white', mec=BLUE, mew=1.4, ms=4.4, zorder=5)
    ax.plot(concentrations, [row['unbound_mc_error'] for row in simulations], 's',
            mfc='white', mec=ORANGE, mew=1.3, ms=4.2, zorder=5)
    ax.set(xlabel=r'concentration $c/K_d$', ylabel=r'$(\delta c/c)^2$',
           xlim=(.033, 3000), ylim=(.002, 3e5))
    ax.yaxis.set_major_locator(FixedLocator([10.**n for n in range(-2, 6)]))
    ax.text(.32, .72, r'bound time $T_B/T_v$', transform=ax.transAxes,
            color=BLUE, fontsize=8.5)
    ax.text(.57, .22, r'unbound time $T_U/T_v$', transform=ax.transAxes,
            color=ORANGE, fontsize=8.5)
    ax.text(.74, .025, 'ideal clock', transform=ax.transAxes,
            color=GRAY, fontsize=8.1)
    ax.tick_params(direction='out', length=3, width=.75)
    for extension in ['pdf', 'png']:
        fig.savefig(OUT / ('Fig_S1_clock_simulation.' + extension),
                    bbox_inches='tight', pad_inches=.06)
    plt.close(fig)
    record = {
        'figure': 'Fig. S1',
        'source': 'Saved theory and simulations used for clock-readout validation figureA',
        'trajectories_per_concentration': 40_000,
        'input_sha256': {
            name: hashlib.sha256((OUT / name).read_bytes()).hexdigest()
            for name in [theory_name, simulation_name]
        },
    }
    (OUT / 'supplement_fig_s1_plot.json').write_text(json.dumps(record, indent=2)+'\n')
    print('Saved Fig. S1 from existing data; clock-readout validation figure is unchanged.')


if __name__ == '__main__':
    main()
