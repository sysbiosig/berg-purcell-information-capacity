"""Bound-time occupancy capacity versus observation time and upper concentration."""
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt
from scipy import special
from scipy.integrate import quad


# -----------------------------
# Parameters used in Fig. 2
# (dimensionless units: time in 1/k_- and concentration in K_d)
# -----------------------------
Kd = 1.0
k_minus = 1.0
alpha = 2.0  # Berg--Purcell time-averaged occupancy.
cmin = 1e-2 * Kd
cmax = 1e2 * Kd

pref = 1.0 / math.sqrt(2.0 * math.pi * math.e)

def capacity_ideal(T: float, hi: float = cmax) -> float:
    """Ideal-timing capacity C_A^*(T) from I(c) = (k_-T/alpha)/[c(c+K_d)]."""
    B = 2.0 * (math.asinh(math.sqrt(hi / Kd)) - math.asinh(math.sqrt(cmin / Kd)))
    V = math.sqrt(k_minus * T / alpha) * B
    return math.log2(pref * V)

def _phi(c: float) -> float:
    """Auxiliary angle phi(c) used in the closed form for the noisy-clock integral."""
    x = c / Kd
    return math.atan(2.0 * math.sqrt(x * (1.0 + x)))

def capacity_noisy_clock(T: float, m: int, hi: float = cmax) -> float:
    """Noisy-clock capacity using the elliptic-integral closed form (Eqs. 9–13)."""
    s2 = 1.0 / m  # (sigma_T/T)^2 = 1/m
    mu = 1.0 - s2 * (k_minus * T) / (4.0 * alpha)
    V = math.sqrt(k_minus * T / alpha) * (
        special.ellipkinc(_phi(hi), mu) - special.ellipkinc(_phi(cmin), mu)
    )
    return math.log2(pref * V)

def check_occupancy_normalization(T, m, hi=cmax):
    # Independent reference: integrate Eq. 9 in log concentration, with the BP factor of two.
    def sensitivity(log_x):
        x = math.exp(log_x)
        error = 2 * (1 + x) / (k_minus * T * x) + (1 + x)**2 / m
        return 1 / math.sqrt(error)

    integral = quad(sensitivity, math.log(cmin / Kd), math.log(hi / Kd))[0]
    expected = math.log2(pref * integral)
    actual = capacity_ideal(T, hi) if math.isinf(m) else capacity_noisy_clock(T, m, hi)
    return actual - expected


def main():
    m_styles = [(10, "#21657f", "-"), (100, "#356f89", "-."), (1000, "#477e99", ":")]
    Ts = np.geomspace(1e-2, 1e3, 400)
    uppers = np.geomspace(.1 * Kd, 1e5 * Kd, 481)
    fixed_T = 10 / k_minus
    checks = [check_occupancy_normalization(t, m, hi)
              for t, hi in [*((t, cmax) for t in Ts), *((fixed_T, hi) for hi in uppers)]
              for m in (math.inf, 10, 100, 1000)]
    np.testing.assert_allclose(checks, 0, rtol=0, atol=1e-8)

    plt.rcParams.update({"font.size":8.5, "axes.linewidth":.75})
    fig, (a, b) = plt.subplots(1, 2, sharey=True, figsize=(7.35, 2.98))
    fig.subplots_adjust(left=.094, right=.974, bottom=.31, top=.86, wspace=.20)
    for ax, xs, params, title, xlabel in (
            (a, k_minus*Ts, [(t,cmax) for t in Ts], "A   Fixed concentration range", r"Observation time $k_-T$"),
            (b, uppers/Kd, [(fixed_T,hi) for hi in uppers], "B   Fixed observation time", r"Upper concentration $c_{\max}/K_d$")):
        ax.set_title(title, loc="left", fontsize=9.5, weight="bold", pad=6)
        ax.plot(xs, [capacity_ideal(t,hi) for t,hi in params], "--", color="#4c4d51",
                lw=1.45, label="Ideal BP occupancy", zorder=3)
        for m, color, style in m_styles:
            ax.plot(xs, [capacity_noisy_clock(t,m,hi) for t,hi in params], style,
                    color=color, lw=1.8, label=rf"$m={m}$")
        ax.set(xscale="log", xlim=(xs[0],xs[-1]), ylim=(-3.7,5.3), yticks=range(-3,6), xlabel=xlabel)
        ax.set_xticks(10.**np.arange(round(math.log10(xs[0])),round(math.log10(xs[-1]))+1))
        ax.minorticks_off()
        ax.tick_params(length=3, labelsize=8)
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y", lw=.45, color=".90")
    a.set_ylabel(r"Asymptotic offset $C_A^*$ (bits)")
    fig.legend(*a.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(.52,.025),
               frameon=False, ncol=4, fontsize=8, handlelength=3.2)
    out = Path(__file__).with_name("fig2_bound_time_capacity.pdf")
    fig.savefig(out)
    plt.close(fig)
    print(f"Max error against direct quadrature: {np.max(np.abs(checks)):.3g} bits")


if __name__ == "__main__":
    main()

