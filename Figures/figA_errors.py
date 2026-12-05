"""Build the lower row of main Fig. 3: occupancy and concentration errors.

Symbols are archived Monte Carlo standard deviations from
40,000 trajectories per occupancy.
They are propagated through the local response slope, not a nonlinear inverse.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


OUT = Path(__file__).resolve().parent
KT, R = 200.0, 0.2
BOUND, UNBOUND, IDEAL = "#21657f", "#a75719", "#4c4d51"
MC = np.array([
    # p, SD(p) from bound time, SD(p) from unbound time
    [0.10, 0.0352, 0.1831], [0.20, 0.0544, 0.1635],
    [0.30, 0.0709, 0.1463], [0.50, 0.1064, 0.1068],
    [0.70, 0.1417, 0.0650], [0.80, 0.1612, 0.0440],
    [0.90, 0.1787, 0.0221], [0.95, 0.1907, 0.0112],
])


def occupancy_sds(p):
    q = 1 - p
    v = (2 / KT) * p * q**2
    return np.asarray([np.sqrt((1 + R**2) * v + (R * p)**2),
                       np.sqrt((1 + R**2) * v + (R * q)**2),
                       np.sqrt(v)])


def main():
    x = np.geomspace(.01, 100., 601)
    p = x / (1 + x)
    occ = occupancy_sds(p)
    # For x=c/Kd, dp/dx=(1-p)^2. Apply the same local slope to theory and data.
    conc = occ / (1-p)**2
    bound, unbound, ideal = conc
    pm, sim = MC[:, 0], MC[:, 1:].T
    xm, sim_c = pm / (1-pm), sim / (1-pm)**2
    np.testing.assert_allclose(bound[x == 1], unbound[x == 1])
    assert np.all(bound[x < 1] < unbound[x < 1])
    assert np.all(bound[x > 1] > unbound[x > 1])
    np.testing.assert_allclose(ideal, np.sqrt(2 / KT * x * (1 + x)))
    np.testing.assert_allclose(sim, occupancy_sds(pm)[:2], rtol=.012)

    matplotlib.rcParams.update({"pdf.fonttype": 42, "font.size": 8})
    fig, (ac, ad) = plt.subplots(1, 2, figsize=(533.133/72, 2.5))
    fig.subplots_adjust(left=.083, right=.975, top=.84, bottom=.32, wspace=.41)
    for ax, xx, yy, mx, my, cross in ((ac, p, occ, pm, sim, .5), (ad, x, conc, xm, sim_c, 1.)):
        ax.set_yscale("log")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(which="minor", length=0)
        ax.axvline(cross, color=".65", ls=":", lw=.8)
        ax.plot(xx, yy[0], color=BOUND, lw=1.5, label=r"Bound time $Y_B$")
        ax.plot(xx, yy[1], color=UNBOUND, lw=1.5, label=r"Unbound time $Y_U$")
        ax.plot(xx, yy[2], "--", color=IDEAL, lw=1.1, label="Exact clock")
        for y, color in zip(my, (BOUND, UNBOUND)):
            ax.plot(mx, y, "o", ms=3.2, mfc="white", mec=color, mew=.8)
    ac.set(xlabel=r"Occupancy $p$", ylabel=r"Occupancy SD $\delta p$",
           xlim=(0, 1), ylim=(.00075, .36), xticks=(0, .25, .5, .75, 1))
    ad.set(xscale="log", xlabel=r"Concentration $c/K_d$", ylabel=r"Concentration SD $\delta c/K_d$",
           xlim=(.01, 100), ylim=(.006, 4200), yticks=(.01, .1, 1, 10, 100, 1000))
    for ax, panel, title in ((ac, "c", "Occupancy error"), (ad, "d", "Absolute concentration error")):
        ax.set_title(title, fontsize=9, loc="left", pad=6)
        ax.text(-.17, 1.065, panel, transform=ax.transAxes, fontsize=10, fontweight="bold")
    lines, labels = ac.get_legend_handles_labels()
    marker = Line2D([], [], ls="none", marker="o", ms=3.2, mfc="white", mec=IDEAL)
    fig.legend([*lines, marker], [*labels, "Simulation"], loc="lower center", ncol=4,
               frameon=False, bbox_to_anchor=(.5, 0), fontsize=8)
    fig.savefig(OUT / "figA_errors.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
