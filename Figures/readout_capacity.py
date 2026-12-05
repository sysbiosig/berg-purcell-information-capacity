"""Shared long-window FI and plotting helpers for Figures 3 and 4."""
from math import asinh, atan, cos, exp, log, pi, sqrt, tanh
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


OUT = Path(__file__).resolve().parent
KT, S, XMIN = 10., .2, .01
SAMPLING_INTERVALS = ((.001, "#194c3c"), (.01, "#359267"), (.1, "#83b998"))
A, BETA = 2 / KT, KT * S**2 / 2
NORM = sqrt(2 * pi * np.e)  # Single-receptor asymptotic offset, N=1.
STYLES = {
    "bound": ("#21657f", "-"), "unbound": ("#a75719", "-"),
    "ideal": ("#4c4d51", "--"),
}


def weight(t, model, eps=None):
    """c sqrt(I_eff(c)), the integration weight for t = ln(c/Kd)."""
    x = exp(t)
    p, q = x / (1 + x), 1 / (1 + x)
    if model == "ideal":
        return sqrt(p / A)
    if model in ("bound", "unbound"):
        return 1 / sqrt(A / p + (S / (q if model == "bound" else p))**2)
    if model == "sampling":
        # Delta/T = eps/KT; rho = exp(-eps/q).
        # Var(Y) ~ pq*Delta/T*coth(eps/(2q)); dp/dln(c) = pq.
        # Hence c*sqrt(I_lead) = sqrt(KT*p*q/eps*tanh(eps/(2q))).
        if eps is None or eps <= 0:
            raise ValueError("Sampling requires positive k_- Delta")
        return sqrt(KT * p * q / eps * tanh(eps / (2*q)))
    raise ValueError(model)


def area(x, model, eps=None):
    return quad(weight, log(XMIN), log(x), args=(model, eps), epsabs=2e-11, epsrel=2e-11)[0]


def curve(ax, x, y, model, label=None):
    color, ls = STYLES[model]
    ax.plot(x, y, ls=ls, color=color, lw=1.75 if ls == "-" else 1.45,
            label=label, zorder=3 if model == "ideal" else 2)


def point(ax, xy, xytext, label, align="left"):
    ax.plot(*xy, "o", ms=4.1, mew=1., mfc="white", mec="#363636", zorder=5)
    ax.annotate(label, xy=xy, xytext=xytext, ha=align, va="center", fontsize=7.8,
                linespacing=1.22, color="#333333",
                arrowprops=dict(arrowstyle="-", lw=.65, color="#686868", shrinkB=3.5))

