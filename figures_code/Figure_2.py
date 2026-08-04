# Exported from Figure_2.ipynb
# Generated for external review package.

# %% Cell 1
import numpy as np
import matplotlib.pyplot as plt
from scipy import special
import math, os
from pathlib import Path


# -----------------------------
# Parameters used in Fig. 2
# (dimensionless units: time in 1/k_- and concentration in K_d)
# -----------------------------
Kd = 1.0
k_minus = 1.0
alpha = 1.0  # 1 for ML; set to 2 for Berg--Purcell occupancy estimate
cmin = 1e-2 * Kd
cmax = 1e2 * Kd

pref = 1.0 / math.sqrt(2.0 * math.pi * math.e)

def capacity_ideal(T: float) -> float:
    """Ideal-timing capacity C_A^*(T) from I(c) = (k_-T/alpha)/[c(c+K_d)]."""
    B = 2.0 * (math.asinh(math.sqrt(cmax / Kd)) - math.asinh(math.sqrt(cmin / Kd)))
    V = math.sqrt(k_minus * T / alpha) * B
    return math.log2(pref * V)

def _phi(c: float) -> float:
    """Auxiliary angle phi(c) used in the closed form for the noisy-clock integral."""
    x = c / Kd
    s = 2.0 * math.sqrt(x * (1.0 + x)) / (1.0 + 2.0 * x)  # in [0,1]
    s = min(1.0, max(0.0, s))
    return math.asin(s)

def capacity_noisy_clock(T: float, m: int) -> float:
    """Noisy-clock capacity using the elliptic-integral closed form (Eqs. 9–13)."""
    s2 = 1.0 / m  # (sigma_T/T)^2 = 1/m
    mu = 1.0 - s2 * (k_minus * T) / (4.0 * alpha)
    V = math.sqrt(k_minus * T / alpha) * (
        special.ellipkinc(_phi(cmax), mu) - special.ellipkinc(_phi(cmin), mu)
    )
    return math.log2(pref * V)

# T range shown in the manuscript figure
Ts = np.logspace(-2, 3, 400)

C_ideal = np.array([capacity_ideal(T) for T in Ts])
C_m10   = np.array([capacity_noisy_clock(T, 10) for T in Ts])
C_m100  = np.array([capacity_noisy_clock(T, 100) for T in Ts])
C_m1000  = np.array([capacity_noisy_clock(T, 1000) for T in Ts])


plt.figure(figsize=(5.2, 3.6))
plt.plot(Ts, C_ideal, label='ideal timing', linewidth=2)
plt.plot(Ts, C_m10,   '--', label=r'noisy clock ($m=10$)', linewidth=2)
plt.plot(Ts, C_m100,  ':',  label=r'noisy clock ($m=100$)', linewidth=2)
plt.plot(Ts, C_m1000,  ':',  label=r'noisy clock ($m=1000$)', linewidth=2)
plt.xscale('log')
plt.xlabel(r'integration time $T$ (arb. units)')
plt.ylabel(r'  capacity (bits)')
plt.legend(frameon=False, fontsize=8, loc='upper left')
ax = plt.gca()
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()

out = Path("fig2_integration_time_vs_dynamic_range.pdf")
plt.savefig(out)
plt.show()
print(f"Saved: {out.resolve()}")

# %% Cell 2

# %% Cell 3

