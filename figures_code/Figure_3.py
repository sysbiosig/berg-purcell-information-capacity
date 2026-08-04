# Exported from Figure_3.ipynb
# Generated for external review package.

# %% Cell 1
import numpy as np
import matplotlib.pyplot as plt
from scipy import special
import math
from pathlib import Path

# -----------------------------
# Fig. 3 parameters (edit these)
# -----------------------------
Kd = 1.0          # dissociation constant (sets concentration unit)
k_minus = 1.0     # unbinding rate (sets time unit)
alpha = 1.0       # 1 for ML/event-counting; use 2 for BP occupancy readout (if desired)
N = 1             # number of independent receptors pooled (Fig. 3 is typically N=1)

T_fixed = 10.0    # mean integration time T (arb. units, consistent with Fig. 2 axes)

cmin = 1e-2 * Kd  # lower concentration bound (absolute); dynamic range changes via cmax/cmin

# dynamic range sweep: r = cmax/cmin
r_min, r_max = 10.0, 1e6
num_points = 500

# noisy clock parameters (gamma clock with CV = 1/sqrt(m))
m_values = [10, 100, 1000]

# -----------------------------
# Helpers
# -----------------------------
pref = 1.0 / math.sqrt(2.0 * math.pi * math.e)

def phi(c: float) -> float:
    """Auxiliary angle used in the closed-form integral."""
    x = c / Kd
    s = 2.0 * math.sqrt(x * (1.0 + x)) / (1.0 + 2.0 * x)  # in [0,1]
    s = min(1.0, max(0.0, s))
    return math.asin(s)

def capacity_ideal(T: float, cmin: float, cmax: float) -> float:
    """
    Ideal-timing capacity:
      I(c) = (k_- T N / alpha) / [c(c+Kd)]
      ∫ sqrt(I) dc = sqrt(k_- T N / alpha) * 2[asinh sqrt(c/Kd)]_{cmin}^{cmax}
    """
    B = 2.0 * (math.asinh(math.sqrt(cmax / Kd)) - math.asinh(math.sqrt(cmin / Kd)))
    V = math.sqrt(k_minus * T * N / alpha) * B
    return math.log2(pref * V)

def capacity_noisy_clock(T: float, m: int, cmin: float, cmax: float) -> float:
    """
    Noisy-clock capacity using elliptic-integral closed form:
      ∫ sqrt(I_clock) dc = sqrt(k_- T N / alpha) [F(phi_max|mu) - F(phi_min|mu)]
    with (sigma_T/T)^2 = 1/m  (gamma clock).
    """
    s2 = 1.0 / m  # (sigma_T/T)^2
    mu = 1.0 - s2 * (k_minus * T) / (4.0 * alpha)  # your modulus/parameter

    V = math.sqrt(k_minus * T * N / alpha) * (
        special.ellipkinc(phi(cmax), mu) - special.ellipkinc(phi(cmin), mu)
    )
    return math.log2(pref * V)

# -----------------------------
# Compute curves
# -----------------------------
r = np.logspace(math.log10(r_min), math.log10(r_max), num_points)
r[0] = r_min+ .0001  # avoid exactly r=1 -> integral=0 -> log2(0)

C_ideal = np.empty_like(r)
C_noisy = {m: np.empty_like(r) for m in m_values}

for i, ri in enumerate(r):
    cmax = cmin * ri
    C_ideal[i] = capacity_ideal(T_fixed, cmin, cmax)
    for m in m_values:
        C_noisy[m][i] = capacity_noisy_clock(T_fixed, m, cmin, cmax)

# -----------------------------
# Plot (match your Fig. 3 style)
# -----------------------------
plt.figure(figsize=(5.2, 3.2))
plt.plot(r, C_ideal, label='ideal timing', linewidth=2)
plt.plot(r, C_noisy[10], '--', label='noisy clock (m=10)', linewidth=2)
plt.plot(r, C_noisy[100], ':', label='noisy clock (m=100)', linewidth=2)
plt.plot(r, C_noisy[1000], ':', label='noisy clock (m=1000)', linewidth=2)


plt.xscale('log')
plt.xlabel(r'dynamic range $c_{\max}/c_{\min}$')
plt.ylabel('capacity (bits)')
#plt.title('Capacity vs dynamic range (T fixed)')
plt.ylim(-2, 3.2)   # optional: matches the visible range in your PDF
plt.legend(frameon=False, fontsize=8, loc='upper left')

ax = plt.gca()
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()

out = Path("fig3_capacity_vs_dynamic_range.pdf")
plt.savefig(out)
plt.show()
print(f"Saved: {out.resolve()}")

# %% Cell 2

