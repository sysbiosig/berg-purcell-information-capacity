Limited time resolution: supplementary Table S1 and Fig. S2

From the repository root, run:
    python Figures/limited_resolution_checks.py
Dependencies: Python, NumPy, SciPy and Matplotlib.
This deterministic calculation writes Fig_S2_limited_resolution.pdf/.png,
the table, and the JSON/CSV files documenting values and optimization gaps.
S1 Text Section 2 gives the derivations, numerical method, and scope.

Implementation checks retained from the full supplementary description:
The full-range integral is evaluated independently in ln(c/Kd) and in
p=sin(theta)^2; the results agree within 1e-9 in J. Repeating the regularized
constant integral with its split at z=2 instead of z=1 reproduces kappa
within 1e-11. The saved results are in limited_resolution_checks.json.

The finite-grid bounds concern the finite-grid optimization,
not an upper bound on the continuous-input capacity.
