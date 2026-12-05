# Numerical data and provenance

`release_manifest.json` records SHA-256 hashes of the supplied code, numerical
data and figure sources.

## Clock-readout validation and supplementary Fig. S1

`Figures/clock_readout_validation_trajectories.npz` contains five groups of 40,000 independent
trajectories, at concentration ratios 0.1, 1, 10, 100 and 1000. Stored variables
include accumulated bound and unbound time, independent Erlang clock duration,
initial state and switch count. Complete event-time lists are not stored.

Simulation summaries, propagated errors, deterministic theory curves and RNG
configuration are supplied as `clock_readout_validation_*.csv` and
`clock_readout_validation_run.json`. The NPZ and all data hashes agree with that run record.
The original recorded script hash predates documentation and filename updates; the current
script hash is in `release_manifest.json`. See `Figures/clock_readout_validation_README.txt`
for conventions and reproduction commands.

## Main Fig. 3

Panels A/B are supplied as archived vector artwork in
`Figures/fig3_readout_distributions.pdf`. The original generating script, cloud
samples and random seed are not available in the archive. Figure assembly
reuses this artwork, rather than claiming to regenerate those samples.

The simulation symbols in panels C/D are the rounded standard deviations in
`Figures/figA_errors.py` (`MC`). Their historical calculation used 40,000 Gillespie
trajectories per occupancy, k_minus = Kd = 1, T = 200, and an independent log-normal
multiplicative clock Z with mean 1 and coefficient of variation 0.2. The original
raw trajectories and seed for this earlier calculation are not archived. The
published symbols are reproduced from the supplied summaries; analytical curves
are recalculated. This limitation does not apply to the separately archived
clock-readout validation simulation described above.

Panels E/F are recomputed from the Fisher-information integrals in
`Figures/readout_capacity.py`.

## Limited time resolution

`Figures/fig4_resolution_comparison.csv` records the full-range numerical FI
integral and rounded small-spacing formula. `fig4_capacity_curves.csv` and
`fig3_fig4_reference_curves.csv` preserve reference capacity curves.

`Figures/limited_resolution_table.csv`, `limited_resolution_variance.csv`,
`limited_resolution_count_capacity.csv` and `limited_resolution_checks.json`
contain the asymptotic expansion check, exact finite-window variance checks,
finite-grid capacity brackets and grid-refinement results. Reproduce them with
`python Figures/limited_resolution_checks.py`. Detailed scope and checks are
documented in `Figures/limited_resolution_README.txt`.
