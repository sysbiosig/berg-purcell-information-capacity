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

Panels A–D are regenerated from a common dataset of 40,000 stationary Gillespie
trajectories at each occupancy 0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 0.80, 0.90
and 0.95 (360,000 records). `Figures/fig3_samples.py` reuses the direct Gillespie
simulator in `clock_readout_validation.py`. Parameters are k_minus = Kd = 1,
T = 200, and an independent log-normal multiplicative clock Z with mean 1 and
coefficient of variation 0.2. The PCG64 master seed is **2026120503**.

`Figures/fig3_samples.npz` archives accumulated bound and unbound time, the clock
factor and clock readout, both normalized outputs, initial state and switch count.
Complete event-time lists are not stored. `fig3_run.json` records RNG streams,
software versions, hashes and exact finite-window moment checks.
The recorded simulation-script hash identifies the original data-generating
version; the current script restores the earlier panel layout and annotations
without changing the simulation or saved samples. Its current hash is in
`release_manifest.json`.

Each marginal histogram in A or B uses all 40,000 samples for its occupancy;
each scatter cloud shows the first 1,500 in stored order, with no reselection.
Histogram bin counts are in `fig3_histograms.csv`. C and D read sample standard
deviations from `fig3_simulation_summary.csv`, calculated directly from the raw
outputs (ddof=1), with no rounded hard-coded values. These are new simulations
replacing the earlier artwork and summaries, not recovered historical samples.
The saved seed was rerun independently and all stored sample arrays and summary
CSVs reproduced exactly in the recorded software environment.

Panels E/F are recomputed from the Fisher-information integrals in
`Figures/readout_capacity.py`.

Rebuild from the archived samples with `python reproduce.py --only fig3`, or
regenerate the samples with `python reproduce.py --only fig3 --rerun-simulations`.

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
