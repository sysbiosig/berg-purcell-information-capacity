# Release verification

Presentation update checked on 7 December 2026: restored the earlier layout,
axes and annotations in Fig. 3A/B, including the overlapping/separated labels.
Replotted from the saved samples without rerunning simulations. The raw sample
archive, seed/run record, summary CSV, histogram CSV and C–F artwork are
byte-for-byte unchanged. Release checksums and data verification pass.

Checked on 5 December 2026 using Python 3.9.13, NumPy 1.21.5, SciPy 1.9.1,
Matplotlib 3.5.2 and TeX Live.

- Rebuilt all figures with `python reproduce.py`, using archived stochastic
  records and recomputing the deterministic numerical calculations.
- Regenerated Fig. 3A–D using the archived Gillespie simulator, with 40,000
  trajectories at each of nine occupancies and master seed 2026120503.
  An independent repeat produced identical arrays in every NPZ field and
  identical summary and histogram CSV files (360,000 trajectories).
- Checked Fig. 3 simulation means and variances against exact stationary
  finite-window and log-normal-clock moments. All mean and variance deviations
  were below six Monte Carlo standard errors; checks are in `fig3_run.json`.
  Checked accumulated-time complements and shared-clock cancellation.
- Recomputed the Fig. S2 finite-grid capacity brackets and Table S1; results agree
  with the archived CSV values (relative tolerance 1e-10, absolute 1e-12).
- Recomputed the clock-readout validation figure Monte Carlo errors directly from all 200,000 stored
  trajectory records; summary values agree to relative tolerance 1e-13.
  This separate Erlang-clock simulation was not rerun in this update.
- Fig. 4 reference-curve comparisons use explicit numerical tolerances rather
  than exact floating-point equality. Independent quadrature agrees.
- `python verify_saved_data.py` checks the release manifest, both simulation
  archives, record dimensions, time complements and Fig. 3 summary values.

The two simulation archives contain 560,000 trajectory records in total.
PDF metadata and run timestamps may differ on reproduction; numerical arrays
and summaries are the relevant reproducibility targets.
