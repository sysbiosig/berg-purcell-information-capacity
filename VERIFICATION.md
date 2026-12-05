# Release verification

Checked on 5 December 2026 using Python 3.9.13, NumPy 1.21.5, SciPy 1.9.1,
Matplotlib 3.5.2 and TeX Live.

- All supplied source-file and simulation-data checksums verified.
- Rebuilt all figures with `python reproduce.py` in an isolated copy, using saved
  simulation results and recomputing the deterministic numerical calculations.
- Recomputed the Fig. S2 finite-grid capacity brackets and Table S1; results agree
  with the archived CSV values (relative tolerance 1e-10, absolute 1e-12).
- Recomputed the clock-readout validation figure Monte Carlo errors directly from all 200,000 stored
  trajectory records; summary values agree to relative tolerance 1e-13.
- The original simulation was not rerun to publish this release. Its saved seed,
  software versions and data remain unchanged.
- Fig. 3 historical-source limitations are described in DATA_README.md.
