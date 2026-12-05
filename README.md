# From Berg–Purcell precision bounds to clock-limited information capacity

Code and generated numerical data for the work by Michał
Komorowski (preprint: https://arxiv.org/abs/2607.21249).

Repository: https://github.com/sysbiosig/berg-purcell-information-capacity

## Versions

- [`arxiv-v1`](https://github.com/sysbiosig/berg-purcell-information-capacity/releases/tag/arxiv-v1)
  preserves the original analytical figure-generation code at commit
  `0b4bbcbfa2c6f0cb84d49647ad636ddefb66a974`.
- [`v2`](https://github.com/sysbiosig/berg-purcell-information-capacity/releases/tag/v2)
  contains the bound/unbound readout comparison, stochastic simulations,
  numerical capacity calculations and periodically observed occupancy as a
  model of limited time resolution.

No experimental data were generated. Numerical results, simulation summaries and
archived trajectory-level variables are supplied with the code. See
[DATA_README.md](DATA_README.md) for what is available for each figure.

## Installation and reproduction

Python 3 with NumPy, SciPy and Matplotlib is required:

```bash
python -m pip install -r requirements.txt
python verify_saved_data.py
python reproduce.py
```

The runner rebuilds Figs. 1–4, the clock-readout validation figure, supplementary Figs. S1 and S2, and Table S1.
It uses saved simulation results by default; the deterministic finite-grid
capacity calculation for Fig. S2 is recalculated. Figures 1 and 3 also require
`pdflatex` with `standalone`, `tikz`, `lmodern`, `amsmath` and `graphicx`
(for example, TeX Live).

```bash
python reproduce.py --only fig2 fig4 s1
python reproduce.py --only clock s1 --rerun-simulations
python reproduce.py --only fig3 --rerun-simulations
```

The second command regenerates the 200,000 trajectories used for clock-readout validation and Fig. S1
with the recorded seed. It takes longer and overwrites their saved results and
metadata in the working copy. The third command regenerates all 360,000
trajectories for Fig. 3A–D using seed 2026120503. Keep a clean release copy
for numerical comparison; run timestamps and PDF metadata can change.

The archived clock-readout simulation used Python 3.9.13, NumPy 1.21.5, SciPy 1.9.1
and Matplotlib 3.5.2. Versions and RNG details are in
`Figures/clock_readout_validation_run.json`. PDF metadata, fonts and rendering can differ
between installations; compare the numerical source files.

## Figure and data map

| Item | Source | Output |
| --- | --- | --- |
| Fig. 1 | `Figures/fig1_hybrid.tex` and `fig1_hybrid_drawing.tex` | `Figures/fig1_hybrid.pdf` |
| Fig. 2 | `Figures/fig2_capacity.py` | `Figures/fig2_bound_time_capacity.pdf` |
| Fig. 3 | `Figures/fig3_samples.py`, `fig3_asymmetry.py`, `figA_errors.py`, `readout_capacity.py`, `fig3_asymmetry.tex` | `Figures/fig3_asymmetry.pdf` |
| Fig. 4 | `Figures/fig4_limited_time_resolution.py`, shared helpers and reference curves | `Figures/fig4_limited_time_resolution.pdf` |
| Clock-readout validation | `Figures/clock_readout_validation.py` | `Clock_readout_validation.pdf` |
| Fig. S1 | `Figures/supplement_fig_s1.py`; saved clock-readout validation figure results | `Figures/Fig_S1_clock_simulation.pdf` |
| Table S1 and Fig. S2 | `Figures/limited_resolution_checks.py` | table CSV/LaTeX, checks JSON, `Figures/Fig_S2_limited_resolution.pdf` |

## Interpretation

Capacity curves generally use the stated long-window/asymptotic Fisher-information
approximation. Negative offsets do not mean negative mutual information.
Finite-grid Blahut–Arimoto brackets in Fig. S2 bracket the specified discrete-input
optimization, not the continuous-input capacity. Limited time resolution is
modeled by periodic state observations, not a hard dwell-time detector cutoff.

The clock-readout simulations use an independent Erlang clock and the error-propagation
convention in `Figures/clock_readout_validation_README.txt`. The Fig. 3 comparison
uses a log-normal multiplicative clock. These are separate calculations.

## License and citation

MIT; see [LICENSE](LICENSE). Please cite the associated manuscript and identify
the release used. Citation metadata is provided in [CITATION.cff](CITATION.cff).
