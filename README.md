# From Berg–Purcell precision bounds to clock-limited information capacity

Code accompanying the manuscript **"From Berg–Purcell precision bounds to
clock-limited information capacity"** (preprint: arXiv:2607.21249,
https://arxiv.org/abs/2607.21249).

The study is entirely analytical: there are no experimental datasets. This
repository contains the code that reproduces the quantitative figures directly
from the closed-form expressions derived in the manuscript.

Repository: https://github.com/sysbiosig/berg-purcell-information-capacity

## Contents

```
figures_code/
  Figure_2.py   / Figure_2.ipynb    -> Fig 2  (capacity vs. mean integration time T)
  Figure_3.py   / Figure_3.ipynb    -> Fig 3  (capacity vs. concentration dynamic range)
  FIGURE_GENERATION_README.md       -> figure-to-script mapping and notes
```

Each figure is provided both as a Jupyter notebook and as an exported,
readable Python script; the two are equivalent.

Figure 1 is a hand-edited schematic (illustrating the noisy-clock model) and
is not produced by code; it is therefore not included here.

## Reproducing the figures

```bash
pip install -r requirements.txt
python figures_code/Figure_1.py
python figures_code/Figure_2.py
python figures_code/Figure_3.py
```

Figures 2 and 3 evaluate the capacity integrals in closed form (the ideal-timing
arcsinh integral and the clock-limited incomplete elliptic integral of the
first kind, via `scipy.special.ellipkinc`). All model parameters
(`Kd`, `k_minus`, `cmin`, `cmax`, `T`, clock steps `m`) are set at the top of
each script in dimensionless units (time in `1/k_-`, concentration in `K_d`).

## Requirements

Python 3 with `numpy`, `scipy`, and `matplotlib` (see `requirements.txt`).

## License

MIT (see `LICENSE`).

## Citation

See `CITATION.cff`. Please cite the associated manuscript.
