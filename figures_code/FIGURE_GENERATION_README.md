# Figure Generation Sources

This folder contains the source notebooks and exported Python scripts used to
generate the quantitative manuscript figures.

## Mapping

- `Figure_2.ipynb` and `Figure_2.py`
  - Generates: `fig2_integration_time_vs_dynamic_range.pdf`
  - Manuscript figure: Figure 2, asymptotic capacity versus mean integration time.

- `Figure_3.ipynb` and `Figure_3.py`
  - Generates: `fig3_capacity_vs_dynamic_range.pdf`
  - Manuscript figure: Figure 3, asymptotic capacity versus concentration dynamic range.

## Note on Figure 1

Figure 1 is a schematic of the noisy-clock model that was edited manually
after an initial draft. It is not reproduced by code and is not included in
this repository.

## Notes

The `.py` files were exported from the notebooks for easier inspection. They
are intended as readable source scripts, not as a separately maintained
codebase.

All model parameters (Kd, k_-, cmin, cmax, T, clock steps m) are set at the
top of each script in dimensionless units (time in 1/k_-, concentration in Kd).
