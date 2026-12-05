Clock-readout validation and supplementary Fig. S1: simulations and figures

From the repository root, run:
    python Figures/clock_readout_validation.py
To redraw the existing data only:
    python Figures/clock_readout_validation.py --plot-only
Requires Python, NumPy, SciPy, Matplotlib. Exact versions and seeds are in
clock_readout_validation_run.json. Outputs use the existing Figures directory; the
full validation figure PDF and PNG are written to the repository root.

Panel A: 40,000 independent Gillespie trajectories per concentration,
c/Kd = 0.1, 1, 10, 100, 1000. k_- = Kd = 1, T = 200. Stationary initial
state. Each trajectory is run until the fixed window T and its final dwell
is clipped exactly. The independent clock readout is Gamma(m=25, T/m=8).
The same clock reading normalizes bound and unbound times of each trajectory.

The saved NPZ contains per-trajectory bound/unbound accumulated times,
clock reading, initial state and switch count, not the complete event list.
Array shape is (5, 40000), with concentrations stored in a separate array.
The CSV gives unbiased sample variances, Monte Carlo standard errors,
linearized theory, and exact finite-window/Erlang moment comparisons.

Error-propagation convention, retained from the original clock-readout validation figure:
    squared relative error = Var(T_state / T_v) / [p(1-p)]^2.
The ideal response slope p(1-p) is used. Neither readout is divided by
E[T/T_v]. With an exact calibration, the values would instead be divided
by E[T/T_v]^2 = (25/24)^2. The plotted theory retains only the leading
switching and clock terms. Finite-clock deviations from that approximation
are therefore expected; the validation uses the exact moments instead.
For Z=T/Tv, E[Z]=m/(m-1), E[Z^2]=m^2/[(m-1)(m-2)], and
Var(Z)=m^2/[(m-1)^2(m-2)]. At m=25 this clock variance is 17.9% above
the leading 1/m approximation. Var(Y_B)=E[Z^2]v+p^2 Var(Z), with
p replaced by 1-p for Y_U. Simply substituting 1/(m-2) for 1/m
does not correct the uncalibrated outputs; 1/(m-2) is CV(Z)^2.

Panel B: asymptotic FI integral at k_-T = 10, N = 1, cmin/Kd = 0.001,
sigma_T/T = 0.1 or 0.3. It is not a simulation-based Shannon capacity estimate.
Its quadrature is independently checked against the analytic ideal integral.

Master seed: 20261204. Ten independent SeedSequence child streams feed
PCG64 generators (receptor then clock at each concentration). The full RNG
spawn keys, package versions, hashes, moment checks and UTC time are saved
in clock_readout_validation_run.json. There was no selection of trajectories or seeds.

Supplementary Fig. S1 contains only the error/simulation comparison. Run:
    python Figures/supplement_fig_s1.py
This reads the saved panel-A theory and simulation CSV files and writes
Figures/Fig_S1_clock_simulation.pdf and .png. It does not rerun simulations
or change the full validation figure. The source-data hashes are saved in
supplement_fig_s1_plot.json.

The run record retains the script hash from the simulation run. The current
source uses descriptive filenames and updated documentation; numerical results
and simulation parameters are unchanged. Current source hashes are recorded in
release_manifest.json.
