"""Rebuild the figures; use archived simulation results unless requested."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
FIGURES = ROOT / 'Figures'

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only', nargs='+', choices=['fig1','fig2','fig3','fig4','clock','s1','s2'],
                        default=['fig1','fig2','fig3','fig4','clock','s1','s2'])
    parser.add_argument('--rerun-simulations', action='store_true',
                        help='Rerun the simulations for selected Fig. 3 and clock-validation panels.')
    args = parser.parse_args()
    selected = set(args.only)
    if args.rerun_simulations and selected.intersection({'clock','s1'}): selected.add('clock')
    env = dict(os.environ)
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        env.setdefault(key, '1')
    def python(name, *extra):
        print('Running', name, *extra, flush=True)
        subprocess.run([sys.executable, str(FIGURES/name), *extra], cwd=ROOT, env=env, check=True)
    def latex(name):
        binary = shutil.which('pdflatex')
        if binary is None:
            raise SystemExit('pdflatex is required for Figs. 1 and 3; install TeX Live or select other figures.')
        print('Compiling', name, flush=True)
        subprocess.run([binary, '-interaction=nonstopmode', '-halt-on-error', name],
                       cwd=FIGURES, env=env, check=True, stdout=subprocess.DEVNULL)
    if 'fig1' in selected: latex('fig1_hybrid.tex')
    if 'fig2' in selected: python('fig2_capacity.py')
    if 'fig3' in selected:
        python('fig3_samples.py', *([] if args.rerun_simulations else ['--plot-only']))
        python('fig3_asymmetry.py')
        latex('fig3_asymmetry.tex')
    if 'fig4' in selected: python('fig4_limited_time_resolution.py')
    if 'clock' in selected:
        python('clock_readout_validation.py', *([] if args.rerun_simulations else ['--plot-only']))
    if 's1' in selected: python('supplement_fig_s1.py')
    if 's2' in selected: python('limited_resolution_checks.py')
    print('Requested figures and calculations completed.', flush=True)

if __name__ == '__main__': main()
