"""Verify archived data hashes and stored trajectory dimensions."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
F = ROOT / 'Figures'

def main():
    manifest = json.loads((ROOT/'release_manifest.json').read_text())
    for name, expected in manifest['source_files_sha256'].items():
        actual = hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit('Release checksum differs: '+name+' (verify an untouched release)')
    run = json.loads((F/'clock_readout_validation_run.json').read_text())
    for name, expected in run['files_sha256'].items():
        assert hashlib.sha256((F/name).read_bytes()).hexdigest() == expected, name
    with np.load(F/'clock_readout_validation_trajectories.npz', allow_pickle=False) as data:
        print('Stored trajectory arrays:', ', '.join(data.files))
        counts = [a.shape for a in data.values() if a.ndim == 2]
        assert counts and all(shape == (5,40000) for shape in counts), counts
    with (F/'clock_readout_validation_simulation_results.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 5
    run3 = json.loads((F/'fig3_run.json').read_text())
    for name, expected in run3['files_sha256'].items():
        assert hashlib.sha256((F/name).read_bytes()).hexdigest() == expected, name
    assert run3['master_seed'] == 2026120503
    with (F/'fig3_simulation_summary.csv').open() as stream:
        rows3 = list(csv.DictReader(stream))
    with np.load(F/'fig3_samples.npz', allow_pickle=False) as data:
        assert len(rows3) == len(data['p']) == 9
        for key in ('bound_time','unbound_time','clock_factor_Z','clock_readout_Tv',
                    'bound_readout','unbound_readout','initial_bound','switch_count'):
            assert data[key].shape == (9,40000), key
        np.testing.assert_allclose(data['bound_time']+data['unbound_time'],200,rtol=0,atol=2e-10)
        np.testing.assert_allclose(data['bound_readout']+data['unbound_readout'],data['clock_factor_Z'],rtol=1e-14,atol=2e-12)
        for i,row in enumerate(rows3):
            for state in ('bound','unbound'):
                sd = data[state+'_readout'][i].std(ddof=1)
                np.testing.assert_allclose(sd,float(row[state+'_sd']),rtol=1e-13)
                np.testing.assert_allclose(sd/(1-data['p'][i])**2,float(row[state+'_concentration_sd']),rtol=1e-13)
    print('Release and simulation hashes verified; 200,000 clock and 360,000 Fig. 3 records present.')

if __name__ == '__main__': main()
