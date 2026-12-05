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
    print('Release and simulation hashes verified; 200,000 trajectory records present.')

if __name__ == '__main__': main()
