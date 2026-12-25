#!/usr/bin/env python3
"""Replay stored inputs of the k-epsilon scheme and compare with the stored results.

usage: replay.py CAPTURE PROGRAM CASE [CASE ...]
CAPTURE/CASE holds operands.RR.SSSS and results.RR.SSSS (rank, step) written by the
reference model: five 4-byte integers nx,ny,nz,i0,j0, then 8-byte arrays with one halo row.
Prints, per field, the largest difference relative to the value at the same point.
"""
import pathlib
import subprocess
import sys
import tempfile

import numpy as np

DT = dict(channel=180., seamount=120.)                # all others 60 s
ZOB = dict(channel=.02, bottom=.02, seamount=.01)     # all others 0
FIELDS = 'tke', 'gls', 'Akv', 'Akt'
LIMIT = 1e-12

capture, program, cases = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
failed = False
for case in cases:
    worst, points, files = np.zeros(4), 0, sorted((capture/case).glob('operands.*'))
    assert files, f'no operands in {capture/case}'
    for path in files:
        with tempfile.NamedTemporaryFile() as out:
            subprocess.run([program, path, out.name, str(DT.get(case, 60.)), str(ZOB.get(case, 0.))], check=True)
            new = np.fromfile(out.name)
        with open(path.with_name(path.name.replace('operands', 'results')), 'rb') as f:
            nx, ny, nz = np.fromfile(f, 'i4', 5)[:3]
            ref = np.fromfile(f, count=5*(nz+1)*(ny+2)*(nx+2)).reshape(5, nz+1, ny+2, nx+2)[:4, :, 1:-1, 1:-1]
        new = new.reshape(4, nz+1, ny, nx)
        assert np.isfinite(new).all()
        diff = abs(new-ref)/np.maximum(abs(ref), 1e-300)
        diff[new == ref] = 0
        worst = np.maximum(worst, diff.max(axis=(1, 2, 3)))
        points += new[0].size
    failed |= worst.max() > LIMIT
    print(f'{case:9s} {len(files):3d} calls {points:9d} points ', *(f'{n} {w:.1e}' for n, w in zip(FIELDS, worst)))
sys.exit(int(failed))
