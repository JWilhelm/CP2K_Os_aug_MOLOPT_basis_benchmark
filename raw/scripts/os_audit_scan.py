#!/usr/bin/env python3
"""Check the twelve Os primitive H/S runs (checks of audit_90_v2.py) and record the CSR hashes."""
import hashlib
import json
import re
from pathlib import Path

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
SCAN = ROOT / 'os_aug_molopt_20261207/scan'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    results = []
    for j in json.loads((SCAN / 'manifest.json').read_text())['jobs']:
        wd = Path(j['workdir'])
        assert sha(wd / 'input.inp') == j['input_sha256'] and sha(j['basis']) == j['basis_sha256']
        txt = (wd / 'output.out').read_text(errors='replace')
        assert txt.count('PROGRAM ENDED AT') == 1 and txt.count('SCF run converged') == 1, wd
        count = int(re.search(r'The number of warnings for this run is\s*:\s*(\d+)', txt).group(1))
        canonical = 'CELL%CANONICALIZE AUTO keeps the' in txt
        assert count == int(canonical), (wd, count)
        assert (wd / 'cp2k.stderr').stat().st_size == 0
        csr = []
        for k in range(1, 5):
            for kind in ('KS', 'S'):
                p = wd / f"{j['uid']}_primitive_{j['candidate']}-{kind}_SPIN_1_K_{k}-1_0.csr"
                assert p.is_file() and p.stat().st_size > 100
                csr.append(dict(path=str(p), size=p.stat().st_size, sha256=sha(p)))
        results.append(dict(uid=j['uid'], element='Os', candidate=j['candidate'], exponent=j['exponent'],
                            output_sha256=sha(wd / 'output.out'), cp2k_warning_count=count,
                            cell_orientation_warning=canonical, csr=csr))
    dest = SCAN / 'audit.json'
    assert not dest.exists()
    dest.write_text(json.dumps({'scope': '12 Os primitive H/S runs', 'jobs': results}, indent=2) + '\n')
    print('AUDIT_OK', len(results), 'orientation_warnings', sum(r['cell_orientation_warning'] for r in results))


if __name__ == '__main__':
    main()
