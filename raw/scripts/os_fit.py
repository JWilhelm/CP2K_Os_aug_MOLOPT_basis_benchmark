#!/usr/bin/env python3
"""Fit of one Os family/exponent candidate: build the four frozen-H/S cases, then fit_bands_v4.

Same case construction as build_case_scan_v2.py and the same fit call as run_fit_scan_v2.py
(5 eV conduction window, 600 iterations); only the paths point to the Os scan.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
sys.path.insert(0, str(ROOT / 'optimizer_v1'))
from build_fit_cases_v1 import csr, bands  # noqa: E402
sys.path.insert(0, str(ROOT / 'reoptimization_constraints_v2'))
from build_transforms_scan_v2 import all_blocks, material_transform, DATA  # noqa: E402

OS = ROOT / 'os_aug_molopt_20261207'
SCAN = OS / 'scan'
TARGETS = ROOT / 'references_buffer_plus4_nscf_remaining_v1'
UIDS = ('1IOsPtBr5-1', '2OsS2-1', '2OsSe2-1', '2OsTe2-1')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build_case(uid, family, candidate, out):
    primitive = SCAN / f'Os_{candidate}_primitive.basis'
    trial = SCAN / 'trial_seeds' / f'Os_{family}_{candidate}.basis'
    audited = [x for x in json.loads((SCAN / 'audit.json').read_text())['jobs']
               if (x['uid'], x['candidate']) == (uid, candidate)]
    assert len(audited) == 1
    wd = SCAN / 'Os' / candidate / uid
    t0, dt, nocc, names = material_transform(uid, 'Os', family, all_blocks(DATA),
                                             all_blocks(primitive), trial)
    h, s = [], []
    for k in range(1, 5):
        paths = [wd / f'{uid}_primitive_{candidate}-{kind}_SPIN_1_K_{k}-1_0.csr' for kind in ('KS', 'S')]
        for path in paths:
            assert [x['sha256'] for x in audited[0]['csr'] if x['path'] == str(path)] == [sha(path)]
        hk, sk = (csr(path) for path in paths)
        assert hk.shape == sk.shape == (t0.shape[0], t0.shape[0])
        h.append(hk)
        s.append(sk)
    target = TARGETS / uid / 'inputo_EIG'
    eig = bands(target)
    assert eig.shape[0] == 4 and 0 < nocc < eig.shape[1]
    cbm_margin = float(np.min(eig[:, -1]) - np.min(eig[:, nocc:]))
    assert cbm_margin >= 5.0
    out.mkdir(parents=True)
    case = out / f'{uid}_Os_{family}_{candidate}.npz'
    np.savez_compressed(case, h=np.asarray(h), s=np.asarray(s), t0=t0, dt=dt, target_ev=eig, nocc=nocc)
    (out / 'manifest.json').write_text(json.dumps(dict(
        uid=uid, family=family, candidate=candidate, target=str(target), target_sha256=sha(target),
        primitive_sha256=sha(primitive), trial_sha256=sha(trial), nocc=nocc, nband=int(eig.shape[1]),
        nref=int(t0.shape[0]), ntrial=int(t0.shape[1]), nparameters=int(len(dt)),
        cbm_margin_ev=cbm_margin, atoms=names, case_sha256=sha(case)), indent=2) + '\n')
    return case


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--family', required=True)
    p.add_argument('--candidate', required=True)
    a = p.parse_args()
    wd = OS / 'fits' / a.candidate / a.family
    assert not wd.exists()
    cases = [build_case(uid, a.family, a.candidate, wd / 'cases' / uid) for uid in UIDS]
    with (wd / 'fit.stdout').open('w') as out, (wd / 'fit.stderr').open('w') as err:
        rc = subprocess.run([sys.executable, str(ROOT / 'optimizer_v1/fit_bands_v4.py'),
                             '--family', a.family, '--cases', *map(str, cases),
                             '--out', str(wd / 'fit'), '--window-ev', '5', '--maxiter', '600'],
                            stdout=out, stderr=err).returncode
    print('OS_FIT_FINISHED', a.family, a.candidate, 'returncode', rc)
    raise SystemExit(rc)


if __name__ == '__main__':
    main()
