#!/usr/bin/env python3
"""Os: best fit per family -> full-precision basis and one-set six-decimal basis, direct CP2K runs, audit.

  export   best valid candidate per family (as export_shortlist_v1.py), then the one-set six-decimal
           form (as merge_round_provisional_v4.py)
  prepare  direct CP2K inputs for both forms on the four Os materials and one farm job
  audit    bands of the direct runs against ABINIT (as audit_direct_shortlist_v2.py)
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
sys.path.insert(0, str(ROOT / 'optimizer_v1'))
from build_transforms import all_blocks  # noqa: E402
from build_fit_cases_v1 import csr, bands  # noqa: E402

OS = ROOT / 'os_aug_molopt_20261207'
SCAN, FITS, OUT = OS / 'scan', OS / 'fits', OS / 'direct'
FAMILIES = ('SZ2', 'DZ1', 'DZ2', 'TZ1', 'TZ2')
CANDIDATES = ('a0', 'a1', 'a2')
UIDS = ('1IOsPtBr5-1', '2OsS2-1', '2OsSe2-1', '2OsTe2-1')
FORMS = ('full', 'compact6')
HA_EV = 27.211386245988
FLOOR = 0.05


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def label_of(path):
    return next(line.split()[1] for line in Path(path).read_text().splitlines() if line.startswith('Os '))


def fitted_sets(family, candidate):
    seed = SCAN / 'trial_seeds' / f'Os_{family}_{candidate}.basis'
    blocks = all_blocks(seed)
    label = next(n for e, n in blocks if e == 'Os')
    sets = blocks['Os', label]
    x = np.load(FITS / candidate / family / 'fit/checkpoint.npz')['x']
    assert len(x) == sum(h[3] - 1 for h, _ in sets[1:])
    p = 0
    for h, a in sets[1:]:
        for i in range(h[3] - 1):
            a[i, 1] += x[p]
            p += 1
    return seed, label, sets


def write_full(family, label, sets):
    lines = [f'Os {label}', str(len(sets))]
    for h, a in sets:
        lines.append(' '.join(map(str, h)))
        lines.extend(' '.join(f'{z:.16E}' for z in row) for row in a)
    path = OUT / f'Os_{family}_full.basis'
    path.write_text('\n'.join(lines) + '\n')
    parsed = all_blocks(path)['Os', label]
    assert all(h == j and np.allclose(a, b, rtol=1e-14, atol=1e-16) for (h, a), (j, b) in zip(sets, parsed))
    return path


def write_compact6(family, label, sets):
    """Parent set plus one added contraction per l on the common exponent grid, one CP2K set."""
    parent_h, parent = sets[0]
    aug = {h[1]: a for h, a in sets[1:]}
    assert parent_h[1] == 0 and all(h[1] == h[2] and h[4] == 1 for h, _ in sets[1:])
    alpha = {float(a[-1, 0]) for a in aug.values()}
    assert len(alpha) == 1
    grid = sorted(set(parent[:, 0]) | alpha, reverse=True)
    assert len(grid) == len(parent) + 1
    index = {x: i for i, x in enumerate(grid)}
    lmax = max(parent_h[2], max(aug))
    cols, counts, offset = [], [], 1
    for l in range(lmax + 1):
        nparent = parent_h[4 + l] if l <= parent_h[2] else 0
        counts.append(nparent + (l in aug))
        for j in range(nparent):
            col = np.zeros(len(grid))
            col[[index[x] for x in parent[:, 0]]] = parent[:, offset + j]
            cols.append(col)
        offset += nparent
        if l in aug:
            col = np.zeros(len(grid))
            for ex, coef in aug[l][:, :2]:
                col[index[ex]] = coef
            cols.append(col)
    matrix = np.column_stack([grid, *cols])
    header = [parent_h[0], 0, lmax, len(grid), *counts]
    lines = [f'Os {label}', '1', ' '.join(map(str, header))]
    lines.extend(' '.join(f'{x: .6f}' for x in row) for row in matrix)
    path = OUT / f'Os_{family}_compact6.basis'
    path.write_text('\n'.join(lines) + '\n')
    (h, rounded), = all_blocks(path)['Os', label]
    assert h == header and np.max(np.abs(rounded - matrix)) <= 5.00000001e-7
    ex = sorted(rounded[:, 0])
    assert ex[0] >= FLOOR and ex[0] / ex[1] >= 0.5 - 1e-12
    lost = int(np.sum((np.abs(matrix[:, 1:]) > 0) & (rounded[:, 1:] == 0)))
    return path, dict(header=header, min_exponent=ex[0], min_next_ratio=ex[0] / ex[1],
                      max_rounding_change=float(np.max(np.abs(rounded - matrix))), lost_coefficients=lost)


def export():
    OUT.mkdir()
    entries = []
    for family in FAMILIES:
        fits = []
        for candidate in CANDIDATES:
            report = FITS / candidate / family / 'fit/report.json'
            if report.is_file():
                r = json.loads(report.read_text())
                fits.append((r['best_loss'], candidate, r['success']))
        assert fits, family
        loss, candidate, success = min(fits)
        seed, label, sets = fitted_sets(family, candidate)
        full = write_full(family, label, sets)
        compact, info = write_compact6(family, label, sets)
        entries.append(dict(family=family, label=label, candidate=candidate, fit_success=success,
                            best_loss_ev2=loss, all_losses={c: l for l, c, _ in fits},
                            seed=str(seed), seed_sha256=sha(seed), full=str(full), full_sha256=sha(full),
                            compact6=str(compact), compact6_sha256=sha(compact), **info))
        print(family, candidate, f'loss {loss:.6g} eV^2', 'converged' if success else 'NOT CONVERGED',
              'min exp', info['min_exponent'], 'ratio', round(info['min_next_ratio'], 3),
              'lost', info['lost_coefficients'])
    (OUT / 'export.json').write_text(json.dumps(dict(entries=entries), indent=2) + '\n')


def prepare():
    entries = json.loads((OUT / 'export.json').read_text())['entries']
    scan = json.loads((SCAN / 'manifest.json').read_text())
    runs = []
    for e in entries:
        for form in FORMS:
            basis = Path(e[form])
            assert sha(basis) == e[f'{form}_sha256']
            for uid in UIDS:
                job, = [j for j in scan['jobs'] if (j['uid'], j['candidate']) == (uid, e['candidate'])]
                template = (Path(job['workdir']) / 'input.inp').read_text()
                assert template.count(job['basis']) == 1
                inp = template.replace(job['basis'], str(basis))
                inp, n = re.subn(r'(BASIS_SET\s+)REF-PRIM-PBE-GTH-q\d+', r'\g<1>' + e['label'], inp)
                assert n == 1
                old = f'{uid}_primitive_{e["candidate"]}'
                assert inp.count(old) == 1
                inp = inp.replace(old, f'{uid}_direct_{e["family"]}_{form}')
                wd = OUT / e['family'] / form / uid
                wd.mkdir(parents=True)
                (wd / 'input.inp').write_text(inp)
                runs.append(dict(family=e['family'], form=form, uid=uid, candidate=e['candidate'],
                                 workdir=str(wd), basis_sha256=sha(basis), input_sha256=sha(wd / 'input.inp')))
    # three streams of 64 cores on one 192-core Otus node
    exe, lib_path = scan['executable'], str(Path(scan['executable']).parent.parent / 'lib')
    streams = [runs[i::3] for i in range(3)]
    body = '\n'.join('(\n' + '\n'.join(
        f'cd {r["workdir"]} && srun --exact --nodes=1 --ntasks=16 --cpus-per-task=4 --cpu-bind=cores '
        f'{exe} -i input.inp -o output.out > cp2k.stdout 2> cp2k.stderr; echo DONE $? {r["family"]} {r["form"]} {r["uid"]}'
        for r in s) + '\n) &' for s in streams)
    libxc = '/opt/software/pc2/SPACK/spack/opt/spack/linux-zen5/libxc-7.1.2-bsr5umvj2cj2zzfkznc35yv2acpcmwpb/lib64'
    (OUT / 'run.sbatch').write_text(f'''#!/bin/bash
#SBATCH --job-name=os_direct
#SBATCH --account=hpc-prf-dyncrys
#SBATCH --partition=normal
#SBATCH --qos=nhr_high_normal
#SBATCH --nodes=1
#SBATCH --ntasks=48
#SBATCH --cpus-per-task=4
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=03:00:00
#SBATCH --output={OUT}/slurm-%j.out
#SBATCH --error={OUT}/slurm-%j.err
set -uo pipefail
module load chem CP2K/2026.2-foss-2025b-cpu
export LD_LIBRARY_PATH={lib_path}:{libxc}:${{LD_LIBRARY_PATH:-}}
export CP2K_DATA_DIR={ROOT.parent}/CP2K_GW_MAIN/data
export OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores OMP_MAX_ACTIVE_LEVELS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{body}
wait
echo OS_DIRECT_FINISHED
''')
    (OUT / 'manifest.json').write_text(json.dumps(dict(runs=runs), indent=2) + '\n')
    print('prepared', len(runs), 'runs')


def gap_check(run):
    wd, uid = Path(run['workdir']), run['uid']
    out = (wd / 'output.out').read_text(errors='replace')
    assert 'PROGRAM ENDED AT' in out and 'SCF run converged' in out, wd
    assert sha(wd / 'input.inp') == run['input_sha256']
    case = json.loads((FITS / run['candidate'] / run['family'] / 'cases' / uid / 'manifest.json').read_text())
    target = Path(case['target'])
    assert sha(target) == case['target_sha256']
    nocc, ref = case['nocc'], bands(target)
    n = ref.shape[1]
    vbm0, cbm0 = ref[:, :nocc].max(), ref[:, nocc:].min()
    pred, conds = [], []
    project = f'{uid}_direct_{run["family"]}_{run["form"]}'
    for k in range(1, 5):
        h, s = (csr(wd / f'{project}-{kind}_SPIN_1_K_{k}-1_0.csr') for kind in ('KS', 'S'))
        h, s = (h + h.conj().T) / 2, (s + s.conj().T) / 2
        d = np.sqrt(np.diag(s).real)
        sev = np.linalg.eigvalsh(s / np.outer(d, d))
        conds.append(float(sev[-1] / sev[0]))
        val, vec = eigh(s)
        mask = val > 1e-5
        assert mask.sum() >= n
        v = vec[:, mask] / np.sqrt(val[mask])
        pred.append(np.linalg.eigvalsh(v.conj().T @ h @ v)[:n] * HA_EV)
    pred = np.asarray(pred)
    vbm, cbm = pred[:, :nocc].max(), pred[:, nocc:].min()
    res = (pred - vbm) - (ref - vbm0)
    window = ((ref - vbm0) >= -5.0) & ((ref - vbm0) <= cbm0 - vbm0 + 5.0)
    warnings = re.findall(r'The number of warnings for this run is\s*:\s*(\d+)', out)
    return dict(run, abinit_gap_ev=float(cbm0 - vbm0), cp2k_gap_ev=float(cbm - vbm),
                gap_error_ev=float((cbm - vbm) - (cbm0 - vbm0)), max_condition=max(conds),
                window_5ev_rms_ev=float(np.sqrt(np.mean(res[window] ** 2))),
                max_abs_band_error_ev=float(np.max(np.abs(res))), warnings=int(warnings[0]),
                stderr_empty=not (wd / 'cp2k.stderr').read_text().strip())


def audit():
    rows = [gap_check(r) for r in json.loads((OUT / 'manifest.json').read_text())['runs']]
    (OUT / 'audit.json').write_text(json.dumps(dict(rows=rows), indent=2) + '\n')
    for r in rows:
        print(f'{r["family"]:4s} {r["form"]:9s} {r["uid"]:12s} gap ABINIT {r["abinit_gap_ev"]:7.3f} '
              f'error {1000 * r["gap_error_ev"]:7.1f} meV  rms {1000 * r["window_5ev_rms_ev"]:6.1f} meV  '
              f'cond {r["max_condition"]:.2e}  warnings {r["warnings"]}  stderr empty {r["stderr_empty"]}')


if __name__ == '__main__':
    dict(export=export, prepare=prepare, audit=audit)[sys.argv[1]]()
