#!/usr/bin/env python3
"""Frozen-operator, multi-material fit of added AO contraction coefficients.

Each input NPZ contains H and S in a fixed primitive reference basis, T0
mapping fixed parent and seed augmentation AOs to that basis, dT for each
variable contraction coefficient, ABINIT bands sorted over folded k points,
and the number of occupied spin-restricted orbitals. H is never recomputed in
the optimization loop. The H/S producer and CP2K basis exporter are separate.
"""
import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import minimize
from condition_feasible_v1 import find_feasible

HA_EV = 27.211386245988
LIMITS = {'SZ2': 1e6, 'DZ1': 1e7, 'DZ2': 1e8, 'TZ1': 1e9, 'TZ2': 1e10}


def load_case(path):
    z = np.load(path)
    needed = ('h', 's', 't0', 'dt', 'target_ev', 'nocc')
    if any(k not in z for k in needed):
        raise ValueError(f'{path}: missing required input')
    case = {k: z[k] for k in needed}
    h, s, t, dt = (case[k] for k in ('h', 's', 't0', 'dt'))
    if not (h.shape == s.shape and h.ndim in (2,3) and h.shape[-1] == t.shape[0]
            and dt.shape == (dt.shape[0], *t.shape)):
        raise ValueError(f'{path}: inconsistent matrix dimensions')
    if h.ndim == 2:
        h, s = h[None], s[None]
        case['h'], case['s'] = h, s
        case['target_ev'] = case['target_ev'][None]
    if not np.isfinite(h).all() or not np.isfinite(s).all():
        raise ValueError(f'{path}: nonfinite H or S')
    # CP2K CSR text output leaves small roundoff asymmetry. Record it and
    # symmetrize only when it is negligible relative to the matrix scale.
    for key, matrix in (('h', h), ('s', s)):
        defect = float(np.max(np.abs(matrix - matrix.conj().transpose(0,2,1))))
        scale = float(np.max(np.abs(matrix)))
        if defect > 1e-8 * max(scale, 1e-12):
            raise ValueError(f'{path}: {key} Hermiticity defect {defect:g} exceeds relative tolerance')
        case[key] = .5 * (matrix + matrix.conj().transpose(0,2,1))
    h, s = case['h'], case['s']
    case['hermiticity_defect'] = {'h': float(np.max(np.abs(h - h.conj().transpose(0,2,1)))),
                                   's': float(np.max(np.abs(s - s.conj().transpose(0,2,1))))}
    case['name'] = path.stem
    case['nocc'] = int(case['nocc'])
    return case



def freeze_case_subspace(case, x, cutoff=1e-5):
    """Fix CP2K-style canonical AO ranks for a local contraction fit.

    CP2K omits overlap eigenvectors below EPS_EIGVAL. Direct generalized
    diagonalization in the full, nearly singular AO space invents low bands.
    A fixed retained subspace makes the local derivative exact; final
    candidates must still be checked by fresh CP2K diagonalization.
    """
    t = case['t0'] + np.tensordot(x, case['dt'], axes=1)
    projectors=[]; ranks=[]; margins=[]
    for sk in case['s']:
        a = t.T @ sk @ t
        a = .5 * (a + a.conj().T)
        values, vectors = eigh(a, check_finite=False)
        keep = values > cutoff
        if int(keep.sum()) < case['target_ev'].shape[1]:
            raise ValueError(f"{case['name']}: fewer canonical AOs than target bands")
        projectors.append(vectors[:, keep])
        ranks.append(int(keep.sum()))
        margins.append(float(np.min(np.abs(values-cutoff))))
    case['projectors']=projectors
    case['canonical_ranks']=ranks
    case['cutoff_margins']=margins
    return {'ranks':ranks,'minimum_distance_to_cutoff':min(margins),'cutoff':cutoff}

def evaluate_case(case, x, window, cond_limit):
    h, s, t0, dt = (case[k] for k in ('h', 's', 't0', 'dt'))
    if h.ndim == 2:
        h, s = h[None], s[None]
        target_input = case['target_ev'][None]
    else:
        target_input = case['target_ev']
    t = t0 + np.tensordot(x, dt, axes=1)
    hc = np.stack([t.T @ hk @ t for hk in h])
    sc = np.stack([t.T @ sk @ t for sk in s])
    hc = (hc + hc.conj().transpose(0,2,1)) * .5
    sc = (sc + sc.conj().transpose(0,2,1)) * .5
    # Normalize each AO before conditioning so arbitrary contraction amplitude
    # cannot improve or worsen the reported condition number.
    scaled = []
    for sk in sc:
        d = np.real(np.diag(sk))
        if np.any(d <= 0):
            return 1e8, np.zeros_like(x), {'condition': float('inf'), 'valid': False}
        inv = 1/np.sqrt(d)
        scaled.append((inv[:,None]*sk)*inv[None,:])
    sw = np.stack([eigvalsh(sk, check_finite=False) for sk in scaled])
    if np.min(sw[:,0]) <= 0 or not np.isfinite(sw).all():
        return 1e8, np.zeros_like(x), {'condition': float('inf'), 'valid': False}
    cond = float(np.max(sw[:,-1] / sw[:,0]))
    if cond >= cond_limit:
        return 1e7 + 1e3 * np.log(cond / cond_limit), np.zeros_like(x), {'condition': cond, 'valid': False}
    nocc = case['nocc']
    target = target_input
    if target.shape[0] != len(h) or target.shape[1] > t.shape[1] or nocc >= target.shape[1]:
        raise ValueError(f"{case['name']}: target/candidate bands missing")
    if 'projectors' not in case:
        raise ValueError(f"{case['name']}: canonical AO subspace not frozen")
    pairs = []
    for hk,sk,q in zip(hc,sc,case['projectors']):
        ev,vec=eigh(q.conj().T@hk@q, q.conj().T@sk@q, check_finite=False,
                    subset_by_index=(0,target.shape[1]-1))
        pairs.append((ev,q@vec))
    eig = np.stack([p[0] for p in pairs])
    calc_vbm = np.max(eig[:,:nocc])
    kvbm, bvbm = np.unravel_index(np.argmax(eig[:,:nocc]), eig[:,:nocc].shape)
    ref_vbm = np.max(target[:,:nocc])
    ref_cbm = np.min(target[:,nocc:])
    calc = (eig-calc_vbm)*HA_EV
    ref = target-ref_vbm
    mask = np.zeros(target.shape, dtype=bool)
    mask[:,:nocc] = ref[:,:nocc] >= -5.
    mask[:,nocc:] = target[:,nocc:] <= ref_cbm + window
    idx = np.argwhere(mask)
    if not len(idx):
        raise ValueError(f"{case['name']}: empty band window")
    weights = np.where(idx[:,1] < nocc, .35, 1.0)
    residual = calc[mask]-ref[mask]
    loss = float(np.dot(weights, residual * residual) / weights.sum())
    # dε_n/dx = 2 (dT v_n)^T (H - ε_n S) (T v_n).
    de = np.empty((len(x), *eig.shape))
    for k,(ev,v) in enumerate(pairs):
        tv=t@v; hv=h[k]@tv; sv=s[k]@tv
        for p in range(len(x)):
            dv=dt[p]@v
            de[p,k] = 2*np.real(np.sum(dv.conj()*(hv-sv*ev),axis=0))*HA_EV
    grad = np.zeros(len(x))
    for j,(k,b) in enumerate(idx):
        grad += 2*weights[j]*residual[j]*(de[:,k,b]-de[:,kvbm,bvbm])
    grad /= weights.sum()
    return loss, grad, dict(condition=cond, valid=True, rmse_ev=float(np.sqrt(loss)),
                            n_bands=int(len(idx)), max_abs_ev=float(np.max(np.abs(residual))))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--family', required=True, choices=LIMITS)
    p.add_argument('--cases', required=True, nargs='+', type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--window-ev', type=float, default=10.)
    p.add_argument('--maxiter', type=int, default=600)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cases = [load_case(q) for q in args.cases]
    npar = cases[0]['dt'].shape[0]
    if any(c['dt'].shape[0] != npar for c in cases):
        raise ValueError('Material coefficient vectors have different sizes')
    x0 = np.zeros(npar)
    checkpoint = args.out / 'checkpoint.npz'
    if checkpoint.exists():
        x0 = np.load(checkpoint)['x']
    stamp = time.monotonic()
    # Heal overlap conditioning before any expensive band evaluation. The
    # original flat rejection penalty had zero gradient outside the feasible
    # region and could strand L-BFGS-B at an invalid starting candidate.
    x0, feasibility = find_feasible(cases, x0, LIMITS[args.family])
    feasibility['elapsed_seconds'] = time.monotonic() - stamp
    (args.out / 'feasibility.json').write_text(json.dumps(feasibility, indent=2) + '\n')
    if not feasibility['success']:
        raise RuntimeError('No coefficient vector satisfying overlap condition ceiling; see feasibility.json')
    subspaces={c['name']:freeze_case_subspace(c,x0) for c in cases}
    (args.out / 'canonical_subspaces.json').write_text(json.dumps(subspaces,indent=2)+'\n')
    evaluations = 0
    best = {'loss': float('inf')}
    trace = open(args.out / 'trace.jsonl', 'a', buffering=1)

    def objective(x):
        nonlocal evaluations, best
        evaluations += 1
        individual = [evaluate_case(c, x, args.window_ev, LIMITS[args.family]) for c in cases]
        # Equal material weights regardless of cell size or number of bands.
        loss = sum(v[0] for v in individual) / len(cases)
        gradient = sum((v[1] for v in individual), np.zeros(npar)) / len(cases)
        if loss < best['loss'] and all(v[2]['valid'] for v in individual):
            best = {'loss': loss, 'x': x.copy(), 'cases': [v[2] for v in individual]}
            np.savez_compressed(checkpoint, x=x, loss=loss, evaluations=evaluations)
        if evaluations % 10 == 0 or evaluations == 1:
            trace.write(json.dumps(dict(evaluation=evaluations, loss=loss,
                                        seconds=time.monotonic()-stamp,
                                        cases={c['name']:v[2] for c,v in zip(cases,individual)}))+'\n')
        return loss, gradient

    # First measure one complete four-material evaluation before setting a long job.
    initial = objective(x0)
    # Eigenvalues can be stationary for zero mixing even when the band error is
    # large. Probe two small, reproducible perturbations before a local solve.
    rng = np.random.default_rng(20261023)
    starts = [x0, np.clip(x0 + .12*rng.standard_normal(npar), -3., 3.),
              np.clip(x0 + .12*rng.standard_normal(npar), -3., 3.)]
    xstart = min(starts, key=lambda x: objective(x)[0])
    with open(args.out / 'benchmark.json', 'w') as f:
        json.dump(dict(first_evaluation_seconds=time.monotonic()-stamp,
                       initial_loss=initial[0], nmaterials=len(cases), nparameters=npar,
                       window_ev=args.window_ev, condition_limit=LIMITS[args.family]), f, indent=2)
    result = minimize(objective, xstart, method='L-BFGS-B', jac=True,
                      options={'maxiter': args.maxiter, 'ftol': 1e-10, 'gtol': 1e-7,
                               'maxls': 30}, bounds=[(-3.,3.)]*npar)
    report = dict(success=bool(result.success), message=str(result.message),
                  iterations=int(result.nit), evaluations=evaluations,
                  elapsed_seconds=time.monotonic()-stamp,
                  best_loss=best['loss'], final_loss=float(result.fun),
                  cases={c['name']:v for c,v in zip(cases,best.get('cases',[]))},
                  input_sha256={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in args.cases})
    (args.out / 'report.json').write_text(json.dumps(report,indent=2)+'\n')
    trace.close()
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
