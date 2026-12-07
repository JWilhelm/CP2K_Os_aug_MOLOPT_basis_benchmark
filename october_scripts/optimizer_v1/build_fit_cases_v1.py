#!/usr/bin/env python3
"""Package verified 150 Ha ABINIT bands and CP2K primitive H/S for fitting."""
import argparse, hashlib, json, re
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
KPTS=np.array([[0,0,0],[.5,0,0],[0,.5,0],[.5,.5,0]])

def csr(path):
    data=np.loadtxt(path)
    i=data[:,0].astype(int)-1; j=data[:,1].astype(int)-1
    n=max(i.max(),j.max())+1
    a=np.zeros((n,n),complex)
    a[i,j]=data[:,2]+1j*data[:,3]
    return a

def bands(path):
    lines=path.read_text().splitlines(); rows=[]; points=[]; vals=[]; nband=None
    for line in lines[1:]:
        if line.lstrip().startswith('kpt#'):
            if points:
                rows.append(vals)
            m=re.search(r'nband=\s*(\d+).*?kpt=\s*([0-9.-]+)\s+([0-9.-]+)\s+([0-9.-]+)',line)
            if not m: raise ValueError('Unrecognized EIG k-point header: '+line)
            nband=int(m.group(1));points.append([float(m.group(i)) for i in (2,3,4)]);vals=[]
        elif points and line.strip():
            vals.extend(float(x) for x in line.split())
    if points: rows.append(vals)
    if len(rows)!=4 or any(len(x)!=nband for x in rows) or not np.allclose(points,KPTS,atol=1e-5):
        raise ValueError(f'{path}: EIG k order/band count mismatch')
    return np.asarray(rows)

def build(uid,element,family,run,out):
    out.mkdir(parents=True,exist_ok=False)
    ref=ROOT/'optimizer_v1/reference_matrices_cholesky_off_v2'/uid
    if uid=='2FeS2-1':ref=ROOT/'optimizer_v1/reference_matrices_cholesky_off_v1'/uid
    assert ref.is_dir()
    xform=ROOT/'optimizer_v1/transforms_v1'/f'{uid}_{element}_{family}.npz'
    z=np.load(xform)
    hs=[];ss=[];src=[]
    for k in range(1,5):
        hfile=ref/f'{uid}_primitive-KS_SPIN_1_K_{k}-1_0.csr'
        sfile=ref/f'{uid}_primitive-S_SPIN_1_K_{k}-1_0.csr'
        h=csr(hfile);s=csr(sfile)
        if h.shape!=s.shape or h.shape[0]!=z['t0'].shape[0]:raise ValueError('CP2K AO dimension differs')
        for name,m in [('H',h),('S',s)]:
            err=np.max(np.abs(m-m.conj().T))/max(np.max(np.abs(m)),1e-12)
            if err>1e-8:raise ValueError(f'{uid} {name} k{k} Hermiticity {err}')
        hs.append(h);ss.append(s)
        src.extend([hfile,sfile])
    targetfile=Path(run)/'inputo_DS2_EIG'
    if not targetfile.exists():targetfile=Path(run)/'inputo_EIG'
    target=bands(targetfile);src.extend([targetfile,xform])
    nocc=int(z['nocc'])
    cbm=np.min(target[:,nocc:]);margin=np.min(target[:,-1]-cbm)
    if margin<5:raise ValueError(f'{uid}: only {margin:.3f} eV above CBM')
    case=out/f'{uid}_{element}_{family}.npz'
    np.savez_compressed(case,h=np.asarray(hs),s=np.asarray(ss),t0=z['t0'],dt=z['dt'],target_ev=target,nocc=nocc)
    report=dict(uid=uid,element=element,family=family,case=str(case),target=str(targetfile),nocc=nocc,
                target_bands=target.shape[1],cbm_margin_ev=float(margin),reference=str(ref),
                sources={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in src},
                case_sha256=hashlib.sha256(case.read_bytes()).hexdigest())
    (out/'manifest.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('uid');ap.add_argument('element');ap.add_argument('family');ap.add_argument('run');ap.add_argument('out',type=Path)
    a=ap.parse_args();print(json.dumps(build(a.uid,a.element,a.family,a.run,a.out),indent=2))
