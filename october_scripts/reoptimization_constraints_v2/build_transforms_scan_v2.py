#!/usr/bin/env python3
"""Map fixed and variable CP2K contractions into an uncontracted AO basis."""
import argparse
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
DATA = ROOT.parent / 'CP2K_GW_MAIN/data/BASIS_MOLOPT_UZH_2026.1'
SYMBOLS = 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi'.split()


def all_blocks(path):
    lines = path.read_text().splitlines(); i=0; result={}
    while i<len(lines):
        line=lines[i].strip()
        if not line or line.startswith('#'):
            i+=1;continue
        labels=line.split(); nset=int(lines[i+1]);i+=2;sets=[]
        for _ in range(nset):
            h=list(map(int,lines[i].split()));i+=1
            rows=np.array([[float(v.replace('D','E')) for v in lines[i+j].split()] for j in range(h[3])])
            i+=h[3]
            assert len(h)==4+h[2]-h[1]+1 and rows.shape==(h[3],1+sum(h[4:]))
            sets.append((h,rows))
        for label in labels[1:]:result[labels[0],label]=sets
    return result


def ao_count(sets):
    return sum(n*(2*l+1) for h,_ in sets for l,n in zip(range(h[1],h[2]+1),h[4:]))


def shell_layout(sets):
    """Yield (set index, l, contraction index, AO offset, coefficient column)."""
    ao=0
    for iset,(h,rows) in enumerate(sets):
        ccol=1
        for l,n in zip(range(h[1],h[2]+1),h[4:]):
            for j in range(n):
                yield iset,l,j,ao,ccol+j
                ao+=2*l+1
            ccol+=n


def atom_transform(element,family,ref_sets,trial_sets):
    nref=ao_count(ref_sets);ntrial=ao_count(trial_sets)
    t=np.zeros((nref,ntrial));variables=[]
    assert len(ref_sets)==1 and ref_sets[0][0][1:3]==[0,4]
    rh,rr=ref_sets[0];grid=rr[:,0];n=len(grid)
    # Reference has one contraction per primitive exponent and angular momentum.
    roffset={};offset=0
    for l in range(5):
        roffset[l]=offset;offset+=n*(2*l+1)
    assert offset==nref
    parent_sets=1
    for iset,l,j,ao,ccol in shell_layout(trial_sets):
        h,rows=trial_sets[iset]
        if iset>=parent_sets:
            assert h[1]==h[2]==l and j==0
        for i,a in enumerate(rows[:,0]):
            matching=np.where(np.isclose(grid,a,rtol=1e-12,atol=1e-14))[0]
            assert len(matching)==1,(element,family,l,a)
            ri=int(matching[0]);c=rows[i,ccol]
            for m in range(2*l+1):
                t[roffset[l]+ri*(2*l+1)+m,ao+m]=c
            if iset>=parent_sets and i!=len(rows)-1:
                variables.append((l,i,roffset[l]+ri*(2*l+1),ao,2*l+1))
    assert len(variables)==sum(h[3]-1 for h,_ in trial_sets[parent_sets:])
    return t,variables


def material_transform(uid,element,family,source,reference,trial_path,coord_input=None):
    if coord_input:
        inp=coord_input.read_text()
        match=re.search(r'(?ms)^\s*&COORD\s*$(.*?)^\s*&END COORD\s*$',inp)
        assert match,(uid,coord_input)
        names=[line.split()[0] for line in match.group(1).splitlines() if line.strip()]
        assert all(name in SYMBOLS for name in names)
    else:
        struct=json.loads((ROOT/'structures'/f'{uid}.json').read_text())['1']
        names=[SYMBOLS[z-1] for z in struct['numbers']]
    ref_label=next(n for (e,n) in reference if e==element)
    assert trial_path.is_file()
    trial_blocks=all_blocks(trial_path)
    trial_label=next(n for (e,n) in trial_blocks if e==element)
    pieces=[];npar=None; nocc2=0
    for symbol in names:
        if symbol==element:
            rsets=reference[symbol,ref_label]
            csets=trial_blocks[symbol,trial_label]
            atom_t,variables=atom_transform(symbol,family,rsets,csets)
            q=int(re.search(r'-q(\d+)',trial_label).group(1))
            if npar is None:npar=len(variables)
            assert npar==len(variables)
        else:
            matched=[(n,sets) for (e,n),sets in source.items() if e==symbol and n.startswith('TZVP-MOLOPT-PBE-GTH-q')]
            assert len(matched)==1,(uid,symbol)
            label,csets=matched[0];rsets=csets
            atom_t=np.eye(ao_count(rsets));variables=[]
            q=int(re.search(r'-q(\d+)',label).group(1))
        nocc2+=q
        pieces.append((atom_t,variables))
    assert nocc2%2==0 and npar is not None
    nr=sum(t.shape[0] for t,_ in pieces);nc=sum(t.shape[1] for t,_ in pieces)
    t0=np.zeros((nr,nc));dt=np.zeros((npar,nr,nc))
    ro=co=0
    for t,variables in pieces:
        r,c=t.shape;t0[ro:ro+r,co:co+c]=t
        for p,(_,_,ri,ci,nm) in enumerate(variables):
            for m in range(nm):dt[p,ro+ri+m,co+ci+m]=1.
        ro+=r;co+=c
    return t0,dt,nocc2//2,names


def main():
    p=argparse.ArgumentParser();p.add_argument('--uid',required=True);p.add_argument('--element',required=True)
    p.add_argument('--family',required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--trial-basis',required=True,type=Path);p.add_argument('--reference-basis',required=True,type=Path)
    p.add_argument('--coord-input',type=Path)
    a=p.parse_args();source=all_blocks(DATA)
    reference=all_blocks(a.reference_basis)
    t,dt,nocc,names=material_transform(a.uid,a.element,a.family,source,reference,a.trial_basis,a.coord_input)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(a.out,t0=t,dt=dt,nocc=nocc)
    print(json.dumps(dict(uid=a.uid,element=a.element,family=a.family,
                          nref=t.shape[0],ntrial=t.shape[1],nparameters=len(dt),
                          nocc=nocc,atoms=names,out=str(a.out))))


if __name__=='__main__':main()
