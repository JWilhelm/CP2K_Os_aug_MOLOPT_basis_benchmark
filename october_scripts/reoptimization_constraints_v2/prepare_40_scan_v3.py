#!/usr/bin/env python3
"""Prepare independent Otus reference-matrix jobs for an eight-element exponent scan."""
import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
OUT = ROOT / 'reoptimization_40_exponent_scan_v2'
PARENT_INPUTS = ROOT / 'optimizer_v1/reference_matrices_cholesky_off_v2'
FE_S2_INPUT = ROOT / 'optimizer_v1/reference_matrices_cholesky_off_v1/2FeS2-1/input.inp'
OLD_PRIMITIVES = ROOT / 'optimizer_v1/reference_matrices_v3/reference_primitive.basis'
ELEMENTS = ('Fe', 'Co', 'Ni', 'Ru', 'Rh', 'Pd', 'Re', 'Ir')
OLD_PRIMITIVE_PATH = str(OLD_PRIMITIVES)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parse_blocks(text):
    lines = [line.strip() for line in text.splitlines()
             if line.strip() and not line.lstrip().startswith('#')]
    out = {}
    i = 0
    while i < len(lines):
        symbols = lines[i].split()
        assert len(symbols) == 2
        start = i
        nset = int(lines[i + 1])
        i += 2
        for _ in range(nset):
            header = [int(v) for v in lines[i].split()]
            assert len(header) == 4 + header[2] - header[1] + 1
            i += 1 + header[3]
        out[symbols[0]] = lines[start:i]
    return out


def reference_basis(lines, element, alpha):
    assert lines[0].startswith(element + ' REF-PRIM-PBE-GTH-q')
    assert lines[1] == '1'
    header = [int(v) for v in lines[2].split()]
    assert header[1:3] == [0, 4]
    rows = [line.split() for line in lines[3:]]
    assert len(rows) == header[3]
    parent = [float(row[0]) for row in rows[:-1]]
    assert math.isclose(float(rows[-1][0]), min(parent) / 3, rel_tol=1e-12)
    rows[-1][0] = f'{alpha:.6f}'
    grid = sorted({float(row[0]) for row in rows})
    floor = 0.08 if element == 'Ir' else 0.05
    assert grid[0] >= floor and grid[0] / grid[1] >= 0.5
    output = lines[:3] + [' '.join(row) for row in rows]
    return '\n'.join(output) + '\n', min(parent)


def values(element, parent_min):
    floor = 0.08 if element == 'Ir' else 0.05
    lower = max(floor, parent_min / 2)
    # ceil at publication precision protects the half-next rule after rounding.
    lower = math.ceil((lower - 1e-12) * 1e6) / 1e6
    assert lower < parent_min
    candidates = [lower, round(lower + 0.5 * (parent_min - lower), 6),
                  round(lower + 0.8 * (parent_min - lower), 6)]
    assert len(set(candidates)) == 3
    assert all(lower <= alpha < parent_min for alpha in candidates)
    return candidates


def prepare():
    assert ROOT.is_dir() and ROOT.resolve() == ROOT and ROOT.exists()
    assert not OUT.exists()
    build_file = ROOT.parent / 'ACTIVE_CP2K_GW_BUILD.json'
    build = json.loads(build_file.read_text())
    runtime = Path(build['runtime'])
    exe = runtime / 'bin/cp2k.psmp'
    lib = runtime / 'lib/libcp2k.so.2026.2'
    libxc = Path('/opt/software/pc2/SPACK/spack/opt/spack/linux-zen5/libxc-7.1.2-bsr5umvj2cj2zzfkznc35yv2acpcmwpb/lib64')
    assert libxc.is_dir()
    assert sha(exe) == build['hashes']['cp2k.psmp']
    assert sha(lib) == build['hashes']['libcp2k.so.2026.2']
    old_basis = parse_blocks(OLD_PRIMITIVES.read_text())
    assert set(ELEMENTS).issubset(old_basis)
    materials = json.loads((ROOT / 'material_selection_v1.json').read_text())['materials']
    chosen = [m for m in materials if m['element'] in ELEMENTS and
              m['uid'] not in ('1BrClFe-1', '1BrFeI-1')]
    assert len(chosen) == 30 and len({m['uid'] for m in chosen}) == 30
    assert not any(m['element'] == 'Os' for m in chosen)
    OUT.mkdir()
    entries = []
    basis_by_candidate = {}
    for element in ELEMENTS:
        _, parent_min = reference_basis(old_basis[element], element,
                                        max(0.08 if element == 'Ir' else 0.05,
                                            float(old_basis[element][-2].split()[0]) / 2))
        for index, alpha in enumerate(values(element, parent_min)):
            text, check_min = reference_basis(old_basis[element], element, alpha)
            assert math.isclose(check_min, parent_min)
            label = f'a{index}'
            p = OUT / f'{element}_{label}_primitive.basis'
            p.write_text(text)
            basis_by_candidate[element, label] = (p, alpha, parent_min)
    for material in chosen:
        uid = material['uid']
        element = material['element']
        source = FE_S2_INPUT if uid == '2FeS2-1' else PARENT_INPUTS / uid / 'input.inp'
        assert source.is_file(), source
        original = source.read_text()
        assert original.count(OLD_PRIMITIVE_PATH) == 1
        assert original.count(f'PROJECT {uid}_primitive') == 1
        assert original.count('KPOINT ') == 4
        assert original.count('CHOLESKY OFF') == 1
        assert len(re.findall(r'(?m)^\s*&KS_CSR_WRITE ON\s*$', original)) == 1
        assert len(re.findall(r'(?m)^\s*&S_CSR_WRITE ON\s*$', original)) == 1
        for index in range(3):
            label = f'a{index}'
            basis_path, alpha, parent_min = basis_by_candidate[element, label]
            wd = OUT / element / label / uid
            wd.mkdir(parents=True)
            assert wd.resolve().is_relative_to(ROOT)
            inp = original.replace(OLD_PRIMITIVE_PATH, str(basis_path))
            inp = inp.replace(f'PROJECT {uid}_primitive', f'PROJECT {uid}_primitive_{label}')
            assert inp != original and inp.count(str(basis_path)) == 1
            (wd / 'input.inp').write_text(inp)
            data = ROOT.parent / 'CP2K_GW_MAIN/data/BASIS_MOLOPT_UZH_2026.1'
            pseudo = ROOT / 'c2db_basis_optimization_20261022/GTH_SOC_POTENTIALS_snapshot_v1'
            script = f'''#!/bin/bash
#SBATCH --job-name=ao40_{element}_{label}_{uid}
#SBATCH --account=hpc-prf-rqsued
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --ntasks-per-node=16
#SBATCH --cpus-per-task=4
#SBATCH --mem=400G
#SBATCH --time=01:00:00
#SBATCH --chdir={wd}
#SBATCH --output={wd}/slurm-%j.out
#SBATCH --error={wd}/slurm-%j.err
set -euo pipefail
unset HISTFILE
export TMPDIR={wd}/tmp XDG_CACHE_HOME={wd}/cache XDG_CONFIG_HOME={wd}/config
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME"
module load chem CP2K/2026.2-foss-2025b-cpu
export LD_LIBRARY_PATH={runtime}/lib:{libxc}:${{LD_LIBRARY_PATH:-}}
export CP2K_DATA_DIR={ROOT.parent}/CP2K_GW_MAIN/data
export OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores OMP_MAX_ACTIVE_LEVELS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c preflight.sha256
ldd -r {exe} > ldd.txt
! grep -Eq 'not found|undefined symbol' ldd.txt
grep -F '{lib}' ldd.txt
srun --nodes=1 --ntasks=16 --ntasks-per-node=16 --cpus-per-task=4 --cpu-bind=cores {exe} -i input.inp -o output.out > cp2k.stdout 2> cp2k.stderr
echo CP2K_REFERENCE_JOB_FINISHED
'''
            (wd / 'run.sbatch').write_text(script)
            files = [wd / 'input.inp', wd / 'run.sbatch', basis_path,
                     data, pseudo, exe, lib]
            assert all(p.is_file() for p in files)
            (wd / 'preflight.sha256').write_text(''.join(f'{sha(p)}  {p}\n' for p in files))
            entries.append(dict(uid=uid, element=element, candidate=label,
                                exponent=alpha, parent_minimum=parent_min,
                                source_input=str(source), source_input_sha256=sha(source),
                                basis=str(basis_path), basis_sha256=sha(basis_path),
                                input_sha256=sha(wd / 'input.inp'),
                                script_sha256=sha(wd / 'run.sbatch'),
                                workdir=str(wd), account='hpc-prf-rqsued',
                                status='PREPARED_NOT_SUBMITTED'))
    assert len(entries) == 90
    manifest = dict(scope='30 fit materials x 3 constrained exponent samples; Os excluded; two Fe spin-mismatched materials excluded from fit',
                    purpose='New primitive CP2K H/S operator data for subsequent coefficient fitting and adaptive exponent refinement; no scientific acceptance from these jobs alone',
                    user_constraints={'Ir_minimum': 0.08, 'other_minimum': 0.05,
                                      'smallest_to_next_minimum_ratio': 0.5},
                    build_file=str(build_file), build_file_sha256=sha(build_file),
                    executable=str(exe), executable_sha256=sha(exe),
                    library=str(lib), library_sha256=sha(lib), jobs=entries)
    (OUT / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('PREPARED', len(entries), 'independent jobs in', OUT)


if __name__ == '__main__':
    prepare()
