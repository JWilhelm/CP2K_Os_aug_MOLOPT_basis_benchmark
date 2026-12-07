#!/usr/bin/env python3
"""Os exponent scan: primitive CP2K H/S runs for three diffuse exponents on the four Os materials.

Same inputs, basis construction and exponent candidates as prepare_40_scan_v3.py of the October
campaign (its functions are imported unchanged); the twelve runs share one Slurm job.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
sys.path.insert(0, str(ROOT / 'reoptimization_constraints_v2'))
from prepare_40_scan_v3 import (OLD_PRIMITIVES, OLD_PRIMITIVE_PATH, PARENT_INPUTS,  # noqa: E402
                                parse_blocks, reference_basis, values)

OUT = ROOT / 'os_aug_molopt_20261207/scan'
UIDS = ('1IOsPtBr5-1', '2OsS2-1', '2OsSe2-1', '2OsTe2-1')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    build = json.loads((ROOT.parent / 'ACTIVE_CP2K_GW_BUILD.json').read_text())
    runtime = Path(build['runtime'])
    exe, lib = runtime / 'bin/cp2k.psmp', runtime / 'lib/libcp2k.so.2026.2'
    assert sha(exe) == build['hashes']['cp2k.psmp'] and sha(lib) == build['hashes']['libcp2k.so.2026.2']
    materials = json.loads((ROOT / 'material_selection_v1.json').read_text())['materials']
    assert sorted(m['uid'] for m in materials if m['element'] == 'Os') == sorted(UIDS)
    old_basis = parse_blocks(OLD_PRIMITIVES.read_text())['Os']
    _, parent_min = reference_basis(old_basis, 'Os', max(0.05, float(old_basis[-2].split()[0]) / 2))
    OUT.mkdir(parents=True)
    candidates = {}
    for index, alpha in enumerate(values('Os', parent_min)):
        text, check_min = reference_basis(old_basis, 'Os', alpha)
        assert math.isclose(check_min, parent_min)
        path = OUT / f'Os_a{index}_primitive.basis'
        path.write_text(text)
        candidates[f'a{index}'] = (path, alpha)
    jobs = []
    for uid in UIDS:
        source = PARENT_INPUTS / uid / 'input.inp'
        original = source.read_text()
        assert original.count(OLD_PRIMITIVE_PATH) == 1 and original.count(f'PROJECT {uid}_primitive') == 1
        for label, (basis, alpha) in candidates.items():
            wd = OUT / 'Os' / label / uid
            wd.mkdir(parents=True)
            inp = original.replace(OLD_PRIMITIVE_PATH, str(basis))
            inp = inp.replace(f'PROJECT {uid}_primitive', f'PROJECT {uid}_primitive_{label}')
            (wd / 'input.inp').write_text(inp)
            jobs.append(dict(uid=uid, element='Os', candidate=label, exponent=alpha,
                             parent_minimum=parent_min, source_input=str(source),
                             source_input_sha256=sha(source), basis=str(basis),
                             basis_sha256=sha(basis), input_sha256=sha(wd / 'input.inp'),
                             workdir=str(wd)))
    libxc = '/opt/software/pc2/SPACK/spack/opt/spack/linux-zen5/libxc-7.1.2-bsr5umvj2cj2zzfkznc35yv2acpcmwpb/lib64'
    runs = '\n'.join(
        f'cd {j["workdir"]} && srun --nodes=1 --ntasks=16 --cpus-per-task=4 --cpu-bind=cores '
        f'{exe} -i input.inp -o output.out > cp2k.stdout 2> cp2k.stderr && echo DONE {j["candidate"]} {j["uid"]}'
        for j in jobs)
    (OUT / 'run.sbatch').write_text(f'''#!/bin/bash
#SBATCH --job-name=os_scan
#SBATCH --account=hpc-prf-dyncrys
#SBATCH --partition=normal
#SBATCH --qos=nhr_high_normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=4
#SBATCH --mem=400G
#SBATCH --time=01:00:00
#SBATCH --output={OUT}/slurm-%j.out
#SBATCH --error={OUT}/slurm-%j.err
set -euo pipefail
module load chem CP2K/2026.2-foss-2025b-cpu
export LD_LIBRARY_PATH={runtime}/lib:{libxc}:${{LD_LIBRARY_PATH:-}}
export CP2K_DATA_DIR={ROOT.parent}/CP2K_GW_MAIN/data
export OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores OMP_MAX_ACTIVE_LEVELS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{runs}
echo OS_SCAN_FINISHED
''')
    (OUT / 'manifest.json').write_text(json.dumps(dict(
        scope='Os: 4 fit materials x 3 constrained exponent candidates (as prepare_40_scan_v3)',
        executable=str(exe), executable_sha256=sha(exe), jobs=jobs), indent=2) + '\n')
    print('PREPARED', len(jobs), 'runs; candidates', {k: v[1] for k, v in candidates.items()},
          'parent minimum', parent_min)


if __name__ == '__main__':
    main()
