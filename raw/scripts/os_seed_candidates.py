#!/usr/bin/env python3
"""Os trial seeds: parent set unchanged, added diffuse exponent = scan candidate (edit() of seed_candidates_v2)."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
sys.path.insert(0, str(ROOT / 'reoptimization_constraints_v2'))
from seed_candidates_v2 import FAMILIES, edit  # noqa: E402

SCAN = ROOT / 'os_aug_molopt_20261207/scan'
OUT = SCAN / 'trial_seeds'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    alphas = {j['candidate']: j['exponent'] for j in json.loads((SCAN / 'manifest.json').read_text())['jobs']}
    assert len(alphas) == 3 and not OUT.exists()
    OUT.mkdir()
    entries = []
    for candidate, alpha in sorted(alphas.items()):
        for family in FAMILIES:
            source = ROOT / 'optimizer_v1/initial_contractible_v4' / f'Os_{family}.basis'
            body, parent_min = edit(source, alpha, 'Os', family)
            dest = OUT / f'Os_{family}_{candidate}.basis'
            dest.write_text(body)
            entries.append(dict(element='Os', family=family, candidate=candidate, alpha=alpha,
                                parent_min=parent_min, source=str(source), source_sha256=sha(source),
                                path=str(dest), sha256=sha(dest)))
    (OUT / 'manifest.json').write_text(json.dumps({'purpose': 'Unfitted Os trial seeds', 'bases': entries}, indent=2) + '\n')
    print('PREPARED trial seeds', len(entries))


if __name__ == '__main__':
    main()
