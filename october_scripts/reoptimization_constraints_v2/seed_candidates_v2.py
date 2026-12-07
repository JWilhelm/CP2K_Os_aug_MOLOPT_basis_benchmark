#!/usr/bin/env python3
"""Prepare fixed-parent trial bases aligned with the fresh primitive scan."""
import hashlib
import json
from pathlib import Path

ROOT = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022')
SCAN = ROOT / 'reoptimization_40_exponent_scan_v2'
OUT = SCAN / 'trial_seeds_v2'
FAMILIES = ('SZ2', 'DZ1', 'DZ2', 'TZ1', 'TZ2')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def edit(source, alpha, element, family):
    lines = source.read_text().splitlines()
    idx = next(i for i, line in enumerate(lines) if line.startswith(element + ' aug-' + family + '-'))
    nset = int(lines[idx + 1])
    assert nset >= 2
    pos = idx + 2
    parent = []
    updated = []
    for block in range(nset):
        h = [int(x) for x in lines[pos].split()]
        n = h[3]
        rows = [lines[pos + i].split() for i in range(1, n + 1)]
        if block == 0:
            parent = [float(row[0]) for row in rows]
        else:
            assert n == len(parent) + 1
            assert sorted(float(row[0]) for row in rows[:-1]) == sorted(parent)
            assert float(rows[-1][0]) < min(parent)
            rows[-1][0] = f'{alpha:.6f}'
            assert min(float(row[0]) for row in rows) == alpha
            updated.append(block)
            for i, row in enumerate(rows, start=1):
                lines[pos + i] = ' '.join(row)
        pos += n + 1
    assert len(updated) == nset - 1
    assert min(parent) > alpha
    distinct = sorted(set(parent + [alpha]))
    assert distinct[0] / distinct[1] >= 0.5
    assert distinct[0] >= (0.08 if element == 'Ir' else 0.05)
    return '\n'.join(lines) + '\n', min(parent)


def main():
    manifest = json.loads((SCAN / 'manifest.json').read_text())
    by_element = {}
    for job in manifest['jobs']:
        key = (job['element'], job['candidate'])
        by_element[key] = job['exponent']
    assert len(by_element) == 24
    assert not OUT.exists()
    OUT.mkdir()
    entries = []
    for (element, candidate), alpha in sorted(by_element.items()):
        for family in FAMILIES:
            source = ROOT / 'optimizer_v1/initial_contractible_v4' / f'{element}_{family}.basis'
            assert source.is_file()
            body, parent_min = edit(source, alpha, element, family)
            dest = OUT / f'{element}_{family}_{candidate}.basis'
            dest.write_text(body)
            entries.append(dict(element=element, family=family, candidate=candidate,
                                alpha=alpha, parent_min=parent_min, source=str(source),
                                source_sha256=sha(source), path=str(dest), sha256=sha(dest)))
    assert len(entries) == 120
    (OUT / 'manifest.json').write_text(json.dumps({'purpose': 'Unfitted trial seeds; no basis accepted',
                                                  'scan_manifest_sha256': sha(SCAN / 'manifest.json'),
                                                  'bases': entries}, indent=2) + '\n')
    print('PREPARED trial seeds', len(entries), 'manifest sha', sha(OUT / 'manifest.json'))


if __name__ == '__main__':
    main()
