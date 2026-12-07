#!/usr/bin/env python3
"""Insert the five six-decimal Os sets into data/BASIS_AUG_MOLOPT_GTH after the existing Os tier-1 set.

usage: os_insert_cp2k.py <direct dir with Os_<F>_compact6.basis + audit.json> <BASIS_AUG_MOLOPT_GTH>
Layout and comment lines as for the Re and Ir sets of the October campaign.
"""
import json
import sys
from pathlib import Path

NAMES = dict(SZ2=('SZV', 2), DZ1=('DZVP', 1), DZ2=('DZVP', 2), TZ1=('TZVP', 1), TZ2=('TZVP', 2))
MATERIALS = (('2OsS2-1', 'OsS2'), ('2OsSe2-1', 'OsSe2'), ('2OsTe2-1', 'OsTe2'), ('1IOsPtBr5-1', 'IOsPtBr5'))


def block(family, direct, rows):
    size, tier = NAMES[family]
    err = {r['uid']: r['gap_error_ev'] for r in rows if r['family'] == family and r['form'] == 'compact6'}
    e = [f'{name} {err[uid]:+.3f}' for uid, name in MATERIALS]
    body = (direct / f'Os_{family}_compact6.basis').read_text().splitlines()[2:]
    return ['', '# pseudopotential: GTH-PBE-q16 (GTH_POTENTIALS)',
            f'# PBE gap error CP2K - ABINIT (eV): {e[0]}; {e[1]}', f'# {e[2]}; {e[3]}',
            f'Os  aug-{size}-MOLOPT-GTH-q16-tier-{tier} aug-{size}-MOLOPT-GTH-tier-{tier}', '1',
            body[0], *(' ' + line for line in body[1:])]


def main():
    direct, target = Path(sys.argv[1]), Path(sys.argv[2])
    rows = json.loads((direct / 'audit.json').read_text())['rows']
    lines = target.read_text().splitlines()
    start = lines.index('Os  aug-SZV-MOLOPT-GTH-q16-tier-1 aug-SZV-MOLOPT-GTH-tier-1')
    end = start + 2 + int(lines[start + 2].split()[3]) + 1  # name, nset, header, exponent rows
    assert lines[end - 1].strip() and not lines[end].strip()
    new = sum((block(f, direct, rows) for f in NAMES), [])
    target.write_text('\n'.join(lines[:end] + new + lines[end:]) + '\n')


if __name__ == '__main__':
    main()
