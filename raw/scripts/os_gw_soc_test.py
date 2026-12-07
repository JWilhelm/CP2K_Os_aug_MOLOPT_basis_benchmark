#!/usr/bin/env python3
"""OsS2 G0W0+SOC with aug-DZVP-MOLOPT-GTH-q16-tier-1 read by name from the changed BASIS_AUG_MOLOPT_GTH."""
import re
from pathlib import Path
OS = Path('/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022/os_aug_molopt_20261207')
src = (OS / 'direct/DZ1/compact6/2OsS2-1/input.inp').read_text()
inp = src.replace('PROJECT 2OsS2-1_direct_DZ1_compact6', 'PROJECT OsS2_G0W0_SOC')
inp = re.sub(r'    BASIS_SET_FILE_NAME .*\n    BASIS_SET_FILE_NAME .*\n',
             f'    BASIS_SET_FILE_NAME {OS}/gw_soc_test/BASIS_AUG_MOLOPT_GTH\n', inp)
inp = re.sub(r'(?s)    &KPOINTS.*?&END KPOINTS\n',
             '    &KPOINTS\n      SCHEME MONKHORST-PACK 6 6 1\n      PARALLEL_GROUP_SIZE -1\n    &END KPOINTS\n', inp)
inp = re.sub(r'(?s)    &PRINT\n      &KS_CSR_WRITE.*?    &END PRINT\n', '', inp)
inp = inp.replace('      &PRINT\n        &RESTART ON\n          BACKUP_COPIES 0\n        &END RESTART\n      &END PRINT\n', '')
inp = inp.replace('      ADDED_MOS 24\n', '      ADDED_MOS -1\n')
inp = inp.replace('BASIS_SET aug-DZ1-MOLOPT-PBE-GTH-q16', 'BASIS_SET aug-DZVP-MOLOPT-GTH-q16-tier-1')
inp = inp.replace('BASIS_SET TZVP-MOLOPT-PBE-GTH-q6', 'BASIS_SET aug-DZVP-MOLOPT-GTH-q6-tier-1')
inp = inp.replace('&END DFT\n', '&END DFT\n  &PROPERTIES\n    &BANDSTRUCTURE\n      &GW\n        &AUTO_RI\n          RI_AO_RATIO 3.0\n        &END AUTO_RI\n      &END GW\n'
                  '      &SOC\n      &END SOC\n    &END BANDSTRUCTURE\n  &END PROPERTIES\n')
inp = inp.replace('      PERIODIC XYZ\n', '      PERIODIC XY\n')
assert 'PERIODIC XY\n' in inp and 'KS_CSR' not in inp and inp.count('aug-DZVP-MOLOPT-GTH-q16-tier-1') == 1
(OS / 'gw_soc_test/input.inp').write_text(inp)
