# Os augmented MOLOPT basis sets for CP2K: fit and validation

Inputs, outputs and scripts for the five Os basis sets added to `data/BASIS_AUG_MOLOPT_GTH` of CP2K:
aug-SZV-MOLOPT-GTH-q16-tier-2, aug-DZVP-MOLOPT-GTH-q16-tier-1, aug-DZVP-MOLOPT-GTH-q16-tier-2,
aug-TZVP-MOLOPT-GTH-q16-tier-1 and aug-TZVP-MOLOPT-GTH-q16-tier-2.

## Method

Same procedure as for the Re, Ir, Ru, Rh, Pd, Ni, Fe and Co sets in CP2K (October 2026):

- Parent sets: DZVP-MOLOPT-PBE-GTH-q16 and TZVP-MOLOPT-PBE-GTH-q16 of `BASIS_MOLOPT_UZH`; for aug-SZV the first two s, the first p and the first d contraction of DZVP-MOLOPT-PBE-GTH-q16, as for Re and Ir. Each augmented set adds one contracted function per angular momentum l = 0 ... l_max (tier-1) or l_max + 1 (tier-2), built on the parent exponents plus one diffuse exponent.
- Diffuse exponent: three candidates between 0.05 bohr⁻² and the smallest parent exponent (0.05, 0.0604, 0.0667); the smallest exponent is at least 0.05 and at least half of the next one.
- Fit materials (C2DB monolayers): OsS₂, OsSe₂, OsTe₂, IOsPtBr₅.
- CP2K PBE Kohn-Sham and overlap matrices are computed once in a large primitive basis at four k-points (`raw/scan/`). The contraction coefficients of the added functions are fitted to ABINIT PBE bands (150 Ha plane-wave cutoff, `abinit_reference/`), occupied bands and conduction bands up to 5 eV above the conduction band minimum, with an upper limit on the condition number of the overlap matrix S(k): 1e6 (SZV tier-2), 1e7 (DZVP tier-1), 1e8 (DZVP tier-2), 1e9 (TZVP tier-1), 1e10 (TZVP tier-2) (`raw/fits/`).
- For every set the lowest fit loss is reached with the exponent 0.05 bohr⁻². The fitted set is written as one CP2K set with six decimals and checked with direct CP2K runs against ABINIT, once with full precision and once with six decimals (`raw/direct/`).
- Control: the published Re aug-TZVP-MOLOPT-GTH-q15-tier-1 fit was rerun with the same code and gives the same loss to all printed digits (0.018407192394590172 eV², `raw/fits/control_Re_TZ1_a0/`).

## Table of all test cases

Gap error = PBE band gap of CP2K minus ABINIT (at the four k-points of the fit, (0,0), (½,0), (0,½), (½,½) in units of the reciprocal lattice vectors). Band RMS = RMS deviation of all bands within 5 eV below the valence band maximum and 5 eV above the conduction band minimum, bands aligned at the valence band maximum. Other atoms (S, Se, Te, Pt, Br, I): TZVP-MOLOPT-PBE-GTH of `BASIS_MOLOPT_UZH`, as in the fit. CP2K: PBE, GTH-PBE pseudopotentials, cutoff 600 Ry.

| Basis set | Material | PBE gap ABINIT (eV) | gap error CP2K − ABINIT, full precision (meV) | gap error, six decimals (meV) | band RMS in ±5 eV window (meV) | max. condition number of S(k) |
|---|---|---|---|---|---|---|
| aug-SZV-MOLOPT-GTH-q16-tier-2 | OsS₂ | 1.370 | +49.5 | +49.5 | 151 | 9.7e+05 |
| aug-SZV-MOLOPT-GTH-q16-tier-2 | OsSe₂ | 1.368 | +39.3 | +39.3 | 235 | 7.7e+05 |
| aug-SZV-MOLOPT-GTH-q16-tier-2 | OsTe₂ | 1.212 | -107.3 | -107.3 | 250 | 6.0e+05 |
| aug-SZV-MOLOPT-GTH-q16-tier-2 | IOsPtBr₅ | 0.497 | +35.7 | +35.7 | 299 | 6.8e+03 |
| aug-DZVP-MOLOPT-GTH-q16-tier-1 | OsS₂ | 1.370 | -56.8 | -56.8 | 114 | 9.4e+06 |
| aug-DZVP-MOLOPT-GTH-q16-tier-1 | OsSe₂ | 1.368 | -24.7 | -24.7 | 213 | 6.9e+06 |
| aug-DZVP-MOLOPT-GTH-q16-tier-1 | OsTe₂ | 1.212 | -22.1 | -22.1 | 284 | 3.0e+06 |
| aug-DZVP-MOLOPT-GTH-q16-tier-1 | IOsPtBr₅ | 0.497 | +2.1 | +2.1 | 250 | 1.1e+04 |
| aug-DZVP-MOLOPT-GTH-q16-tier-2 | OsS₂ | 1.370 | -59.0 | -59.0 | 89 | 2.1e+07 |
| aug-DZVP-MOLOPT-GTH-q16-tier-2 | OsSe₂ | 1.368 | -23.6 | -23.6 | 166 | 1.7e+07 |
| aug-DZVP-MOLOPT-GTH-q16-tier-2 | OsTe₂ | 1.212 | -26.9 | -26.9 | 179 | 8.9e+06 |
| aug-DZVP-MOLOPT-GTH-q16-tier-2 | IOsPtBr₅ | 0.497 | +0.9 | +0.9 | 220 | 4.7e+04 |
| aug-TZVP-MOLOPT-GTH-q16-tier-1 | OsS₂ | 1.370 | -56.9 | -56.9 | 101 | 5.5e+06 |
| aug-TZVP-MOLOPT-GTH-q16-tier-1 | OsSe₂ | 1.368 | -25.6 | -25.6 | 183 | 4.7e+06 |
| aug-TZVP-MOLOPT-GTH-q16-tier-1 | OsTe₂ | 1.212 | -22.9 | -22.9 | 224 | 2.9e+06 |
| aug-TZVP-MOLOPT-GTH-q16-tier-1 | IOsPtBr₅ | 0.497 | +1.0 | +1.0 | 204 | 7.0e+04 |
| aug-TZVP-MOLOPT-GTH-q16-tier-2 | OsS₂ | 1.370 | -59.1 | -59.1 | 83 | 9.3e+07 |
| aug-TZVP-MOLOPT-GTH-q16-tier-2 | OsSe₂ | 1.368 | -25.8 | -25.8 | 159 | 5.2e+07 |
| aug-TZVP-MOLOPT-GTH-q16-tier-2 | OsTe₂ | 1.212 | -24.4 | -24.4 | 174 | 2.6e+07 |
| aug-TZVP-MOLOPT-GTH-q16-tier-2 | IOsPtBr₅ | 0.497 | +0.9 | +0.9 | 206 | 6.7e+04 |

| Basis set | exponent of the added functions (bohr⁻²) | fit loss a0 / a1 / a2 (eV²) |
|---|---|---|
| aug-SZV-MOLOPT-GTH-q16-tier-2 | 0.05 | 0.0706 / 0.1767 / 0.1226 |
| aug-DZVP-MOLOPT-GTH-q16-tier-1 | 0.05 | 0.0826 / 0.1240 / 0.1069 |
| aug-DZVP-MOLOPT-GTH-q16-tier-2 | 0.05 | 0.0473 / 0.1023 / 0.1366 |
| aug-TZVP-MOLOPT-GTH-q16-tier-1 | 0.05 | 0.0546 / 0.0868 / 0.1018 |
| aug-TZVP-MOLOPT-GTH-q16-tier-2 | 0.05 | 0.0420 / 0.0665 / 0.0857 |

The fit loss is the mean squared band error (eV²) over the four materials; a0, a1, a2 are the three exponent candidates.

## Files

- `raw/scan/`: CP2K inputs and outputs of the primitive-basis runs, trial bases (`trial_seeds/`).
- `raw/fits/`: case manifests, fit outputs and reports for all 15 fits and the Re control fit.
- `raw/direct/`: the fitted bases (`Os_*_full.basis`, `Os_*_compact6.basis`), the 40 direct CP2K runs and `audit.json` (all numbers of the table).
- `raw/scripts/`: scripts of this fit; `october_scripts/`: the scripts of the October 2026 campaign that they import.
- `abinit_reference/`: ABINIT inputs and band energies of the four materials.

Matrices (`*.csr`), wavefunctions and fit checkpoints are not included (size); the scripts recreate them.
