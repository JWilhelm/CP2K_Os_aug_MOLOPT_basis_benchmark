#!/bin/bash
#SBATCH --job-name=os_fits
#SBATCH --account=hpc-prf-dyncrys
#SBATCH --partition=normal
#SBATCH --qos=nhr_high_normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=7G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022/os_aug_molopt_20261207/fits/slurm-%j.out
#SBATCH --error=/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022/os_aug_molopt_20261207/fits/slurm-%j.err
set -euo pipefail
R=/scratch/hpc-prf-metdyn/eprop2d1_Jan/06_CP2K_development/072_c2db_ao_basis_optimization_20261022
module load chem CP2K/2026.2-foss-2025b-cpu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd $R
for c in a0 a1 a2; do for f in SZ2 DZ1 DZ2 TZ1 TZ2; do
  srun --exact --ntasks=1 --cpus-per-task=4 python3 os_aug_molopt_20261207/scripts/os_fit.py --family $f --candidate $c > os_aug_molopt_20261207/fits/log_${c}_${f}.txt 2>&1 &
done; done
# control: refit the published Re TZ1 a0 from the October cases (best loss there 0.018407192394590172 eV^2)
W=reoptimization_40_re_fit_window5_v1/Re/a0/TZ1/cases
srun --exact --ntasks=1 --cpus-per-task=4 python3 optimizer_v1/fit_bands_v4.py --family TZ1 \
  --cases $W/4ReO2-1/4ReO2-1_Re_TZ1_a0.npz $W/4ReS2-1/4ReS2-1_Re_TZ1_a0.npz $W/4ReSe2-1/4ReSe2-1_Re_TZ1_a0.npz $W/4ReTe2-1/4ReTe2-1_Re_TZ1_a0.npz \
  --out os_aug_molopt_20261207/fits/control_Re_TZ1_a0 --window-ev 5 --maxiter 600 > os_aug_molopt_20261207/fits/log_control_Re_TZ1_a0.txt 2>&1 &
wait
echo OS_FITS_FINISHED
