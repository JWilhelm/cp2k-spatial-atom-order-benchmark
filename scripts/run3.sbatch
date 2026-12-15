#!/bin/bash
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --exclusive
#SBATCH --no-requeue
# Benchmark of TOPOLOGY%SPATIAL_ATOM_ORDER: RI-RS G0W0 of one system (inputs of Tyagi, Graml, Wilhelm) with the atoms
# in random order + SPATIAL_ATOM_ORDER, in random order, and in the original order, one after the other on the same nodes
# usage: sbatch -N <n> -t <time> -J <name> -D <run dir> run3.sbatch <system> ["<variants>"]
C=/scratch/hpc-prf-dyncrys/eprop2d1_Jan/54_Claude/cp2k_spatial_atom_order
module --force purge; module load DefaultModules; module load toolchain; module load foss/2025b
export CP2K_DATA_DIR=$C/source/data OMP_NUM_THREADS=16 OMP_PLACES=cores OMP_PROC_BIND=true OMP_STACKSIZE=256M
export LD_LIBRARY_PATH=$C/runtime_n1:$LD_LIBRARY_PATH
ulimit -s unlimited
for v in ${2:-random_keyword random original}; do
  srun -c $SLURM_CPUS_PER_TASK $C/runtime_n1/cp2k.psmp -i ${1}_$v.inp -o ${1}_$v.out
done
