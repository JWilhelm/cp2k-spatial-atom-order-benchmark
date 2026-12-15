# Atom order and run time of RI-RS G0W0 in CP2K

Benchmark on Noctua 2 (PC2 Paderborn), 15 December 2026.

## Result

The order of the atoms in the input does not matter for the run time of RI-RS G0W0.
With the atoms in the original order of the input, in random order, and in random order with the
new keyword `SPATIAL_ATOM_ORDER`, the total run times agree within 0-3 % for all systems but one.
The largest difference is 9 % (nanographene with 584 atoms on 1 node: 977 s in random order,
900 s in the original order); it shrinks to 3 % on 4 nodes. The keyword removes this difference
(908 s) but gives no speedup over the original order: an unfavourable atom order does not make
RI-RS slow.

Figure: [results/fig_times.pdf](results/fig_times.pdf) (total run time on 1 and 4 nodes).

| nodes | system | original (s) | random (s) | random + keyword (s) | G0W0 gap orig / rand / rand+kw (eV) |
|---|---|---|---|---|---|
| 1 | AGNR, 214 atoms | 862 | 883 | 860 | 0.811 / 0.811 / 0.811 |
| 1 | Si216 bulk | - | 1738 | 1736 | - / 2.385 / 2.385 |
| 1 | nanographene, 296 atoms | 362 | 370 | 365 | 4.128 / 4.129 / 4.129 |
| 1 | nanographene, 584 atoms | 900 | 977 | 908 | 4.024 / 4.030 / 4.024 |
| 1 | nanographene, 1160 atoms | - | - | 2933 | - / - / 3.997 |
| 4 | AGNR, 214 atoms | 293 | 292 | 293 | 0.811 / 0.811 / 0.811 |
| 4 | Si216 bulk | 516 | 515 | 517 | 2.385 / 2.385 / 2.385 |
| 4 | nanographene, 296 atoms | 143 | 144 | 143 | 4.130 / 4.128 / 4.129 |
| 4 | nanographene, 584 atoms | 354 | 363 | 358 | 4.028 / 4.028 / 4.024 |
| 4 | nanographene, 1160 atoms | - | 1033 | 1001 | - / 3.999 / 3.997 |

A dash marks a run that is not finished yet.

**Accuracy.** The SCF total energies agree to 1e-9 Ha between the three atom orders. The G0W0 gaps
of the nanographenes scatter by up to 6 meV. The same scatter appears for one and the same input
on 1 and on 4 nodes (584 atoms, original order: 4.024 and 4.028 eV), so it does not come from the
atom order; it likely comes from the numerical settings of these inputs, e.g. the matrix filtering
(`EPS_FILTER 1e-10`), which depends on the distribution of the matrix blocks (not tested).

## What was run

`&TOPOLOGY SPATIAL_ATOM_ORDER T` (local patch on the current CP2K master, off by default) renumbers
the atoms along a Morton (Z-order) curve, so that atoms with consecutive numbers are close in space.
Mean distance of atoms with consecutive numbers, original / random / with the keyword:
nanographene 296 atoms 4.35 / 25.5 / 2.47 Å, 584 atoms 4.89 / 48.0 / 2.49 Å,
1160 atoms 4.49 / 94.9 / 2.49 Å, Si293H172 9.20 / 13.1 / 3.70 Å.
The random order is a numpy permutation with seed 2026.

Systems: nanographenes with 296, 584 and 1160 atoms (inputs unchanged from
github.com/RitajTyagi/Low_Scaling_RI-RS_G0W0_CP2K, RI-RS-Opt; non-periodic, all-electron GAPW,
aug-SZV-MOLOPT-ae-mini), an armchair graphene nanoribbon (AGNR, 214 atoms) and bulk Si216 (both
periodic, Gamma point). All variants start from an atomic guess. Each job runs the three variants
one after the other on the same nodes (AMD EPYC Milan, 128 cores per node, 8 MPI ranks x 16 OpenMP
threads per node), on 1 and on 4 nodes.

## Contents

- `runs/n<nodes>_<system>/`: inputs `*_original.inp`, `*_random.inp`, `*_random_keyword.inp`,
  structures `struc.xyz` / `struc_random.xyz`, basis files, outputs `*.out`.
- `scripts/`: `make_variants.py` writes the three variants, `make_inputs_agnr8_si216.py` writes the
  AGNR and Si216 inputs, `run3.sbatch` is the Slurm job, `collect.py` makes the table, the json file
  and the figure.
- `results/`: `table.md`, `results.json` (run times incl. timers of the expensive routines, energies,
  gaps), `fig_times.pdf`.
- `cp2k_patch/spatial_atom_order.patch`: the keyword as a git patch on the current CP2K master.

The runs of the Si293H172 nanocluster (465 atoms) and the 1-node and 4-node runs marked with a dash
were stopped before they finished (inputs are in `runs/`).
