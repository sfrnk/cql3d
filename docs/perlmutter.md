# CQL3D Turbo on Perlmutter

The best settings for one CPU node, measured on 2026-12-29 at 300 x 600 points in velocity space with 24 and 60 flux surfaces. All measurements are in [performance.md](performance.md), section "Perlmutter".

**In short: one MPI rank, one thread for each flux surface, threads spread over the node, and OpenBLAS instead of LibSci.**

## Settings

| Setting | 60 surfaces | 24 surfaces |
|---|---|---|
| MPI ranks, `srun -n` | 1 | 1 |
| `OMP_NUM_THREADS` | 60 | 24 |
| `srun -c`, with `--cpu-bind=cores` | 256 | 256 |
| `OMP_PLACES` | `cores` | `cores` |
| `OMP_PROC_BIND` | `spread` | `spread` |
| Whole run | ITER, 1 step: 3 s | test 3, 2 steps: 4 s |
| Memory | 16 GB | 6 GB |

For another number of surfaces (`lrz` in `cqlinput`), use as many threads as there are surfaces. More have nothing to do in the velocity-space solve, and made runs with 24 and 60 surfaces slower. For the same reason the 128 ranks of the old batch script were a waste: ITER took 48 s with them.

## Build, once

```bash
module load cpu python              # "cpu": else the MPI library for GPUs is linked
make/build_openblas.sh              # OpenBLAS in ~/opt/openblas
make -j8 cql3d BUILD=perlmutter-gnu
```

Load `cpu` and `python` again in each new shell before `make`. Do not build with `BLAS=system`, which is LibSci: its LU gives wrong results when several threads call it.

## Run

As a batch job, from the directory with `cqlinput`:

```bash
CQL3D_TURBO=~/cql3d_turbo sbatch ~/cql3d_turbo/make/perlmutter/perl_batchscript_mpi_gnu
```

`CQL3D_TURBO` is the directory of the code. In the script, set `OMP_NUM_THREADS` to the number of surfaces (it has 60), and your account and time limit. In an interactive job (`salloc -N 1 -C cpu -q interactive -t 30 -A ACCOUNT`):

```bash
export OMP_NUM_THREADS=60 OMP_PLACES=cores OMP_PROC_BIND=spread
srun -n 1 -c 256 --cpu-bind=cores ~/cql3d_turbo/exec/xcql3d_perlmutter-gnu
```

## In `cqlinput`

- **`iactst="disabled"`**, the default. `"enabled"` is a check for debugging, and is on in several test inputs. With radial transport it takes 0.46 s per step with 60 surfaces.
- **Binary RF files** (`rdcfile`) are read faster than text: convert them with `python/rdc_text2bin.py`.

## What makes no difference

Huge pages, `--mem-bind=local` and Lustre striping. Interleaved memory (`numactl --interleave=all`) may gain 5% with radial transport and 60 surfaces, which is within the scatter.

## What makes it slower

- **More ranks,** also one for each NUMA domain: 8 x 8 takes 4.1 s in ITER, 1 x 60 takes 3.2 s.
- **`OMP_PROC_BIND=close`:** 11 to 13% for the whole run.

## Tests

In an interactive job, `make test BUILD=perlmutter-gnu` runs the regression tests with `srun`.

## Not tried

Several nodes, GPUs, and the build with Intel compilers (`perlmutter-intel`).
