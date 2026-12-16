# ExCALI_v1

ExCALI_v1 is a Fortran Lambert solver for elliptic zero-revolution transfers.

## What you need

- **gfortran** (GNU Fortran). Check that it is installed by running `gfortran --version` in a terminal.
  - Windows: install [MSYS2](https://www.msys2.org), then run `pacman -S mingw-w64-ucrt-x86_64-gcc-fortran` in the MSYS2 terminal, and add `C:\msys64\ucrt64\bin` to your PATH.
  - Mac: `brew install gcc`
  - Linux: `sudo apt install gfortran`
- About 1 GB of free disk space, for the benchmark dataset

## Folder contents

| File | What it is |
|---|---|
| `solver/excali_v1.F90` | The solver |
| `examples/example.f90` | A short example that calls the solver |
| `benchmark/gen_dataset.f90` | Makes 5,000,000 random test problems with exact (quad-precision) answers |
| `benchmark/bench.f90` | Measures the solver's accuracy and speed on those problems |

## How to run

Open a terminal in this folder and type the commands below, one line at a time. They work in PowerShell, Mac Terminal and Linux shells. In the old Windows Command Prompt (cmd), leave out the `./`.

### 1. Run the example

```
gfortran -cpp -O3 solver/excali_v1.F90 examples/example.f90 -o example
./example
```

It prints the velocities for one Lambert problem, then for a batch of three.

### 2. Make the test problems (once)

```
gfortran -O2 -fopenmp benchmark/gen_dataset.f90 -o gen_dataset
./gen_dataset 5000000 dataset.bin 2 1
```

- This writes `dataset.bin` (820 MB) and takes a few minutes. It uses all CPU cores.
- The arguments are: number of problems, output file, random seed, number of problem groups.
- The same seed gives the same problems on any computer.
- For a quick test, use `50000` instead of `5000000`.

### 3. Build and run the benchmark

Serial build (one problem at a time, no SIMD):

```
gfortran -cpp -O3 -fno-tree-vectorize -fno-tree-slp-vectorize solver/excali_v1.F90 benchmark/bench.f90 -o bench_serial
./bench_serial dataset.bin
```

Vectorized build (32 problems at a time with SIMD instructions):

```
gfortran -cpp -O3 -march=native -fno-trapping-math -DEXCALI_VECTOR solver/excali_v1.F90 benchmark/bench.f90 -o bench_vectorized
./bench_vectorized dataset.bin
```

Each run takes about 10 seconds and prints the accuracy and the time per problem.

- Close other programs while it runs, because they slow down the timings.
- Both builds use a single CPU thread.

## Expected results

Measured on 5,000,000 problems, Intel Core Ultra 7 265:

| | Serial | Vectorized |
|---|---:|---:|
| Median error | 2.4e-16 | 2.2e-16 |
| 99.9% error | 3.4e-13 | 3.4e-13 |
| Max error | 2.5e-9 | 2.4e-9 |
| Pass | 99.968% | 99.968% |
| No solution (refused) | 1,551 | 1,551 |
| Time per problem, batch | ~72 ns | ~31 ns |
| Time per problem, one per call (Q = 1) | ~107 ns | ~99 ns |

- The errors should match on any computer. The times depend on the CPU.
- **Error** is the largest velocity error at either end, max(|ΔV1|, |ΔV2|), compared with the exact answer. Units are DU/TU with μ = 1.
- **Pass** means both errors are within 1e-10 + 1e-10·|v_true|.
- **No solution** counts transfer angles within about 0.06° of 0° or 360°, which the solver refuses.

## Use the solver in your own code

```fortran
use excali_v1_mod, only: dp, excali_v1
call excali_v1(R1, R2, dt, mu, H, V1, V2, Q)
```

| Argument | Size | Meaning |
|---|---|---|
| `R1`, `R2` | `(3,Q)` | Departure and arrival positions |
| `dt` | `(Q)` | Time of flight |
| `mu` | number | Gravitational parameter (any consistent units) |
| `H` | `(3,Q)` | Direction of the orbit normal; it picks the prograde or retrograde transfer |
| `V1`, `V2` | `(3,Q)` | Output: departure and arrival velocities |
| `Q` | integer | Number of problems in this call |

- Each column is one problem. Solving many problems in one call is faster per problem.
- Refused problems return NaN velocities.
- Compile `solver/excali_v1.F90` together with your code, with `-cpp`. See the example in step 1.

## If something goes wrong

| Problem | Fix |
|---|---|
| `gfortran: command not found` / `not recognized` | gfortran is not installed or not on your PATH. See "What you need". |
| Windows: the program closes or reports a missing `.dll` | Add `-static` to the `gfortran` command and build again. |
| `cannot open dataset` | Run step 2 first, in the same folder. |
| `-march=native` is not supported (e.g. Apple M-series Mac) | Use `-mcpu=native` instead. |
| Out of disk space in step 2 | Use a smaller number of problems, e.g. `500000`. |
