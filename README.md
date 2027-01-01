# ExCALI v1 and v1.1

Fortran solvers for Lambert's problem: given two positions and a time of flight, find the velocities at both ends. They solve **elliptic transfers with less than one revolution**.

These are earlier versions of [ExCALI](https://github.com/Ossama-Abdelkhalik-Lab/ExCALI). The current version also covers hyperbolas and multiple revolutions, so use that one for new work.

| Version | File | First guess |
|---|---|---|
| **v1.1** (newer and better, use this one) | `solver/excali_v1_1.F90` | 256 x 128 table, and contour rectangles that stay farther from the 360° limit |
| v1 (older) | `solver/excali_v1.F90` | 64 x 32 table |

**Use v1.1.** On some short arcs with long flight times, v1 returns wrong velocities without a warning. v1.1 fixes this and is about as fast. v1 is kept only so that earlier results can be reproduced.

Both then follow the same steps: a thin contour rectangle around the guess gives the root as a ratio of two sums, and one Newton step corrects it. If the guess picked the wrong rectangle, the solver tries again with the right one.

[docs/METHOD.md](docs/METHOD.md) has the equations, the rectangles and the cases the solver refuses.

## Try it

You need gfortran (`brew install gcc`, `sudo apt install gfortran`, or [MSYS2](https://www.msys2.org) with `pacman -S mingw-w64-ucrt-x86_64-gcc-fortran` on Windows).

```
gfortran -cpp -O3 solver/excali_v1_1.F90 examples/example.f90 -o example
./example
```

This prints the velocities for one problem, then for three problems in one call.

## Use it in your code

```fortran
use excali_v1_1_mod, only: dp, excali_v1_1
call excali_v1_1(R1, R2, dt, mu, H, V1, V2, Q)
```

| Argument | Size | Meaning |
|---|---|---|
| `R1`, `R2` | `(3,Q)` | start and end positions, one problem per column |
| `dt` | `(Q)` | times of flight |
| `mu` | number | gravitational parameter, in any consistent units |
| `H` | `(3,Q)` | any vector on the side of the orbit normal; it picks the direction of motion |
| `V1`, `V2` | `(3,Q)` | output: velocities at the start and the end |
| `Q` | integer | number of problems |

- For v1, use the module `excali_v1_mod` and the routine `excali_v1`.
- The velocities are NaN when the solver refuses a problem: hyperbolic times, or transfer angles within about 0.06° of 0° or 360°.
- The first call fills the tables. Before calling the solver from several threads, call `init_cache` from the same module once.

There are two builds of the same file:

| Build | Flags |
|---|---|
| Serial: one problem at a time | `-cpp -O3 -fno-tree-vectorize -fno-tree-slp-vectorize` |
| Vectorized: 32 problems at a time | `-cpp -O3 -march=native -fno-trapping-math -DEXCALI_VECTOR` (on Apple M-series, `-mcpu=native`) |

## Accuracy and speed

Largest error at either end, max(|ΔV1|, |ΔV2|), against quad-precision answers with μ = 1, over the problems each solver answers. Serial build. Each row has 1,000,000 problems.

| Problems | v1, 99.9% | v1.1, 99.9% | v1, worst | v1.1, worst |
|---|---:|---:|---:|---:|
| General: a = 1 to 10, e = 0 to 0.9, any angle | 3.6e-13 | 7.6e-14 | 2.1e-10 | 9.6e-11 |
| Angle below 5° | 3.4e-14 | 3.4e-14 | 1.4e-2 | 1.4e-13 |
| Within 5° of 180° | 2.5e-12 | 2.5e-12 | 3.3e-10 | 3.3e-10 |
| Angle above 355° | 2.9e-11 | 4.5e-14 | 1.2e-9 | 2.0e-13 |
| e below 0.05 | 2.5e-13 | 6.1e-14 | 1.4e-10 | 1.4e-10 |
| e = 0.85 to 0.999 | 2.8e-13 | 2.0e-13 | 1.2e-1 | 3.5e-9 |

Time per problem on the general set, one thread:

| Build | v1, one call | v1.1, one call | v1, one problem per call | v1.1, one problem per call |
|---|---:|---:|---:|---:|
| Serial | 83 ns | 80 ns | 110 ns | 117 ns |
| Vectorized | 64 ns | 65 ns | 112 ns | 121 ns |

Measured on an Apple M1 Pro with gfortran 16.2 on 2027-01-01. Times depend on the processor; the vectorized build gains more on recent x86 processors.

## Run the benchmark

Make the test problems once. This writes 1,000,000 random problems with their answers (164 MB):

```
gfortran -O2 -fopenmp benchmark/gen_dataset.f90 -o gen_dataset
./gen_dataset 1000000 dataset.bin 2 1
```

The arguments are the number of problems, the output file, the random seed and the number of problem groups.

Then build and run. Leave out `-DEXCALI_V1_1` and use `solver/excali_v1.F90` to test v1:

```
gfortran -cpp -O3 -march=native -fno-trapping-math -DEXCALI_VECTOR -DEXCALI_V1_1 solver/excali_v1_1.F90 benchmark/bench.f90 -o bench
./bench dataset.bin
```

- On Windows, add `-static` if a `.dll` is missing.
- The other sets in the table above are not included here.

## Authors

Matthew Staber, Ossama Abdelkhalik, Laila Yahya, David Tuck Forbes and Aimar Negrete. Developed at the Department of Aerospace Engineering, Iowa State University.

## License

Copyright (C) 2026-2027 Matthew Staber, Ossama Abdelkhalik, Laila Yahya, David Tuck Forbes, Aimar Negrete.

ExCALI v1 and v1.1 are free software under the GNU General Public License, version 3 or (at your option) any later version. They come without any warranty. See [LICENSE](LICENSE).
