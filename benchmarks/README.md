# Benchmarks

The benchmarks are optional standalone programs. The first measures
`sparse_newton_solver` with its default ILUT-preconditioned GMRES solver.
Results are exploratory, not general rankings of compilers or algorithms.

## Build and run

From the repository root, initialize the compiler environment and use a
separate build directory for each compiler. The existing presets select
`RelWithDebInfo`, static libraries, and the benchmark option:

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF `
  -DBUILD_NONLIN_EXAMPLES=OFF -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF `
  -DBLA_VENDOR=Intel10_64_dyn
cmake --build build\gfortran-benchmark --target sparse_newton_benchmark

cmake --preset ifx-benchmark -DBUILD_TESTING=OFF `
  -DBUILD_NONLIN_EXAMPLES=OFF -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF `
  -DBLA_VENDOR=Intel10_64_dyn
cmake --build build\ifx-benchmark --target sparse_newton_benchmark
```

For IFX on Windows, initialize both the Visual Studio and oneAPI environments
in the shell that configures and builds. Choose BLAS/LAPACK appropriate for
the machine; `Intel10_64_dyn` selects oneMKL and is not required by the
benchmark. Use the same dependency versions and BLAS for both compilers.
CMake can fetch dependencies; alternatively, specify the same local source
checkouts with `FETCHCONTENT_SOURCE_DIR_LINALG`,
`FETCHCONTENT_SOURCE_DIR_AUTODIFF`, and `FETCHCONTENT_SOURCE_DIR_ARPACK`.

The executable accepts `[line|grid [size [repetitions [profile]]]]`, defaulting
to `grid 40 5 0`. The line size is 4--25600; the grid size is 4--160 per
dimension. Repetitions are 1--10000. `profile` is 0 or 1. For example:

```powershell
$env:OMP_NUM_THREADS = "1"
$env:OMP_DYNAMIC = "FALSE"
$env:OMP_MAX_ACTIVE_LEVELS = "1"
$env:MKL_NUM_THREADS = "1"
$env:MKL_DYNAMIC = "FALSE"
$env:MKL_THREADING_LAYER = "SEQUENTIAL"
$env:OPENBLAS_NUM_THREADS = "1"
$bin = ".\build\gfortran-benchmark\benchmarks\sparse_newton_benchmark.exe"
& $bin line 6400 5 0
& $bin grid 40 5 0
& $bin grid 80 5 0
& $bin grid 80 10 1
```

Substitute `ifx-benchmark` for the IFX build. The last command adds coarse
wall-time instrumentation around the residual callback, Jacobian callback,
and linear solver. It delegates to the same GMRES implementation but adds
timer and wrapper overhead; use profile mode to identify broad cost centers,
not for the compiler timing comparison.

When both `BUILD_TESTING` and `BUILD_NONLIN_BENCHMARKS` are enabled, run the
benchmark smoke tests with `ctest --test-dir <build-dir> --output-on-failure
-R "^benchmark_sparse_newton_"`.

## Workloads and measurement

The manufactured problem has solution `x = 1` and residual

```
F_i = d * (x_i - 1) - sum(x_j - 1 over interior neighbors j)
      + x_i**3 - 1
```

`line` uses a tridiagonal stencil with `d=2`; `grid` uses a five-point
stencil with `d=4` and `size**2` unknowns. Boundary neighbors are fixed at
one. The initial guess is `0.5`; the user callback assembles the analytical
CSR Jacobian on each iteration. The solver uses the default line search,
function tolerance `1e-8`, and default GMRES tolerance `sqrt(epsilon(1.0d0))`
and ILUT settings. This is a regular, diagonally dominated model, not a
coverage claim for arbitrary sparse systems.

Before timing, the program checks the analytical Jacobian against a centered
directional finite difference at the starting point and performs one warm-up
solve. It then resets the initial guess and reuses the same solver for every
measured solve. Each solve is timed separately, including iteration, Jacobian
assembly, factorization, line search and iteration-statistics initialization.
Resetting the guess, solution validation and output are outside the timed
interval. Each result must converge on the residual, have maximum solution
error at most `1e-6`, and have an independently recomputed maximum residual
at most `1e-8`. The reported time is the mean of the repeated solves.

The timer selects the finer reported resolution of `system_clock` and the
OpenMP wall clock. Run multiple independent processes in interleaved compiler
order; do not time compilers concurrently. Record dependencies, optimization
flags, thread settings, iteration counts and accuracy alongside timings.

## Initial compiler comparison

Measured 18 December 2026 on Windows 10 22H2, Intel Core i7-4790K (four cores,
eight logical processors). NONLIN was revision `6fc1844` plus this benchmark
harness; LINALG was `1b2417da`, autodiff `95ad1a7`, and ARPACK `315a4ac`.
GNU Fortran 15.2.0 and Intel IFX 2026.2.1 used Ninja, static
`RelWithDebInfo` builds, IPO disabled, and the same Intel oneMKL 2026.0.2
`mkl_rt`. Fortran flags included `-O2 -g` for GNU and `/O2 /debug:full` for
IFX. The builds used their respective OpenMP runtimes; one OpenMP and one
sequential MKL thread were selected as above. IFX emitted an existing warning
that `/qopenmp` was ignored; its build also passed `/Qopenmp` and `-Qiopenmp`.
Compiler defaults and runtime differences are part of this comparison.

Each entry is the median of three independent process runs, ordered GNU/IFX,
IFX/GNU, GNU/IFX. Each process averaged five timed solves after one warm-up.
The reported clock resolution was `1e-7` seconds for both compilers. Ranges
are the minimum and maximum of those three process means.

| Problem | Unknowns | Jacobian nonzeros | GNU median ms (range) | IFX median ms (range) | Max solution error | Max checked residual |
|---|---:|---:|---:|---:|---:|---:|
| Line, 6400 | 6400 | 19198 | 12.794 (12.734--12.850) | 18.298 (18.101--18.937) | 6.212e-12 | 2.048e-11 |
| Grid, 40 x 40 | 1600 | 7840 | 29.237 (27.908--30.513) | 45.202 (33.383--46.737) | 6.257e-13 | 2.414e-12 |
| Grid, 80 x 80 | 6400 | 31680 | 127.601 (114.918--127.632) | 141.340 (140.815--142.554) | 2.316e-12 | 8.025e-12 |

Both compilers performed six nonlinear iterations, nine residual evaluations,
and six Jacobian evaluations per solve for all three workloads. The IFX
40-by-40 range in particular is noisy. These results do not isolate compiler
code generation from allocator, runtime or library effects.

## Profile observations

One separate instrumented process per compiler ran `grid 80 10 1`. The
timings below are summed over the ten measured solves; they exclude warm-up
and validation. Linear time includes **both** ILUT preparation and GMRES,
not just factorization. Callback time includes only the benchmark callbacks.
The remaining time includes nonlinear iteration, validation internal to the
solver, line search, and instrumentation overhead.

| Compiler | Total wall s | Linear solve s | Residual callback s | Jacobian callback s |
|---|---:|---:|---:|---:|
| GNU | 1.2940 | 1.2618 (97.5%) | 0.0029 | 0.0102 |
| IFX | 1.4990 | 1.4392 (96.0%) | 0.0022 | 0.0205 |

Intel VTune 2026.7 user-mode software sampling, separately run with
`grid 80 40 0`, gave the following largest self-CPU-time samples. Sampling
includes process initialization, the Jacobian check and the warm-up solve;
percentages are of sampled process CPU time, not the timed interval above.
VTune did not have all Windows system symbols or hardware sampling
permissions. Short samples and missing/inlined symbols limit attribution.

| Compiler | Sampled process CPU | Selected functions: self CPU time |
|---|---:|---|
| GNU | 4.921 s | `malloc_base` 1.247 s (25.3%); `free_base` 0.860 s (17.5%); LINALG `sift_down` 0.951 s (19.3%); `ilut_factor_arrays` 0.416 s (8.4%) |
| IFX | 6.252 s | `for_allocate_handle` 1.153 s (18.4%); `for_deallocate_handle` 1.046 s (16.7%); LINALG `sift_down` 0.798 s (12.8%); `ilut_factor_arrays` 0.688 s (11.0%) |

The first avenues to investigate are allocation call stacks and ILUT setup,
including its heap/selection work in LINALG. Allocation samples alone do not
identify their callers. Preconditioner reuse or different drop tolerances
could change convergence and numerical behavior, so any such experiment needs
separate accuracy and iteration-count checks rather than assuming a speedup.
No optimization was applied in this baseline.

To collect a comparable VTune profile in an initialized environment:

```powershell
vtune -collect hotspots -knob sampling-mode=sw `
  -knob enable-stack-collection=true -result-dir build\vtune-my-run -- `
  .\build\gfortran-benchmark\benchmarks\sparse_newton_benchmark.exe grid 80 40 0
vtune -report hotspots -result-dir build\vtune-my-run -group-by function
```

Use a new result directory for each collection. VTune is optional; the
instrumented benchmark mode does not require it.
