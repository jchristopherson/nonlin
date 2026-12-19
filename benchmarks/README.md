# Benchmarks

The benchmarks are optional standalone programs. They cover sparse Newton,
dense Newton and quasi-Newton, unconstrained and constrained least squares,
and fixed-parameter and pseudo-arclength continuation. Results are
exploratory, not general rankings of compilers or algorithms.

## Build and run

From the repository root, initialize the compiler environment and use a
separate build directory for each compiler. The existing presets select
`RelWithDebInfo`, static libraries, and the benchmark option:

```powershell
cmake --preset gfortran-benchmark -DBUILD_TESTING=OFF `
  -DBUILD_NONLIN_EXAMPLES=OFF -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF `
  -DBLA_VENDOR=Intel10_64_dyn
cmake --build build\gfortran-benchmark --target sparse_newton_benchmark `
  dense_solver_benchmark

cmake --preset ifx-benchmark -DBUILD_TESTING=OFF `
  -DBUILD_NONLIN_EXAMPLES=OFF -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF `
  -DBLA_VENDOR=Intel10_64_dyn
cmake --build build\ifx-benchmark --target sparse_newton_benchmark `
  dense_solver_benchmark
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
benchmark smoke tests with:

```powershell
ctest --test-dir build\gfortran-debug-static --output-on-failure -R "^benchmark_"
```

## Sparse Newton workloads and measurement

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

## Sparse Newton compiler comparison

Measured on Windows 10 22H2, Intel Core i7-4790K (four cores,
eight logical processors). NONLIN was revision `6fc1844` plus this benchmark
harness; LINALG was `1b2417da`, autodiff `95ad1a7`, and ARPACK `315a4ac`.
GNU Fortran 15.2.0 and Intel IFX 2026.2.1 used Ninja, static
`RelWithDebInfo` builds, IPO disabled, and the same Intel oneMKL 2026.0.2
`mkl_rt`. Fortran flags included `-O2 -g` for GNU and `/O2 /debug:full` for
IFX. The builds used their respective OpenMP runtimes; one OpenMP and one
sequential MKL thread were selected as above.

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

## Sparse Newton profile observations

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

## Dense nonlinear and least-squares benchmarks

The dense benchmark uses `[solver [size [repetitions [jacobian [problem]]]]]`,
defaulting to `newton 64 10 analytic root`. Solvers are `newton`, `quasi`,
`least`, `constrained`, `continuation`, and `pseudo` (pseudo-arclength
continuation). The size is 2--512 and repetitions 1--100000. Jacobian modes
are `analytic`, `fd`, and `ad`. The `active` problem is available only for
`constrained`; all solvers support `root`.

Use the same thread settings as above, and change the executable and arguments:

```powershell
$bin = ".\build\gfortran-benchmark\benchmarks\dense_solver_benchmark.exe"
foreach ($solver in "newton", "quasi", "least", "constrained", `
    "continuation", "pseudo") {
  foreach ($jacobian in "analytic", "fd", "ad") {
    & $bin $solver 128 8 $jacobian root
  }
}
& $bin constrained 16 50 analytic active
```

In all modes the same smooth, coupled manufactured system is used:

```
F_i = (x_i - 1) + 0.2 * (x_i**2 - 1)
      + (0.1 / N) * sum_j(x_j - 1)
```

The least-squares solvers use `2N` residuals by appending
`0.5 * (x_i**2 - 1)`; the other solvers use the `N` square residuals.
The starting vector is `0.3 + 0.3*mod(i,17)/16`, using one-based `i`.
The known root is `x_i=1`. The constrained root problem has bounds `[0,2]`,
so the root is interior. The active problem instead imposes `[0,0.8]`.
Its known minimum is `x_i=0.8`: on that box all residuals are nonpositive
and each increases with every variable on which it depends. Its nonzero
maximum residual is `0.292`; a zero residual is not the correct success
criterion. All bounds are active at the optimum.

Before timing, the program compares both the selected and analytical Jacobian
against a centered directional difference at `x=0.5`. The directional error
limit is `1e-7` for analytic/AD and `1e-4` for FD; FD uses a smaller
perturbation in the solver and can accumulate roundoff in the dense coupling.
One warm-up precedes repeated solves on the same solver object. Resetting the
guess and independent result checks are outside the timed interval. Each solve
must report convergence, return finite values, and match the known solution
within `1e-6`. Root cases must have maximum checked residual at most `1e-8`.
The active case additionally checks bounds and the infinity norm of the
projected gradient `x - projection(x - J^T F)` at most `1e-6`. All cases
compare the returned residual with an independent evaluation.

AD mode registers a dual callback and uses it for **both** residual values
and Jacobians; FD and analytic modes use the ordinary real callback. This is
the library's callback selection behavior, so AD-versus-FD timings also
include their different residual-evaluation costs. Actual real, dual, and
analytic-Jacobian callback counts are reported separately from the solver's
iteration statistics. In particular, solver-reported function counts need not
include every finite-difference or AD evaluation.

### Dense compiler results

Measured on the same machine and toolchains as the sparse comparison above,
using NONLIN `acbef37` plus this harness and the same LINALG, autodiff,
ARPACK and oneMKL revisions. `RelWithDebInfo` used GNU `-O2 -g` and IFX
`/O2 /debug:full`; static libraries, IPO disabled, one OpenMP and one
sequential MKL thread. IFX emitted an existing warning that `/qopenmp` was
ignored; its compile also included `/Qopenmp` and `-Qiopenmp`. Compiler
defaults and different runtime implementations remain part of the comparison.

Each root case has 128 unknowns and, for least squares, 256 residuals. Every
entry is the median of three process means, each averaging eight timed solves
after a warm-up, interleaved GNU/IFX, IFX/GNU, GNU/IFX. Units are milliseconds
per solve. Shared-machine noise is significant: for example GNU pseudo/FD
ranged from 35.269 to 40.856 ms. These are not universal rankings.

| Solver | GNU analytic | GNU FD | GNU AD | IFX analytic | IFX FD | IFX AD |
|---|---:|---:|---:|---:|---:|---:|
| Newton | 0.720 | 1.143 | 1.799 | 1.113 | 1.280 | 3.314 |
| Quasi-Newton | 2.184 | 1.991 | 2.266 | 2.212 | 2.273 | 3.302 |
| Least squares | 14.296 | 14.944 | 16.873 | 10.891 | 10.878 | 15.878 |
| Constrained, interior | 5.212 | 5.762 | 7.746 | 5.677 | 5.612 | 12.294 |
| Continuation, fixed | 6.044 | 7.062 | 10.111 | 6.700 | 6.910 | 15.730 |
| Continuation, pseudo | 30.304 | 35.439 | 52.396 | 33.670 | 35.679 | 75.577 |

Across both compilers and all derivative modes, the largest checked root
residual was `4.889e-10` (pseudo/FD IFX) and largest solution error was
`3.309e-10`. Each solve used 4 Newton iterations, 7 quasi-Newton iterations,
6 least-squares iterations, 8 constrained iterations, 15 fixed-continuation
iterations or 38 pseudo-continuation iterations. Their reported Jacobian
counts were respectively 4, 2, 6, 7, 15 and 72. Least-squares analytic and
FD runs reported 6 residual evaluations per GNU solve versus 7 for IFX;
other modes can have different underlying callback counts. For example, on
the fixed continuation problem, FD invoked the real callback 1965 times and
AD invoked the dual callback 1950 times per solve, versus the 30 residual
evaluations reported by the solver.

For the **16-variable active-bound case**, three interleaved process runs
averaged 50 solves each. Median milliseconds were:

| Jacobian | GNU | IFX |
|---|---:|---:|
| Analytic | 0.142 | 0.173 |
| FD | 0.175 | 0.207 |
| AD | 0.274 | 0.467 |

All six combinations reached the upper bound with projected gradient zero
and maximum residual `0.292`, taking 19 iterations per solve. GNU analytic
ranged from 0.141 to 0.259 ms; these short measurements are noisy.

**Historical correctness failure:** On the 128-variable active-bound problem,
the measured solver version reported `converge_on_fcn` before reaching the
known optimum. GNU returned a solution range `[0.57535, 0.8]` with maximum
error and projected-gradient norm about `0.22465`; IFX returned
`[0.59507, 0.8]`, both about `0.20493`. The harness rejected these results.
The failure also reproduced at 32 and 64 variables.

The solver now checks the scaled projected gradient at the returned point
before reporting convergence. The 128-variable active case subsequently
passed with analytic, FD and AD Jacobians on both compilers, with maximum
solution error and unscaled projected-gradient norm at most `1.111e-16`.
These are correctness checks, not new timing measurements. Reproduce with:

```powershell
& $bin constrained 128 1 analytic active
```

The timing and profile results above were collected before the convergence
and trust-region fixes and have not been remeasured.

### Dense profile observations and opportunities

VTune 2026.7 user-mode software sampling was run separately on each compiler
with 128 variables and an analytical Jacobian. Each process included
initialization, one warm-up and the stated number of measured solves; samples
are self CPU times, not percentages of the solver-only wall-time benchmark.
VTune lacked some system/MKL debug symbols and hardware-counter permissions;
inlining, stripped symbols and short samples limit attribution. These runs
used the same solve path before the final additional post-solve checks.

| Solver | Solves | GNU selected self CPU time | IFX selected self CPU time |
|---|---:|---|---|
| Newton | 4000 | `dgetrf` 1.526 s; LU wrapper 0.308 s | `dgetrf` 1.455 s; floating-point classification 0.874 s |
| Quasi-Newton | 1800 | `dgeqrf` 0.791 s; `dorgqr` 0.569 s | `dgeqrf` 1.201 s; `dorgqr` 0.567 s |
| Least squares | 250 | `lmfactor` 3.544 s | `lmfactor` 2.654 s |
| Constrained | 650 | `dgeqrf` 2.235 s | `dgeqrf` 2.693 s |
| Continuation, fixed | 500 | `dgelsy` 2.935 s | `dgelsy` 3.252 s |
| Continuation, pseudo | 100 | `dgelsy` 3.119 s | `dgelsy` 3.353 s |

Promising follow-up experiments, subject to accuracy and stability testing:

- Investigate the unblocked pivoted QR in `lmfactor`; compare a suitable
  pivoted LAPACK QR implementation while preserving MINPACK's factor,
  permutation, and scaling semantics. It dominates the sampled least-squares
  workload, but its relative cost may differ for other matrix shapes.
- Examine repeated QR formation/updates in quasi-Newton and constrained
  solves and repeated `dgelsy` factorizations in both continuation modes.
  Fewer factorizations or reuse may change rank handling or convergence.
- IFX samples include time in floating-point classification for Newton and
  quasi-Newton. Investigate call sites and vectorization before considering
  changes; do not remove finite-value checks based on this profile alone.
- For fixed continuation with FD (300 solves), GNU sampled `dgelsy` 1.861 s,
  the real residual callback 0.201 s, and the Jacobian helper 0.169 s.
  With AD, GNU sampled `dgelsy` 1.729 s and multiple dual operations.
  IFX AD sampled `dgelsy` 1.932 s and a math-library power routine 1.216 s.
  These reflect this callback's arithmetic as well as AD implementation;
  investigate dual-operation cost and compiler specialization on other models.

For example, profile fixed continuation with AD using:

```powershell
vtune -collect hotspots -knob sampling-mode=sw `
  -knob enable-stack-collection=true -result-dir build\vtune-dense-example -- `
  .\build\gfortran-benchmark\benchmarks\dense_solver_benchmark.exe `
  continuation 128 300 ad root
vtune -report hotspots -result-dir build\vtune-dense-example -group-by function
```

These are investigation candidates, not demonstrated optimizations. No solver
implementation was changed for the benchmark.
