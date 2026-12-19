# Benchmarks

The benchmarks are optional standalone programs. They cover sparse Newton,
Jacobian-free Newton--Krylov (JFNK),
dense Newton and quasi-Newton, unconstrained and constrained least squares,
fixed-parameter and pseudo-arclength continuation, BFGS, Nelder--Mead,
Brent, and safeguarded scalar Newton. Results are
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
  dense_solver_benchmark other_solver_benchmark bfgs_product_benchmark

cmake --preset ifx-benchmark -DBUILD_TESTING=OFF `
  -DBUILD_NONLIN_EXAMPLES=OFF -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF `
  -DBLA_VENDOR=Intel10_64_dyn
cmake --build build\ifx-benchmark --target sparse_newton_benchmark `
  dense_solver_benchmark other_solver_benchmark bfgs_product_benchmark
```

For IFX on Windows, initialize both the Visual Studio and oneAPI environments
in the shell that configures and builds. Choose BLAS/LAPACK appropriate for
the machine; `Intel10_64_dyn` selects oneMKL and is not required by the
benchmark. Use the same dependency versions and BLAS for both compilers.
CMake can fetch dependencies; alternatively, specify the same local source
checkouts with `FETCHCONTENT_SOURCE_DIR_LINALG`,
`FETCHCONTENT_SOURCE_DIR_AUTODIFF`, and `FETCHCONTENT_SOURCE_DIR_ARPACK`.

The sparse executable accepts
`[line|grid|transport [size [repetitions [profile [fixed|adaptive [sparse|jfnk-ad|jfnk-fd]]]]]]`,
defaulting to `grid 40 5 0 fixed sparse`. JFNK requires `adaptive` and
selects either AD or finite-difference products. The line size is 4--25600; the grid
and transport sizes are 4--160 per dimension. Repetitions are 1--10000.
`profile` is 0 or 1. For example:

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
& $bin grid 80 5 0 adaptive
& $bin transport 80 5 0 adaptive
& $bin grid 80 5 0 adaptive jfnk-ad
& $bin transport 80 5 0 adaptive jfnk-fd
```

Substitute `ifx-benchmark` for the IFX build. Profile mode adds coarse
wall-time instrumentation around the residual callback, Jacobian callback,
and linear solver, and counts GMRES operator and preconditioner applications.
It delegates to the same GMRES implementation but adds timer and wrapper
overhead; use profile mode to identify broad cost centers, not for the
compiler timing comparison.
For JFNK it instead reports residual callback time and JVP application counts.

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
stencil with `d=4` and `size**2` unknowns. `transport` uses the same
two-dimensional grid, replaces the cubic term with `0.01 * (x_i**3 - 1)`,
and adds `5 * ((x_i - 1) - (x_left - 1))`. The upwind transport term
produces a nonsymmetric Jacobian. Boundary neighbors are fixed at one.
The initial guess is `0.5`; the callback assembles the analytic CSR
Jacobian on every iteration. The solver uses the default line search,
function tolerance `1e-8`, and default ILUT settings. Fixed forcing uses
linear tolerance `sqrt(epsilon(1.0d0))`; adaptive forcing uses the default
initial value `0.1`, bounds `sqrt(epsilon(1.0d0))` and `0.9`, and the
accepted-residual update documented in the library README. These models
are not a coverage claim for arbitrary sparse systems.

Before timing, the program checks the analytical Jacobian against a centered
directional finite difference at the starting point and performs one warm-up
solve. JFNK additionally checks its selected product against that Jacobian
and checks its residual callback against the real-valued residual. It then
resets the initial guess and reuses the same solver for every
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

## Sparse Newton forcing and compiler comparison

Measured on Windows 10 22H2, Intel Core i7-4790K (four cores, eight logical
processors), NONLIN `a2f7471` plus adaptive-forcing and benchmark changes,
LINALG `1b2417da`, autodiff `95ad1a7`, and ARPACK `315a4ac`. GNU Fortran
15.2.0 and Intel IFX 2026.2.1 used Ninja, static `RelWithDebInfo` builds,
IPO disabled, and Intel oneMKL 2026.0.2 `mkl_rt`. Flags included `-O2 -g`
for GNU and `/O2 /debug:full` for IFX. One OpenMP and one sequential MKL
thread were selected. Compiler runtimes and allocator behavior differ.

Each entry is the median of three independent process means, each averaging
five timed solves after a warm-up. Compiler and forcing variants were run
in forward, reverse, and forward order, without overlapping benchmark
processes. Times are milliseconds per solve; parentheses show the minimum
and maximum process means. Shared-machine noise is substantial.

| Problem | Unknowns | GNU fixed | GNU adaptive | IFX fixed | IFX adaptive |
|---|---:|---:|---:|---:|---:|
| Line, 6400 | 6400 | 15.485 (14.437--28.526) | 15.096 (13.295--16.914) | 19.603 (19.550--19.872) | 19.627 (18.778--20.154) |
| Grid, 40 x 40 | 1600 | 29.208 (27.024--29.604) | 27.153 (26.801--28.787) | 34.477 (33.975--47.392) | 32.951 (32.809--33.056) |
| Grid, 80 x 80 | 6400 | 112.479 (111.207--188.759) | 110.439 (108.478--116.657) | 146.954 (144.846--153.217) | 139.169 (137.670--140.009) |
| Transport, 80 x 80 | 6400 | 78.170 (78.115--85.050) | 81.717 (73.233--86.246) | 103.361 (101.571--152.159) | 105.708 (93.480--136.160) |

Across all timing runs, the maximum solution error was `2.993e-9` and the
maximum checked residual `1.308e-9`; both occurred in adaptive transport.
Line and grid cases used six nonlinear iterations, nine residual
evaluations, and six Jacobians per solve in both modes and compilers.
Transport used four iterations, five residual evaluations, and four
Jacobians. All timed solves met the same root-accuracy checks.

## Sparse Newton profile observations

Separate instrumented processes ran ten checked solves per entry. Counts
below are per solve and were identical for both compilers. Operator counts
include GMRES initial/restart and final true-residual products; they are not
Krylov iteration counts. Each nonlinear iteration rebuilds ILUT in both
modes.

| Problem | Fixed operator / preconditioner calls | Adaptive operator / preconditioner calls |
|---|---:|---:|
| Line, 6400 | 18 / 6 | 18 / 6 |
| Grid, 40 x 40 | 34 / 22 | 19 / 7 |
| Grid, 80 x 80 | 34 / 22 | 19 / 7 |
| Transport, 80 x 80 | 54 / 46 | 31 / 23 |

For `grid 80`, the instrumented ten-solve linear times, including both
ILUT preparation and GMRES, were GNU 1.247 s fixed / 1.239 s adaptive
and IFX 1.428 s fixed / 1.347 s adaptive. Instrumentation and noise mean
these times should not be substituted for the timing table.

VTune 2026.7 software-sampling call graphs of 30 `grid 80` solves per
process attributed the following inclusive sampled CPU seconds to the
CSR ILUT factorization routine and to GMRES. ILUT preconditioner-operator
construction outside the factorization is not included in the first
column. Times include initialization, the warm-up and result checks.

| Compiler and forcing | Process CPU | CSR ILUT factorization | GMRES |
|---|---:|---:|---:|
| GNU fixed | 5.015 | 4.522 | 0.246 |
| GNU adaptive | 3.555 | 3.114 | 0.103 |
| IFX fixed | 5.045 | 3.989 | 0.246 |
| IFX adaptive | 4.805 | 4.206 | 0.123 |

For GNU `transport 80`, the same profiling method sampled 2.548 / 3.153 s
process CPU, 1.933 / 2.792 s in CSR ILUT factorization, and 0.476 / 0.239 s
in GMRES for fixed / adaptive forcing respectively.

These are separate sampled processes, not paired wall-time measurements;
missing symbols, inlining, unavailable hardware counters and shared-machine
noise limit attribution. Despite fewer Krylov products, repeated ILUT setup
still dominates these profiles. Preconditioner reuse, allocation behavior,
and ILUT drop settings warrant investigation, but can change convergence
and numerical behavior.

For a comparable profile, use a fresh result directory:

```powershell
vtune -collect hotspots -knob sampling-mode=sw `
  -knob enable-stack-collection=true -result-dir build\vtune-my-run -- `
  .\build\gfortran-benchmark\benchmarks\sparse_newton_benchmark.exe `
  grid 80 30 0 adaptive
vtune -report gprof-cc -result-dir build\vtune-my-run
```

## JFNK comparison

These are separate runs on the same machine and toolchains described above,
with the current JFNK and benchmark changes. Each entry is the median of
three process means, each averaging five checked solves after a warm-up;
parentheses show the minimum and maximum means. Variants ran sequentially
in forward, reverse, and forward order. Times are milliseconds per solve;
shared-machine noise remains significant.

Sparse Newton uses its adaptive forcing and rebuilds ILUT each iteration.
JFNK uses adaptive forcing with bounds `1e-5` and `0.9`, unpreconditioned
GMRES with restart 50 and a 2000-product budget, and a 20000-evaluation
nonlinear budget. Thus the comparison includes different preconditioning
and forcing bounds; it does not isolate Jacobian assembly or establish a
general ranking. The GMRES final check and nonlinear slope check are
additional products outside the backend GMRES budget.

| Problem | Compiler | Sparse adaptive | JFNK AD | JFNK FD |
|---|---|---:|---:|---:|
| Line 6400 | GNU | 13.115 (12.984--13.602) | 22.887 (22.347--32.304) | 8.516 (7.894--9.116) |
| Line 6400 | IFX | 18.561 (18.420--19.035) | 25.930 (25.822--25.995) | 12.120 (11.440--12.161) |
| Grid 40 x 40 | GNU | 29.663 (27.642--34.710) | 9.943 (9.776--16.531) | 2.908 (2.857--3.478) |
| Grid 40 x 40 | IFX | 32.689 (32.178--40.472) | 9.501 (9.460--9.737) | 3.673 (3.564--4.009) |
| Grid 80 x 80 | GNU | 128.125 (124.776--129.609) | 31.728 (31.455--32.759) | 9.829 (9.491--11.277) |
| Grid 80 x 80 | IFX | 143.100 (136.442--157.521) | 31.271 (30.401--35.678) | 12.754 (12.575--14.117) |
| Transport 80 x 80 | GNU | 78.494 (73.811--80.902) | 462.433 (462.284--465.501) | 178.666 (176.273--182.766) |
| Transport 80 x 80 | IFX | 91.587 (91.145--106.128) | 419.992 (411.937--442.184) | 212.668 (193.333--216.414) |

Per solve, the JFNK nonlinear iterations / residual evaluations / JVP
applications were:

| Problem | AD, both compilers | FD, GNU | FD, IFX |
|---|---:|---:|---:|
| Line 6400 | 7 / 51 / 41 | 7 / 51 / 41 | 7 / 51 / 41 |
| Grid 40 x 40 | 7 / 60 / 51 | 7 / 60 / 51 | 7 / 60 / 51 |
| Grid 80 x 80 | 6 / 50 / 41 | 6 / 50 / 41 | 6 / 50 / 41 |
| Transport 80 x 80 | 5 / 572 / 566 | 5 / 582 / 576 | 5 / 590 / 584 |

Evaluation counts include the AD or FD function calls inside JVPs. Product
counts include zero-vector, GMRES residual-check and nonlinear slope-check
applications; they are not Krylov iteration counts. In these runs sparse
Newton used six iterations and nine residual evaluations per line/grid
solve, and four and five respectively for transport. The maximum solution
error and checked residual across all variants were `2.993e-9` and
`1.308e-9`, both from sparse transport. All runs met the same independent
root checks.

For these inexpensive stencil callbacks FD products were faster than AD,
but FD remains approximate and may fail at tighter tolerances. The
unpreconditioned transport case needed many more products than the grids;
an effective JFNK preconditioner could change that result.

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
using the same LINALG, autodiff, ARPACK and oneMKL revisions. Except for
least squares, the measurements use NONLIN `acbef37` plus this harness;
least squares uses `3f78f68` plus the LAPACK QR changes. `RelWithDebInfo`
used GNU `-O2 -g` and IFX `/O2 /debug:full`; static libraries, IPO disabled,
one OpenMP and one
sequential MKL thread. IFX emitted an existing warning that `/qopenmp` was
ignored; its compile also included `/Qopenmp` and `-Qiopenmp`. Compiler
defaults and different runtime implementations remain part of the comparison.
The updated constrained-solver results are reported separately below.

Each root case has 128 unknowns and, for least squares, 256 residuals. Every
entry is the median of three process means, each averaging eight timed solves
after a warm-up, interleaved GNU/IFX, IFX/GNU, GNU/IFX. Units are milliseconds
per solve. Shared-machine noise is significant: for example GNU pseudo/FD
ranged from 35.269 to 40.856 ms. These are not universal rankings.

| Solver | GNU analytic | GNU FD | GNU AD | IFX analytic | IFX FD | IFX AD |
|---|---:|---:|---:|---:|---:|---:|
| Newton | 0.720 | 1.143 | 1.799 | 1.113 | 1.280 | 3.314 |
| Quasi-Newton | 2.184 | 1.991 | 2.266 | 2.212 | 2.273 | 3.302 |
| Least squares | 4.249 | 4.941 | 6.696 | 4.601 | 4.739 | 10.163 |
| Continuation, fixed | 6.044 | 7.062 | 10.111 | 6.700 | 6.910 | 15.730 |
| Continuation, pseudo | 30.304 | 35.439 | 52.396 | 33.670 | 35.679 | 75.577 |

Across both compilers and all derivative modes, the largest checked root
residual was `4.889e-10` (pseudo/FD IFX) and largest solution error was
`3.309e-10`. The updated least-squares runs had maximum checked residual
`5.5511e-17` and zero reported maximum solution error. Each 128-variable
solve used 4 Newton iterations, 7 quasi-Newton iterations,
6 least-squares iterations, 15 fixed-continuation iterations or 38
pseudo-continuation iterations. Their reported Jacobian counts were
respectively 4, 2, 6, 15 and 72. Least-squares analytic and FD runs reported
6 residual evaluations per GNU solve versus 7 for IFX;
other modes can have different underlying callback counts. For example, on
the fixed continuation problem, FD invoked the real callback 1965 times and
AD invoked the dual callback 1950 times per solve, versus the 30 residual
evaluations reported by the solver.

### Constrained-solver results

The following measurements use NONLIN `7c38479`, with the same machine,
compiler versions, dependencies, build flags, and single-thread settings
described above. The timing runs did not overlap. For each entry, three
independent processes were run in GNU/IFX, IFX/GNU, GNU/IFX order. Each
process included a warm-up and averaged eight checked solves for the
128-variable problems or 50 for the 16-variable problem. The table gives
the median process mean in milliseconds.

| Problem | GNU analytic | GNU FD | GNU AD | IFX analytic | IFX FD | IFX AD |
|---|---:|---:|---:|---:|---:|---:|
| Interior, 128 variables | 4.886 | 5.704 | 7.876 | 5.358 | 5.603 | 12.084 |
| Active, 16 variables | 0.139 | 0.204 | 0.259 | 0.179 | 0.247 | 0.487 |
| Active, 128 variables | 15.835 | 62.942 | 84.502 | 57.239 | 29.562 | 88.293 |

The interior problem used eight residual and eight Jacobian evaluations per
solve. These short measurements are noisy and are not universal rankings.

For the 128-variable active problem, the three process means ranged from
15.729--17.351, 62.646--63.015, and 84.280--90.522 ms for GNU analytic,
FD and AD, respectively, and from 57.235--58.088, 29.048--29.742, and
86.607--98.040 ms for IFX. The solver-reported iteration and Jacobian
counts per solve were:

| Problem | GNU analytic | GNU FD | GNU AD | IFX analytic | IFX FD | IFX AD |
|---|---:|---:|---:|---:|---:|---:|
| Interior, 128 variables | 8 | 8 | 8 | 8 | 8 | 8 |
| Active, 16 variables | 19 | 19 | 19 | 19 | 19 | 19 |
| Active, 128 variables | 28 | 94 | 89 | 86 | 43 | 56 |

The active 128-variable residual-evaluation counts were 28/94/91 for GNU
and 88/43/57 for IFX. These numbers include neither the per-column FD
evaluations nor AD calls performed in the Jacobian helper. Actual callback
counts were 28 real, 12,126 real, and 11,483 dual for GNU analytic/FD/AD,
versus 88 real, 5,547 real, and 7,225 dual for IFX. Different compiler and
derivative paths therefore perform different amounts of iteration work;
the timing differences should not be attributed solely to compiler speed.
The cause of the iteration-count differences has not been established.

Across all constrained timing runs, the largest root solution error was
`1.333e-15` and the largest root residual was `1.916e-15`. Active runs had
maximum solution error and unscaled projected-gradient norm at most
`1.111e-16`, with maximum residual `0.292`. The largest discrepancy between
returned and independently recomputed residuals was `5.552e-17`.

### Least-squares LAPACK QR results

The solver uses `DGEQP3` for pivoted QR and `DORMQR` for the transformed
residual, while retaining MINPACK's original-column scaling, permutation
mapping, initial step factor, `lmpar`, and `lmsolve`. Rank decisions still
depend on exact zero diagonals of the computed triangular factor.
Rank-deficient problems can have non-unique solutions, and different LAPACK
implementations or factorization methods may choose different solutions.

Additional analytic-Jacobian timings use the same setup and compiler order
as the dense table. Each entry is the median of three process means after
warm-up, averaging 50 solves at 16 variables or two at 512. Units are
milliseconds per solve; ranges are the minimum and maximum process means.

| Variables | GNU median (range) | IFX median (range) |
|---|---:|---:|
| 16 | 0.070 (0.061--0.077) | 0.068 (0.067--0.072) |
| 512 | 177.218 (167.587--180.698) | 189.445 (183.378--189.623) |

All runs passed their independent solution and residual checks. IFX's
128-variable analytic process means ranged from 4.586 to 5.855 ms,
illustrating shared-machine noise. The 512-variable GNU run used six
iterations, six residual evaluations and six Jacobians per solve; IFX
reported seven iterations, seven residual evaluations and six Jacobians.

VTune 2026.7 software sampling of 500 analytic 128-variable solves
attributed 1.910 seconds of 2.449 seconds sampled GNU process CPU to
`dgeqp3`, and 0.092 seconds to `dormqr`. IFX sampled 2.329 seconds in
`dgeqp3` and 0.092 seconds in `dormqr` out of 2.958 seconds process CPU.
IFX also sampled 0.246 seconds in a floating-point classification routine.
These process samples include setup, warm-up and result checks, and are not
solver-only wall times. Missing system symbols and unavailable hardware
counters limit attribution.

### Constrained-solver profiles

VTune 2026.7 software sampling was run separately for each compiler.
Every process included initialization, the Jacobian checks, one warm-up,
and independent checks after every solve. Values below are sampled
self CPU time, not solver-only wall time; missing system/MKL debug symbols,
inlining, and unavailable hardware counters limit attribution.

| Problem and Jacobian | Solves | GNU process CPU; selected self CPU | IFX process CPU; selected self CPU |
|---|---:|---|---|
| Interior analytic | 650 | 3.104 s; `dgeqrf` 1.963 s, `dormqr` 0.276 s | 3.956 s; `dgeqrf` 2.113 s, finite-value classification 0.601 s across two functions |
| Active analytic | 120 | 2.093 s; `dgeqrf` 1.477 s, `dgemv` 0.240 s | 7.391 s; `dgeqrf` 4.592 s, finite-value classification 0.983 s across two functions |
| Active FD | 80 | 5.136 s; `dgeqrf` 3.368 s, Jacobian helper 0.585 s | 2.946 s; `dgeqrf` 1.454 s, `dgemv` 0.222 s |
| Active AD | 60 | 5.246 s; `dgeqrf` 2.291 s, dual assignment 0.399 s | 5.922 s; power routine 1.751 s, `dgeqrf` 1.421 s |

All profile cases had 128 variables and 256 residuals. The IFX classification
samples above sum `IEEE_ARITHMETIC_mp_FOR_IEEE_IS_FINITE_K8` and
`for_fp_class_t_`; do not remove finite-value checks based on sampling alone.
AD includes the dual residual callback's arithmetic as well as Jacobian
generation. The IFX power hotspot reflects this callback and compiler.

The strongest optimization candidate is avoiding an unnecessary QR
factorization when the dogleg uses the active-bound steepest-descent path:
the solver currently factors the Jacobian before determining whether
`solve_qr` will be called. In a separate GNU **debug** run of the analytic
128-variable active case, 23 of 27 dogleg calls took the active-bound path,
which does not use the QR factors. The interior run had zero such calls out
of seven. These counts are workload- and build-specific; verify any change
against the same convergence and accuracy checks before claiming a speedup.
The large iteration-count differences between active Jacobian modes also
warrant investigation before interpreting compiler timing comparisons.

For example, collect an updated active-bound profile with:

```powershell
vtune -collect hotspots -knob sampling-mode=sw `
  -knob enable-stack-collection=true -result-dir build\vtune-cls-example -- `
  .\build\gfortran-benchmark\benchmarks\dense_solver_benchmark.exe `
  constrained 128 120 analytic active
vtune -report hotspots -result-dir build\vtune-cls-example -group-by function
```

### Dense profile observations and opportunities

VTune 2026.7 user-mode software sampling was run separately on each compiler
for the other dense solvers at NONLIN `acbef37`, with 128 variables and an
analytical Jacobian. Each process included initialization, one warm-up and
the stated number of measured solves; samples
are self CPU times, not percentages of the solver-only wall-time benchmark.
VTune lacked some system/MKL debug symbols and hardware-counter permissions;
inlining, stripped symbols and short samples limit attribution. These runs
used the same solve path before the final additional post-solve checks.

| Solver | Solves | GNU selected self CPU time | IFX selected self CPU time |
|---|---:|---|---|
| Newton | 4000 | `dgetrf` 1.526 s; LU wrapper 0.308 s | `dgetrf` 1.455 s; floating-point classification 0.874 s |
| Quasi-Newton | 1800 | `dgeqrf` 0.791 s; `dorgqr` 0.569 s | `dgeqrf` 1.201 s; `dorgqr` 0.567 s |
| Continuation, fixed | 500 | `dgelsy` 2.935 s | `dgelsy` 3.252 s |
| Continuation, pseudo | 100 | `dgelsy` 3.119 s | `dgelsy` 3.353 s |

Promising follow-up experiments, subject to accuracy and stability testing:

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

These are investigation candidates, not demonstrated optimizations.

## Optimization and scalar solver benchmarks

`other_solver_benchmark` accepts
`[solver [variables [repetitions [mode [stats|nostats [cubic|cosine]]]]]]`.
The defaults are `bfgs 16 10 analytic stats cubic`. Repetitions are
1--1,000,000. Optimizers require 2--512 variables; scalar solvers require
one. Modes are `analytic`, `fd`, or `ad` for `bfgs`; `real` or `ad` for
`nelder`; `none` for `brent`; and `analytic` or `fd` for `newton1`.
Nelder--Mead and Brent do not compute derivatives; scalar Newton has no AD
interface. Nelder's AD mode measures an AD-only **objective**, not an AD
gradient. `stats` requests iteration history and counts, while `nostats`
omits the optional statistics argument entirely.

For example, after setting the thread environment above:

```powershell
$bin = ".\build\gfortran-benchmark\benchmarks\other_solver_benchmark.exe"
& $bin bfgs 128 25 analytic stats
& $bin bfgs 128 25 fd stats
& $bin bfgs 128 25 ad stats
& $bin nelder 16 500 real stats
& $bin brent 1 200000 none stats cubic
& $bin newton1 1 200000 fd nostats cosine
```

The optimizer minimizes a manufactured coupled positive-definite quadratic
plus quartic, with `d_i = x_i - 1`,

```
f(x) = sum(0.5 * (1 + 4*(i-1)/n) * d_i**2 + 0.025*d_i**4)
       + 0.05/n * (sum(d_i))**2.
```

The unique minimum is `x=1`, `f=0`. Starting values range from 0.3 to 0.6.
BFGS uses gradient tolerance `1e-7` and a 1,000-evaluation limit; Nelder--Mead
uses objective-spread tolerance `1e-12` and a 20,000-evaluation limit. Before
each Nelder--Mead solve, the benchmark resets the retained simplex to the
same axis-aligned simplex with edge length 1; otherwise the object reuses its
previous simplex. Resetting it is outside the timed interval. The scalar
problems are `x**3 - 2` on `[0,2]` and `cos(x) - x` on `[0,1]`, with
function tolerance `1e-10`, variable tolerance `1e-12`, and a limit of 100.

The analytic gradient is checked against a centered directional difference;
for BFGS the selected gradient is checked too. After one warm-up, each solve
is timed separately and then independently checked outside the timed region.
Optimizer results must be finite, have max solution error and analytic
gradient 2-norm each at most `1e-5`; scalar results must have root error at
most `1e-8` and residual at most `1e-9`. All returned objective/residual
values must agree with independent evaluation within `1e-9`. When `stats`
is requested a convergence flag is also required. The timed interval includes
allocations, line search and, where requested, history setup and logging, but
not reset, checking, or output. The program reports actual real, dual,
gradient, scalar function, and scalar derivative callback calls separately
from solver counters. AD mode registers only the dual callback, so it also
uses dual arithmetic for ordinary objective values. An application can
register both real and dual callbacks to avoid that cost for ordinary values.

### Measurements

Measured on the Intel Core i7-4790K, using the same optimized GNU 15.2.0 and IFX 2026.2.1
builds, sequential oneMKL and thread settings as above. BFGS runs include the
triangular-product change, scalar runs include the Newton returned-residual
fix, and the benchmark harness is uncommitted. Each entry is the arithmetic
mean of three
independent process means, ordered GNU/IFX, IFX/GNU, GNU/IFX. The timed
repetitions per process are shown; accuracy checks passed in every run.
Units are **microseconds per solve** and `stats` is enabled unless stated
otherwise. These synthetic inexpensive callbacks, a shared machine and
short solve times make the results illustrative, not general rankings.

| Solver | Variables | Mode | Solves/process | GNU us | IFX us |
|---|---:|---|---:|---:|---:|
| BFGS | 16 | analytic | 3000 | 53.8 | 48.7 |
| BFGS | 16 | FD | 1500 | 68.0 | 58.9 |
| BFGS | 16 | AD | 1000 | 173.7 | 334.8 |
| BFGS | 64 | analytic | 400 | 998.1 | 839.5 |
| BFGS | 64 | FD | 200 | 1281 | 1009 |
| BFGS | 64 | AD | 100 | 3430 | 6399 |
| BFGS | 128 | analytic | 150 | 7285 | 5877 |
| BFGS | 128 | FD | 150 | 9409 | 6710 |
| BFGS | 128 | AD | 50 | 17108 | 28813 |
| Nelder--Mead | 4 | real | 10000 | 31.3 | 29.8 |
| Nelder--Mead | 4 | AD objective | 5000 | 51.7 | 89.0 |
| Nelder--Mead | 8 | real | 3000 | 93.6 | 73.7 |
| Nelder--Mead | 16 | real | 500 | 388.6 | 335.0 |
| Nelder--Mead | 16 | AD objective | 250 | 1046 | 1923 |
| Brent, cubic | 1 | no derivative | 200000 | 0.668 | 0.731 |
| Brent, cubic | 1 | no derivative, nostats | 200000 | 0.337 | 0.212 |
| Newton, cubic | 1 | analytic | 200000 | 0.641 | 0.768 |
| Newton, cubic | 1 | analytic, nostats | 200000 | 0.253 | 0.213 |
| Newton, cubic | 1 | FD | 200000 | 0.702 | 0.785 |
| Newton, cubic | 1 | FD, nostats | 200000 | 0.291 | 0.236 |
| Brent, cosine | 1 | no derivative | 200000 | 0.561 | 0.738 |
| Newton, cosine | 1 | analytic | 200000 | 0.776 | 0.745 |
| Newton, cosine | 1 | FD | 200000 | 0.657 | 0.804 |

Noise is material: GNU Nelder--Mead at `n=8` ranged from 57.9 to 111.8 us
and GNU BFGS analytic at `n=128` ranged from 6.95 to 7.54 ms. Scalar
results are especially approximate: the reported clock resolution is
0.1 us, each solve is timed separately, and timer overhead and quantization
are significant relative to the solve. The comparison with and without
statistics changes history collection but not the returned value or checks.
A separate three-process Nelder `n=16` comparison gave GNU means of
323 us with statistics and 263 us without; IFX gave 305 us and 224 us.
The runs were not interleaved, and should be interpreted with the observed
noise, not as precise speedups.

Per solve, BFGS used 20, 28 and 29 iterations at `n=16`, 64 and 128.
At `n=128`, it reported 31 function and 30 gradient evaluations. Analytic
mode actually made 31 real objective and 30 gradient calls; FD made 3,871
real objective calls and AD made 3,871 dual calls. At `n=4`, 8 and 16,
Nelder--Mead used 120, 331 and 1,598 iterations and 216, 527 and 2,216
objective calls. Brent cubic used 7 iterations and 8 residual calls; scalar
Newton cubic used 5 iterations, 9 reported residual evaluations and 6
derivatives. Its FD path actually made 15 residual calls, since the reported
count omits the 6 finite-difference probes. Counts describe these cases,
not universal costs. In the measured GNU cases the largest optimizer
solution error was `6.46e-7` and gradient norm `3.07e-6`; the largest
checked scalar residual was `3.43e-13`.

### Profiles and opportunities

VTune 2026.7 user-mode software sampling with call stacks was run serially.
The BFGS profiles include the triangular-product change; the Nelder and
scalar profiles predate the scalar Newton returned-residual fix.
Profiles include the benchmark's setup, warm-up, resets and independent
checks, unlike the timed interval. System and MKL symbols were incomplete,
hardware counters unavailable, and short-run sampling and profiler overhead
limit attribution. Percentages below are fractions of **whole-process sampled
CPU time**, not wall-time savings, and inclusive entries overlap their
children:

| Profile | Solves | Selected sampled CPU time |
|---|---:|---|
| GNU BFGS 128 analytic | 600 | fallback `tri_mtx_mult` 3.327 s self / 4.672 s total (71.2%) |
| IFX BFGS 128 analytic | 600 | fallback `tri_mtx_mult` 2.543 s self / 4.191 s total (60.7%) |
| GNU Nelder 16 real | 6000 | history logging 2.770 s inclusive / 4.805 s total; extrapolation 1.110 s inclusive |
| GNU Nelder 16 AD | 2500 | dual objective 2.106 s inclusive / 3.893 s total; history logging 0.941 s inclusive |
| GNU Brent cubic, stats | 1000000 | history logging 2.189 s inclusive / 2.929 s total |
| GNU Newton cubic FD, stats | 1000000 | history logging 1.820 s inclusive / 2.589 s total |

The following are proposed experiments, not implemented or guaranteed gains:

- BFGS still reconstructs `B = R^T R` in the initial and low-curvature
  fallback branches. The profile indicates that this remaining work is
  important on the measured problem. Any alternative needs to preserve
  factorization failure and numerical behavior; limited-memory BFGS would
  be a separate large-problem algorithm.
- The optimizer helper's forward AD and FD gradient paths evaluate the
  objective once per coordinate. Analytic gradients avoid those calls.
  Consider alternative gradient implementations or batched differentiation
  where supported; for derivative-free Nelder--Mead, provide a real objective
  when possible rather than paying for dual arithmetic.
- History initialization allocates and fills arrays sized by the evaluation
  limit, and logging computes three logarithms per recorded iteration.
  Consider a separately selectable lightweight counts-only mode, reusable
  buffers, or deferred history conversion while preserving existing history
  semantics. Supplying no statistics already avoids these costs. Profile
  Nelder's simplex scans and strided row sums separately after history cost
  is reduced; the current samples do not establish that they dominate.
- Scalar Newton computes the derivative before checking the newly evaluated
  residual for convergence, and performs a final residual call when an output
  value is requested. Consider deferring the derivative until needed and
  reusing a known-current residual. Validate endpoint, bisection and
  small-step paths and actual callback counts.

Scalar Newton now retains its freshly evaluated final residual rather than
overwriting it with the previous iteration's value. Regression tests exercise
Newton and bisection small-step exits, analytic and FD derivatives, callback
counts, and the optional-statistics path.

### BFGS product

The rank-update branch needs `B*s` for `B=R^T R` and `s=dx`. In exact
arithmetic this is `R^T*(R*s)`. The solver now uses two upper-triangular
BLAS `dtrmv` calls in that branch instead of constructing the full matrix.
The initial iteration and the `y^T s <= 1e-10` fallback still use
reconstruction and Cholesky factorization. In particular,
skipping the fallback factorization merely because the input is already a
factor would change behavior for singular, nonfinite or ill-conditioned
matrices and is not justified by this experiment.

An isolated GNU `-O2`, sequential-oneMKL kernel probe compared the current
`tri_mtx_mult` plus `dsymv` with two `dtrmv` calls on deterministic upper
triangular factors with diagonal entries `1 + 4*(j-1)/n`, off-diagonal
entries `0.05*sin(i*j)/n`, and vector entries `sin(j)`. It timed batches
with the vector copied for the triangular calls and alternated order
current/alternative, alternative/current, current/alternative. Each value is
the mean of three process means, in microseconds per product. Batch sizes
were 300,000/2,000,000 at `n=16`, 20,000/800,000 at `n=64`,
3,000/250,000 at `n=128`, and 400/60,000 at `n=256` for the
current/alternative kernels respectively.
Each loop slightly increments the first vector entry and accumulates a
checksum; these operations are included in both timings. The numerical
comparison is made before timing.

| Variables | Reconstruct and multiply | Two triangular products |
|---:|---:|---:|
| 16 | 1.038 | 0.266 |
| 64 | 54.62 | 0.645 |
| 128 | 459.8 | 1.917 |
| 256 | 3832 | 9.750 |

Across these samples the initial vectors agreed to relative infinity-norm
error at most `7.2e-16`, and `s^T B s` to relative error at most `3.5e-16`.
These are kernel measurements on well-conditioned synthetic factors, **not**
an end-to-end solver speedup or a numerical-stability proof. Regression
tests compare steps against independently assembled BFGS Hessian updates
and check coupled objectives with and without a line search; the full-solve
benchmarks above check analytic, AD and FD gradients. These cases do not
establish robustness on all ill-conditioned problems.

The standalone probe accepts `[variables [reconstruction-repetitions
[triangular-repetitions [order]]]]`; order 1 times reconstruction first
and 2 times the triangular products first. For example:

```powershell
$probe = ".\build\gfortran-benchmark\benchmarks\bfgs_product_benchmark.exe"
& $probe 128 3000 250000 1
& $probe 128 3000 250000 2
```

### Iteration-history investigation

Nelder--Mead and both scalar solvers already avoid history allocation and
logging when `ib` is omitted; the `nostats` rows demonstrate that path. This
also omits iteration counts and convergence flags, so it is not an isolated
measurement of a counts-only mode. With `ib` present, `initialize` allocates
and fills three arrays sized to the evaluation limit and each recorded
iteration computes three `log10` values. At the Nelder benchmark's limit of
20,000 this is 480,000 bytes of array storage per initialization. The VTune
samples above show logging as a significant cost for these cheap objectives.

Removing history whenever statistics are requested would change the public
`get_convergence_history()` behavior and break existing tests and callers.
Nelder logs objective spread with NaN placeholders; Brent logs residual and
bracket change with a NaN placeholder; Newton logs residual, step and
derivative after evaluating a step. History snapshots are independent, and
zero and NaN entries have established semantics. A compatible direction is
an explicit **counts-only opt-in**, retaining history by default. Configuration
placement needs care: several other solvers declare `ib` as `intent(out)`,
so a setting stored only on a preconfigured `ib` object cannot be assumed
to survive entry across the existing solver interfaces. Alternatively,
retaining history while reusing buffers or deferring logarithms may reduce
overhead, but must preserve reset, snapshot, NaN and zero behavior.
No history-collection behavior has been changed.

Example profile (use a new result directory for each run):

```powershell
vtune -collect hotspots -knob sampling-mode=sw `
  -knob enable-stack-collection=true -result-dir build\vtune-bfgs-example -- `
  .\build\gfortran-benchmark\benchmarks\other_solver_benchmark.exe `
  bfgs 128 400 analytic stats
vtune -report gprof-cc -result-dir build\vtune-bfgs-example
```
