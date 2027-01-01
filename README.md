# nonlin

A Fortran library for nonlinear equations, nonlinear least squares, local optimization, and polynomial operations.

## Status

[![CMake](https://github.com/jchristopherson/nonlin/actions/workflows/cmake.yml/badge.svg)](https://github.com/jchristopherson/nonlin/actions/workflows/cmake.yml)
[![Actions Status](https://github.com/jchristopherson/nonlin/workflows/fpm/badge.svg)](https://github.com/jchristopherson/nonlin/actions)

## Documentation

See the [NONLIN API documentation](https://jchristopherson.github.io/nonlin/).
Benchmark instructions and results are in [benchmarks](benchmarks/README.md).

## Capabilities Matrix

Here, M is the number of residual equations and N is the number of unknowns. AD means forward-mode automatic differentiation through [autodiff](https://github.com/jchristopherson/autodiff).

| Solver | Problem | Finite-difference derivatives | User derivatives | AD | Bounds or bracket | Parallel Jacobian |
| --- | --- | --- | --- | --- | --- | --- |
| `brent_solver` | One scalar root | Not needed | Not needed | No | Root bracket | No |
| `newton_1var_solver` | One scalar root | Yes | First derivative | No | Root bracket | No |
| `newton_solver` | Nonlinear system, M = N | Yes | Jacobian or JVP | Yes | No | JVP, AD and finite differences |
| `sparse_newton_solver` | Sparse nonlinear system, M = N | No | CSR Jacobian required | Residual only | No | User callback |
| `jfnk_solver` | Matrix-free nonlinear system, M = N | Yes | JVP | JVP | No | User callback |
| `quasi_newton_solver` | Nonlinear system, M = N | Yes | Jacobian or JVP | Yes | No | JVP, AD and finite differences |
| `continuation_solver` | Nonlinear system, M = N | Yes | Jacobian or JVP | Yes | No | JVP, AD and finite differences |
| `least_squares_solver` | Minimize sum of squared residuals, M >= N | Yes | Jacobian or JVP | Yes | No | JVP, AD and finite differences |
| `constrained_least_squares_solver` | Minimize sum of squared residuals, M >= N | Yes | Jacobian or JVP | Yes | Variable box bounds | JVP, AD and finite differences |
| `nelder_mead` | Scalar objective, N variables | Not needed | Not needed | Function values only | No | No |
| `bfgs` | Scalar objective, N variables | Yes | Gradient | Yes | No | No |

The library also provides polynomial evaluation, fitting, arithmetic, and root calculations through `polynomial`. Underdetermined residual systems (M < N), general nonlinear constraints, and global optimization are not provided by the solvers above.

### Derivatives and Threading

- Vector solvers use `vecfcn_helper`: register a real-valued callback with `set_fcn`, an AD-compatible callback with `set_auto_fcn`, an optional analytic Jacobian with `set_jacobian`, and an optional Jacobian-vector product with `set_jacobian_vector`.
- Scalar-objective optimizers use `fcnnvar_helper`: register callbacks with `set_fcn` or `set_auto_fcn`, and an optional analytic gradient with `set_gradient_fcn`.
- Scalar root solvers use `fcn1var_helper`; `set_diff` supplies an optional analytic first derivative for Newton's method.
- Dense vector solvers choose derivatives in this order: explicit dense Jacobian, user JVP, AD, then finite differences. A user JVP is applied to each coordinate direction to assemble the dense Jacobian: this requires N products and dense storage and factorization; it does **not** make these solvers matrix-free. A nonzero JVP status produces a NaN Jacobian and the solver reports failure. Scalar-objective analytic gradients take priority over AD and finite differences.
- Sparse Newton requires a user-supplied CSR Jacobian and does not assemble one from JVPs. If both are registered, it uses the CSR Jacobian; use `jfnk_solver` for matrix-free JVPs.
- For function values, `vecfcn_helper` prefers the AD callback, while `fcnnvar_helper` prefers the ordinary callback if both are registered. When supplying multiple callbacks, ensure they describe the same function and derivatives.
- Vector Jacobian evaluation is serial by default. Set `obj%set_thread_count(n)` to request OpenMP workers for user-JVP, AD or finite-difference **columns**. This does not parallelize entire solver iterations, user-supplied full Jacobians, or an individual JVP.
- Multi-threaded callbacks must be thread-safe. Do not evaluate the same helper concurrently from separate callers; its workspaces are mutable. More threads are not necessarily faster for small or inexpensive problems.

Solver evaluation limits and `iteration_behavior%fcn_count` include direct
objective or residual evaluations, line-search trials, and evaluations used
for finite-difference derivatives. A solver stops without computing a partial
finite-difference derivative if the remaining budget is insufficient, so it
may stop below the limit. Derivative computations are also reported in the
gradient or Jacobian count. Dense and scalar solvers do not count work inside
user derivative callbacks or AD derivative calculations; JFNK's AD and FD JVP
accounting is described below. Continuation counts homotopy evaluations and
helper calls inside its derivative bindings; custom callbacks are responsible
for work they perform outside the helper.

For a manually computed **exact Newton** direction `p` satisfying `J(xold)*p = -F(xold)`, `line_search%search_newton` performs residual-norm backtracking without a gradient. Pass `dir = p`, or pass an already shortened `dir = beta*p` together with `step_scale = beta` in `(0, 1]`; the routine does not rescale `dir`. An optional `fold` supplies `0.5*dot_product(F(xold), F(xold))` to avoid reevaluating the initial residual. Check for a root before calling. The caller must ensure the Newton-step and `fold` assumptions hold; do not use this shortcut for inexact Newton–Krylov or quasi-Newton directions.

For an inexact direction with a known merit directional derivative `dot_product(F(xold), J(xold)*p)`, use `line_search%search_directional` instead; it does not require the full gradient.

## Available Solvers

These are local methods: starting points, smoothness, scaling, and tolerances affect convergence. For least squares, convergence can occur at a nonzero residual; inspect both the returned residual/objective and `iteration_behavior` rather than treating every stopping flag as an exact root.

| Solver | Method and Description | Recommendation |
| --- | --- | --- |
| `brent_solver` | Bracket-preserving combination of bisection, secant steps, and inverse quadratic interpolation; no derivative required. | First choice for a continuous scalar function with a known sign-changing bracket. |
| `newton_1var_solver` | Safeguarded scalar Newton iteration within a root bracket; uses an analytic derivative or finite differences. | Use for smooth scalar equations when derivative information is reliable; prefer Brent when derivatives are unreliable or expensive. |
| `newton_solver` | Solves the linearized square system using a freshly evaluated Jacobian each iteration; optional backtracking line search, enabled by default. | First choice for smooth square systems, especially with AD or an analytic Jacobian and a reasonable starting point. |
| `sparse_newton_solver` | Evaluates a user-supplied CSR Jacobian and solves each Newton system with a configurable linear solver (ILUT-preconditioned GMRES by default); optional backtracking line search, enabled by default. | Use for square systems with a sparse Jacobian that can be assembled by the application. Convergence depends on scaling and the selected linear solver. |
| `jfnk_solver` | Matrix-free inexact Newton with restarted GMRES, adaptive forcing, optional right preconditioning and backtracking. | Use for square systems where JVPs are available or Jacobian assembly is undesirable. Effective preconditioning is often essential for large systems. |
| `quasi_newton_solver` | Broyden rank-one Jacobian updates with periodic/restarted Jacobian evaluations and optional backtracking, enabled by default. | Use when repeated Jacobian evaluations are costly. Tune `set_jacobian_interval`; prefer Newton when the approximation becomes unreliable. |
| `continuation_solver` | Selectable fixed-parameter or pseudo-arclength continuation with a damped Newton corrector. The default homotopy is $H(x,\lambda)=(1-\lambda)(x-x_0)+\lambda F(x)$; its derivatives use `vecfcn_helper`. | Use fixed-parameter mode for well-behaved paths. Enable pseudo-arclength with `set_use_pseudo_arclength(.true.)` to follow regular folds where lambda reverses direction. It does not guarantee passage through singular branch points or selection of a desired branch. |
| `least_squares_solver` | Levenberg-Marquardt method with damping and variable scaling. | First choice for unconstrained data fitting or overdetermined systems; also useful when a square system needs a least-squares approach. |
| `constrained_least_squares_solver` | Bound-aware trust-region dogleg method with backtracking and projected-gradient steps at active bounds. | Use for residual minimization with lower/upper variable limits. Set bounds with `set_lower_limits` and `set_upper_limits`. |
| `nelder_mead` | Derivative-free simplex search for a local minimum of a scalar objective. | Use for modest-dimensional problems when useful derivatives are unavailable; generally less efficient than gradient methods for smooth, larger problems. |
| `bfgs` | Quasi-Newton scalar minimization with gradient evaluations, curvature updates, and line search. | First choice for smooth unconstrained scalar objectives with AD or analytic gradients. Prefer a least-squares solver when the objective naturally consists of residuals. |

## Building NONLIN

### Prerequisites

- A Fortran 2018-capable compiler with OpenMP support, such as a recent GNU Fortran (`gfortran`). Use a consistent compiler/toolchain for NONLIN and its dependencies because Fortran module files are compiler-specific.
- Git and internet access for dependencies that are not already installed or cached.
- BLAS and LAPACK libraries compatible with the compiler. FPM also needs ARPACK for the current `linalg` dependency. For example, on Debian/Ubuntu, install `gfortran`, `git`, `libblas-dev`, `liblapack-dev`, and `libarpack2-dev`, plus the chosen build tool. CMake can fetch/build ARPACK when required by `linalg`.
- For CMake: [CMake](https://cmake.org/) 3.24 or newer and a build backend such as Make or Ninja. The current CMake configuration requires OpenMP.
- For FPM: a recent [Fortran Package Manager](https://fpm.fortran-lang.org/) with [OpenMP metapackage support](https://fpm.fortran-lang.org/spec/metapackages.html#openmp).

On Windows, run commands from a shell where the compiler and build backend are on PATH (for example, a configured MinGW-w64 or compiler developer shell). Native Windows PowerShell and MSYS2 shells may require different CMake generators; use the one matching your toolchain.

Start from the repository root:

```sh
git clone https://github.com/jchristopherson/nonlin.git
cd nonlin
```

### CMake

Configure an out-of-source Release build with tests and examples explicitly enabled:

```sh
cmake -S . -B build-cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DBUILD_NONLIN_EXAMPLES=ON
cmake --build build-cmake --parallel
ctest --test-dir build-cmake --output-on-failure
```

`build-cmake` keeps CMake output separate from FPM's `build` directory. CMake uses installed `linalg` (version 4.2.1 or newer) and `autodiff` (version 1.1.0 or newer) packages when found; otherwise it downloads and builds them. Tests also require `fortran_test_helper`, which is fetched when necessary. Transitive dependencies may also be downloaded on the first configuration.

| CMake Option | Purpose |
| --- | --- |
| `CMAKE_Fortran_COMPILER` | Select the compiler, e.g. `-DCMAKE_Fortran_COMPILER=gfortran`; set this when creating a new build directory. |
| `CMAKE_BUILD_TYPE` | `Release` for optimized builds or `Debug` for debugging with single-configuration generators. |
| `BUILD_SHARED_LIBS` | `OFF` (default) builds static libraries; `ON` builds shared libraries. |
| `BUILD_TESTING` | Enable/disable the test executables and CTest registration. |
| `BUILD_NONLIN_EXAMPLES` | Enable/disable example executables (default `OFF`). |

For a library-only build, configure with `-DBUILD_TESTING=OFF -DBUILD_NONLIN_EXAMPLES=OFF`. To select a backend explicitly, add `-G Ninja` or, for MinGW Make, `-G "MinGW Makefiles"` to the configure command. Use a fresh build directory when changing compiler or generator.

For multi-configuration generators, select the configuration at build and test time instead:

```sh
cmake --build build-cmake --config Release --parallel
ctest --test-dir build-cmake -C Release --output-on-failure
```

Install to a writable prefix after a successful build:

```sh
cmake --install build-cmake --prefix ./install --config Release
```

The installation includes libraries, Fortran module files, and CMake/pkg-config metadata. Shared-library users must also make the installed runtime libraries discoverable by their operating system.

### FPM

The supplied manifest pins `linalg` to v4.2.1, `autodiff` to v1.1.0, and the test helper to v1.0.1. FPM downloads these Git dependencies and enables compiler-appropriate OpenMP flags automatically. NONLIN links against `blas` and `lapack`, and the `linalg` dependency also links against `arpack`; install these first and make their library directories visible to the linker. A library-only build can succeed without these libraries, but linking tests or applications requires them.

```sh
fpm build --profile release --build-dir build-fpm
fpm test --profile debug --build-dir build-fpm
fpm test --profile debug --build-dir build-fpm -- jacobian_threads
```

Use a recent FPM version supporting `--build-dir`; `build-fpm` avoids collisions with existing CMake output or old dependency caches. The last command runs the threaded AD/finite-difference Jacobian regression through the existing test executable. The manifest disables automatic example and executable discovery; use CMake with `BUILD_NONLIN_EXAMPLES=ON` to build the supplied examples.

Select another compiler with `--compiler`, for example `fpm build --compiler gfortran --profile release --build-dir build-fpm`. If BLAS/LAPACK/ARPACK are installed outside the default search path, pass their directory with `--link-flag "-L/path/to/libraries"` when building or testing with GNU Fortran. Linker errors such as `cannot find -lblas`, `-llapack`, or `-larpack` mean these libraries or their search paths are missing. On Windows, an OpenBLAS installation may expose only an `openblas` library name, not the `blas`/`lapack` names the manifest requests; use compatible linker aliases or choose CMake's vendor discovery instead. CMake is usually easier with a vendor-specific BLAS/LAPACK package such as MKL.

To install the library and module files to a local prefix:

```sh
fpm install --profile release --build-dir build-fpm --prefix ./install-fpm
```

To use NONLIN in another FPM project, add this to that project's manifest:

```toml
[dependencies]
nonlin = { git = "https://github.com/jchristopherson/nonlin" }
```

For reproducible builds, add a `rev` specifying the NONLIN commit you have validated. If your own source directly imports `autodiff` or `linalg`, declare it as a direct dependency too. The application still needs compatible BLAS/LAPACK/ARPACK libraries available to its linker.

## External Libraries

| Dependency | Role |
| --- | --- |
| [BLAS](https://www.netlib.org/blas/) and [LAPACK](https://www.netlib.org/lapack/) | Dense numerical linear algebra. |
| [ARPACK](https://github.com/opencollab/arpack-ng) | Eigenvalue routines required by the current `linalg` dependency. |
| [linalg](https://github.com/jchristopherson/linalg) | Linear-algebra interfaces and algorithms, with additional transitive dependencies. |
| [autodiff](https://github.com/jchristopherson/autodiff) | Forward-mode automatic differentiation. |
| [fortran_test_helper](https://github.com/jchristopherson/fortran_test_helper) | Test assertions; required only for testing. |

## Choosing an API

NONLIN offers simple wrapper functions and configurable solver objects:

| API | Use it when | Trade-off |
| --- | --- | --- |
| Simple functions such as `solve_brent`, `solve_newton`, `solve_quasi_newton`, `solve_nelder_mead`, `solve_continuation`, `solve_continuation_pseudo_arclength`, and `solve_bfgs` | You want a short call with default solver settings and an initial guess. Callback procedures are passed directly. | Less setup; solver controls, custom derivatives, and iteration statistics are not exposed by the wrapper. |
| Solver objects such as `brent_solver`, `newton_solver`, `quasi_newton_solver`, `continuation_solver`, `nelder_mead`, and `bfgs` | You need to configure tolerances, bounds/brackets, derivative callbacks, line search behavior, continuation steps, or inspect iteration statistics. | More setup; you provide helper objects and configure the solver explicitly. |

For example, the simple BFGS wrapper takes an AD-compatible objective and an initial guess:

```fortran
x = solve_bfgs(rosenbrock, initial_guess)
```

The solver-object API makes setup and controls explicit:

```fortran
call objective%set_fcn(fcn, 2)
call solver%set_fcn_tolerance(1.0d-10)
call solver%solve(objective, x, value)
```

The simple wrappers cover scalar root-finding (`solve_brent`, `solve_newton_1var`), square nonlinear systems (`solve_newton`, `solve_quasi_newton`), and unconstrained scalar-objective minimization (`solve_nelder_mead`, `solve_bfgs`).  Use solver objects for least-squares problems or whenever you need more control or reporting.

## Monitoring and Convergence Control
The following apply to the equation solvers (`equation_solver` and its extensions).

- `set_iteration_monitor` attaches a routine of the `iteration_monitor` interface that observes each iteration and may request a stop.  The routine receives the optional `args` passed to `solve`.
- `set_require_residual_convergence(.true.)` accepts only convergence on the residual.  A small step or a stationary point of the residual norm is reported as a failure.
- `iteration_behavior%stopped_by_monitor` reports a stop request, and `iteration_behavior%singular_jacobian` reports a rank deficient Jacobian from the Newton, quasi-Newton, Levenberg-Marquardt, and continuation solvers.  Supply an analytic Jacobian for reliable detection.

`continuation_solver` also accepts systems with more equations than unknowns when its `homotopy`, `homotopy_jacobian`, and `homotopy_lambda_derivative` procedures are overridden.

## Sparse Newton Solver

`sparse_newton_solver` solves nonempty square systems `F(x) = 0` using an assembled CSR Jacobian. Import it from `nonlin_sparse_solve` or `nonlin`. Register the residual and a `sparsejacobianfcn` callback on a `vecfcn_helper`. Calling `set_sparse_jacobian` with an associated procedure pointer enables sparse mode. Dense AD and finite-difference Jacobians are not converted to CSR for this solver.

The callback must return a valid `linalg` `csr_matrix`: one-based row pointers and column indices, no duplicate columns within a row, and finite values. For example:

```fortran
program sparse_example
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use nonlin, only : vecfcn_helper, vecfcn, sparsejacobianfcn, iteration_behavior
    use nonlin_sparse_solve, only : sparse_newton_solver
    use linalg, only : csr_matrix, create_empty_csr_matrix
    implicit none

    type(vecfcn_helper) :: equations
    type(sparse_newton_solver) :: solver
    type(iteration_behavior) :: info
    procedure(vecfcn), pointer :: residual
    procedure(sparsejacobianfcn), pointer :: jacobian
    real(real64) :: x(2), f(2)

    residual => residual_fcn
    jacobian => jacobian_fcn
    call equations%set_fcn(residual, 2, 2)
    call equations%set_sparse_jacobian(jacobian)
    x = 1.0d0
    call solver%solve(equations, x, f, info)

    if (.not.all(ieee_is_finite(f)) .or. .not.info%converge_on_fcn) &
        error stop "Sparse Newton did not converge on the residual"
    print *, x  ! Approximately [2, 3].

contains
    subroutine residual_fcn(x, f, args)
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = [x(1)**2 - 4.0d0, x(2)**2 - 9.0d0]
    end subroutine

    subroutine jacobian_fcn(x, jac, args)
        real(real64), intent(in) :: x(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = create_empty_csr_matrix(2, 2, 2)
        jac%row_indices = [1, 2, 3]
        jac%column_indices = [1, 2]
        jac%values = 2.0d0 * x
    end subroutine
end program
```

By default, the solver rebuilds an ILUT preconditioner at each iteration and uses GMRES for the linear correction; it is not matrix-free. The default GMRES iteration budget is fixed internally. The line search uses `F**T*(J*p)`, appropriate for an inexact step. Use `set_use_line_search`, `set_fcn_tolerance`, `set_var_tolerance`, and `set_max_fcn_evals` to configure the nonlinear solve.

Adaptive inexact Newton is opt-in:

```fortran
call solver%set_use_adaptive_forcing(.true.)
! Optional: initial, minimum, and maximum relative linear tolerances.
call solver%set_forcing_parameters(0.1d0, sqrt(epsilon(1.0d0)), 0.9d0)
```

By default the initial tolerance is `0.1`, bounded by `sqrt(epsilon(1.0d0))` and `0.9`. After an accepted step, the next tolerance is `0.9 * (norm2(F_new) / norm2(F_old))**1.5`, clipped to those bounds. The parameters must be finite and satisfy `0 < minimum <= initial <= maximum < 1`. Forcing history is reset on each call to `solve`. With adaptive forcing enabled, a small step without residual convergence is treated as stagnation: the residual is returned as NaN and convergence flags are false. Without it, the existing small-step convergence behavior is retained.

To supply a different linear solver, extend `sparse_linear_solver`, implement its deferred `solve` binding, and pass an instance to `solver%set_linear_solver(custom)`. The binding has the following interface, with `this` declared as the extending type:

```fortran
subroutine solve(this, a, b, x, tol, flag)
    class(my_sparse_solver), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    real(real64), intent(in), dimension(:) :: b
    real(real64), intent(out), dimension(:) :: x
    real(real64), intent(in) :: tol
    integer, intent(out) :: flag
    ! Compute x and set flag.
end subroutine
```

`a` is the current valid square CSR Jacobian, and `b` is the right-hand side. On success, return `flag = 0` and a finite solution satisfying `norm2(matmul(a, x) - b) <= tol * norm2(b)` (where `matmul` denotes the CSR matrix-vector product); return a nonzero flag on failure. The matrix, its sparsity pattern, and its dimension can change between calls, so cached factors must be refreshed when needed. The solver can retain its own workspace in `this`. Sparse Newton passes `tol = sqrt(epsilon(1.0d0))` by default, or the current forcing tolerance when adaptive forcing is enabled, and independently checks the true residual before accepting a step.

`set_linear_solver` stores a copy; later changes to the original object do not change that copy, except through any pointer components that retain their normal Fortran association semantics. The stored instance persists across iterations and calls to `solve`. `get_linear_solver` returns a copy, including retained state, and `set_default_linear_solver` restores a fresh GMRES solver. A solver is created lazily if none has been set.

Inspect both the residual and `iteration_behavior`: in fixed mode, convergence on a small change in `x` does not necessarily mean a small residual. Factorization, linear-solve, nonfinite-value, and evaluation-budget failures return NaN residuals. Invalid setup, such as a missing callback or non-square system, terminates with an error. Finite residuals whose squared norm overflows are reported as a failure; scale the problem when necessary. The default `sparse_gmres_solver` exposes the most recent GMRES diagnostics through `get_last_solve_info`.

## Jacobian-Free Newton--Krylov

`jfnk_solver` solves nonempty square systems without constructing a Jacobian.
Register the residual on `vecfcn_helper` as usual. JVP selection is user JVP,
then AD through a registered `set_auto_fcn` function, then forward differences
of a real-valued residual. Full dense and CSR Jacobian callbacks are not used
by this solver. A user JVP can be registered as follows:

```fortran
procedure(jacobian_vector_fcn), pointer :: product
product => my_jvp
call equations%set_jacobian_vector(product)
```

The callback interface is:

```fortran
subroutine my_jvp(x, v, jv, flag, args)
    use iso_fortran_env, only : real64
    real(real64), intent(in) :: x(:), v(:)
    real(real64), intent(out) :: jv(:)
    integer, intent(out) :: flag
    class(*), intent(in), optional :: args
    ! Set jv to J(x)*v and flag to zero, or return a nonzero failure flag.
end subroutine
```

The AD path uses `autodiff`'s direct JVP with the helper's reusable workspace.
The helper thread count controls parallel *dense Jacobian columns*, not one
AD JVP; the residual callback may implement its own parallelism. A helper's
workspace cannot be shared concurrently between solves. The FD product uses a
scaled forward difference; it is approximate and not exactly linear, so GMRES
residual and line-search slope checks are approximate in that mode. Neither FD
nor AD removes the need for smooth, consistently implemented callbacks.

GMRES is unpreconditioned by default. To provide a fixed right approximate
inverse, extend `jfnk_preconditioner` and implement `prepare(this, x, f, flag,
args)`, `size(this, dim)`, and `apply(this, x, y)`. `prepare` is called at
each nonlinear iterate; `apply` must compute the same linear map throughout
that GMRES solve. Return nonzero from `prepare` on failure and nonfinite output
from `apply` if application fails. `set_preconditioner` stores a copy,
`get_preconditioner` returns a copy, and `clear_preconditioner` restores
unpreconditioned GMRES. Pointer components retain normal Fortran association
semantics. Preconditioner setup and user JVP internals are responsible for
their own evaluation accounting.

`set_krylov_parameters(restart, max_products)` sets the basis length and
per-linear-solve GMRES product budget (defaults 30 and 300; restart is capped
to `max(2,N)`). The GMRES final residual check and the nonlinear slope check
perform additional products outside that backend budget.
`set_forcing_parameters(initial, minimum, maximum)`
sets adaptive tolerances (defaults 0.1, 1e-5, 0.9). After each accepted step,
the next tolerance is `0.9*(norm2(F_new)/norm2(F_old))**1.5`, clipped to the
bounds. The lower bound can be adjusted for product accuracy; an
overly demanding tolerance, especially with FD, can cause a linear-solve
failure rather than a false success.

`iteration_behavior%fcn_count` and the function-evaluation limit include AD
and FD JVP residual calls as well as ordinary residual and line-search calls;
they exclude work hidden inside user JVPs and preconditioners.
`get_last_solve_info(info, products, status)` returns the last GMRES
diagnostics, total JVP applications and nonlinear failure status. A small step
without residual convergence, a failed product or linear solve, and budget
exhaustion return NaN residuals and false convergence flags. Check residual
convergence and scale difficult problems appropriately.

## Example 1: Quasi-Newton System Solve

Solve two equations in two unknowns. This version estimates the Jacobian numerically; configure the solver or provide derivatives with `vecfcn_helper` when needed.

```fortran
type(vecfcn_helper) :: equations
type(quasi_newton_solver) :: solver
procedure(vecfcn), pointer :: fcn
real(real64) :: x(2), residual(2)

fcn => misc_2fcn
call equations%set_fcn(fcn, 2, 2)
x = 1.0d0
call solver%solve(equations, x, residual)
```

The unknowns converge to `(5, 3)`. See [examples/nonlin_quasi_newton_example.f90](examples/nonlin_quasi_newton_example.f90) for the full program.

## Example 2: Polynomial Fit with Least Squares

Fit a cubic model to 21 measured data points by minimizing the residual vector over four coefficients. Least squares is available through the solver-object API.

```fortran
type(vecfcn_helper) :: residuals
type(least_squares_solver) :: solver
procedure(vecfcn), pointer :: fcn
real(real64) :: coefficients(4), residual(21)

fcn => lsq_poly_fit_fcn
call residuals%set_fcn(fcn, 21, 4)
coefficients = 1.0d0
call solver%solve(residuals, coefficients, residual)
```

Source: [examples/nonlin_least_squares_example.f90](examples/nonlin_least_squares_example.f90).

## Example 3: Polynomial Utilities

Use the `polynomial` type for direct polynomial fitting without configuring a nonlinear solver. `x_data` and `y_data` are the sampled points.

```fortran
type(polynomial) :: p

call p%fit(x_data, y_data, 3)
y_fit = p%evaluate(x_data)
```

Source: [examples/nonlin_poly_fit_example.f90](examples/nonlin_poly_fit_example.f90).

## Example 4: Nelder-Mead Minimization

Minimize the Rosenbrock objective without derivatives:

```fortran
type(fcnnvar_helper) :: objective
type(nelder_mead) :: solver
procedure(fcnnvar), pointer :: fcn
real(real64) :: x(2), value

fcn => rosenbrock
call objective%set_fcn(fcn, 2)
x = [0.0d0, 0.0d0]
call solver%solve(objective, x, value)
```

Source: [examples/nonlin_nm_opt_example.f90](examples/nonlin_nm_opt_example.f90).

## Example 5: Simple API with BFGS

The convenience wrapper minimizes a smooth objective with default solver settings. Its callback accepts dual numbers, allowing NONLIN to obtain gradients by AD without a procedure pointer or a helper object.

```fortran
use nonlin
use autodiff, only : dual

real(real64) :: x(2), initial_guess(2)
initial_guess = [0.0d0, 0.0d0]
x = solve_bfgs(rosenbrock, initial_guess)

contains
    function rosenbrock(x, args) result(f)
        type(dual), intent(in), dimension(:) :: x
        class(*), intent(in), optional :: args
        type(dual) :: f
        f = 1.0d2 * (x(2) - x(1)**2)**2 + (x(1) - 1.0d0)**2
    end function
```

See [examples/nonlin_simple_bfgs_example.f90](examples/nonlin_simple_bfgs_example.f90) for the complete program and [examples/nonlin_bfgs_example.f90](examples/nonlin_bfgs_example.f90) for the configurable solver-object approach.

## Example 6: Powell's Singular Function

This four-equation system has the root `x = [0, 0, 0, 0]`. Its last two equations are squares, so their first derivatives vanish at the root. The root Jacobian has rank 2 rather than 4, making this a singular endpoint rather than a regular fold.

```fortran
type(vecfcn_helper) :: equations
type(continuation_solver) :: solver
procedure(vector_function), pointer :: fcn
real(real64) :: x(4), residual(4)

fcn => fcn_
call equations%set_auto_fcn(fcn, 4, 4)
x = 1.0d0
call solver%solve(equations, x, residual)
```

The default fixed-parameter continuation succeeds on this example. Pseudo-arclength is not a suitable solver here: at the endpoint, the augmented derivative `[J_F, H_lambda]` also loses row rank, so the solution path has no unique tangent for the pseudo-arclength corrector to follow. This differs from a regular fold, where `J_F` may be singular while the augmented derivative remains full row rank. See [examples/nonlin_continuation_example.f90](examples/nonlin_continuation_example.f90) for the full Powell system and convergence-history output.

## References

### Algorithm References

- E. L. Allgower and K. Georg, *Numerical Continuation Methods*, Springer, 1990. [DOI: 10.1007/978-3-642-61257-2](https://doi.org/10.1007/978-3-642-61257-2). General reference for parameter and pseudo-arclength continuation.
- C. G. Broyden, "A class of methods for solving nonlinear simultaneous equations," *Mathematics of Computation*, 19(92), 577-593, 1965. [AMS article](https://www.ams.org/journals/mcom/1965-19-092/S0025-5718-1965-0198670-6/S0025-5718-1965-0198670-6.pdf).
- R. P. Brent, "An algorithm with guaranteed convergence for finding a zero of a function," *The Computer Journal*, 14(4), 422-425, 1971. [DOI: 10.1093/comjnl/14.4.422](https://doi.org/10.1093/comjnl/14.4.422).
- T. F. Coleman and Y. Li, "An interior trust region approach for nonlinear minimization subject to bounds," *SIAM Journal on Optimization*, 6(2), 418-445, 1996. [DOI: 10.1137/0806023](https://doi.org/10.1137/0806023).
- F. Gao and L. Han, "Implementing the Nelder-Mead simplex algorithm with adaptive parameters," *Computational Optimization and Applications*, 51, 259-277, 2012. [DOI: 10.1007/s10589-010-9329-3](https://doi.org/10.1007/s10589-010-9329-3).
- J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory," in *Numerical Analysis*, Lecture Notes in Mathematics, vol. 630, 1978. [DOI: 10.1007/BFb0067700](https://doi.org/10.1007/BFb0067700).
- J. J. Moré, B. S. Garbow, and K. E. Hillstrom, *User Guide for MINPACK-1*, Argonne National Laboratory Report ANL-80-74, 1980. Background for the unconstrained least-squares implementation.
- J. A. Nelder and R. Mead, "A simplex method for function minimization," *The Computer Journal*, 7(4), 308-313, 1965. [DOI: 10.1093/comjnl/7.4.308](https://doi.org/10.1093/comjnl/7.4.308).
- M. J. D. Powell, "A hybrid method for nonlinear equations," in *Numerical Methods for Nonlinear Algebraic Equations*, P. Rabinowitz, ed., Gordon and Breach, 1970, pp. 87-114. Background for dogleg-based trust-region methods.
- J. Nocedal and S. J. Wright, *Numerical Optimization*, 2nd ed., Springer, 2006. [DOI: 10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5). General reference for BFGS, line searches, and nonlinear optimization.

### Online Resources Cited in the API Documentation

- [Brent's method notes](https://maths-people.anu.edu.au/~brent/pub/pub011.html) and [Brent's method overview](https://en.wikipedia.org/wiki/Brent%27s_method).
- [Broyden's method](https://en.wikipedia.org/wiki/Broyden%27s_method), [BFGS](https://en.wikipedia.org/wiki/Broyden-Fletcher-Goldfarb-Shanno_algorithm), and [quasi-Newton methods](https://en.wikipedia.org/wiki/Quasi-Newton_method).
- [Backtracking line search](https://en.wikipedia.org/wiki/Backtracking_line_search), [Oxford lecture notes](https://people.maths.ox.ac.uk/hauser/hauser_lecture2.pdf), and [Wolfram line-search tutorial](https://reference.wolfram.com/language/tutorial/UnconstrainedOptimizationLineSearchMethods.html).
- [Nelder-Mead overview](https://en.wikipedia.org/wiki/Nelder%E2%80%93Mead_method) and [NLopt algorithm notes](https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/).
- [BFGS minFunc documentation](https://www.cs.ubc.ca/~schmidtm/Software/minFunc.html) and [Numerical Recipes](https://numerical.recipes/).
- [Companion matrix](https://en.wikipedia.org/wiki/Companion_matrix) overview and [MathWorld reference](https://mathworld.wolfram.com/CompanionMatrix.html).
- [Backtracking line-search discussion](https://scicomp.stackexchange.com/questions/26330/backtracking-armijo-line-search-algorithm), [nonlinear optimization discussion](https://scicomp.stackexchange.com/questions/14787/fortran-library-for-minimization-or-maximization-of-functions-optimization-prob), and [NCSU Center for Theoretical and Computational Mathematics](https://ctk.math.ncsu.edu/).
