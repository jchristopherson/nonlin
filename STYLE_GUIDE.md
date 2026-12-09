# Style Guide

This guide describes the conventions used in the `nonlin` Fortran library.
Follow the patterns in the surrounding code when they differ from this guide,
and prefer consistency within a module over sweeping reformatting. The rules
below reflect what the existing sources do; where the sources are inconsistent,
the guide states the preferred form for new code.

## Files and Naming

- Source files live under `src/`.
- Name files and modules `nonlin_<topic>.f90` and use the same name for the
  module, for example `nonlin_optimize`.
- Test modules live in `tests/` and use the `nonlin_<topic>_tests.f90` form.
- Begin new source files with copyright text.

## Layout and Formatting

- Use free-form Fortran 2018 with the `.f90` extension.
- Indent with four spaces. Do not use tab characters; two existing files
  contain tabs and should not be used as a model.
- Keep lines at or below 80 characters.
- Write Fortran keywords in lowercase.
- Use a separator line of 80 characters (`! ---...`) between procedures
  after `contains`.
- Use `end subroutine` and `end function` without the procedure name.
- When calling a function or subroutine, if the length of the call exceeds
  80 characters, place one argument per line, and end the trailing parenthesis
  on it's own line:
  ```fortran
  call fcn( &
    x, &
    y, &
    z &
  )
  ```

## Modules and Scoping

- Every module should contain `implicit none`.
- Make entities `private` by default and declare public names explicitly with
  `public ::`.  Only one name per `public` statement.
- Use `use <module>, only : <names>` rather than importing whole modules.
- Take kinds from `iso_fortran_env`, such as `real64` and `int64`. Do not use
  legacy forms such as `real(8)` or `real*8`.
- Write `real64` literals using `d` exponents, for example `1.0d0` and
  `1.0d-9`, rather than the `_real64` suffix.
- Do not use legacy constructs such as `goto`, `common`, `equivalence`, or the
  old operators `.eq.`, `.ne.`, `.lt.`, and so on. Use `==`, `/=`, `<`, and
  related symbols.

## Declarations

- Declare one entity per line for function and subroutine arguments:
  ```fortran
  real(real64), intent(in) :: x
  real(real64), intent(in) :: y
  ```
  Do not write `real(real64), intent(in) :: x, y`.
- Declarations should be combined for local variables within a function or subroutine:
  `real(real64) :: x, y` is ok within the routine.
- For deferred-shape arrays, put bounds in the `dimension` attribute, not
  after the entity name. This applies to allocatable arrays and assumed-shape
  dummy arguments:
  ```fortran
  real(real64), intent(in), dimension(:) :: x
  real(real64), allocatable, dimension(:,:) :: y
  ```
  Fixed-size arrays may put bounds after the entity name:
  `real(real64) :: x(10)`.
- Give every dummy argument an explicit `intent`.
- Type-bound procedures take the object as `class(...), intent(in) :: this`
  (or `intent(inout)`, as needed).

## Documentation

Documentation comments use FORD-style `!!` markers. Plain `!` is for
implementation notes.

- Place a module description immediately after the `module` line.
- Place a procedure description as the first `!!` block inside the procedure,
  before the declarations.
- Place argument documentation as a `!!` block directly below each argument
  declaration. Describe the contract: units, allowed ranges, allocation state,
  and what the routine returns or rejects.
- Document behavior on invalid input in the procedure description, for example
  whether the routine returns a status or calls `error stop`.
- Only comment code where a reader would otherwise need clarification.
  Do not restate what the code obviously does.

## Errors and Invariants

- Use `error stop "<message>"` for violated invariants and invalid
  configurations. This is the convention used throughout the library.
- Do not use bare `stop`.
- Name the error condition clearly in the message, and document it in the
  procedure description.

## Tests

- Place tests in `tests/` and add them to the existing module for the
  subsystem where possible.
- Name test procedures for the behavior they check.
- Add tests only for behavior a change introduces or fixes. Cover the edge
  cases that would fail without the change.

## Validation Before Submitting

Run the build and tests with one of the following:

```sh
fpm build
fpm test
```

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```