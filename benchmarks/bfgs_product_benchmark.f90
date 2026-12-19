! MIT License
!
! Copyright (c) 2026 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
program bfgs_product_benchmark
    !! Compares two ways of computing (R^T R)*x for an upper-triangular R.
    !!
    !! Arguments are dimension, reconstruction repetitions, triangular-product
    !! repetitions, and order (1: reconstruction first, 2: triangular first).
    !! Invalid arguments or a failed numerical comparison terminate execution.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use linalg, only : tri_mtx_mult
    use omp_lib, only : omp_get_wtime
    implicit none
    interface
        subroutine dsymv(uplo, n, alpha, a, lda, x, incx, beta, y, incy)
            use iso_fortran_env, only : real64
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda, incx, incy
            real(real64), intent(in) :: alpha, beta, a(lda,*), x(*)
            real(real64), intent(inout) :: y(*)
        end subroutine
        subroutine dtrmv(uplo, trans, diag, n, a, lda, x, incx)
            use iso_fortran_env, only : real64
            character, intent(in) :: uplo, trans, diag
            integer, intent(in) :: n, lda, incx
            real(real64), intent(in) :: a(lda,*)
            real(real64), intent(inout) :: x(*)
        end subroutine
    end interface
    integer :: n, reps(2), i, j, k, trial, order, stat
    real(real64) :: t0, elapsed(2), sumcheck, err, denom_error
    real(real64), allocatable, dimension(:,:) :: r, b
    real(real64), allocatable, dimension(:) :: x, y, ref
    character(len=32) :: arg

    n = 128
    reps = [3000, 250000]
    order = 1
    if (command_argument_count() > 4) error stop "Too many arguments"
    do i = 1, command_argument_count()
        call get_command_argument(i, arg)
        select case (i)
        case (1)
            read(arg, *, iostat=stat) n
        case (2)
            read(arg, *, iostat=stat) reps(1)
        case (3)
            read(arg, *, iostat=stat) reps(2)
        case (4)
            read(arg, *, iostat=stat) order
        end select
        if (stat /= 0) error stop "Invalid numeric argument"
    end do
    if (n < 2 .or. n > 512) error stop "Dimension must be between 2 and 512"
    if (any(reps < 1) .or. any(reps > 10000000)) &
        error stop "Repetitions must be between 1 and 10000000"
    if (order /= 1 .and. order /= 2) error stop "Order must be 1 or 2"

    allocate(r(n,n), b(n,n), x(n), y(n), ref(n))
    r = 0.0d0
    do j = 1, n
        do i = 1, j-1
            r(i,j) = 0.05d0 * sin(real(i*j, real64)) / real(n, real64)
        end do
        r(j,j) = 1.0d0 + 4.0d0 * real(j-1, real64) / real(n, real64)
        x(j) = sin(real(j, real64))
    end do
    call tri_mtx_mult(.true., 1.0d0, r, 0.0d0, b)
    call dsymv('U', n, 1.0d0, b, n, x, 1, 0.0d0, ref, 1)
    y = x
    call dtrmv('U', 'N', 'N', n, r, n, y, 1)
    call dtrmv('U', 'T', 'N', n, r, n, y, 1)
    err = maxval(abs(y-ref)) / maxval(abs(ref))
    denom_error = abs(dot_product(x,y)-dot_product(x,ref)) / &
        abs(dot_product(x,ref))
    if (.not.ieee_is_finite(err) .or. .not.ieee_is_finite(denom_error)) &
        error stop "Nonfinite comparison"
    if (err > 1.0d-12 .or. denom_error > 1.0d-12) &
        error stop "Product comparison failed"

    sumcheck = 0.0d0
    do trial = 1, 2
        k = trial
        if (order == 2) k = 3-trial
        t0 = omp_get_wtime()
        do i = 1, reps(k)
            x(1) = x(1) + 1.0d-14
            if (k == 1) then
                call tri_mtx_mult(.true., 1.0d0, r, 0.0d0, b)
                call dsymv('U', n, 1.0d0, b, n, x, 1, 0.0d0, y, 1)
            else
                y = x
                call dtrmv('U', 'N', 'N', n, r, n, y, 1)
                call dtrmv('U', 'T', 'N', n, r, n, y, 1)
            end if
            sumcheck = sumcheck + y(1)
        end do
        elapsed(k) = (omp_get_wtime() - t0) / reps(k)
    end do
    if (.not.all(ieee_is_finite(elapsed)) .or. .not.ieee_is_finite(sumcheck)) &
        error stop "Nonfinite timing or checksum"
    if (any(elapsed <= 0.0d0)) error stop "Clock did not advance"
    print "(A,I0)", "Variables: ", n
    print "(A,2I12)", "Reconstruction and triangular repetitions: ", reps
    print "(A,2ES15.6)", "Mean seconds per product: ", elapsed
    print "(A,2ES12.3)", "Relative product and denominator errors: ", &
        err, denom_error
    print "(A,ES12.3)", "Checksum: ", sumcheck
end program
