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
module benchmark_clock
    !! Selects the finer available wall clock for benchmark measurements.
    use iso_fortran_env, only : int64, real64
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_wtime, omp_get_wtick
    implicit none
    private
    public :: initialize_clock, wall_seconds, clock_resolution

    integer(int64) :: system_rate = 0
        !! System clock counts per second when that clock is selected.
    real(real64) :: clock_resolution = 0.0d0
        !! Reported resolution of the selected clock in seconds.
contains
! ------------------------------------------------------------------------------
    subroutine initialize_clock()
        !! Selects the finer valid clock or stops if neither is available.
        integer(int64) :: rate
        real(real64) :: omp_tick, system_tick

        call system_clock(count_rate = rate)
        omp_tick = omp_get_wtick()
        system_tick = huge(1.0d0)
        if (rate > 0) system_tick = 1.0d0 / real(rate, real64)
        if (.not.ieee_is_finite(omp_tick)) omp_tick = huge(1.0d0)
        if (omp_tick <= 0.0d0) omp_tick = huge(1.0d0)
        if (system_tick == huge(1.0d0) .and. &
            omp_tick == huge(1.0d0)) error stop "No usable wall clock"
        if (system_tick <= omp_tick) then
            system_rate = rate
            clock_resolution = system_tick
        else
            system_rate = 0
            clock_resolution = omp_tick
        end if
    end subroutine

! ------------------------------------------------------------------------------
    function wall_seconds() result(seconds)
        !! Returns the selected clock reading in seconds.
        real(real64) :: seconds
            !! Wall clock reading with an arbitrary epoch.
        integer(int64) :: count

        if (system_rate > 0) then
            call system_clock(count = count)
            seconds = real(count, real64) / real(system_rate, real64)
        else
            seconds = omp_get_wtime()
        end if
    end function
end module
