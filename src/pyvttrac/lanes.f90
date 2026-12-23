! Sums over the template pixels for NLANE windows at once.
!
! Nearly all of the run time is spent here. The sums cannot be vectorized over
! the pixels, because that would change their rounding (and -ffast-math is not
! an option, see meson.build). Instead, NLANE windows that are neighbors in x
! are handled together, one per vector lane. Each lane adds up its terms in the
! same order as a plain loop over a single window does, so the sums are the
! same to the last bit.
!
! These routines have a file of their own so that they are compiled on their
! own: inlined into their callers, GCC unrolls the loops over the lanes before
! it gets to vectorize them, which makes them several times slower.
!
! An image is passed as `y`, starting at the corner of the first of the NLANE
! windows, and `off` is the position in it of each template pixel.
module pyvttrac_lanes
  use, intrinsic :: iso_fortran_env, only: sp => real32, int32
  implicit none
  private
  public :: match_lanes, match_lanes_masked, first_window_sums

  ! Eight single-precision lanes keep the additions of a 4-wide vector unit
  ! busy; wider units handle them just as well.
  integer, parameter, public :: NLANE = 8

contains

  !> Sum of squares `syy` of NLANE windows about their means `ym`, and sum of
  !> their products `sxy` with the template `x`.
  pure subroutine match_lanes(np, off, x, y, ym, syy, sxy)
    integer, intent(in) :: np, off(np)
    real(sp), intent(in) :: x(np), y(0:off(np) + NLANE - 1), ym(NLANE)
    real(sp), intent(out) :: syy(NLANE), sxy(NLANE)
    integer :: p
    syy = 0.0_sp; sxy = 0.0_sp
    do p = 1, np - 3, 4
      call add4(y(off(p)), y(off(p + 1)), y(off(p + 2)), y(off(p + 3)), x(p), ym, syy, sxy)
    end do
    do p = np - mod(np, 4) + 1, np
      call add1(y(off(p)), x(p), ym, syy, sxy)
    end do
  end subroutine match_lanes

  !> Add four template pixels to all lanes, one after the other in each lane.
  pure subroutine add4(y1, y2, y3, y4, x, ym, syy, sxy)
    real(sp), intent(in), dimension(NLANE) :: y1, y2, y3, y4, ym
    real(sp), intent(in) :: x(4)
    real(sp), intent(inout) :: syy(NLANE), sxy(NLANE)
    real(sp) :: d1, d2, d3, d4
    integer :: m
    !$omp simd private(d1, d2, d3, d4)
    do m = 1, NLANE
      d1 = y1(m) - ym(m); d2 = y2(m) - ym(m); d3 = y3(m) - ym(m); d4 = y4(m) - ym(m)
      syy(m) = (((syy(m) + d1 * d1) + d2 * d2) + d3 * d3) + d4 * d4
      sxy(m) = (((sxy(m) + x(1) * d1) + x(2) * d2) + x(3) * d3) + x(4) * d4
    end do
  end subroutine add4

  pure subroutine add1(y1, x, ym, syy, sxy)
    real(sp), intent(in) :: y1(NLANE), x, ym(NLANE)
    real(sp), intent(inout) :: syy(NLANE), sxy(NLANE)
    real(sp) :: d1
    integer :: m
    !$omp simd private(d1)
    do m = 1, NLANE
      d1 = y1(m) - ym(m)
      syy(m) = syy(m) + d1 * d1
      sxy(m) = sxy(m) + x * d1
    end do
  end subroutine add1

  !> Over the pixels visible in NLANE windows: their number `cnt`, and the sums
  !> of squares and products of template `x` and window about their means.
  !> `v` holds -1 (all bits set) for a visible pixel of the image and 0 for a
  !> masked one, where `y` must be 0.
  pure subroutine match_lanes_masked(np, off, x, y, v, cnt, sxx, syy, sxy)
    integer, intent(in) :: np, off(np)
    real(sp), intent(in) :: x(np), y(0:off(np) + NLANE - 1)
    integer(int32), intent(in) :: v(0:off(np) + NLANE - 1)
    integer, intent(out) :: cnt(NLANE)
    real(sp), intent(out), dimension(NLANE) :: sxx, syy, sxy
    real(sp), dimension(NLANE) :: xm, ym
    integer :: p

    cnt = 0; xm = 0.0_sp; ym = 0.0_sp
    do p = 1, np - 3, 4
      call add4_visible(y(off(p)), y(off(p + 1)), y(off(p + 2)), y(off(p + 3)), &
                        v(off(p)), v(off(p + 1)), v(off(p + 2)), v(off(p + 3)), x(p), cnt, xm, ym)
    end do
    do p = np - mod(np, 4) + 1, np
      call add1_visible(y(off(p)), v(off(p)), x(p), cnt, xm, ym)
    end do
    xm = xm / real(cnt, sp); ym = ym / real(cnt, sp)

    sxx = 0.0_sp; syy = 0.0_sp; sxy = 0.0_sp
    do p = 1, np - 3, 4
      call add4_products(y(off(p)), y(off(p + 1)), y(off(p + 2)), y(off(p + 3)), &
                         v(off(p)), v(off(p + 1)), v(off(p + 2)), v(off(p + 3)), x(p), xm, ym, sxx, syy, sxy)
    end do
    do p = np - mod(np, 4) + 1, np
      call add1_products(y(off(p)), v(off(p)), x(p), xm, ym, sxx, syy, sxy)
    end do
  end subroutine match_lanes_masked

  !> `a` where visible, else 0. (Bitwise, since a condition on a floating-point
  !> value keeps the loops below from being vectorized.)
  pure elemental function visible(a, v) result(b)
    real(sp), intent(in) :: a
    integer(int32), intent(in) :: v
    real(sp) :: b
    b = transfer(iand(transfer(a, v), v), a)
  end function visible

  pure subroutine add4_visible(y1, y2, y3, y4, v1, v2, v3, v4, x, cnt, sx, sy)
    real(sp), intent(in), dimension(NLANE) :: y1, y2, y3, y4
    integer(int32), intent(in), dimension(NLANE) :: v1, v2, v3, v4
    real(sp), intent(in) :: x(4)
    integer, intent(inout) :: cnt(NLANE)
    real(sp), intent(inout) :: sx(NLANE), sy(NLANE)
    integer :: m
    !$omp simd
    do m = 1, NLANE
      cnt(m) = cnt(m) - (v1(m) + v2(m) + v3(m) + v4(m))
      sx(m) = (((sx(m) + visible(x(1), v1(m))) + visible(x(2), v2(m))) + visible(x(3), v3(m))) + visible(x(4), v4(m))
      sy(m) = (((sy(m) + y1(m)) + y2(m)) + y3(m)) + y4(m)
    end do
  end subroutine add4_visible

  pure subroutine add1_visible(y1, v1, x, cnt, sx, sy)
    real(sp), intent(in) :: y1(NLANE), x
    integer(int32), intent(in) :: v1(NLANE)
    integer, intent(inout) :: cnt(NLANE)
    real(sp), intent(inout) :: sx(NLANE), sy(NLANE)
    integer :: m
    !$omp simd
    do m = 1, NLANE
      cnt(m) = cnt(m) - v1(m)
      sx(m) = sx(m) + visible(x, v1(m))
      sy(m) = sy(m) + y1(m)
    end do
  end subroutine add1_visible

  pure subroutine add4_products(y1, y2, y3, y4, v1, v2, v3, v4, x, xm, ym, sxx, syy, sxy)
    real(sp), intent(in), dimension(NLANE) :: y1, y2, y3, y4, xm, ym
    integer(int32), intent(in), dimension(NLANE) :: v1, v2, v3, v4
    real(sp), intent(in) :: x(4)
    real(sp), intent(inout), dimension(NLANE) :: sxx, syy, sxy
    real(sp) :: a1, a2, a3, a4, b1, b2, b3, b4
    integer :: m
    !$omp simd private(a1, a2, a3, a4, b1, b2, b3, b4)
    do m = 1, NLANE
      a1 = visible(x(1) - xm(m), v1(m)); b1 = visible(y1(m) - ym(m), v1(m))
      a2 = visible(x(2) - xm(m), v2(m)); b2 = visible(y2(m) - ym(m), v2(m))
      a3 = visible(x(3) - xm(m), v3(m)); b3 = visible(y3(m) - ym(m), v3(m))
      a4 = visible(x(4) - xm(m), v4(m)); b4 = visible(y4(m) - ym(m), v4(m))
      sxx(m) = (((sxx(m) + a1 * a1) + a2 * a2) + a3 * a3) + a4 * a4
      syy(m) = (((syy(m) + b1 * b1) + b2 * b2) + b3 * b3) + b4 * b4
      sxy(m) = (((sxy(m) + a1 * b1) + a2 * b2) + a3 * b3) + a4 * b4
    end do
  end subroutine add4_products

  pure subroutine add1_products(y1, v1, x, xm, ym, sxx, syy, sxy)
    real(sp), intent(in), dimension(NLANE) :: y1, xm, ym
    integer(int32), intent(in) :: v1(NLANE)
    real(sp), intent(in) :: x
    real(sp), intent(inout), dimension(NLANE) :: sxx, syy, sxy
    real(sp) :: a1, b1
    integer :: m
    !$omp simd private(a1, b1)
    do m = 1, NLANE
      a1 = visible(x - xm(m), v1(m)); b1 = visible(y1(m) - ym(m), v1(m))
      sxx(m) = sxx(m) + a1 * a1
      syy(m) = syy(m) + b1 * b1
      sxy(m) = sxy(m) + a1 * b1
    end do
  end subroutine add1_products

  !> Sum over the first window of NLANE successive rows, one row per lane.
  pure subroutine first_window_sums(y, ld, nsx, nsy, s)
    integer, intent(in) :: ld, nsx, nsy
    real(sp), intent(in) :: y(ld, nsy + NLANE - 1)
    real(sp), intent(out) :: s(NLANE)
    integer :: i, k, m
    s = 0.0_sp
    do k = 1, nsy
      do i = 1, nsx
        do m = 1, NLANE
          s(m) = s(m) + y(i, k + m - 1)
        end do
      end do
    end do
  end subroutine first_window_sums

end module pyvttrac_lanes
