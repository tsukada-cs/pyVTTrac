! Templates: reading them out of an image at possibly fractional positions, and
! the tests that decide whether one is worth tracking.
module pyvttrac_template
  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64
  use pyvttrac_lanes, only: NLANE
  implicit none
  private
  public :: place_t, place, nearest_int, template_fits, template_area, read_template, mask_template
  public :: has_missing, has_masked, value_range, is_constant, peak_inside

  !> Where a template centered at a possibly fractional position sits.
  type :: place_t
    integer :: i0, k0          ! its first pixel, for the center rounded to an integer
    integer :: isx, isy        ! neighbor to interpolate with: -1, 0 (none) or 1
    real(sp) :: w11, w01       ! weights of the pixel itself and of its neighbor in x,
    real(sp) :: w10, w00       ! and of their neighbors in y
  end type place_t

contains

  !> The nearest integer. For NaN, or a number that is too large for an integer,
  !> one that is outside of any image.
  pure integer function nearest_int(x)
    real(dp), intent(in) :: x
    nearest_int = -2**30
    if (abs(x) < 1.0e9_dp) nearest_int = nint(x)
  end function nearest_int

  pure function place(xc, yc, nsx, nsy) result(p)
    real(dp), intent(in) :: xc, yc
    integer, intent(in) :: nsx, nsy
    type(place_t) :: p
    integer :: xi, yi
    real(dp) :: ddx, ddy
    real(sp) :: dx0, dx1, dy0, dy1

    xi = nearest_int(xc); yi = nearest_int(yc)
    ddx = xc - real(xi, dp); ddy = yc - real(yi, dp)
    p%isx = 0; if (ddx > 0.0_dp) p%isx = 1; if (ddx < 0.0_dp) p%isx = -1
    p%isy = 0; if (ddy > 0.0_dp) p%isy = 1; if (ddy < 0.0_dp) p%isy = -1
    p%i0 = xi - nsx / 2
    p%k0 = yi - nsy / 2
    dx0 = real(abs(ddx), sp); dx1 = 1.0_sp - dx0
    dy0 = real(abs(ddy), sp); dy1 = 1.0_sp - dy0
    p%w11 = dx1 * dy1; p%w01 = dx0 * dy1; p%w10 = dx1 * dy0; p%w00 = dx0 * dy0
  end function place

  !> Are all pixels that a template is made of inside the image?
  pure logical function template_fits(p, nsx, nsy, nx, ny)
    type(place_t), intent(in) :: p
    integer, intent(in) :: nsx, nsy, nx, ny
    template_fits = p%i0 >= 1 - min(0, p%isx) .and. p%i0 <= nx - (nsx - 1 + max(0, p%isx)) .and. &
                    p%k0 >= 1 - min(0, p%isy) .and. p%k0 <= ny - (nsy - 1 + max(0, p%isy))
  end function template_fits

  !> Is any pixel of z(i1:i2, k1:k2) missing: not a finite number, or equal to
  !> `zmiss`? (`zmiss` is NaN, which equals nothing, if there is no such value.)
  pure logical function has_missing(z, nx, ny, i1, i2, k1, k2, zmiss)
    integer, intent(in) :: nx, ny, i1, i2, k1, k2
    real(sp), intent(in) :: z(nx, ny), zmiss
    integer :: i, k, n
    n = 0
    do k = k1, k2
      do i = i1, i2
        n = n + merge(0, 1, abs(z(i, k)) <= huge(zmiss)) + merge(1, 0, z(i, k) == zmiss)
      end do
    end do
    has_missing = n > 0
  end function has_missing

  !> Is any pixel of masked(i1:i2, k1:k2) masked?
  pure logical function has_masked(masked, nx, ny, i1, i2, k1, k2)
    integer, intent(in) :: nx, ny, i1, i2, k1, k2
    integer(1), intent(in) :: masked(nx, ny)
    integer :: i, k, n
    n = 0
    do k = k1, k2
      do i = i1, i2
        n = n + merge(1, 0, masked(i, k) /= 0)
      end do
    end do
    has_masked = n > 0
  end function has_masked

  !> The pixels that a template is made of: i1..i2 in x, k1..k2 in y.
  pure subroutine template_area(p, nsx, nsy, i1, i2, k1, k2)
    type(place_t), intent(in) :: p
    integer, intent(in) :: nsx, nsy
    integer, intent(out) :: i1, i2, k1, k2
    i1 = p%i0 + min(0, p%isx); i2 = p%i0 + max(0, p%isx) + nsx - 1
    k1 = p%k0 + min(0, p%isy); k2 = p%k0 + max(0, p%isy) + nsy - 1
  end subroutine template_area

  !> Read a template, bilinearly interpolated between pixels. `ok` is false if it
  !> leaves the image or if any pixel it is made of is missing. (VTTrac.jl v2.0.0
  !> looks for missing pixels one column or row off if the interpolation is with
  !> the previous one.)
  subroutine read_template(z, nx, ny, nsx, nsy, p, zmiss, tmpl, ok)
    integer, intent(in) :: nx, ny, nsx, nsy
    real(sp), intent(in) :: z(nx, ny), zmiss
    type(place_t), intent(in) :: p
    real(sp), intent(out) :: tmpl(nsx, nsy)
    logical, intent(out) :: ok
    integer :: i, k, ii, kk, i1, i2, k1, k2

    ok = template_fits(p, nsx, nsy, nx, ny)
    if (.not. ok) return
    call template_area(p, nsx, nsy, i1, i2, k1, k2)
    ok = .not. has_missing(z, nx, ny, i1, i2, k1, k2, zmiss)
    if (.not. ok) return

    if (p%isx == 0 .and. p%isy == 0) then
      tmpl = z(i1:i2, k1:k2)
      return
    end if
    do k = 1, nsy
      kk = p%k0 + k - 1
      do i = 1, nsx
        ii = p%i0 + i - 1
        tmpl(i, k) = p%w11 * z(ii, kk) + p%w01 * z(ii + p%isx, kk) &
                   + p%w10 * z(ii, kk + p%isy) + p%w00 * z(ii + p%isx, kk + p%isy)
      end do
    end do
  end subroutine read_template

  !> Find out which pixels of a template from `read_template` are visible: `vis`
  !> is 1 where at least half of the interpolation weight is on visible pixels,
  !> else 0. The values of masked pixels do not enter visible ones: these are
  !> the weighted mean of the visible pixels only. (VTTrac.jl v2.0.0 lets them in.)
  subroutine mask_template(z, masked, nx, ny, nsx, nsy, p, tmpl, vis)
    integer, intent(in) :: nx, ny, nsx, nsy
    real(sp), intent(in) :: z(nx, ny)
    integer(1), intent(in) :: masked(nx, ny)
    type(place_t), intent(in) :: p
    real(sp), intent(inout) :: tmpl(nsx, nsy)
    real(sp), intent(out) :: vis(nsx, nsy)
    integer :: i, k, ii, kk
    logical :: v11, v01, v10, v00
    real(sp) :: weight

    vis = 1.0_sp
    do k = 1, nsy
      kk = p%k0 + k - 1
      do i = 1, nsx
        ii = p%i0 + i - 1
        v11 = masked(ii, kk) == 0;         v01 = masked(ii + p%isx, kk) == 0
        v10 = masked(ii, kk + p%isy) == 0; v00 = masked(ii + p%isx, kk + p%isy) == 0
        if (v11 .and. v01 .and. v10 .and. v00) cycle
        weight = merge(p%w11, 0.0_sp, v11) + merge(p%w01, 0.0_sp, v01) &
               + merge(p%w10, 0.0_sp, v10) + merge(p%w00, 0.0_sp, v00)
        if (weight < 0.5_sp) then
          vis(i, k) = 0.0_sp
        else
          tmpl(i, k) = (merge(p%w11 * z(ii, kk), 0.0_sp, v11) + merge(p%w01 * z(ii + p%isx, kk), 0.0_sp, v01) &
                      + merge(p%w10 * z(ii, kk + p%isy), 0.0_sp, v10) &
                      + merge(p%w00 * z(ii + p%isx, kk + p%isy), 0.0_sp, v00)) / weight
        end if
      end do
    end do
  end subroutine mask_template

  !> Smallest and largest value. (minval and maxval, but vectorizable: one lane
  !> per 8th value.)
  pure subroutine value_range(a, n, lo, hi)
    integer, intent(in) :: n
    real(sp), intent(in) :: a(n)
    real(sp), intent(out) :: lo, hi
    real(sp) :: los(NLANE), his(NLANE)
    integer :: i, m

    los = huge(los); his = -huge(his)
    do i = 0, n - NLANE, NLANE
      do m = 1, NLANE
        his(m) = merge(a(i + m), his(m), a(i + m) > his(m))
        los(m) = merge(a(i + m), los(m), a(i + m) < los(m))
      end do
    end do
    do i = n - mod(n, NLANE) + 1, n
      if (a(i) > his(1)) his(1) = a(i)
      if (a(i) < los(1)) los(1) = a(i)
    end do
    lo = minval(los); hi = maxval(his)
  end subroutine value_range

  !> Are values between `lo` and `hi` all equal, up to rounding errors in single
  !> precision? Their variance does not tell: unless it is 0, a constant differs
  !> from its computed mean, and then the variance is slightly above zero.
  elemental logical function is_constant(lo, hi)
    real(sp), intent(in) :: lo, hi
    is_constant = hi - lo <= 4.0_sp * epsilon(1.0_sp) * max(abs(lo), abs(hi))
  end function is_constant

  !> Is there a peak or trough inside the template that stands out from the
  !> pixels at its sides by more than `th` times the range of values inside?
  !> Mirrors VTTrac.jl's chk_zsub_peak_inside, but pixels with vis = 0 do not
  !> count. Needs nsx >= 3 and nsy >= 3.
  pure logical function peak_inside(tmpl, vis, nsx, nsy, th)
    integer, intent(in) :: nsx, nsy
    real(sp), intent(in) :: tmpl(nsx, nsy), vis(nsx, nsy), th
    logical :: side(nsx, nsy), inner(nsx, nsy)
    real(sp) :: smax, smin, imax, imin

    side = .true.; side(2:nsx - 1, 2:nsy - 1) = .false.
    inner = .not. side .and. vis > 0.0_sp
    side = side .and. vis > 0.0_sp
    peak_inside = any(side) .and. any(inner)
    if (.not. peak_inside) return
    smax = maxval(tmpl, side); smin = minval(tmpl, side)
    imax = maxval(tmpl, inner); imin = minval(tmpl, inner)
    peak_inside = imax > smax + th * (imax - imin) .or. imin < smin - th * (imax - imin)
  end function peak_inside

end module pyvttrac_template
