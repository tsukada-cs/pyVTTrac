! Scores of a template against every window of a search region.
!
! Windows are scored in blocks of NLANE neighbors in x; the sums over the
! template pixels are in lanes.f90. Everything here is 1-based, and windows are
! numbered (k, l) by their displacement in x and y; window (1, 1) sits at the
! low corner of the region.
!
! A window without a score has NaN: with the correlation coefficient if the
! pixels compared are all equal, in the window or in the template, and with a
! mask if there are too few of them. (VTTrac.jl v2.0.0 has -999 instead, which
! it also uses to refine a peak nearby.)
module pyvttrac_scoring
  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, int32
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use pyvttrac_lanes
  use pyvttrac_template, only: has_missing, has_masked, is_constant
  implicit none
  private
  public :: region_t, region_init, region_resize, region_fits, region_visible
  public :: region_load, region_load_mask, region_scale, region_peak, peak_t
  public :: demean, score_all, score_all_masked, scaling

  integer, parameter, public :: METHOD_XCOR = 0
  integer, parameter, public :: METHOD_NCOV = 1

  !> The highest score in a search region.
  type :: peak_t
    integer :: k, l                        ! its window; (0, 0) if no window has a score
    real(dp) :: c                          ! the score
    real(dp) :: left, right, below, above  ! those of the neighboring windows, if k and l are not at the edge;
                                           ! NaN if they have none
    real(dp) :: corner(4)                  ! likewise at (k-1, l-1), (k+1, l-1), (k-1, l+1) and (k+1, l+1)
    real(dp) :: edge                       ! the highest score at the edge of the region; -huge if there is none
  end type peak_t

  !> One thread's copy of a search region, and the scores of its windows.
  !> The copy is contiguous and padded, so whole blocks of NLANE windows can be
  !> read even where fewer remain.
  type :: region_t
    integer :: nsx, nsy                    ! template size
    integer :: np                          ! number of template pixels
    integer :: ld                          ! leading dimension of y and v
    real(sp) :: nan
    ! The size of the current region, see `region_resize`:
    integer :: nk, nl                      ! number of windows in x and y
    integer :: mx, my                      ! number of pixels in x and y
    integer :: nblk                        ! blocks of NLANE windows that cover nk
    real(sp), allocatable :: y(:, :)       ! the image, multiplied by 2**ex
    integer :: ex                          ! see `scaling`
    real(sp) :: top                        ! largest absolute value of y
    integer(int32), allocatable :: v(:, :) ! -1 = visible, 0 = masked (only with a mask)
    integer, allocatable :: off(:)         ! position in y of each template pixel, from the window's corner
    real(sp), allocatable :: s0(:)         ! sum over the first window of each row
    real(sp), allocatable :: cs(:)         ! column sums over the current row of windows
    real(sp), allocatable :: ym(:, :)      ! mean of each window
    real(sp), allocatable :: syy(:)        ! sum of squares about the mean of each window of the current row
    real(sp), allocatable :: scr(:, :)     ! score of each window; (nk, nl) of it is meaningful
    integer, allocatable :: offv(:)        ! `off` of the visible template pixels
    real(sp), allocatable :: xv(:)         ! their values
  end type region_t

contains

  !> Allocate for search regions of up to nk*nl windows.
  subroutine region_init(r, nsx, nsy, nk, nl, use_mask)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: nsx, nsy, nk, nl
    logical, intent(in) :: use_mask
    integer :: i, k, nrow

    r%nsx = nsx; r%nsy = nsy; r%np = nsx * nsy
    r%nan = ieee_value(r%nan, ieee_quiet_nan)
    call region_resize(r, nk, nl)
    r%ld = r%nblk * NLANE + nsx
    nrow = nl + nsy - 1 + NLANE
    allocate (r%y(r%ld, nrow), r%off(r%np), r%s0(nrow), r%cs(r%ld), r%ym(r%nblk * NLANE, nl), &
              r%syy(r%nblk * NLANE), r%scr(r%nblk * NLANE, nl))
    r%y = 0.0_sp; r%cs = 0.0_sp; r%ym = 0.0_sp; r%scr = 0.0_sp
    do k = 1, nsy
      do i = 1, nsx
        r%off((k - 1) * nsx + i) = (k - 1) * r%ld + i - 1
      end do
    end do
    if (use_mask) then
      allocate (r%v(r%ld, nrow), r%offv(r%np), r%xv(r%np))
      r%v = 0
    end if
  end subroutine region_init

  !> Set the number of windows for the next regions. (A region that does not fit
  !> into the image can be larger than what was allocated.)
  pure subroutine region_resize(r, nk, nl)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: nk, nl
    r%nk = nk; r%nl = nl
    r%mx = nk + r%nsx - 1; r%my = nl + r%nsy - 1
    r%nblk = (nk + NLANE - 1) / NLANE
  end subroutine region_resize

  !> Is the search region whose first window is centered at (k0, l0) inside the
  !> image?
  pure logical function region_fits(r, nx, ny, k0, l0)
    type(region_t), intent(in) :: r
    integer, intent(in) :: nx, ny, k0, l0
    integer :: ix, iy
    ix = k0 - r%nsx / 2 - 1; iy = l0 - r%nsy / 2 - 1
    region_fits = ix >= 0 .and. ix <= nx - r%mx .and. iy >= 0 .and. iy <= ny - r%my
  end function region_fits

  !> Copy the search region whose first window is centered at (k0, l0). `ok` is
  !> false if the region leaves the image or holds a missing pixel.
  subroutine region_load(r, z, nx, ny, k0, l0, zmiss, ok)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: nx, ny, k0, l0
    real(sp), intent(in) :: z(nx, ny)
    real(sp), intent(in) :: zmiss          ! see `has_missing`
    logical, intent(out) :: ok
    integer :: ix, iy, i, l
    real(sp) :: top

    ok = region_fits(r, nx, ny, k0, l0)
    if (.not. ok) return
    ix = k0 - r%nsx / 2 - 1; iy = l0 - r%nsy / 2 - 1
    top = 0.0_sp
    do l = 1, r%my
      !$omp simd reduction(max: top)
      do i = 1, r%mx
        r%y(i, l) = z(ix + i, iy + l)
        top = max(top, abs(r%y(i, l)))
      end do
    end do
    r%top = top
    ok = .not. has_missing(r%y, r%ld, size(r%y, 2), 1, r%mx, 1, r%my, zmiss)
  end subroutine region_load

  !> Is there no masked pixel in the search region?
  pure logical function region_visible(r, masked, nx, ny, k0, l0)
    type(region_t), intent(in) :: r
    integer, intent(in) :: nx, ny, k0, l0
    integer(1), intent(in) :: masked(nx, ny)
    integer :: ix, iy
    ix = k0 - r%nsx / 2 - 1; iy = l0 - r%nsy / 2 - 1
    region_visible = .not. has_masked(masked, nx, ny, ix + 1, ix + r%mx, iy + 1, iy + r%my)
  end function region_visible

  !> Copy the mask of the region last loaded with `region_load`, and set the
  !> masked pixels to 0.
  subroutine region_load_mask(r, masked, nx, ny, k0, l0)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: nx, ny, k0, l0
    integer(1), intent(in) :: masked(nx, ny)
    integer :: ix, iy, i, l

    ix = k0 - r%nsx / 2 - 1; iy = l0 - r%nsy / 2 - 1
    do l = 1, r%my
      do i = 1, r%mx
        r%v(i, l) = merge(0, -1, masked(ix + i, iy + l) /= 0)
        r%y(i, l) = merge(0.0_sp, r%y(i, l), masked(ix + i, iy + l) /= 0)
      end do
    end do
    r%top = maxval(abs(r%y(1:r%mx, 1:r%my)))
  end subroutine region_load_mask

  !> Bring the region to a magnitude whose squares are within the range of single
  !> precision.
  subroutine region_scale(r)
    type(region_t), intent(inout) :: r
    r%ex = scaling(r%top)
    if (r%ex == 0) return
    r%y(1:r%mx, 1:r%my) = scale(r%y(1:r%mx, 1:r%my), r%ex); r%top = scale(r%top, r%ex)
  end subroutine region_scale

  !> The exponent of the power of two to multiply values up to `a` by. (This
  !> rounds nothing.) 0, i.e. leave them as they are, for usual magnitudes.
  !> Outside of these limits, the product of two sums of squares, as in
  !> `score_all_masked`, could leave the range of single precision: it is up to
  !> (N*a**2)**2, and down to d**4 if the values vary by d = 2**-21*a, by which
  !> `is_constant` tells them from a constant.
  pure integer function scaling(a)
    real(sp), intent(in) :: a
    scaling = 0
    if (a > 0.0_sp .and. (a < 2.0_sp**(-10) .or. a > 2.0_sp**20)) scaling = -exponent(a)
  end function scaling

  !> Subtract the mean of a template; `sigx` is its (population) standard deviation.
  pure subroutine demean(tmpl, nsx, nsy, xd, sigx)
    integer, intent(in) :: nsx, nsy
    real(sp), intent(in) :: tmpl(nsx, nsy)
    real(sp), intent(out) :: xd(nsx, nsy), sigx
    real(sp) :: xm, s
    xm = sum(tmpl) / real(nsx * nsy, sp)
    xd = tmpl - xm
    s = sum(xd * xd) / real(nsx * nsy, sp)
    sigx = sqrt(s)
  end subroutine demean

  !===========================================================================
  ! Without a mask: correlation coefficient (METHOD_XCOR) or covariance over
  ! the template's variance (METHOD_NCOV). Mirrors VTTrac.jl's sliding_xcor /
  ! sliding_ncov.
  !===========================================================================
  !> Score every window of the region against the demeaned template `xd`.
  subroutine score_all(r, xd, sigx, method)
    type(region_t), intent(inout) :: r
    real(sp), intent(in) :: xd(r%np), sigx
    integer, intent(in) :: method
    integer :: kb, l
    real(sp) :: low, dy

    ! The sum of squares of a window that is constant up to rounding: each pixel
    ! deviates from the computed mean by `is_constant`'s tolerance at most, plus
    ! the error of the mean (see `window_factors` in shared.f90).
    dy = r%np + 9 + (r%nk - 1) * (2.0_sp * r%nsy / r%nsx + 5)
    low = 1.1_sp * r%np * (dy * 0.5_sp * epsilon(dy) * r%top)**2
    do l = 1, r%nl
      if (mod(l, NLANE) == 1) call first_window_sums(r%y(1, l), r%ld, r%nsx, r%nsy, r%s0(l))
      call window_means(r, l)
      do kb = 1, r%nblk
        call score_block(r, kb, l, xd, sigx, method)
      end do
      if (method == METHOD_XCOR) call drop_constant(r, l, low)
    end do
  end subroutine score_all

  !> Score the windows NLANE*(kb-1)+1 .. NLANE*kb of row `l`.
  subroutine score_block(r, kb, l, xd, sigx, method)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: kb, l, method
    real(sp), intent(in) :: xd(r%np), sigx
    real(sp) :: syy(NLANE), sxy(NLANE), rn, vyy, vxy
    integer :: ka, m

    ka = (kb - 1) * NLANE + 1
    call match_lanes(r%np, r%off, xd, r%y(ka, l), r%ym(ka, l), syy, sxy)
    r%syy(ka:ka + NLANE - 1) = syy
    rn = real(r%np, sp)
    if (method == METHOD_XCOR) then
      do m = 1, NLANE
        vyy = syy(m) / rn
        vxy = sxy(m) / rn
        r%scr(ka + m - 1, l) = merge(r%nan, vxy / sqrt(vyy) / sigx, vyy <= 0.0_sp)
      end do
    else
      do m = 1, NLANE
        vxy = sxy(m) / rn
        r%scr(ka + m - 1, l) = vxy / (sigx * sigx)
      end do
    end if
  end subroutine score_block

  !> Take their scores from the constant windows of row `l`. They are among those
  !> with a sum of squares of `low` or less.
  subroutine drop_constant(r, l, low)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: l
    real(sp), intent(in) :: low
    integer :: k, n
    n = 0
    do k = 1, r%nk
      n = n + merge(1, 0, r%syy(k) <= low)
    end do
    if (n == 0) return
    do k = 1, r%nk
      if (r%syy(k) > low) cycle
      associate (y => r%y(k:k + r%nsx - 1, l:l + r%nsy - 1))
        if (is_constant(minval(y), maxval(y))) r%scr(k, l) = r%nan
      end associate
    end do
  end subroutine drop_constant

  !> Means of the image over all windows of row `l`, given the sum over the first
  !> one. Along the row the mean is updated by the columns that enter and leave
  !> (fine for a mean, unlike for a variance, which `match_lanes` therefore
  !> computes anew for every window).
  subroutine window_means(r, l)
    type(region_t), intent(inout) :: r
    integer, intent(in) :: l
    integer :: i, k, m, mx
    real(sp) :: rn

    mx = r%mx
    associate (y => r%y, cs => r%cs)
      cs(1:mx) = 0.0_sp
      do k = l, l + r%nsy - 4, 4
        do i = 1, mx
          cs(i) = (((cs(i) + y(i, k)) + y(i, k + 1)) + y(i, k + 2)) + y(i, k + 3)
        end do
      end do
      do k = l + r%nsy - mod(r%nsy, 4), l + r%nsy - 1
        do i = 1, mx
          cs(i) = cs(i) + y(i, k)
        end do
      end do
    end associate

    rn = real(r%np, sp)
    r%ym(1, l) = r%s0(l) / rn
    do m = 2, r%nk
      r%ym(m, l) = (r%cs(m - 1 + r%nsx) - r%cs(m - 1)) / rn
    end do
    do m = 2, r%nk
      r%ym(m, l) = r%ym(m - 1, l) + r%ym(m, l)
    end do
  end subroutine window_means

  !===========================================================================
  ! With a mask: the same two scores over the pixels visible in both the
  ! template and the window (sxy/sqrt(sxx*syy) and sxy/sxx, i.e. the same
  ! normalization as without a mask). Mirrors VTTrac.jl's
  ! get_score_xcor_with_visible / get_score_ncov_with_visible.
  !
  ! The caller uses `score_all` if all pixels are visible, both in the template
  ! and in the region. (VTTrac.jl v2.0.0 does so already if those in the region
  ! are, and then the masked pixels of the template enter the score.)
  !===========================================================================
  !> `any_ok` is false if no window has `min_samples` jointly visible pixels.
  subroutine score_all_masked(r, tmpl, vis, method, min_samples, any_ok)
    type(region_t), intent(inout) :: r
    real(sp), intent(in) :: tmpl(r%np)     ! template, mean not removed
    real(sp), intent(in) :: vis(r%np)      ! 1 = visible, 0 = masked; at least one is visible
    integer, intent(in) :: method, min_samples
    logical, intent(out) :: any_ok
    real(sp), dimension(NLANE) :: sxx, syy, sxy, s
    real(sp) :: low, xlow, ylow
    integer :: cnt(NLANE)
    integer :: p, nv, kb, ka, l, m

    nv = 0
    do p = 1, r%np
      if (vis(p) /= 0.0_sp) then
        nv = nv + 1
        r%offv(nv) = r%off(p); r%xv(nv) = tmpl(p)
      end if
    end do

    ! Sums of squares of pixels that are constant up to rounding, as in `score_all`.
    low = 1.1_sp * nv * ((nv + 9) * 0.5_sp * epsilon(low))**2
    xlow = low * maxval(abs(r%xv(1:nv)))**2; ylow = low * r%top**2

    any_ok = .false.
    do l = 1, r%nl
      do kb = 1, r%nblk
        ka = (kb - 1) * NLANE + 1
        call match_lanes_masked(nv, r%offv, r%xv, r%y(ka, l), r%v(ka, l), cnt, sxx, syy, sxy)
        if (method == METHOD_XCOR) then
          s = sxy / sqrt(sxx * syy)
        else
          s = sxy / sxx
        end if
        do m = 1, min(NLANE, r%nk - ka + 1)
          any_ok = any_ok .or. cnt(m) >= min_samples
          if (cnt(m) < min_samples) then
            s(m) = r%nan
          else if (sxx(m) <= xlow .or. (method == METHOD_XCOR .and. syy(m) <= ylow)) then
            if (constant_in_window(ka + m - 1)) s(m) = r%nan
          end if
          r%scr(ka + m - 1, l) = s(m)
        end do
      end do
    end do

  contains

    !> Are the visible pixels of the template or, for the correlation
    !> coefficient, of window (k, l) all equal?
    pure logical function constant_in_window(k)
      integer, intent(in) :: k
      real(sp) :: xlo, xhi, ylo, yhi, a
      integer :: i, i1, l1
      xlo = huge(xlo); xhi = -huge(xhi); ylo = xlo; yhi = xhi
      do i = 1, nv
        i1 = k + mod(r%offv(i), r%ld); l1 = l + r%offv(i) / r%ld
        if (r%v(i1, l1) == 0) cycle
        a = r%y(i1, l1)
        xlo = min(xlo, r%xv(i)); xhi = max(xhi, r%xv(i))
        ylo = min(ylo, a); yhi = max(yhi, a)
      end do
      constant_in_window = is_constant(xlo, xhi) .or. (method == METHOD_XCOR .and. is_constant(ylo, yhi))
    end function constant_in_window
  end subroutine score_all_masked

  !> The score peak, once the windows are scored. Windows without a score at the
  !> edge of the region are ignored.
  subroutine region_peak(r, want_edge, peak)
    type(region_t), intent(inout) :: r
    logical, intent(in) :: want_edge           ! is peak%edge needed?
    type(peak_t), intent(out) :: peak
    real(sp) :: best, edge
    integer :: k, l

    call locate_max(r, peak%k, peak%l, best)
    peak%c = real(best, dp)
    if (peak%k <= 1 .or. peak%k >= r%nk .or. peak%l <= 1 .or. peak%l >= r%nl) return
    associate (scr => r%scr, nk => r%nk, nl => r%nl)
      peak%left = real(scr(peak%k - 1, peak%l), dp); peak%right = real(scr(peak%k + 1, peak%l), dp)
      peak%below = real(scr(peak%k, peak%l - 1), dp); peak%above = real(scr(peak%k, peak%l + 1), dp)
      peak%corner(1:2) = real(scr(peak%k - 1:peak%k + 1:2, peak%l - 1), dp)
      peak%corner(3:4) = real(scr(peak%k - 1:peak%k + 1:2, peak%l + 1), dp)
      if (.not. want_edge) return
      edge = -huge(edge)
      do k = 1, nk
        if (scr(k, 1) > edge) edge = scr(k, 1)
        if (scr(k, nl) > edge) edge = scr(k, nl)
      end do
      do l = 2, nl - 1
        if (scr(1, l) > edge) edge = scr(1, l)
        if (scr(nk, l) > edge) edge = scr(nk, l)
      end do
      peak%edge = merge(real(edge, dp), -huge(1.0_dp), edge > -huge(edge))
    end associate
  end subroutine region_peak

  !> Highest score and its window; (0, 0) if there is none. NaN is skipped, and
  !> of equal scores the last one in (outer k, inner l) order wins, to match
  !> VTTrac.jl's `>=`-based findlast-like tie-break -- the first one would shift
  !> status/count on ties and break golden-data parity.
  subroutine locate_max(r, kk, ll, best)
    type(region_t), intent(inout) :: r
    integer, intent(out) :: kk, ll
    real(sp), intent(out) :: best
    integer :: k, l
    associate (scr => r%scr, colmax => r%cs)   ! cs is free once the scores are done
      colmax(1:r%nk) = -huge(best)
      do l = 1, r%nl
        do k = 1, r%nk
          colmax(k) = merge(scr(k, l), colmax(k), scr(k, l) >= colmax(k))
        end do
      end do
      best = -huge(best)
      kk = 0; ll = 0
      do k = 1, r%nk
        if (colmax(k) > -huge(best) .and. colmax(k) >= best) then
          best = colmax(k); kk = k
        end if
      end do
      if (kk == 0) return
      do l = 1, r%nl
        if (scr(kk, l) == best) ll = l
      end do
    end associate
  end subroutine locate_max

end module pyvttrac_scoring
