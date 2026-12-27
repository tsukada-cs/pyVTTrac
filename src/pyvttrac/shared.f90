! Scores of many neighboring seeds, from sums that they share.
!
! The score of a window is a correlation coefficient. With sums over the N
! pixels i of the template t and the window y, it is
!
!     r = (sum of t(i)*y(i) - N*mean(t)*mean(y)) / (N*std(t)*std(y)).
!
! Running sums over the images give the means and standard deviations of all
! templates and windows at once. For dense seeds they also give the sum of
! products: with a template that starts at p and a window that starts at p + e,
! it is
!
!     v(e, p) = sum of z1(p + i) * z2(p + e + i),
!
! and for the same displacement e, templates at neighboring positions p have
! most of the terms in common. A window then costs a few operations whatever
! the template size. A template between pixels is a weighted mean of up to four
! templates on pixels (see `place_t`), and so are its sums.
!
! These sums are in double precision. The scores of scoring.f90, which are in
! single precision, differ from them by their rounding errors. That would only
! matter if another window came out as the best one. Hence `find_peak` serves a
! seed only if the best window is ahead of all others by more than rounding
! errors can account for. All other seeds are left to scoring.f90, and so are
! those that need the score of a constant window, which has none.
!
! The rounding errors. Let u = 2**-24 (rounding to single precision). Let x and
! e be the template and the window minus their means. scoring.f90 uses x + dx + h
! and e + dy instead, where the numbers dx and dy are the errors of the two
! means, and h (one number per pixel) comes from rounding in the interpolation
! of the template. As the sums of x, e and h are zero, it returns
!
!     (sum(x*e) + sum(h*e) + N*dx*dy) / (|x + dx + h| * |e + dy|)
!
! up to rounding, which differs from r = sum(x*e) / (|x|*|e|) by no more than
!
!     (2*N + 14)*u             rounding in the sums, square roots and divisions,
!     8*u*max|z1|/std(t)       from h, as |h| <= 4*u*max|z1|,
!     (a + b)**2/2             with a = |dx|/std(t) and b = |dy|/std(y),
!
! where (a + b)**2/2 <= a**2 + b**2, |dx| <= (N + 1)*u*max|z1|, and |dy| is given
! in `window_factors`.
module pyvttrac_shared
  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64
  use pyvttrac_template, only: place_t, template_area, has_missing
  use pyvttrac_scoring, only: peak_t
  implicit none
  private
  public :: shared_t, shared_init, shared_resize, shared_gain, shared_plan, shared_peaks

  real(dp), parameter :: U = 0.5_dp * epsilon(1.0_sp)

  !> Most sums over template columns to keep in memory (8 bytes each).
  real, parameter :: MAX_SUMS = 4.0e6

  !> Smallest standard deviation of a template or window for which the sums are
  !> accurate enough, for images scaled to -1..1.
  real(dp), parameter :: MIN_STD = 1.0e-4_dp

  type :: shared_t
    integer :: nsx, nsy                        ! template size
    integer :: nk, nl                          ! number of windows in x and y

    ! Input for each seed: where its template and its search region are.
    type(place_t), allocatable :: p(:)
    integer, allocatable :: qx(:), qy(:)       ! first pixel of the search region

    ! For each seed: is it served, and with which result?
    logical, allocatable :: on(:)
    type(peak_t), allocatable :: peak(:)

    ! What covers all seeds served: templates that start at px+1..px+npx in x and
    ! py+1..py+npy in y, displacements ex..ex+nex-1 and ey..ey+ney-1, and hence
    ! windows that start at px+ex+1..px+ex+nqx and py+ey+1..py+ey+nqy.
    integer :: px, py, npx, npy, ex, ey, nex, ney, nqx, nqy
    logical :: between                         ! is any template between pixels?
    real(dp) :: scale1, scale2                 ! the images were divided by these
    real(dp) :: zmax1, zmax2                   ! largest absolute value in each image
    real(dp) :: uncmax                         ! highest value of `unc`

    ! Work arrays; see `shared_peaks` for their shapes.
    real(dp), allocatable :: a1(:), a2(:), tmp(:), s1(:), q1(:, :), s2(:), r2(:), unc(:), col(:), run(:), v(:)
    real(dp), allocatable :: g(:, :), top(:)
    logical, allocatable :: const(:)
    integer, allocatable :: next(:), traits(:, :)
  end type shared_t

  interface reserve
    module procedure reserve_dp, reserve_logical
  end interface reserve

contains

  !> Allocate for up to nk*nl windows.
  subroutine shared_init(s, nsx, nsy, nk, nl, nseed)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: nsx, nsy, nk, nl
    integer, intent(in) :: nseed               ! largest number of seeds at once
    s%nsx = nsx; s%nsy = nsy
    call shared_resize(s, nk, nl)
    if (nseed < 1) return
    allocate (s%p(nseed), s%qx(nseed), s%qy(nseed), s%on(nseed), s%peak(nseed), s%next(nseed), s%traits(nseed, 4), &
              s%g(nk, nl), s%top(nl))
  end subroutine shared_init

  !> Set the number of windows for the next search regions.
  pure subroutine shared_resize(s, nk, nl)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: nk, nl
    s%nk = nk; s%nl = nl
  end subroutine shared_resize

  !> Time in ns that is saved by treating `n` seeds together, for the given
  !> numbers of template positions and displacements: a rough model, good enough
  !> to choose by.
  pure real function shared_gain(s, n, npx, npy, nex, ney)
    type(shared_t), intent(in) :: s
    integer, intent(in) :: n, npx, npy, nex, ney
    real :: np, one_by_one, together, sums
    np = real(s%nsx * s%nsy)
    one_by_one = s%nl * (110.0 + 0.4 * np + 2.8 * np * ((s%nk + 7) / 8)) + np     ! score_all and what it needs
    together = 100.0 + 1.6 * s%nk * s%nl                                          ! find_peak
    sums = real(nex) * ney * ((npx + s%nsx) * (0.4 * s%nsy + 0.7 * npy) + 0.5 * npx * npy) &
           + 30.0 * (npx + nex + s%nsx) * (npy + ney + s%nsy)
    shared_gain = n * (one_by_one - together) - sums
    if (real(nex) * ney * (npx + s%nsx) > MAX_SUMS) shared_gain = 0.0
  end function shared_gain

  !> Decide which of the first `n` seeds with `on` set are served, and for which
  !> range of positions and displacements. The sums cover all combinations of
  !> these, so seeds that moved differently from most others are left out.
  subroutine shared_plan(s, n, tile)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: n
    integer, intent(in) :: tile                ! the seeds started from an area of tile*tile pixels
    integer, parameter :: SPREAD(5) = [0, 1, 2, 4, 8]
    integer :: i, j, h, nin, typical(4), lo(4), hi(4)
    real :: gain, best

    associate (t => s%traits)
      do i = 1, n
        if (s%on(i)) t(i, :) = [s%p(i)%i0, s%p(i)%k0, s%qx(i) - s%p(i)%i0, s%qy(i) - s%p(i)%k0]
      end do
      do j = 1, 4
        typical(j) = median(t(:, j), s%on, n)
      end do

      best = 0.0; h = -1
      do j = 1, size(SPREAD)
        call cover(SPREAD(j))
        gain = shared_gain(s, nin, hi(1) - lo(1) + 1, hi(2) - lo(2) + 1, hi(3) - lo(3) + 1, hi(4) - lo(4) + 1)
        if (nin > 0 .and. gain > best) then
          best = gain; h = SPREAD(j)
        end if
        if (nin == count(s%on(1:n))) exit
      end do

      if (h < 0) then
        s%on(1:n) = .false.
        return
      end if
      call cover(h)
      s%between = .false.
      do i = 1, n
        if (s%on(i)) s%on(i) = fits(i, h)
        if (s%on(i)) s%between = s%between .or. s%p(i)%isx /= 0 .or. s%p(i)%isy /= 0
      end do
    end associate
    s%px = lo(1) - 1; s%npx = hi(1) - lo(1) + 1
    s%py = lo(2) - 1; s%npy = hi(2) - lo(2) + 1
    s%ex = lo(3); s%nex = hi(3) - lo(3) + 1
    s%ey = lo(4); s%ney = hi(4) - lo(4) + 1
    s%nqx = s%npx + s%nex - 1; s%nqy = s%npy + s%ney - 1

  contains

    pure logical function fits(i, h)
      integer, intent(in) :: i, h
      fits = all(abs(s%traits(i, :) - typical) <= [tile, tile, h, h])
    end function fits

    !> The number of seeds that fit, and the range they need. A template between
    !> pixels takes sums from its neighbors, too, at the opposite displacement.
    subroutine cover(h)
      integer, intent(in) :: h
      integer :: i
      nin = 0; lo = huge(lo); hi = -huge(hi)
      do i = 1, n
        if (.not. s%on(i)) cycle
        if (.not. fits(i, h)) cycle
        nin = nin + 1
        associate (t => s%traits(i, :), sx => s%p(i)%isx, sy => s%p(i)%isy)
          lo = min(lo, [t(1) + min(0, sx), t(2) + min(0, sy), t(3) - max(0, sx), t(4) - max(0, sy)])
          hi = max(hi, [t(1) + max(0, sx), t(2) + max(0, sy), t(3) - min(0, sx) + s%nk - 1, t(4) - min(0, sy) + s%nl - 1])
        end associate
      end do
    end subroutine cover
  end subroutine shared_plan

  !> Median of the elements of `a` with `on`, or of a sample if there are many.
  pure integer function median(a, on, n)
    integer, intent(in) :: n, a(n)
    logical, intent(in) :: on(n)
    integer, parameter :: MANY = 63
    integer :: b(MANY), i, j, m, seen, every, x
    every = (count(on) + MANY - 1) / MANY
    m = 0; seen = 0
    do i = 1, n
      if (.not. on(i)) cycle
      seen = seen + 1
      if (mod(seen, every) /= 0) cycle
      x = a(i)
      j = m
      do while (j > 0)
        if (b(j) <= x) exit
        b(j + 1) = b(j); j = j - 1
      end do
      b(j + 1) = x; m = m + 1
    end do
    median = 0
    if (m > 0) median = b((m + 1) / 2)
  end function median

  !> Find the score peaks of the seeds chosen by `shared_plan`. Afterwards `on`
  !> is false for seeds that cannot be served after all.
  subroutine shared_peaks(s, n, z1, z2, nx, ny, zmiss, want_edge)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: n, nx, ny
    real(sp), intent(in) :: z1(nx, ny), z2(nx, ny)   ! images of the templates and of the windows
    real(sp), intent(in) :: zmiss                    ! see `has_missing`
    logical, intent(in) :: want_edge                 ! is peak%edge needed?
    integer :: i, i1, i2, k1, k2, mx1, my1, mx2, my2, nq
    logical :: ok, any1, any2                        ! is any pixel missing?

    mx1 = s%npx + s%nsx - 1; my1 = s%npy + s%nsy - 1
    mx2 = s%nqx + s%nsx - 1; my2 = s%nqy + s%nsy - 1
    nq = s%nqx * s%nqy
    call reserve(s%a1, mx1 * my1); call reserve(s%a2, mx2 * my2); call reserve(s%tmp, max(mx1 * my1, mx2 * my2))
    call load_area(z1, nx, ny, s%px, s%py, mx1, my1, zmiss, s%a1, s%scale1, s%zmax1, any1)
    call load_area(z2, nx, ny, s%px + s%ex, s%py + s%ey, mx2, my2, zmiss, s%a2, s%scale2, s%zmax2, any2)
    ok = s%scale1 > 0.0_dp .and. s%scale2 > 0.0_dp
    do i = 1, n
      s%on(i) = s%on(i) .and. ok
      if (any1 .and. s%on(i)) then
        call template_area(s%p(i), s%nsx, s%nsy, i1, i2, k1, k2)
        s%on(i) = .not. has_missing(z1, nx, ny, i1, i2, k1, k2, zmiss)
      end if
      if (any2 .and. s%on(i)) then
        i1 = s%qx(i); i2 = i1 + s%nk + s%nsx - 2; k1 = s%qy(i); k2 = k1 + s%nl + s%nsy - 2
        s%on(i) = .not. has_missing(z2, nx, ny, i1, i2, k1, k2, zmiss)
      end if
    end do
    if (.not. any(s%on(1:n))) return

    if (.not. allocated(s%q1)) allocate (s%q1(0, 5))
    if (size(s%q1, 1) < s%npx * s%npy) then
      deallocate (s%q1); allocate (s%q1(s%npx * s%npy, 5))
    end if
    call reserve(s%s1, s%npx * s%npy)
    call template_sums(s, s%a1, mx1, my1, s%tmp)
    call reserve(s%s2, nq); call reserve(s%r2, nq); call reserve(s%unc, nq); call reserve(s%const, nq)
    call box_sums(s%a2, mx2, my2, s%nsx, s%nsy, s%nqx, s%nqy, s%s2)
    s%tmp(1:mx2 * my2) = s%a2(1:mx2 * my2)**2
    call box_sums(s%tmp, mx2, my2, s%nsx, s%nsy, s%nqx, s%nqy, s%r2)
    call find_constant(z2, nx, ny, s%px + s%ex, s%py + s%ey, mx2, my2, s%nsx, s%nsy, s%nqx, s%nqy, s%const)
    call window_factors(s, nq, s%s2, s%const, s%r2, s%unc)

    call reserve(s%col, s%nex * s%ney * mx1); call reserve(s%run, s%nex * s%ney)
    call reserve(s%v, s%nex * s%ney * s%npx * 2)
    call sum_products(s, n, s%a1, mx1, my1, s%a2, mx2, my2, want_edge, s%col, s%run, s%v)
  end subroutine shared_peaks

  !> Copy mx*my pixels of an image from (x0+1, y0+1) on, shifted by a constant
  !> and scaled to -1..1. Pixels that are missing or outside the image become 0;
  !> no window in use holds any of these. `scale` is 0 if the area cannot be
  !> used: all values the same, or near the limits of single precision.
  subroutine load_area(z, nx, ny, x0, y0, mx, my, zmiss, a, scale, zmax, missing)
    integer, intent(in) :: nx, ny, x0, y0, mx, my
    real(sp), intent(in) :: z(nx, ny), zmiss
    real(dp), intent(out) :: a(mx, my), scale, zmax
    logical, intent(out) :: missing
    integer :: i, k, i1, i2, k1, k2, n
    real(dp) :: shift, d
    real(sp) :: v

    i1 = max(1, 1 - x0); i2 = min(mx, nx - x0)
    k1 = max(1, 1 - y0); k2 = min(my, ny - y0)
    n = 0; shift = 0.0_dp; zmax = 0.0_dp; scale = 0.0_dp
    do k = k1, k2
      do i = i1, i2
        v = z(x0 + i, y0 + k)
        if (abs(v) <= huge(v) .and. v /= zmiss) then       ! not missing, see `has_missing`
          n = n + 1; shift = shift + v; zmax = max(zmax, abs(real(v, dp)))
        end if
      end do
    end do
    missing = n < max(0, i2 - i1 + 1) * max(0, k2 - k1 + 1)
    if (n == 0 .or. zmax > 1.0e30_dp) return
    shift = shift / n
    a = 0.0_dp; d = 0.0_dp
    do k = k1, k2
      do i = i1, i2
        v = z(x0 + i, y0 + k)
        if (abs(v) <= huge(v) .and. v /= zmiss) then
          a(i, k) = v - shift; d = max(d, abs(a(i, k)))
        end if
      end do
    end do
    if (d < 1.0e-30_dp) return
    scale = d
    a = a / scale
  end subroutine load_area

  !> Sums of `f` over nsx*nsy pixels, starting at each of the first nqx*nqy pixels.
  pure subroutine box_sums(f, mx, my, nsx, nsy, nqx, nqy, s)
    integer, intent(in) :: mx, my, nsx, nsy, nqx, nqy
    real(dp), intent(in) :: f(mx, my)
    real(dp), intent(out) :: s(nqx, nqy)
    real(dp) :: col(mx), run
    integer :: i, k, l
    col = 0.0_dp
    do k = 1, nsy - 1
      col = col + f(:, k)
    end do
    do l = 1, nqy
      col = col + f(:, l + nsy - 1)
      run = sum(col(1:nsx - 1))
      do i = 1, nqx
        run = run + col(i + nsx - 1)
        s(i, l) = run
        run = run - col(i)
      end do
      col = col - f(:, l)
    end do
  end subroutine box_sums

  !> Sums over the templates on pixels: `s1` of the pixels, q1(:, 1) of their
  !> squares, and, if there are templates between pixels, q1(:, 2:5) of their
  !> products with the next pixel in x, in y, and diagonally, and of the products
  !> of the next pixel in x and that in y.
  subroutine template_sums(s, a, mx, my, tmp)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: mx, my
    real(dp), intent(in) :: a(mx, my)
    real(dp), intent(out) :: tmp(mx, my)
    integer :: j
    call box_sums(a, mx, my, s%nsx, s%nsy, s%npx, s%npy, s%s1)
    do j = 1, merge(5, 1, s%between)
      tmp = 0.0_dp       ! at the end of a row or column: used with weight 0 only
      select case (j)
      case (1); tmp = a**2
      case (2); tmp(:mx - 1, :) = a(:mx - 1, :) * a(2:, :)
      case (3); tmp(:, :my - 1) = a(:, :my - 1) * a(:, 2:)
      case (4); tmp(:mx - 1, :my - 1) = a(:mx - 1, :my - 1) * a(2:, 2:)
      case (5); tmp(:mx - 1, :my - 1) = a(2:, :my - 1) * a(:mx - 1, 2:)
      end select
      call box_sums(tmp, mx, my, s%nsx, s%nsy, s%npx, s%npy, s%q1(1, j))
    end do
  end subroutine template_sums

  !> Windows whose pixels are all equal. (Those that are equal only up to
  !> rounding, see `is_constant`, are covered by `window_factors`.)
  subroutine find_constant(z, nx, ny, x0, y0, mx, my, nsx, nsy, nqx, nqy, const)
    integer, intent(in) :: nx, ny, x0, y0, mx, my, nsx, nsy, nqx, nqy
    real(sp), intent(in) :: z(nx, ny)
    logical, intent(out) :: const(nqx, nqy)
    integer :: i, k, same                      ! equal pixels in this row, up to this one
    integer :: rows(mx)                        ! rows, up to this one, whose last nsx pixels equal this one
    real(sp) :: v

    rows = 0; const = .false.
    do k = max(1, 1 - y0), min(my, ny - y0)
      same = 0
      do i = max(1, 1 - x0), min(mx, nx - x0)
        v = z(x0 + i, y0 + k)
        if (same > 0) same = merge(same, 0, v == z(x0 + i - 1, y0 + k))
        same = same + 1
        if (same < nsx) then
          rows(i) = 0
        else if (rows(i) == 0) then
          rows(i) = 1
        else
          rows(i) = merge(rows(i) + 1, 1, v == z(x0 + i, y0 + k - 1))
        end if
        if (rows(i) >= nsy) const(i - nsx + 1, k - nsy + 1) = .true.
      end do
    end do
  end subroutine find_constant

  !> For each of nq windows: r2 = 1/(N*std(y)), and the uncertainty unc = b**2 of
  !> its score. On input, `s2` holds the sum of its pixels and `r2` that of their
  !> squares. Constant windows get r2 = 0 and hence a score of exactly 0, by which
  !> `find_peak` recognizes them.
  subroutine window_factors(s, nq, s2, const, r2, unc)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: nq
    real(dp), intent(in) :: s2(nq)
    logical, intent(in) :: const(nq)
    real(dp), intent(inout) :: r2(nq)
    real(dp), intent(out) :: unc(nq)
    real(dp) :: np, dy, std, low
    integer :: i

    np = real(s%nsx * s%nsy, dp)
    ! `window_means` starts with a sum over N pixels, whose rounding error is at
    ! most N*u*max|z2| for the mean. Every step to the next window adds the
    ! errors of two column sums (2*nsy/nsx) and of the operations with them.
    dy = (np + 1 + (s%nk - 1) * (2.0_dp * s%nsy / s%nsx + 5)) * U * s%zmax2 / s%scale2
    ! A window that `is_constant` has a range of at most 8*u*max|z2|.
    low = max(MIN_STD, 5 * U * s%zmax2 / s%scale2)
    do i = 1, nq
      std = sqrt(max(0.0_dp, np * r2(i) - s2(i)**2)) / np
      if (const(i)) then
        r2(i) = 0.0_dp; unc(i) = 0.0_dp
      else if (std < low) then
        r2(i) = 0.0_dp; unc(i) = 1.0e30_dp     ! could be anything
      else
        r2(i) = 1.0_dp / (np * std); unc(i) = (dy / std)**2
      end if
    end do
    s%uncmax = maxval(unc)
  end subroutine window_factors

  !> The sums of products, and from them the score peak of each seed.
  subroutine sum_products(s, n, a1, mx1, my1, a2, mx2, my2, want_edge, col, run, v)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: n, mx1, my1, mx2, my2
    real(dp), intent(in) :: a1(mx1, my1), a2(mx2, my2)
    logical, intent(in) :: want_edge
    real(dp), intent(out) :: col(s%nex, s%ney, mx1)          ! sums over one column of the template
    real(dp), intent(out) :: run(s%nex, s%ney)               ! sum over nsx of these
    real(dp), intent(out) :: v(s%nex, s%ney, s%npx, 0:1)     ! the sums for even and for odd rows
    integer :: first(s%npy), i, ix, iy, k
    logical :: needed(s%npy)

    ! List the seeds by the row of `v` that completes what they need.
    first = 0; needed = .false.
    do i = n, 1, -1
      if (.not. s%on(i)) cycle
      iy = s%p(i)%k0 + max(0, s%p(i)%isy) - s%py
      s%next(i) = first(iy); first(iy) = i
      needed(iy) = .true.
      if (s%p(i)%isy /= 0) needed(iy - 1) = .true.
    end do

    col = 0.0_dp
    do k = 1, s%nsy
      do ix = 1, mx1
        call add_product(s%nex, s%ney, a1(ix, k), a2(ix, k), mx2, col(1, 1, ix))
      end do
    end do
    do iy = 1, s%npy
      if (iy > 1) then
        k = iy + s%nsy - 1
        do ix = 1, mx1
          call swap_product(s%nex, s%ney, a1(ix, k), a2(ix, k), a1(ix, iy - 1), a2(ix, iy - 1), mx2, col(1, 1, ix))
        end do
      end if
      if (.not. needed(iy)) cycle
      run = 0.0_dp
      do ix = 1, s%nsx
        run = run + col(:, :, ix)
      end do
      v(:, :, 1, mod(iy, 2)) = run
      do ix = 2, s%npx
        call slide(s%nex * s%ney, col(1, 1, ix + s%nsx - 1), col(1, 1, ix - 1), run, v(1, 1, ix, mod(iy, 2)))
      end do
      i = first(iy)
      do while (i > 0)
        call find_peak(s, i, v, s%s1, s%q1, size(s%q1, 1), s%s2, s%r2, s%unc, want_edge)
        i = s%next(i)
      end do
    end do
  end subroutine sum_products

  pure subroutine add_product(nex, ney, a, b, ld, c)
    integer, intent(in) :: nex, ney, ld
    real(dp), intent(in) :: a, b(ld, ney)
    real(dp), intent(inout) :: c(nex, ney)
    integer :: j
    do j = 1, ney
      c(:, j) = c(:, j) + a * b(1:nex, j)
    end do
  end subroutine add_product

  pure subroutine swap_product(nex, ney, a, b, a_old, b_old, ld, c)
    integer, intent(in) :: nex, ney, ld
    real(dp), intent(in) :: a, b(ld, ney), a_old, b_old(ld, ney)
    real(dp), intent(inout) :: c(nex, ney)
    integer :: j
    do j = 1, ney
      c(:, j) = (c(:, j) + a * b(1:nex, j)) - a_old * b_old(1:nex, j)
    end do
  end subroutine swap_product

  pure subroutine slide(n, enter, leave, run, v)
    integer, intent(in) :: n
    real(dp), intent(in) :: enter(n), leave(n)
    real(dp), intent(inout) :: run(n)
    real(dp), intent(out) :: v(n)
    integer :: i
    do i = 1, n
      run(i) = (run(i) + enter(i)) - leave(i)
      v(i) = run(i)
    end do
  end subroutine slide

  !> The score peak of seed `i`. `on` becomes false if it is not certain that
  !> scoring.f90 finds the highest score in the same window.
  subroutine find_peak(s, i, v, s1, q1, ldq, s2, r2, unc, want_edge)
    type(shared_t), intent(inout) :: s
    integer, intent(in) :: i, ldq
    real(dp), intent(in) :: v(s%nex, s%ney, s%npx, 0:1), s1(s%npx, s%npy), q1(ldq, 5)
    real(dp), intent(in), dimension(s%nqx, s%nqy) :: s2, r2, unc
    logical, intent(in) :: want_edge
    integer :: ix, jx, iy, jy, ex, fx, ey, fy, qx, qy, l, a, b, k0, l0, near
    real(dp) :: np, w11, w01, w10, w00, st, std, err, best, limit

    np = real(s%nsx * s%nsy, dp)
    associate (p => s%p(i), nk => s%nk, nl => s%nl, g => s%g, top => s%top, peak => s%peak(i))
      ! The template starts at (ix, iy); (jx, jy) is the neighbor it is
      ! interpolated with, whose displacement to the same window is (fx, fy).
      ix = p%i0 - s%px; jx = ix + p%isx
      iy = p%k0 - s%py; jy = iy + p%isy
      ex = s%qx(i) - p%i0 - s%ex; fx = ex - p%isx
      ey = s%qy(i) - p%k0 - s%ey; fy = ey - p%isy
      qx = s%qx(i) - s%px - s%ex; qy = s%qy(i) - s%py - s%ey
      a = mod(iy, 2); b = mod(jy, 2)
      w11 = p%w11; w01 = p%w01; w10 = p%w10; w00 = p%w00

      st = w11 * s1(ix, iy) + w01 * s1(jx, iy) + w10 * s1(ix, jy) + w00 * s1(jx, jy)
      std = sqrt(max(0.0_dp, np * squares(p, min(ix, jx), min(iy, jy), s%npx, q1, ldq) - st**2)) / np
      err = (2 * np + 20) * U + 9 * U * s%zmax1 / (std * s%scale1) + 1.1_dp * ((np + 1) * U * s%zmax1 / (std * s%scale1))**2
      s%on(i) = std >= MIN_STD .and. err < 0.05_dp
      if (.not. s%on(i)) return

      do l = 1, nl
        if (p%isx == 0 .and. p%isy == 0) then
          call score_row(nk, v(ex + 1, ey + l, ix, a), st / np, s2(qx, qy + l - 1), r2(qx, qy + l - 1), g(1, l), top(l))
        else
          call score_row_between(nk, v(ex + 1, ey + l, ix, a), v(fx + 1, ey + l, jx, a), v(ex + 1, fy + l, ix, b), &
                                 v(fx + 1, fy + l, jx, b), w11, w01, w10, w00, st / np, s2(qx, qy + l - 1), &
                                 r2(qx, qy + l - 1), g(1, l), top(l))
        end if
      end do
      l0 = maxloc(top(1:nl), 1); best = top(l0)
      k0 = maxloc(g(1:nk, l0), 1)

      ! Count the windows that might be the best one.
      limit = best - std * (2 * err + unc(qx + k0 - 1, qy + l0 - 1))
      near = 0
      do l = 1, nl
        if (top(l) + std * s%uncmax >= limit) near = near + count_near(nk, g(1, l), std, unc(qx, qy + l - 1), limit)
      end do
      s%on(i) = near == 1 .and. best > 0.0_dp
      if (.not. s%on(i)) return

      peak%k = k0; peak%l = l0; peak%c = best / std
      if (k0 == 1 .or. k0 == nk .or. l0 == 1 .or. l0 == nl) return
      peak%left = g(k0 - 1, l0) / std; peak%right = g(k0 + 1, l0) / std
      peak%below = g(k0, l0 - 1) / std; peak%above = g(k0, l0 + 1) / std
      peak%corner = [g(k0 - 1, l0 - 1), g(k0 + 1, l0 - 1), g(k0 - 1, l0 + 1), g(k0 + 1, l0 + 1)] / std
      if (want_edge) peak%edge = max(top(1), top(nl), maxval(g(1, 1:nl)), maxval(g(nk, 1:nl))) / std
      ! 0 is for a constant window, which has no score.
      s%on(i) = all([peak%left, peak%right, peak%below, peak%above, peak%corner] /= 0.0_dp) &
                .and. .not. (want_edge .and. peak%edge == 0.0_dp)
    end associate
  end subroutine find_peak

  !> Sum of the squares of a template's pixels. The four pixels that each of them
  !> is interpolated from begin at (i, k); see `template_sums` for `q1`.
  pure real(dp) function squares(p, i, k, npx, q1, ldq)
    type(place_t), intent(in) :: p
    integer, intent(in) :: i, k, npx, ldq
    real(dp), intent(in) :: q1(ldq, 5)
    integer :: at, x, y
    real(dp) :: w(4)
    at = i + (k - 1) * npx
    if (p%isx == 0 .and. p%isy == 0) then
      squares = q1(at, 1)
      return
    end if
    x = abs(p%isx); y = abs(p%isy) * npx       ! steps to the next pixel in x and y, 0 if not needed
    w = [real(dp) :: p%w11, p%w01, p%w10, p%w00]
    if (p%isx < 0) w = w([2, 1, 4, 3])
    if (p%isy < 0) w = w([3, 4, 1, 2])
    squares = w(1)**2 * q1(at, 1) + w(2)**2 * q1(at + x, 1) + w(3)**2 * q1(at + y, 1) + w(4)**2 * q1(at + x + y, 1) &
              + 2 * (w(1) * w(2) * q1(at, 2) + w(3) * w(4) * q1(at + y, 2) + w(1) * w(3) * q1(at, 3) + w(2) * w(4) * q1(at + x, 3) &
                     + w(1) * w(4) * q1(at, 4) + w(2) * w(3) * q1(at, 5))
  end function squares

  !> Scores times std(t) of a row of windows, for a template on pixels.
  pure subroutine score_row(nk, v, mt, s2, r2, g, top)
    integer, intent(in) :: nk
    real(dp), intent(in) :: v(nk), mt, s2(nk), r2(nk)
    real(dp), intent(out) :: g(nk), top        ! the scores, and the highest of them
    integer :: k
    top = -huge(top)
    !$omp simd reduction(max: top)
    do k = 1, nk
      g(k) = (v(k) - mt * s2(k)) * r2(k)
      top = max(top, g(k))
    end do
  end subroutine score_row

  !> The same for a template between pixels.
  pure subroutine score_row_between(nk, v11, v01, v10, v00, w11, w01, w10, w00, mt, s2, r2, g, top)
    integer, intent(in) :: nk
    real(dp), intent(in), dimension(nk) :: v11, v01, v10, v00, s2, r2
    real(dp), intent(in) :: w11, w01, w10, w00, mt
    real(dp), intent(out) :: g(nk), top
    integer :: k
    top = -huge(top)
    !$omp simd reduction(max: top)
    do k = 1, nk
      g(k) = (w11 * v11(k) + w01 * v01(k) + w10 * v10(k) + w00 * v00(k) - mt * s2(k)) * r2(k)
      top = max(top, g(k))
    end do
  end subroutine score_row_between

  !> How many windows of a row can have a score of `limit` or more?
  pure integer function count_near(nk, g, std, unc, limit) result(n)
    integer, intent(in) :: nk
    real(dp), intent(in) :: g(nk), std, unc(nk), limit
    integer :: k
    n = 0
    !$omp simd reduction(+: n)
    do k = 1, nk
      n = n + merge(1, 0, g(k) + std * unc(k) >= limit)
    end do
  end function count_near

  !> Make sure that a work array has at least `n` elements.
  subroutine reserve_dp(a, n)
    real(dp), allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
    if (allocated(a)) then
      if (size(a) >= n) return
      deallocate (a)
    end if
    allocate (a(n))
  end subroutine reserve_dp

  subroutine reserve_logical(a, n)
    logical, allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
    if (allocated(a)) then
      if (size(a) >= n) return
      deallocate (a)
    end if
    allocate (a(n))
  end subroutine reserve_logical

end module pyvttrac_shared
