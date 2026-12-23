! pyvttrac computational core.
!
! Fortran port of VTTrac.jl v2.0.0 (https://github.com/tsukada-cs/VTTrac.jl),
! with some corrections: see "Differences from VTTrac.jl v2.0.0" in
! docs/migration-v1-to-v2.md.
! A single public entry point, `track`, is exposed: one Fortran call performs
! the entire multi-step, multi-seed tracking run. 
! The loop over the seeds, in small groups, is parallelized with OpenMP;
! everything touched inside it is read-only shared data, the outputs of these
! seeds, or the thread's own `work_t`, so no explicit locking is needed.
!
! This file holds the tracking logic and the refinement of the score peak.
! template.f90 reads and screens the templates, scoring.f90 computes the scores
! for one seed, and shared.f90 for many neighboring seeds at once.
!
! Index convention: this module is entirely 1-based (Fortran-native), mirroring
! VTTrac.jl's 1-based (Julia-native) indexing. The 0-based <-> 1-based
! conversion at the package boundary is handled in Python (src/pyvttrac/api.py),
! exactly as v1 pyVTTrac did around its juliacall calls.
!
! Memory layout: `z` is declared `z(nx,ny,nt)` so that a NumPy C-order
! `(nt,ny,nx)` array and this Fortran array alias the same bytes with no
! transpose/copy (x, the innermost sliding-window scan direction, is
! contiguous in memory either way). The outputs `(n, nsteps+1)` likewise are
! `(nsteps+1, n)` for NumPy.
module pyvttrac_core
  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
  use pyvttrac_template
  use pyvttrac_scoring
  use pyvttrac_shared
#ifdef _OPENMP
  use omp_lib
#endif
  implicit none
  private
  public :: track

  ! With fewer seeds than this, only the tracking itself runs in parallel: for
  ! small loops, waiting for all threads takes longer than the work.
  integer, parameter :: MANY = 50000

  ! status codes (must match pyvttrac.status.Status)
  integer, parameter :: ST_OK = 0
  integer, parameter :: ST_TID_START_OUT_OF_RANGE = 1
  integer, parameter :: ST_TEMPLATE_READ_FAILED = 2
  integer, parameter :: ST_LOW_CONTRAST = 3
  integer, parameter :: ST_PEAK_NOT_INSIDE_TEMPLATE = 4
  integer, parameter :: ST_TID_END_OUT_OF_RANGE = 5
  integer, parameter :: ST_SCORE_COMPUTATION_FAILED = 6
  integer, parameter :: ST_PEAK_NOT_FOUND = 7
  integer, parameter :: ST_SCORE_BELOW_THRESHOLD = 8
  integer, parameter :: ST_VELOCITY_CHANGE_TOO_LARGE = 9
  integer, parameter :: ST_SCORE_MARGIN_TOO_SMALL = 10

  ! Dense seeds are grouped by tiles of the image of TILE_SIZE**2 pixels, and at
  ! most SHARE_MAX of them are tracked together. Which seeds these are affects the
  ! rounding of their scores, so it must not depend on the number of threads.
  integer, parameter :: TILE_SIZE = 32, SHARE_MAX = 1024

  !> What one thread works on. Kept on the heap: large templates or search
  !> radii would not fit on a thread's stack.
  type :: work_t
    type(region_t) :: r
    real(sp), allocatable :: tmpl(:, :)      ! template
    real(sp), allocatable :: vis(:, :)       ! 1 = visible, 0 = masked
    real(sp), allocatable :: xd(:, :)        ! template minus its mean
    real(sp), allocatable :: tdiag(:, :), vdiag(:, :)   ! template and visibility read for the diagnostics only
    integer :: seed = 0                      ! the seed that `tmpl` belongs to
    real(sp) :: lo, hi                       ! smallest and largest value of its visible pixels
    integer :: ex                            ! `tmpl` was multiplied by 2**ex, see `scaling`
    type(shared_t) :: s                      ! for groups of dense seeds
    integer, allocatable :: live(:)          ! seeds of the group that are still tracked
  end type work_t

contains

  !===========================================================================
  ! Public entry point
  !===========================================================================
  subroutine track( &
       z, nx, ny, nt, t, &
       zmiss, &
       use_mask, masked, mx, my, mt, min_samples, &
       nsx, nsy, ixhw, iyhw, &
       itstep, nsteps, &
       n, tid0, x0, y0, vx0, vy0, &
       method, subgrid, subgrid_gaus, &
       sth0, sth1, use_vch, vxch, vych, use_peak_th, peak_th, use_cth, cth, &
       use_mth, mth, &
       fixed_template, &
       nthreads, &
       cnt, status, tid, xo, yo, vxo, vyo, score, &
       want_zss, zss, want_scr, scr_ary)

    ! -- data --------------------------------------------------------------
    integer, intent(in) :: nx, ny, nt
    real(sp), intent(in) :: z(nx, ny, nt)
    real(dp), intent(in) :: t(nt)
    real(sp), intent(in) :: zmiss          ! stands for a missing pixel, as do NaN and infinity; NaN if not declared
    logical, intent(in) :: use_mask
    integer, intent(in) :: mx, my, mt      ! nx, ny, nt; all 1 if use_mask is false
    integer(1), intent(in) :: masked(mx, my, mt)
    integer, intent(in) :: min_samples

    ! -- template / search geometry -----------------------------------------
    integer, intent(in) :: nsx, nsy
    integer, intent(in) :: ixhw(nt), iyhw(nt)   ! search radius for a step from each frame; at least 1

    ! -- time stepping -------------------------------------------------------
    integer, intent(in) :: itstep, nsteps

    ! -- seeds ----------------------------------------------------------------
    integer, intent(in) :: n
    integer, intent(in) :: tid0(n)
    real(dp), intent(in) :: x0(n), y0(n), vx0(n), vy0(n)

    ! -- scoring --------------------------------------------------------------
    integer, intent(in) :: method  ! 0=xcor, 1=ncov
    logical, intent(in) :: subgrid, subgrid_gaus

    ! -- screening --------------------------------------------------------------
    real(dp), intent(in) :: sth0, sth1
    logical, intent(in) :: use_vch
    real(dp), intent(in) :: vxch, vych
    logical, intent(in) :: use_peak_th
    real(sp), intent(in) :: peak_th
    logical, intent(in) :: use_cth
    real(sp), intent(in) :: cth
    logical, intent(in) :: use_mth
    real(sp), intent(in) :: mth
    logical, intent(in) :: fixed_template

    ! -- threading --------------------------------------------------------------
    integer, intent(in) :: nthreads

    ! -- outputs (not reached: NaN, and 0 for tid) --------------------------------
    integer, intent(out) :: cnt(n)
    integer, intent(out) :: status(n)
    integer, intent(out) :: tid(n, nsteps + 1)
    real(dp), intent(out) :: xo(n, nsteps + 1), yo(n, nsteps + 1)
    real(dp), intent(out) :: vxo(n, nsteps), vyo(n, nsteps)
    real(dp), intent(out) :: score(n, nsteps)

    ! -- optional diagnostics (what is not reached remains as it is) ----------------
    logical, intent(in) :: want_zss, want_scr
    real(sp), intent(inout) :: zss(:, :, :, :)      ! (nsx,nsy,nsteps+1,n) if want_zss
    real(sp), intent(inout) :: scr_ary(:, :, :, :)  ! (2*rx+1,2*ry+1,nsteps,n) if want_scr, for a radius up to (rx, ry)

    ! -- locals -----------------------------------------------------------------
    type(work_t), allocatable :: work(:)   ! one per thread
    integer, allocatable :: order(:)       ! the seeds, group by group
    integer, allocatable :: first(:)       ! where in `order` each group begins (and the last one ends)
    real(dp) :: missing
    integer, parameter :: BLOCK = 4096     ! seeds initialized at a time
    integer :: g, nthr, ith, nmax, m1, m2, j
    integer :: nk, nl                      ! number of windows in the largest search region

    ! Resolved locally rather than via omp_set_num_threads(), which would
    ! mutate process-wide OpenMP state and leak into unrelated track() calls
    ! (and other OpenMP-using libraries) for the rest of the process lifetime.
    nthr = 1
#ifdef _OPENMP
    if (nthreads > 0) then
      nthr = nthreads
    else if (nthreads < 0) then
      nthr = omp_get_num_procs()
    else
      nthr = omp_get_max_threads()
    end if
    nthr = max(1, min(nthr, n))            ! starting idle threads takes time, too
#endif

    missing = ieee_value(missing, ieee_quiet_nan)
    ! (one that is larger than the image is never searched)
    nk = 1 + 2 * max(1, maxval(ixhw, 2 * ixhw + nsx <= nx .and. 2 * iyhw + nsy <= ny))
    nl = 1 + 2 * max(1, maxval(iyhw, 2 * ixhw + nsx <= nx .and. 2 * iyhw + nsy <= ny))

    ! -- initial record (unconditional, mirrors VTTrac.jl do_tracking) ----------
    !$omp parallel do default(shared) num_threads(nthr) private(g, m1, m2, j) schedule(static) if (n > MANY)
    do g = 0, (n - 1) / BLOCK
      m1 = g * BLOCK + 1; m2 = min(n, m1 + BLOCK - 1)
      if (subgrid) then
        xo(m1:m2, 1) = x0(m1:m2)
        yo(m1:m2, 1) = y0(m1:m2)
      else
        xo(m1:m2, 1) = anint(x0(m1:m2))
        yo(m1:m2, 1) = anint(y0(m1:m2))
      end if
      tid(m1:m2, 1) = tid0(m1:m2)
      cnt(m1:m2) = 0
      status(m1:m2) = ST_OK
      do j = 1, nsteps
        xo(m1:m2, j + 1) = missing
        yo(m1:m2, j + 1) = missing
        tid(m1:m2, j + 1) = 0
        vxo(m1:m2, j) = missing; vyo(m1:m2, j) = missing; score(m1:m2, j) = missing
      end do
    end do
    !$omp end parallel do

    call make_groups(n, tid0, x0, y0, nx, ny, nt, nsx, nsy, nk, nl, nthr, &
                     method == METHOD_XCOR, order, first, nmax)
    allocate (work(nthr))
    !$omp parallel default(none) num_threads(nthr) private(g, ith) &
    !$omp   shared(work, nsx, nsy, nk, nl, use_mask, order, first, nmax)
    ith = 1
#ifdef _OPENMP
    ith = omp_get_thread_num() + 1
#endif
    call work_init(work(ith), nsx, nsy, nk, nl, use_mask, nmax)
    !$omp do schedule(dynamic)
    do g = 1, size(first) - 1
      call track_group(first(g + 1) - first(g), order(first(g)), work(ith))
    end do
    !$omp end do
    !$omp end parallel

  contains

    !> Track a group of seeds: one after the other, or, if they are dense, all
    !> together step by step.
    subroutine track_group(ng, seeds, w)
      integer, intent(in) :: ng, seeds(ng)
      type(work_t), intent(inout) :: w
      integer :: i, j, live

      if (ng > nmax) then
        do i = 1, ng
          do j = 1, nsteps
            if (status(seeds(i)) /= ST_OK) exit
            call advance(seeds(i), j, w, 0)
          end do
        end do
        return
      end if
      do j = 1, nsteps
        live = 0
        do i = 1, ng
          if (status(seeds(i)) /= ST_OK) cycle
          live = live + 1; w%live(live) = seeds(i)
        end do
        if (live == 0) return
        call share_scores(live, w%live, j, w%r, w%s)
        do i = 1, live
          call advance(w%live(i), j, w, merge(i, 0, w%s%on(i)))
        end do
      end do
    end subroutine track_group

    !> Find the score peaks for step `j` of the seeds `live`, or of some of them.
    subroutine share_scores(nlive, live, j, r, s)
      integer, intent(in) :: nlive, live(nlive), j
      type(region_t), intent(inout) :: r
      type(shared_t), intent(inout) :: s
      integer :: i, m, tidf, tidl, tidt, kc, lc, i1, i2, k1, k2

      s%on(1:nlive) = .false.
      tidf = tid0(live(1)) + (j - 1) * itstep
      tidl = tidf + itstep
      if (tidf < 1 .or. tidf > nt .or. tidl < 1 .or. tidl > nt) return
      call region_resize(r, 2 * ixhw(tidf) + 1, 2 * iyhw(tidf) + 1)
      call shared_resize(s, r%nk, r%nl)
      do i = 1, nlive
        m = live(i)
        if (tid0(m) /= tid0(live(1))) cycle            ! only possible in tile 0
        call find_template(m, j, tidt, s%p(i))
        call find_region(m, j, t(tidl) - t(tidf), kc, lc)
        kc = kc - ixhw(tidf); lc = lc - iyhw(tidf)     ! the first window
        s%qx(i) = kc - nsx / 2; s%qy(i) = lc - nsy / 2
        s%on(i) = template_fits(s%p(i), nsx, nsy, nx, ny) .and. region_fits(r, nx, ny, kc, lc)
        if (.not. (s%on(i) .and. use_mask)) cycle
        call template_area(s%p(i), nsx, nsy, i1, i2, k1, k2)
        s%on(i) = .not. has_masked(masked(1, 1, tidt), nx, ny, i1, i2, k1, k2) .and. &
                  region_visible(r, masked(1, 1, tidl), nx, ny, kc, lc)
      end do
      call shared_plan(s, nlive, TILE_SIZE)
      if (.not. any(s%on(1:nlive))) return
      tidt = merge(tid0(live(1)), tidf, fixed_template)
      call shared_peaks(s, nlive, z(1, 1, tidt), z(1, 1, tidl), nx, ny, zmiss, use_mth)
    end subroutine share_scores

    !> Frame and place of the template of seed `m` for the step from record `j`.
    subroutine find_template(m, j, tidt, p)
      integer, intent(in) :: m, j
      integer, intent(out) :: tidt
      type(place_t), intent(out) :: p
      integer :: jt
      jt = merge(1, j, fixed_template)
      tidt = tid0(m) + (jt - 1) * itstep
      p = place(xo(m, jt), yo(m, jt), nsx, nsy)
    end subroutine find_template

    !> Center of its search region.
    subroutine find_region(m, j, dtt, kc, lc)
      integer, intent(in) :: m, j
      real(dp), intent(in) :: dtt
      integer, intent(out) :: kc, lc
      if (j == 1) then
        kc = nearest_int(xo(m, j) + vx0(m) * dtt)
        lc = nearest_int(yo(m, j) + vy0(m) * dtt)
      else
        kc = nearest_int(xo(m, j) + vxo(m, j - 1) * dtt)
        lc = nearest_int(yo(m, j) + vyo(m, j - 1) * dtt)
      end if
    end subroutine find_region

    !> Track seed `m` from record `j` to record `j + 1`, or set its status. If
    !> `is` is not 0, w%s holds its score peak as number `is`.
    subroutine advance(m, j, w, is)
      integer, intent(in) :: m, j, is
      type(work_t), intent(inout) :: w
      type(place_t) :: p
      type(peak_t) :: peak
      integer :: tidf, tidl, tidt, kc, lc, i, l
      real(dp) :: xcur, ycur, dtt, xw, yw, vxw, vyw
      real(dp) :: kpi_r, lpi_r, best
      logical :: ok, need_read, vchange_failed

      xcur = xo(m, j)
      ycur = yo(m, j)
      tidf = tid0(m) + (j - 1) * itstep
      tidl = tidf + itstep

      if (tidf < 1 .or. tidf > nt) then
        status(m) = ST_TID_START_OUT_OF_RANGE
        return
      end if

      need_read = .not. (fixed_template .and. w%seed == m)
      if (is > 0) need_read = need_read .and. (use_cth .or. use_peak_th .or. use_mask .or. want_zss .or. want_scr)
      if (need_read) then
        w%seed = 0
        call find_template(m, j, tidt, p)
        call read_patch(tidt, p, w%tmpl, w%vis, ok)
        if (ok .and. use_mask) ok = nint(sum(w%vis)) >= min_samples
        if (.not. ok) then
          status(m) = ST_TEMPLATE_READ_FAILED
          return
        end if
        w%seed = m; w%ex = 0
        if (use_mask) then
          w%lo = minval(w%tmpl, w%vis > 0.0_sp); w%hi = maxval(w%tmpl, w%vis > 0.0_sp)
        else
          call value_range(w%tmpl, nsx * nsy, w%lo, w%hi)
        end if

        ! Nothing correlates with a constant template. (Its computed variance is
        ! a rounding error above zero, though, and would give arbitrary scores.)
        ok = .not. is_constant(w%lo, w%hi)
        if (use_cth) ok = ok .and. .not. w%hi - w%lo < cth
        if (.not. ok) then
          status(m) = ST_LOW_CONTRAST
          return
        end if
        if (use_peak_th) then
          if (.not. peak_inside(w%tmpl, w%vis, nsx, nsy, peak_th)) then
            status(m) = ST_PEAK_NOT_INSIDE_TEMPLATE
            return
          end if
        end if
      end if

      if (want_zss) then
        if (j == 1 .or. .not. fixed_template) then
          zss(:, :, j, m) = w%tmpl
        else
          p = place(xcur, ycur, nsx, nsy)
          call read_patch(tidf, p, w%tdiag, w%vdiag, ok)
          if (.not. ok) then
            status(m) = ST_TEMPLATE_READ_FAILED
            return
          end if
          zss(:, :, j, m) = w%tdiag
        end if
      end if

      if (tidl < 1 .or. tidl > nt) then
        status(m) = ST_TID_END_OUT_OF_RANGE
        return
      end if
      dtt = t(tidl) - t(tidf)

      call find_region(m, j, dtt, kc, lc)

      call region_resize(w%r, 2 * ixhw(tidf) + 1, 2 * iyhw(tidf) + 1)
      if (is == 0 .or. want_scr) then
        call score_region(w, tidl, kc - ixhw(tidf), lc - iyhw(tidf), ok)
        if (.not. ok) then
          status(m) = ST_SCORE_COMPUTATION_FAILED
          return
        end if
        if (want_scr) then
          i = size(scr_ary, 1) / 2 - ixhw(tidf); l = size(scr_ary, 2) / 2 - iyhw(tidf)
          scr_ary(i + 1:i + w%r%nk, l + 1:l + w%r%nl, j, m) = w%r%scr(1:w%r%nk, 1:w%r%nl)
        end if
      end if
      if (is > 0) then
        peak = w%s%peak(is)            ! even if there are scores: diagnostics must not affect the results
      else
        call region_peak(w%r, use_mth, peak)
      end if

      call refine_peak(peak, w%r%nk, w%r%nl, subgrid, subgrid_gaus, kpi_r, lpi_r, ok)
      if (.not. ok) then
        status(m) = ST_PEAK_NOT_FOUND
        return
      end if

      ! Ridge screening: on quasi-1-D texture (streaks, wave striations) the
      ! score surface is a ridge running to the edge of the search window;
      ! the along-ridge displacement is then ill-determined even though the
      ! peak itself is high. Require the interior peak to stand above the
      ! best boundary score by a margin, in score units. (The subgrid
      ! refinement does not enter, so this is a property of the raw score
      ! surface; a boundary without any score cannot veto the peak.)
      if (use_mth) then
        if (peak%c - peak%edge < real(mth, dp)) then
          status(m) = ST_SCORE_MARGIN_TOO_SMALL
          return
        end if
      end if

      ! The score is that of the best window. (VTTrac.jl v2.0.0 takes the height
      ! of the fitted peak instead, which is no correlation: it is often above 1.)
      ! Rounding errors must not lift a correlation above 1 either.
      best = peak%c
      if (method == METHOD_XCOR) best = min(best, 1.0_dp)
      if (best < merge(sth0, sth1, j == 1)) then
        status(m) = ST_SCORE_BELOW_THRESHOLD
        return
      end if

      xw = kpi_r + real(kc, dp) - 1.0_dp - real(ixhw(tidf), dp)
      yw = lpi_r + real(lc, dp) - 1.0_dp - real(iyhw(tidf), dp)
      vxw = (xw - xcur) / dtt
      vyw = (yw - ycur) / dtt

      if (use_vch .and. j > 1) then
        vchange_failed = (abs(vxw - vxo(m, j - 1)) > vxch .or. abs(vyw - vyo(m, j - 1)) > vych)
        if (vchange_failed) then
          if (j == 2) then
            cnt(m) = 0
            tid(m, 2) = 0
            xo(m, 2) = missing
            yo(m, 2) = missing
            vxo(m, 1) = missing
            vyo(m, 1) = missing
            score(m, 1) = missing
          end if
          status(m) = ST_VELOCITY_CHANGE_TOO_LARGE
          return
        end if
      end if

      cnt(m) = j + 1
      tid(m, j + 1) = tidl
      xo(m, j + 1) = xw
      yo(m, j + 1) = yw
      vxo(m, j) = vxw
      vyo(m, j) = vyw
      score(m, j) = best

      if (want_zss .and. j == nsteps) then
        p = place(xw, yw, nsx, nsy)
        call read_patch(tidl, p, w%tdiag, w%vdiag, ok)
        if (.not. ok) then
          status(m) = ST_TEMPLATE_READ_FAILED
          return
        end if
        zss(:, :, j + 1, m) = w%tdiag
      end if
    end subroutine advance

    !> Read a template from frame `tid`, and with a mask which of its pixels are visible.
    subroutine read_patch(tid, p, tmpl, vis, ok)
      integer, intent(in) :: tid
      type(place_t), intent(in) :: p
      real(sp), intent(out) :: tmpl(nsx, nsy)
      real(sp), intent(inout) :: vis(nsx, nsy)
      logical, intent(out) :: ok
      call read_template(z(1, 1, tid), nx, ny, nsx, nsy, p, zmiss, tmpl, ok)
      if (ok .and. use_mask) call mask_template(z(1, 1, tid), masked(1, 1, tid), nx, ny, nsx, nsy, p, tmpl, vis)
    end subroutine read_patch

    !> Score the template w%tmpl against all windows of a search region.
    subroutine score_region(w, tidl, k0, l0, ok)
      type(work_t), intent(inout) :: w
      integer, intent(in) :: tidl, k0, l0
      logical, intent(out) :: ok
      real(sp) :: sigx
      integer :: e
      logical :: visible

      associate (r => w%r)
        call region_load(r, z(1, 1, tidl), nx, ny, k0, l0, zmiss, ok)
        if (.not. ok) return
        visible = .true.
        if (use_mask) then
          visible = all(w%vis > 0.0_sp) .and. region_visible(r, masked(1, 1, tidl), nx, ny, k0, l0)
          if (.not. visible) call region_load_mask(r, masked(1, 1, tidl), nx, ny, k0, l0)
        end if

        call region_scale(r)
        e = scaling(max(abs(w%lo), abs(w%hi)))
        if (e /= 0) then                    ! once for each template: afterwards e is 0
          w%tmpl = scale(w%tmpl, e); w%lo = scale(w%lo, e); w%hi = scale(w%hi, e)
          w%ex = e
        end if
        if (visible) then
          call demean(w%tmpl, nsx, nsy, w%xd, sigx)
          call score_all(r, w%xd, sigx, method)
        else
          call score_all_masked(r, w%tmpl, w%vis, method, min_samples, ok)
        end if
        if (method == METHOD_NCOV .and. r%ex /= w%ex) r%scr = scale(r%scr, w%ex - r%ex)
      end associate
    end subroutine score_region
  end subroutine track

  subroutine work_init(w, nsx, nsy, nk, nl, use_mask, nmax)
    type(work_t), intent(inout) :: w
    integer, intent(in) :: nsx, nsy
    integer, intent(in) :: nk, nl          ! largest number of windows in x and y
    logical, intent(in) :: use_mask
    integer, intent(in) :: nmax            ! largest number of seeds tracked together
    call region_init(w%r, nsx, nsy, nk, nl, use_mask)
    allocate (w%tmpl(nsx, nsy), w%xd(nsx, nsy), w%vis(nsx, nsy), w%tdiag(nsx, nsy), w%vdiag(nsx, nsy))
    w%vis = 1.0_sp
    call shared_init(w%s, nsx, nsy, nk, nl, nmax)
    allocate (w%live(nmax))
  end subroutine work_init

  !===========================================================================
  ! Divide the seeds into groups, the units of work of a thread. Group g is
  ! order(first(g):first(g+1)-1).
  !
  ! If seeds are dense enough to be tracked together, a group is made of at
  ! most `nmax` seeds that start in the same frame and in the same tile of the
  ! image. Otherwise `nmax` is 0, and groups are short runs of the list:
  ! neighbors in the list are usually neighbors in the image, so a run shares
  ! cache lines of the images and of the outputs.
  !===========================================================================
  subroutine make_groups(n, tid0, x0, y0, nx, ny, nt, nsx, nsy, nk, nl, nthr, may_share, order, first, nmax)
    integer, intent(in) :: n, tid0(n), nx, ny, nt, nsx, nsy, nk, nl, nthr
    real(dp), intent(in) :: x0(n), y0(n)
    logical, intent(in) :: may_share
    integer, allocatable, intent(out) :: order(:), first(:)
    integer, intent(out) :: nmax
    integer, allocatable :: tile(:), start(:)
    integer :: m, i, chunk, ng

    nmax = 0
    if (may_share .and. n > 1 .and. nk > 2 .and. nl > 2) call find_tiles()

    allocate (order(n), first(n + 1))
    ng = 0
    if (nmax == 0) then
      chunk = max(1, min(16, n / (8 * nthr)))
      do m = 1, n
        order(m) = m
        if (mod(m - 1, chunk) == 0) then
          ng = ng + 1; first(ng) = m
        end if
      end do
    else
      ! Sort by tile; within a tile, the seeds keep their order.
      do i = 0, ubound(start, 1) - 1
        do m = start(i), start(i + 1) - 1, nmax
          ng = ng + 1; first(ng) = m
        end do
      end do
      do m = 1, n
        order(start(tile(m))) = m
        start(tile(m)) = start(tile(m)) + 1
      end do
    end if
    first(ng + 1) = n + 1
    first = first(1:ng + 1)

  contains

    !> Number the tiles, count the seeds in each, and see whether it pays to
    !> track them together. Tile 0 is for seeds outside the images.
    subroutine find_tiles()
      type(shared_t) :: s
      integer :: lo(3), hi(3), pos(3), ntx, nty, most
      integer(int64) :: ntile

      lo = huge(lo); hi = 0
      !$omp parallel do default(shared) num_threads(nthr) private(m, pos) reduction(min: lo) reduction(max: hi) &
      !$omp   schedule(static) if (n > MANY)
      do m = 1, n
        pos = pixel(m)
        if (pos(1) > 0) then
          lo = min(lo, pos); hi = max(hi, pos)
        end if
      end do
      !$omp end parallel do
      if (hi(1) == 0) return
      ntx = (hi(1) - lo(1)) / TILE_SIZE + 1; nty = (hi(2) - lo(2)) / TILE_SIZE + 1
      ntile = int(ntx, int64) * nty * (hi(3) - lo(3) + 1)
      if (ntile > 100000 + 4 * int(n, int64)) return       ! far apart, not dense

      allocate (tile(n), start(0:ntile + 1))
      !$omp parallel do default(shared) num_threads(nthr) private(m, pos) schedule(static) if (n > MANY)
      do m = 1, n
        pos = pixel(m)
        tile(m) = 0
        if (pos(1) > 0) then
          pos = pos - lo
          tile(m) = 1 + pos(1) / TILE_SIZE + ntx * (pos(2) / TILE_SIZE + nty * pos(3))
        end if
      end do
      !$omp end parallel do
      start = 0
      do m = 1, n
        start(tile(m) + 1) = start(tile(m) + 1) + 1
      end do
      call shared_init(s, nsx, nsy, nk, nl, 0)
      most = min(maxval(start(2:)), SHARE_MAX)
      if (shared_gain(s, most, min(TILE_SIZE, hi(1) - lo(1) + 1), min(TILE_SIZE, hi(2) - lo(2) + 1), nk, nl) > 0) nmax = most
      start(0) = 1
      do i = 1, ubound(start, 1)
        start(i) = start(i) + start(i - 1)
      end do
    end subroutine find_tiles

    !> Pixel and frame that seed `m` starts from; (0, 0, 0) if outside.
    pure function pixel(m) result(pos)
      integer, intent(in) :: m
      integer :: pos(3)
      pos = 0
      if (.not. (x0(m) >= 0.5_dp .and. x0(m) < nx + 0.5_dp .and. y0(m) >= 0.5_dp .and. y0(m) < ny + 0.5_dp)) return
      if (tid0(m) < 1 .or. tid0(m) > nt) return
      pos = [int(x0(m) + 0.5_dp), int(y0(m) + 0.5_dp), tid0(m)]
    end function pixel
  end subroutine make_groups

  !===========================================================================
  ! Position of the score peak from the scores of five windows, by an optional
  ! 5-point fit. Mirrors VTTrac.jl's find_score_peak. `ok` is false if there is
  ! no peak inside the search region, or if the template might match even better
  ! next to the peak: at the edge, or where a window has no score.
  ! (VTTrac.jl v2.0.0 fits the peak to its -999 for such windows.)
  !===========================================================================
  pure subroutine refine_peak(p, nk, nl, subgrid, use_gaussian, kpi, lpi, ok)
    type(peak_t), intent(in) :: p
    integer, intent(in) :: nk, nl                  ! number of windows in x and y
    logical, intent(in) :: subgrid, use_gaussian
    real(dp), intent(out) :: kpi, lpi
    logical, intent(out) :: ok
    real(dp) :: dk, dl
    logical :: failed

    kpi = 0.0_dp; lpi = 0.0_dp
    ok = p%k > 1 .and. p%k < nk .and. p%l > 1 .and. p%l < nl
    if (.not. ok) return
    ok = .not. any(ieee_is_nan([p%left, p%right, p%below, p%above]))
    if (.not. ok) return
    if (.not. subgrid) then
      kpi = real(p%k, dp); lpi = real(p%l, dp)
      return
    end if
    if (use_gaussian) then
      call subgrid_peak_gaussian(p%c, p%left, p%right, p%below, p%above, dk, dl, failed)
    else
      call subgrid_peak_epara(p%c, p%left, p%right, p%below, p%above, dk, dl, failed)
    end if
    ok = .not. failed
    if (.not. ok) return
    kpi = real(p%k, dp) + dk
    lpi = real(p%l, dp) + dl
  end subroutine refine_peak

  !===========================================================================
  ! 5-point elliptic-paraboloid subgrid peak. Mirrors
  ! VTTrac.jl's find_subgrid_peak_5pt_epara.
  !===========================================================================
  pure subroutine subgrid_peak_epara(c, l, r, b, t, kp, lp, stat)
    real(dp), intent(in) :: c, l, r, b, t
    real(dp), intent(out) :: kp, lp
    logical, intent(out) :: stat
    real(dp) :: ld, rd, bd, td, p, q

    ld = l - c; rd = r - c; bd = b - c; td = t - c
    stat = .not. (ld <= 0.0_dp .and. rd <= 0.0_dp .and. bd <= 0.0_dp .and. td <= 0.0_dp &
            .and. (ld < 0.0_dp .or. rd < 0.0_dp) .and. (bd < 0.0_dp .or. td < 0.0_dp))
    if (stat) then
      kp = 0.0_dp; lp = 0.0_dp
      return
    end if
    p = -(ld + rd) / 2.0_dp
    q = -(bd + td) / 2.0_dp
    kp = (rd - ld) / (4.0_dp * p)
    lp = (td - bd) / (4.0_dp * q)
  end subroutine subgrid_peak_epara

  !===========================================================================
  ! 5-point Gaussian subgrid peak (log-space elliptic paraboloid). Mirrors
  ! VTTrac.jl's find_subgrid_peak_5pt_gaus. Requires all five inputs positive.
  !===========================================================================
  pure subroutine subgrid_peak_gaussian(c, l, r, b, t, kp, lp, stat)
    real(dp), intent(in) :: c, l, r, b, t
    real(dp), intent(out) :: kp, lp
    logical, intent(out) :: stat
    real(dp) :: cc, lc, rc, bc, tc, p, q

    stat = .not. (c > 0.0_dp .and. l > 0.0_dp .and. r > 0.0_dp .and. b > 0.0_dp .and. t > 0.0_dp)
    if (stat) then
      kp = 0.0_dp; lp = 0.0_dp
      return
    end if
    cc = log(c)
    lc = log(l) - cc; rc = log(r) - cc; bc = log(b) - cc; tc = log(t) - cc
    stat = .not. (lc <= 0.0_dp .and. rc <= 0.0_dp .and. bc <= 0.0_dp .and. tc <= 0.0_dp &
            .and. (lc < 0.0_dp .or. rc < 0.0_dp) .and. (bc < 0.0_dp .or. tc < 0.0_dp))
    if (stat) then
      kp = 0.0_dp; lp = 0.0_dp
      return
    end if
    p = -(lc + rc) / 2.0_dp
    q = -(bc + tc) / 2.0_dp
    kp = (rc - lc) / (4.0_dp * p)
    lp = (tc - bc) / (4.0_dp * q)
  end subroutine subgrid_peak_gaussian

end module pyvttrac_core
