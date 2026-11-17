!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.5
!
! Copyright (c) 2024 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
#include "LIS_misc.h"
!BOP
!
! !MODULE: LIS_LSTobsOpMod
!
! !DESCRIPTION:
!  Shared observation operator for land surface temperature (LST) data
!  assimilation with temporally aggregated observations (e.g. the morning
!  LST rise, Delta LST, following Hain et al. and Anderson et al. 2012).
!
!  Every supported aggregation is expressed as a weighted sum of hourly
!  LST samples:
!
!     obs(g) = sum_i  w(g,i) * LST(g, hourkey(g,i))
!
!  The observation reader (e.g. GOES_LST) fills the per-obs-gridcell terms
!  (hour keys and weights) at the time it creates an observation. The LSM
!  side stores hourly samples of its radiometric skin temperature in obs
!  ensemble space (one sample per hour key) and applies exactly the same
!  weights to compute the predicted observation, so that the model
!  equivalent is sampled at the same (clear-sky) hours as the observation.
!
!  For the multi-day composite of Delta LST, daily model Delta LST values are
!  stored per obs gridcell and ensemble member in a daily ring buffer, and
!  the composite is the mean over the same days that were used for the
!  observed composite.
!
!  Time convention: all times are seconds since 2000-01-01 00:00 UTC (real*8).
!  The hour key of a time s is floor((s - sample_minute*60)/3600), so that a
!  satellite scan at HH:0x and the first model step after HH:mm share the
!  same key for any model time step <= 1 hour.
!
!  The module also provides solar timing (sunrise, solar noon, sunset)
!  following the NOAA general solar position algorithm.
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation for GOES LST DA
!
!EOP
module LIS_LSTobsOpMod

  implicit none

  PRIVATE

  ! aggregation modes
  integer, parameter, public :: LSTOP_INST      = 1
  integer, parameter, public :: LSTOP_SNAPSHOT  = 2
  integer, parameter, public :: LSTOP_DAILYMEAN = 3
  integer, parameter, public :: LSTOP_DAYMEAN   = 4
  integer, parameter, public :: LSTOP_NIGHTMEAN = 5
  integer, parameter, public :: LSTOP_DLST      = 6
  integer, parameter, public :: LSTOP_DLSTCOMP  = 7

  public :: LSTop_init
  public :: LSTop_isActive
  public :: LSTop_mode
  public :: LSTop_maxterm
  public :: LSTop_epoch_seconds
  public :: LSTop_now_seconds
  public :: LSTop_hourkey
  public :: LSTop_civil_from_days
  public :: LSTop_solar_times
  public :: LSTop_local_day
  public :: LSTop_reset_terms
  public :: LSTop_set_terms
  public :: LSTop_set_daily_terms
  public :: LSTop_set_composite_days
  public :: LSTop_model_register
  public :: LSTop_model_isActive
  public :: LSTop_model_sample_due
  public :: LSTop_model_store
  public :: LSTop_model_daily
  public :: LSTop_model_terms_available
  public :: LSTop_model_pred

  type LSTop_dec
     logical              :: active = .false.
     logical              :: model_active = .false.
     integer              :: mode
     integer              :: ngrid          ! LIS_rc%obs_ngrid(k)
     integer              :: nens           ! LIS_rc%nensem(n)
     integer              :: maxterm
     integer              :: nslot          ! hourly ring buffer length
     integer              :: ndays          ! daily ring buffer length
     integer              :: sample_minute

     ! terms of the current observation, per obs gridcell (gindex)
     integer, allocatable :: nterm(:)
     integer, allocatable :: term_key(:,:)
     real,    allocatable :: term_w(:,:)

     ! daily Delta LST terms (composite mode), per obs gridcell
     logical, allocatable :: dnew(:)
     integer, allocatable :: dday(:)
     integer, allocatable :: dnterm(:)
     integer, allocatable :: dterm_key(:,:)
     real,    allocatable :: dterm_w(:,:)

     ! days used for the current composite observation, per obs gridcell
     integer, allocatable :: cnday(:)
     integer, allocatable :: cday(:,:)

     ! model hourly samples in obs ensemble space
     real,    allocatable :: mod_buf(:,:,:)   ! (ngrid, nens, nslot)
     integer, allocatable :: mod_key(:)       ! (nslot)
     integer              :: last_key
     ! model daily Delta LST in obs ensemble space (composite mode)
     real,    allocatable :: mod_day(:,:,:)   ! (ngrid, nens, ndays)
     integer, allocatable :: mod_day_id(:,:)  ! (ngrid, ndays)
  end type LSTop_dec

  type(LSTop_dec), allocatable, save :: LSTop(:,:)  ! (nnest, ndas)

contains

!BOP
! !ROUTINE: LSTop_init
! \label{LSTop_init}
!
! !INTERFACE:
  subroutine LSTop_init(n, k, mode, maxterm, nslot, ndays, sample_minute)
! !USES:
    use LIS_coreMod, only : LIS_rc
    use LIS_logMod,  only : LIS_logunit
!
! !DESCRIPTION:
!  Called by the observation reader during setup. Allocates the term
!  arrays for observation set k.
!EOP
    integer, intent(in) :: n, k, mode, maxterm, nslot, ndays, sample_minute

    if (.not.allocated(LSTop)) then
       allocate(LSTop(LIS_rc%nnest, LIS_rc%ndas))
    endif

    LSTop(n,k)%active        = .true.
    LSTop(n,k)%mode          = mode
    LSTop(n,k)%ngrid         = LIS_rc%obs_ngrid(k)
    LSTop(n,k)%nens          = LIS_rc%nensem(n)
    LSTop(n,k)%maxterm       = maxterm
    LSTop(n,k)%nslot         = nslot
    LSTop(n,k)%ndays         = max(1, ndays)
    LSTop(n,k)%sample_minute = sample_minute
    LSTop(n,k)%last_key      = -huge(1)

    allocate(LSTop(n,k)%nterm(LSTop(n,k)%ngrid))
    allocate(LSTop(n,k)%term_key(LSTop(n,k)%ngrid, maxterm))
    allocate(LSTop(n,k)%term_w(LSTop(n,k)%ngrid, maxterm))
    LSTop(n,k)%nterm = 0
    LSTop(n,k)%term_key = 0
    LSTop(n,k)%term_w = 0.0

    if (mode.eq.LSTOP_DLSTCOMP) then
       allocate(LSTop(n,k)%dnew(LSTop(n,k)%ngrid))
       allocate(LSTop(n,k)%dday(LSTop(n,k)%ngrid))
       allocate(LSTop(n,k)%dnterm(LSTop(n,k)%ngrid))
       allocate(LSTop(n,k)%dterm_key(LSTop(n,k)%ngrid, 4))
       allocate(LSTop(n,k)%dterm_w(LSTop(n,k)%ngrid, 4))
       allocate(LSTop(n,k)%cnday(LSTop(n,k)%ngrid))
       allocate(LSTop(n,k)%cday(LSTop(n,k)%ngrid, LSTop(n,k)%ndays))
       LSTop(n,k)%dnew = .false.
       LSTop(n,k)%dday = -1
       LSTop(n,k)%dnterm = 0
       LSTop(n,k)%cnday = 0
       LSTop(n,k)%cday = -1
    endif

    write(LIS_logunit,*) '[INFO] LST obs operator initialized for obs set ', k, &
         ' mode ', mode, ' maxterm ', maxterm, ' nslot ', nslot, &
         ' ndays ', LSTop(n,k)%ndays
  end subroutine LSTop_init

  logical function LSTop_isActive(n, k)
    integer, intent(in) :: n, k
    LSTop_isActive = .false.
    if (allocated(LSTop)) LSTop_isActive = LSTop(n,k)%active
  end function LSTop_isActive

  integer function LSTop_mode(n, k)
    integer, intent(in) :: n, k
    LSTop_mode = LSTop(n,k)%mode
  end function LSTop_mode

  integer function LSTop_maxterm(n, k)
    integer, intent(in) :: n, k
    LSTop_maxterm = LSTop(n,k)%maxterm
  end function LSTop_maxterm

!BOP
! !ROUTINE: LSTop_days_from_civil
!
! !DESCRIPTION:
!  Days since 2000-01-01 for a proleptic Gregorian date (H. Hinnant).
!EOP
  integer function days_from_civil(y0, m, d)
    integer, intent(in) :: y0, m, d
    integer :: y, era, yoe, doy, doe, mp
    y = y0
    if (m <= 2) y = y - 1
    if (y >= 0) then
       era = y / 400
    else
       era = (y - 399) / 400
    endif
    yoe = y - era * 400
    if (m > 2) then
       mp = m - 3
    else
       mp = m + 9
    endif
    doy = (153 * mp + 2) / 5 + d - 1
    doe = yoe * 365 + yoe / 4 - yoe / 100 + doy
    days_from_civil = era * 146097 + doe - 719468 - 10957
  end function days_from_civil

!BOP
! !ROUTINE: LSTop_civil_from_days
! \label{LSTop_civil_from_days}
!
! !DESCRIPTION:
!  Inverse of days_from_civil: date and day of year for a day index
!  (days since 2000-01-01).
!EOP
  subroutine LSTop_civil_from_days(days, y, m, d, doy)
    integer, intent(in)  :: days
    integer, intent(out) :: y, m, d, doy
    integer :: z, era, doe, yoe, dy, mp
    z = days + 10957 + 719468
    if (z >= 0) then
       era = z / 146097
    else
       era = (z - 146096) / 146097
    endif
    doe = z - era * 146097
    yoe = (doe - doe/1460 + doe/36524 - doe/146096) / 365
    y = yoe + era * 400
    dy = doe - (365*yoe + yoe/4 - yoe/100)
    mp = (5*dy + 2) / 153
    d = dy - (153*mp + 2)/5 + 1
    if (mp < 10) then
       m = mp + 3
    else
       m = mp - 9
    endif
    if (m <= 2) y = y + 1
    doy = days_from_civil(y, m, d) - days_from_civil(y, 1, 1) + 1
  end subroutine LSTop_civil_from_days

  real*8 function LSTop_epoch_seconds(yr, mo, da, hr, mn, ss)
    integer, intent(in) :: yr, mo, da, hr, mn, ss
    LSTop_epoch_seconds = dble(days_from_civil(yr, mo, da)) * 86400.0d0 + &
         dble(hr) * 3600.0d0 + dble(mn) * 60.0d0 + dble(ss)
  end function LSTop_epoch_seconds

  real*8 function LSTop_now_seconds()
    use LIS_coreMod, only : LIS_rc
    LSTop_now_seconds = LSTop_epoch_seconds(LIS_rc%yr, LIS_rc%mo, LIS_rc%da, &
         LIS_rc%hr, LIS_rc%mn, LIS_rc%ss)
  end function LSTop_now_seconds

  integer function LSTop_hourkey(s, sample_minute)
    real*8,  intent(in) :: s
    integer, intent(in) :: sample_minute
    LSTop_hourkey = floor((s - dble(sample_minute) * 60.0d0) / 3600.0d0)
  end function LSTop_hourkey

  ! local solar day index (days since 2000-01-01) of time s at longitude lon
  integer function LSTop_local_day(s, lon)
    real*8, intent(in) :: s
    real,   intent(in) :: lon
    LSTop_local_day = floor((s + dble(lon) * 240.0d0) / 86400.0d0)
  end function LSTop_local_day

!BOP
! !ROUTINE: LSTop_solar_times
! \label{LSTop_solar_times}
!
! !INTERFACE:
  subroutine LSTop_solar_times(lat, lon, day, sunrise, noon, sunset, ok)
!
! !DESCRIPTION:
!  Sunrise, solar noon and sunset (seconds since 2000-01-01 00 UTC) for the
!  local solar day "day" (see LSTop\_local\_day) at (lat, lon), using the
!  NOAA general solar position equations (fractional year, equation of
!  time, declination) and a solar zenith of 90.833 deg at sunrise/sunset.
!  ok is .false. during polar day/night (sunrise/sunset undefined).
!EOP
    real,    intent(in)  :: lat, lon
    integer, intent(in)  :: day
    real*8,  intent(out) :: sunrise, noon, sunset
    logical, intent(out) :: ok

    real*8, parameter :: pi = 3.14159265358979d0
    real*8, parameter :: d2r = pi / 180.0d0
    integer :: y, m, d, doy, ndays_yr
    real*8  :: gam, eqtime, decl, cosha, ha, latr, utcday0

    call LSTop_civil_from_days(day, y, m, d, doy)
    ndays_yr = days_from_civil(y+1, 1, 1) - days_from_civil(y, 1, 1)
    ! fractional year at local noon
    gam = 2.0d0 * pi / dble(ndays_yr) * dble(doy - 1)
    eqtime = 229.18d0 * (0.000075d0 + 0.001868d0*cos(gam) &
         - 0.032077d0*sin(gam) - 0.014615d0*cos(2*gam) &
         - 0.040849d0*sin(2*gam))
    decl = 0.006918d0 - 0.399912d0*cos(gam) + 0.070257d0*sin(gam) &
         - 0.006758d0*cos(2*gam) + 0.000907d0*sin(2*gam) &
         - 0.002697d0*cos(3*gam) + 0.00148d0*sin(3*gam)

    latr = dble(lat) * d2r
    ! UTC midnight of the calendar day "day"; times in minutes from it
    utcday0 = dble(day) * 86400.0d0
    noon = utcday0 + (720.0d0 - 4.0d0*dble(lon) - eqtime) * 60.0d0

    cosha = cos(90.833d0*d2r) / (cos(latr)*cos(decl)) - tan(latr)*tan(decl)
    if (cosha > 1.0d0 .or. cosha < -1.0d0) then
       ok = .false.
       sunrise = noon
       sunset  = noon
       return
    endif
    ok = .true.
    ha = acos(cosha) / d2r
    sunrise = noon - 4.0d0 * ha * 60.0d0
    sunset  = noon + 4.0d0 * ha * 60.0d0
  end subroutine LSTop_solar_times

!BOP
! !ROUTINE: LSTop_reset_terms
! \label{LSTop_reset_terms}
!
! !DESCRIPTION:
!  Clears the terms (and daily composite flags) at the start of each
!  observation read.
!EOP
  subroutine LSTop_reset_terms(n, k)
    integer, intent(in) :: n, k
    LSTop(n,k)%nterm = 0
    if (LSTop(n,k)%mode.eq.LSTOP_DLSTCOMP) then
       LSTop(n,k)%dnew = .false.
       LSTop(n,k)%cnday = 0
    endif
  end subroutine LSTop_reset_terms

  subroutine LSTop_set_terms(n, k, gid, nt, keys, w)
    integer, intent(in) :: n, k, gid, nt
    integer, intent(in) :: keys(nt)
    real,    intent(in) :: w(nt)
    integer :: nn
    nn = min(nt, LSTop(n,k)%maxterm)
    LSTop(n,k)%nterm(gid) = nn
    LSTop(n,k)%term_key(gid,1:nn) = keys(1:nn)
    LSTop(n,k)%term_w(gid,1:nn) = w(1:nn)
  end subroutine LSTop_set_terms

  subroutine LSTop_set_daily_terms(n, k, gid, day, nt, keys, w)
    integer, intent(in) :: n, k, gid, day, nt
    integer, intent(in) :: keys(nt)
    real,    intent(in) :: w(nt)
    integer :: nn
    nn = min(nt, 4)
    LSTop(n,k)%dnew(gid) = .true.
    LSTop(n,k)%dday(gid) = day
    LSTop(n,k)%dnterm(gid) = nn
    LSTop(n,k)%dterm_key(gid,1:nn) = keys(1:nn)
    LSTop(n,k)%dterm_w(gid,1:nn) = w(1:nn)
  end subroutine LSTop_set_daily_terms

  subroutine LSTop_set_composite_days(n, k, gid, nd, days)
    integer, intent(in) :: n, k, gid, nd
    integer, intent(in) :: days(nd)
    integer :: nn
    nn = min(nd, LSTop(n,k)%ndays)
    LSTop(n,k)%cnday(gid) = nn
    LSTop(n,k)%cday(gid,1:nn) = days(1:nn)
  end subroutine LSTop_set_composite_days

!------------------------------------------------------------------------
! model side
!------------------------------------------------------------------------

!BOP
! !ROUTINE: LSTop_model_register
! \label{LSTop_model_register}
!
! !DESCRIPTION:
!  Called by the LSM DA init routine. Allocates the model sample buffers.
!  Must be called after the obs reader setup (LIS initializes the
!  observations before the LSM DA routines).
!EOP
  subroutine LSTop_model_register(n, k)
    use LIS_logMod, only : LIS_logunit, LIS_endrun
    integer, intent(in) :: n, k

    if (.not.LSTop_isActive(n,k)) then
       write(LIS_logunit,*) '[ERR] LSTop_model_register: LST observation ', &
            'operator not initialized for obs set ', k
       call LIS_endrun()
    endif
    if (LSTop(n,k)%model_active) return
    LSTop(n,k)%model_active = .true.
    allocate(LSTop(n,k)%mod_buf(LSTop(n,k)%ngrid, LSTop(n,k)%nens, &
         LSTop(n,k)%nslot))
    allocate(LSTop(n,k)%mod_key(LSTop(n,k)%nslot))
    LSTop(n,k)%mod_buf = 0.0
    LSTop(n,k)%mod_key = -huge(1)
    if (LSTop(n,k)%mode.eq.LSTOP_DLSTCOMP) then
       allocate(LSTop(n,k)%mod_day(LSTop(n,k)%ngrid, LSTop(n,k)%nens, &
            LSTop(n,k)%ndays))
       allocate(LSTop(n,k)%mod_day_id(LSTop(n,k)%ngrid, LSTop(n,k)%ndays))
       LSTop(n,k)%mod_day = 0.0
       LSTop(n,k)%mod_day_id = -1
    endif
    write(LIS_logunit,'(a,i3,a,f10.1,a)') ' [INFO] LST obs operator model buffers for obs set ', &
         k, ': ', 4.0*real(LSTop(n,k)%ngrid)*real(LSTop(n,k)%nens)* &
         real(LSTop(n,k)%nslot + merge(LSTop(n,k)%ndays, 0, &
         LSTop(n,k)%mode.eq.LSTOP_DLSTCOMP)) / 1.0e6, ' MB'
  end subroutine LSTop_model_register

  logical function LSTop_model_isActive(n, k)
    integer, intent(in) :: n, k
    LSTop_model_isActive = .false.
    if (LSTop_isActive(n,k)) LSTop_model_isActive = LSTop(n,k)%model_active
  end function LSTop_model_isActive

  logical function LSTop_model_sample_due(n, k)
    integer, intent(in) :: n, k
    integer :: key
    LSTop_model_sample_due = .false.
    if (.not.LSTop_model_isActive(n,k)) return
    key = LSTop_hourkey(LSTop_now_seconds(), LSTop(n,k)%sample_minute)
    LSTop_model_sample_due = key.ne.LSTop(n,k)%last_key
  end function LSTop_model_sample_due

!BOP
! !ROUTINE: LSTop_model_store
! \label{LSTop_model_store}
!
! !DESCRIPTION:
!  Stores a model skin temperature sample (patch space) for the current
!  hour key, converted to obs ensemble space.
!EOP
  subroutine LSTop_model_store(n, k, pvar)
    use LIS_coreMod, only : LIS_rc
    use LIS_DAobservationsMod, only : LIS_convertPatchSpaceToObsEnsSpace
    integer, intent(in) :: n, k
    real                :: pvar(LIS_rc%npatch(n,LIS_rc%lsm_index))
    integer :: key, slot

    key = LSTop_hourkey(LSTop_now_seconds(), LSTop(n,k)%sample_minute)
    slot = modulo(key, LSTop(n,k)%nslot) + 1
    call LIS_convertPatchSpaceToObsEnsSpace(n, k, LIS_rc%lsm_index, pvar, &
         LSTop(n,k)%mod_buf(:,:,slot))
    LSTop(n,k)%mod_key(slot) = key
    LSTop(n,k)%last_key = key
  end subroutine LSTop_model_store

  ! weighted sum of model hourly samples for (gid, member m)
  real function model_terms_value(n, k, gid, m, nt, keys, w)
    use LIS_coreMod, only : LIS_rc
    integer, intent(in) :: n, k, gid, m, nt
    integer, intent(in) :: keys(nt)
    real,    intent(in) :: w(nt)
    integer :: i, slot
    real    :: v
    model_terms_value = 0.0
    do i = 1, nt
       slot = modulo(keys(i), LSTop(n,k)%nslot) + 1
       if (LSTop(n,k)%mod_key(slot).ne.keys(i)) then
          model_terms_value = LIS_rc%udef
          return
       endif
       v = LSTop(n,k)%mod_buf(gid, m, slot)
       if (v.eq.LIS_rc%udef) then
          model_terms_value = LIS_rc%udef
          return
       endif
       model_terms_value = model_terms_value + w(i) * v
    enddo
  end function model_terms_value

!BOP
! !ROUTINE: LSTop_model_daily
! \label{LSTop_model_daily}
!
! !DESCRIPTION:
!  Composite mode: computes the model daily Delta LST for all obs
!  gridcells with a new daily observation, using the daily terms, and
!  stores it in the daily ring buffer. Called by the obs reader right
!  after setting the daily terms.
!EOP
  subroutine LSTop_model_daily(n, k)
    use LIS_coreMod, only : LIS_rc
    integer, intent(in) :: n, k
    integer :: g, m, dslot, nt

    if (.not.LSTop_model_isActive(n,k)) return
    if (LSTop(n,k)%mode.ne.LSTOP_DLSTCOMP) return
    do g = 1, LSTop(n,k)%ngrid
       if (.not.LSTop(n,k)%dnew(g)) cycle
       nt = LSTop(n,k)%dnterm(g)
       dslot = modulo(LSTop(n,k)%dday(g), LSTop(n,k)%ndays) + 1
       LSTop(n,k)%mod_day_id(g, dslot) = LSTop(n,k)%dday(g)
       do m = 1, LSTop(n,k)%nens
          LSTop(n,k)%mod_day(g, m, dslot) = model_terms_value(n, k, g, m, nt, &
               LSTop(n,k)%dterm_key(g,1:nt), LSTop(n,k)%dterm_w(g,1:nt))
       enddo
    enddo
  end subroutine LSTop_model_daily

!BOP
! !ROUTINE: LSTop_model_terms_available
! \label{LSTop_model_terms_available}
!
! !DESCRIPTION:
!  Returns .true. if the model samples needed for the current terms of
!  gridcell gid are available (always .true. if no LSM side is
!  registered, e.g. for observation-only runs).
!EOP
  logical function LSTop_model_terms_available(n, k, gid)
    use LIS_coreMod, only : LIS_rc
    integer, intent(in) :: n, k, gid
    integer :: i, slot, dslot
    LSTop_model_terms_available = .true.
    if (.not.LSTop_model_isActive(n,k)) return
    if (LSTop(n,k)%mode.eq.LSTOP_DLSTCOMP) then
       do i = 1, LSTop(n,k)%cnday(gid)
          dslot = modulo(LSTop(n,k)%cday(gid,i), LSTop(n,k)%ndays) + 1
          if (LSTop(n,k)%mod_day_id(gid,dslot).ne.LSTop(n,k)%cday(gid,i) .or. &
               LSTop(n,k)%mod_day(gid,1,dslot).eq.LIS_rc%udef) then
             LSTop_model_terms_available = .false.
             return
          endif
       enddo
    else
       do i = 1, LSTop(n,k)%nterm(gid)
          slot = modulo(LSTop(n,k)%term_key(gid,i), LSTop(n,k)%nslot) + 1
          if (LSTop(n,k)%mod_key(slot).ne.LSTop(n,k)%term_key(gid,i)) then
             LSTop_model_terms_available = .false.
             return
          endif
       enddo
    endif
  end function LSTop_model_terms_available

!BOP
! !ROUTINE: LSTop_model_pred
! \label{LSTop_model_pred}
!
! !DESCRIPTION:
!  Predicted observation (obs ensemble space) for the current terms.
!EOP
  subroutine LSTop_model_pred(n, k, obs_pred)
    use LIS_coreMod, only : LIS_rc
    integer, intent(in) :: n, k
    real                :: obs_pred(LIS_rc%obs_ngrid(k), LIS_rc%nensem(n))
    integer :: g, m, i, nt, nd, dslot
    real    :: s, v

    obs_pred = LIS_rc%udef
    if (.not.LSTop_model_isActive(n,k)) return

    do g = 1, LSTop(n,k)%ngrid
       if (LSTop(n,k)%mode.eq.LSTOP_DLSTCOMP) then
          nd = LSTop(n,k)%cnday(g)
          if (nd.le.0) cycle
          do m = 1, LSTop(n,k)%nens
             s = 0.0
             do i = 1, nd
                dslot = modulo(LSTop(n,k)%cday(g,i), LSTop(n,k)%ndays) + 1
                v = LSTop(n,k)%mod_day(g, m, dslot)
                if (LSTop(n,k)%mod_day_id(g,dslot).ne.LSTop(n,k)%cday(g,i) &
                     .or. v.eq.LIS_rc%udef) then
                   s = LIS_rc%udef
                   exit
                endif
                s = s + v / real(nd)
             enddo
             obs_pred(g, m) = s
          enddo
       else
          nt = LSTop(n,k)%nterm(g)
          if (nt.le.0) cycle
          do m = 1, LSTop(n,k)%nens
             obs_pred(g, m) = model_terms_value(n, k, g, m, nt, &
                  LSTop(n,k)%term_key(g,1:nt), LSTop(n,k)%term_w(g,1:nt))
          enddo
       endif
    enddo
  end subroutine LSTop_model_pred

end module LIS_LSTobsOpMod
