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
! !MODULE: GOESLST_Mod
!
! !DESCRIPTION:
!  Data assimilation observation reader for the GOES-R ABI L2+ Land Surface
!  (Skin) Temperature product (ABI-L2-LSTC, CONUS sector, hourly) from
!  GOES-East (G16) and GOES-West (G17/G18).
!
!  Two observation sets are provided by this module:
!   - "GOES LST"  : absolute LST, aggregated as instantaneous hourly values,
!                   daily / daytime / nighttime means, or a local (solar)
!                   time snapshot.
!   - "GOES dLST" : morning LST rise, Delta LST = LST(t2) - LST(t1), with
!                   t1 = local sunrise + offset1 and t2 = local solar noon -
!                   offset2 (default 1.5 h each, Hain et al.; Anderson et
!                   al. 2012), either daily or as a multi-day composite.
!
!  Processing:
!   1. Files on the native geostationary fixed grid are found by globbing
!        <dir>/YYYY/DDD/OR_ABI-L2-LSTC-*_sYYYYDDDHH*.nc
!      and processed in the model step in which their scan starts.
!   2. Each pixel is quality controlled with DQF and the bit-packed PQI
!      (cloud, input data, AOD, surface type, view angle) and a view zenith
!      angle threshold.
!   3. Pixels are geolocated with the GOES-R fixed grid navigation and
!      mapped to the (processor local) LIS observation grid of any
!      projection using the observation grid's map projection:
!       - "average": all valid pixels falling into a LIS cell are averaged
!                    (LIS grid coarser than the ~2 km GOES grid)
!       - "nearest": each LIS cell takes the nearest GOES pixel
!                    (LIS grid finer than the GOES grid)
!   4. East and West values for the same hour are merged per LIS cell by
!      keeping the value with the smaller view zenith angle.
!   5. Merged hourly values are kept in an hourly ring buffer, from which
!      the configured aggregation is computed per cell at its own local
!      time. The weights of the aggregation (hour keys and weights) are
!      published to LIS_LSTobsOpMod, where the LSM side applies them to its
!      hourly skin temperature samples to compute the predicted
!      observation.
!
!  lis.config options (<P> is "GOES LST" or "GOES dLST"):
!   <P> data directory (east):          path or none
!   <P> data directory (west):          path or none
!   <P> aggregation:                    GOES LST : instantaneous | daily mean |
!                                         daytime mean | nighttime mean |
!                                         local time snapshot
!                                       GOES dLST: morning rise |
!                                         morning rise composite
!   <P> snapshot local time (hour):     (snapshot only, default 13)
!   <P> snapshot local time (minute):   (snapshot only, default 30)
!   <P> sunrise offset (hours):         (default 1.5)
!   <P> noon offset (hours):            (default 1.5)
!   <P> time matching method:           interpolate | nearest (default interpolate)
!   <P> time matching tolerance (minutes): (nearest only, default 30)
!   <P> composite window (days):        (default 3)
!   <P> composite minimum valid days:   (default 1)
!   <P> minimum valid hours for mean:   (default 6 daily, 3 daytime/nighttime)
!   <P> maximum DQF:                    0 high, 1 medium, 2 low (default 0)
!   <P> accept probably clear:          0/1 (default 0)
!   <P> exclude snow/ice:               0/1 (default 1)
!   <P> maximum view zenith angle:      degrees (default 60)
!   <P> regridding method:              auto | average | nearest (default auto)
!   <P> minimum valid fraction:         (average only, default 0.5)
!   <P> model sampling minute:          minute after the hour at which the
!                                       model skin temperature is sampled
!                                       (default 2)
!   Data assimilation scaling strategy: none | CDF matching |
!                                       Normal deviate scaling |
!                                       Neighbor Anomaly Scaling
!   <P> model CDF file:                 (CDF matching / normal deviate)
!   <P> observation CDF file:           (CDF matching / normal deviate)
!   <P> CDF variable name:              (CDF matching / normal deviate,
!                                        default LST or dLST)
!   <P> number of bins in the CDF:      (CDF matching)
!   <P> use scaled standard deviation model: 0/1 (CDF matching / normal deviate)
!   <P> neighbor climatology file:      (Neighbor Anomaly Scaling)
!   <P> neighbor climatology variable name: (default nonirr_neighbor)
!   <P> model climatology file:         (Neighbor Anomaly Scaling)
!   <P> model climatology variable name: (default dLST_climatology or
!                                        LST_climatology)
!
!  Neighbor Anomaly Scaling (same scheme as SMAP(NASA), used to keep the
!  irrigation signal): the observation is referenced to the climatology of
!  the surrounding non-irrigated cells instead of its own climatology, and
!  the departure is added to the model climatology of the cell,
!      y* = y - nbr_clim(t) + model_clim(t)
!  i.e. a pure shift per cell and time of year. An irrigated cell that is
!  persistently cooler (smaller dLST) than its non-irrigated neighbours
!  keeps that departure, which CDF matching against its own climatology
!  would remove. Unlike SMAP, the time index t is taken per cell from the
!  local solar day of the observation (the event day for dLST and daily
!  aggregates, the local solar hour as well for instantaneous LST), and a
!  composite uses the mean shift over its valid days. Both files have the
!  layout of the SMAP files: variables (ntimes, ngrid) on the global obs
!  land grid, fill -9999, global attribute temporal_resolution = ntimes,
!  with ntimes:
!      1 constant, 12 monthly, 365/366 calendar day of year,
!      24 local solar hour, 288 month x local solar hour
!  (hour-resolving files only for "instantaneous"). Observations whose
!  neighbour or model climatology is undefined, or whose shifted value
!  leaves the valid range, are dropped.
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation
!  02 Dec 2026: Vinayak Huggannavar; Neighbor Anomaly Scaling (as SMAP)
!
!EOP
module GOESLST_Mod

  use ESMF
  use map_utils
  use LIS_LSTobsOpMod

  implicit none

  PRIVATE

  public :: GOESLST_setup
  public :: read_GOESLST
  public :: write_GOESLSTobs

  integer, parameter :: NSAT = 2          ! 1 = east, 2 = west
  integer, parameter :: REGRID_AVERAGE = 1
  integer, parameter :: REGRID_NEAREST = 2
  integer, parameter :: MATCH_INTERP   = 1
  integer, parameter :: MATCH_NEAREST  = 2
  integer, parameter :: NOKEY = -999999999

  type goes_geom
     logical              :: valid = .false.
     integer              :: nx, ny
     real*8               :: x1, dx, y1, dy     ! scan angles of first pixel, spacing (rad)
     real*8               :: lon0, hsat, req, rpol
     integer, allocatable :: pix2cell(:)       ! average mode, (nx*ny)
     real,    allocatable :: pix_vza(:)        ! average mode, (nx*ny)
     integer, allocatable :: cell_npix(:)      ! average mode, (ncell)
     integer, allocatable :: cell2pix(:)       ! nearest mode, (ncell)
     real,    allocatable :: cell_vza(:)       ! nearest mode, (ncell)
     ! pixel window (i0:i1, j0:j1) containing all pixels this processor
     ! needs; usable = .false. if the satellite contributes nothing here
     integer              :: i0 = 1, i1 = 0, j0 = 1, j1 = 0
     logical              :: usable = .false.
  end type goes_geom

  type GOESLST_dec
     character*50          :: obsid
     character*50          :: prefix
     integer               :: mode
     character*256         :: dir(NSAT)
     logical               :: use_sat(NSAT)
     integer               :: max_dqf
     integer               :: accept_prob_clear
     integer               :: exclude_snow
     real                  :: max_vza
     integer               :: regrid
     real                  :: min_valid_frac
     integer               :: match
     real*8                :: match_tol
     real*8                :: max_gap
     real*8                :: off1, off2
     integer               :: snap_hr, snap_mn
     integer               :: comp_days, comp_min_days
     integer               :: min_hours
     integer               :: sample_minute
     integer               :: maxterm
     real                  :: valid_min, valid_max

     integer               :: ncell, nslot
     real*8                :: run_start
     real*8                :: last_scan(NSAT)

     ! hourly ring buffer of merged observations, (ncell, nslot)
     real,    allocatable  :: obs_val(:,:)
     real,    allocatable  :: obs_vza(:,:)
     real*8,  allocatable  :: obs_time(:,:)
     integer, allocatable  :: obs_key(:)
     logical, allocatable  :: newobs(:)       ! (ncell) value inserted this step
     integer, allocatable  :: newkey(:)       ! (ncell) key of that value
     integer, allocatable  :: last_day(:)     ! (ncell) last processed local day
     ! daily Delta LST ring (composite), (ncell, comp_days)
     real,    allocatable  :: dval(:,:)
     integer, allocatable  :: dday(:,:)

     type(goes_geom)       :: geom(NSAT)

     ! perturbation / scaling
     real                  :: ssdev_inp
     integer               :: useSsdevScal
     integer               :: nbins
     integer               :: ntimes
     real,    allocatable  :: model_xrange(:,:,:)
     real,    allocatable  :: obs_xrange(:,:,:)
     real,    allocatable  :: model_cdf(:,:,:)
     real,    allocatable  :: obs_cdf(:,:,:)
     real,    allocatable  :: model_mu(:,:)
     real,    allocatable  :: obs_mu(:,:)
     real,    allocatable  :: model_sigma(:,:)
     real,    allocatable  :: obs_sigma(:,:)
     ! Neighbor Anomaly Scaling: climatologies (obs_ngrid, ntimes), number
     ! of seasonal steps (1, 12, 365, 366) and of local hours (1 or 24)
     logical               :: nbr_anom = .false.
     real,    allocatable  :: nbr_clim(:,:)
     real,    allocatable  :: model_clim(:,:)
     integer               :: clim_nseas = 0
     integer               :: clim_nhr = 1
     real,    allocatable  :: bc_off(:)       ! (ncell) shift for the obs in obs_current
  end type GOESLST_dec

  type(GOESLST_dec), allocatable, save :: GOESLST_struc(:,:)   ! (nnest, ndas)

contains

!------------------------------------------------------------------------
! config helpers
!------------------------------------------------------------------------
  subroutine cfg_char(label, val, default)
    use LIS_coreMod, only : LIS_config
    character(len=*), intent(in)  :: label
    character(len=*), intent(out) :: val
    character(len=*), intent(in)  :: default
    integer :: status
    call ESMF_ConfigFindLabel(LIS_config, trim(label), rc=status)
    if (status.ne.0) then
       val = default
    else
       call ESMF_ConfigGetAttribute(LIS_config, val, rc=status)
       if (status.ne.0) val = default
    endif
  end subroutine cfg_char

  subroutine cfg_int(label, val, default)
    use LIS_coreMod, only : LIS_config
    character(len=*), intent(in)  :: label
    integer,          intent(out) :: val
    integer,          intent(in)  :: default
    integer :: status
    call ESMF_ConfigFindLabel(LIS_config, trim(label), rc=status)
    if (status.ne.0) then
       val = default
    else
       call ESMF_ConfigGetAttribute(LIS_config, val, rc=status)
       if (status.ne.0) val = default
    endif
  end subroutine cfg_int

  subroutine cfg_real(label, val, default)
    use LIS_coreMod, only : LIS_config
    character(len=*), intent(in)  :: label
    real,             intent(out) :: val
    real,             intent(in)  :: default
    integer :: status
    call ESMF_ConfigFindLabel(LIS_config, trim(label), rc=status)
    if (status.ne.0) then
       val = default
    else
       call ESMF_ConfigGetAttribute(LIS_config, val, rc=status)
       if (status.ne.0) val = default
    endif
  end subroutine cfg_real

  subroutine cfg_char_req(label, val)
    use LIS_coreMod, only : LIS_config
    use LIS_logMod,  only : LIS_verify
    character(len=*), intent(in)  :: label
    character(len=*), intent(out) :: val
    integer :: status
    call ESMF_ConfigFindLabel(LIS_config, trim(label), rc=status)
    call LIS_verify(status, trim(label)//' not defined')
    call ESMF_ConfigGetAttribute(LIS_config, val, rc=status)
    call LIS_verify(status, trim(label)//' not defined')
  end subroutine cfg_char_req

  ! obs grid spacing in degrees (gridDesc(10) is not the spacing for
  ! projected grids)
  real function obsres_deg(k)
    use LIS_coreMod, only : LIS_rc
    integer, intent(in) :: k
    select case (nint(LIS_rc%obs_gridDesc(k,1)))
    case (1, 3, 5)
       obsres_deg = LIS_rc%obs_gridDesc(k,8) / 111.195
    case default
       obsres_deg = LIS_rc%obs_gridDesc(k,10)
    end select
  end function obsres_deg

!BOP
! !ROUTINE: GOESLST_setup
! \label{GOESLST_setup}
!
! !INTERFACE:
  subroutine GOESLST_setup(k, OBS_State, OBS_Pert_State)
! !USES:
    use LIS_coreMod
    use LIS_timeMgrMod
    use LIS_historyMod
    use LIS_dataAssimMod
    use LIS_perturbMod
    use LIS_DAobservationsMod
    use LIS_logMod

    implicit none
! !ARGUMENTS:
    integer                :: k
    type(ESMF_State)       :: OBS_State(LIS_rc%nnest)
    type(ESMF_State)       :: OBS_Pert_State(LIS_rc%nnest)
!
! !DESCRIPTION:
!  Reads the run time options, initializes the observation and
!  perturbation states, the scaling data and the LST observation operator.
!EOP
    integer                :: n, i, ngrid
    integer                :: ftn, status
    type(ESMF_Field)       :: obsField(LIS_rc%nnest)
    type(ESMF_Field)       :: pertField(LIS_rc%nnest)
    type(ESMF_ArraySpec)   :: realarrspec, pertArrSpec
    character*100          :: temp
    character*1            :: vid(2)
    type(pert_dec_type)    :: obs_pert
    real, pointer          :: obs_temp(:,:)
    real, allocatable      :: ssdev(:)
    character*40, allocatable :: vname(:)
    real,         allocatable :: varmin(:), varmax(:)
    character*256          :: cval, modelscalingfile, obsscalingfile
    character*100          :: scalingvarname, nbrvarname
    character*50           :: P
    real                   :: rval
    integer                :: ival
    real*8                 :: tmp8

    if (.not.allocated(GOESLST_struc)) then
       allocate(GOESLST_struc(LIS_rc%nnest, LIS_rc%ndas))
    endif

    call ESMF_ArraySpecSet(realarrspec, rank=1, typekind=ESMF_TYPEKIND_R4, rc=status)
    call LIS_verify(status)
    call ESMF_ArraySpecSet(pertArrSpec, rank=2, typekind=ESMF_TYPEKIND_R4, rc=status)
    call LIS_verify(status)

    do n = 1, LIS_rc%nnest
       associate(s => GOESLST_struc(n,k))

       s%obsid = trim(LIS_rc%daset(k))
       s%prefix = s%obsid
       P = s%prefix

       !---------------------------------------------------------------
       ! options
       !---------------------------------------------------------------
       call cfg_char(trim(P)//" data directory (east):", s%dir(1), "none")
       call cfg_char(trim(P)//" data directory (west):", s%dir(2), "none")
       do i = 1, NSAT
          s%use_sat(i) = trim(s%dir(i)).ne."none"
       enddo
       if (.not.any(s%use_sat)) then
          write(LIS_logunit,*) '[ERR] '//trim(P)//': neither east nor west data directory given'
          call LIS_endrun()
       endif
       call ESMF_AttributeSet(OBS_State(n), "Data Directory", trim(s%dir(1)), rc=status)
       call LIS_verify(status)

       if (trim(s%obsid).eq."GOES dLST") then
          call cfg_char(trim(P)//" aggregation:", cval, "morning rise")
          select case (trim(cval))
          case ("morning rise")
             s%mode = LSTOP_DLST
          case ("morning rise composite")
             s%mode = LSTOP_DLSTCOMP
          case default
             write(LIS_logunit,*) '[ERR] '//trim(P)//' aggregation must be '//&
                  '"morning rise" or "morning rise composite", got: ', trim(cval)
             call LIS_endrun()
          end select
       else
          call cfg_char(trim(P)//" aggregation:", cval, "instantaneous")
          select case (trim(cval))
          case ("instantaneous")
             s%mode = LSTOP_INST
          case ("daily mean")
             s%mode = LSTOP_DAILYMEAN
          case ("daytime mean")
             s%mode = LSTOP_DAYMEAN
          case ("nighttime mean")
             s%mode = LSTOP_NIGHTMEAN
          case ("local time snapshot")
             s%mode = LSTOP_SNAPSHOT
          case default
             write(LIS_logunit,*) '[ERR] '//trim(P)//' aggregation must be one of '//&
                  '"instantaneous", "daily mean", "daytime mean", "nighttime mean", '//&
                  '"local time snapshot", got: ', trim(cval)
             call LIS_endrun()
          end select
       endif

       call cfg_int(trim(P)//" snapshot local time (hour):", s%snap_hr, 13)
       call cfg_int(trim(P)//" snapshot local time (minute):", s%snap_mn, 30)
       call cfg_real(trim(P)//" sunrise offset (hours):", rval, 1.5)
       s%off1 = dble(rval) * 3600.0d0
       call cfg_real(trim(P)//" noon offset (hours):", rval, 1.5)
       s%off2 = dble(rval) * 3600.0d0

       call cfg_char(trim(P)//" time matching method:", cval, "interpolate")
       if (trim(cval).eq."interpolate") then
          s%match = MATCH_INTERP
       elseif (trim(cval).eq."nearest") then
          s%match = MATCH_NEAREST
       else
          write(LIS_logunit,*) '[ERR] '//trim(P)//' time matching method must be '//&
               '"interpolate" or "nearest", got: ', trim(cval)
          call LIS_endrun()
       endif
       call cfg_real(trim(P)//" time matching tolerance (minutes):", rval, 30.0)
       s%match_tol = dble(rval) * 60.0d0
       ! two scans bracketing a target time must be adjacent hourly scans
       s%max_gap = 5400.0d0

       call cfg_int(trim(P)//" composite window (days):", s%comp_days, 3)
       call cfg_int(trim(P)//" composite minimum valid days:", s%comp_min_days, 1)
       if (s%mode.eq.LSTOP_DAILYMEAN) then
          call cfg_int(trim(P)//" minimum valid hours for mean:", s%min_hours, 6)
       else
          call cfg_int(trim(P)//" minimum valid hours for mean:", s%min_hours, 3)
       endif

       call cfg_int(trim(P)//" maximum DQF:", s%max_dqf, 0)
       call cfg_int(trim(P)//" accept probably clear:", s%accept_prob_clear, 0)
       call cfg_int(trim(P)//" exclude snow/ice:", s%exclude_snow, 1)
       call cfg_real(trim(P)//" maximum view zenith angle:", s%max_vza, 60.0)
       call cfg_real(trim(P)//" minimum valid fraction:", s%min_valid_frac, 0.5)
       call cfg_int(trim(P)//" model sampling minute:", s%sample_minute, 2)

       call cfg_char(trim(P)//" regridding method:", cval, "auto")
       select case (trim(cval))
       case ("average")
          s%regrid = REGRID_AVERAGE
       case ("nearest")
          s%regrid = REGRID_NEAREST
       case default
          ! GOES ABI LST is ~2 km (0.018 deg) at nadir
          if (obsres_deg(k).gt.0.02) then
             s%regrid = REGRID_AVERAGE
          else
             s%regrid = REGRID_NEAREST
          endif
       end select

       if (s%mode.eq.LSTOP_DLST .or. s%mode.eq.LSTOP_DLSTCOMP) then
          s%valid_min = -20.0
          s%valid_max = 40.0
       else
          s%valid_min = 230.0
          s%valid_max = 345.0
       endif

       ! ring buffer length and number of terms per observation
       select case (s%mode)
       case (LSTOP_INST)
          s%nslot = 3
          s%maxterm = 1
       case (LSTOP_SNAPSHOT)
          s%nslot = 6
          s%maxterm = 2
       case (LSTOP_DLST, LSTOP_DLSTCOMP)
          s%nslot = 24
          s%maxterm = 4
       case default
          s%nslot = 48
          s%maxterm = 48
       end select

       write(LIS_logunit,*) '[INFO] '//trim(P)//' east dir: ', trim(s%dir(1))
       write(LIS_logunit,*) '[INFO] '//trim(P)//' west dir: ', trim(s%dir(2))
       write(LIS_logunit,*) '[INFO] '//trim(P)//' aggregation mode: ', s%mode, &
            ' time matching: ', s%match, ' regridding: ', s%regrid, &
            ' (obs grid spacing ', obsres_deg(k), ' deg)'
       write(LIS_logunit,*) '[INFO] '//trim(P)//' QC: max DQF ', s%max_dqf, &
            ' probably clear ', s%accept_prob_clear, ' exclude snow ', s%exclude_snow, &
            ' max VZA ', s%max_vza

       !---------------------------------------------------------------
       ! buffers
       !---------------------------------------------------------------
       s%ncell = LIS_rc%obs_lnc(k) * LIS_rc%obs_lnr(k)
       allocate(s%obs_val(s%ncell, s%nslot))
       allocate(s%obs_vza(s%ncell, s%nslot))
       allocate(s%obs_time(s%ncell, s%nslot))
       allocate(s%obs_key(s%nslot))
       allocate(s%newobs(s%ncell))
       allocate(s%newkey(s%ncell))
       allocate(s%last_day(s%ncell))
       allocate(s%bc_off(s%ncell))
       s%bc_off = LIS_rc%udef
       s%obs_val = LIS_rc%udef
       s%obs_vza = 999.0
       s%obs_time = 0.0d0
       s%obs_key = NOKEY
       s%newobs = .false.
       s%newkey = NOKEY
       s%last_day = -huge(1)
       if (s%mode.eq.LSTOP_DLSTCOMP) then
          allocate(s%dval(s%ncell, s%comp_days))
          allocate(s%dday(s%ncell, s%comp_days))
          s%dval = LIS_rc%udef
          s%dday = -1
       endif
       s%run_start = LSTop_now_seconds()
       s%last_scan = s%run_start - 86400.0d0

       call LSTop_init(n, k, s%mode, s%maxterm, s%nslot, s%comp_days, s%sample_minute)

       !---------------------------------------------------------------
       ! scaling options
       !---------------------------------------------------------------
       s%useSsdevScal = 0
       s%nbr_anom = .false.
       if (LIS_rc%dascaloption(k).eq."Neighbor Anomaly Scaling") then
          ! pure shift: the observation error is not rescaled
          s%nbr_anom = .true.
          call cfg_char_req(trim(P)//" neighbor climatology file:", modelscalingfile)
          call cfg_char_req(trim(P)//" model climatology file:", obsscalingfile)
          call cfg_char(trim(P)//" neighbor climatology variable name:", nbrvarname, &
               "nonirr_neighbor")
          if (s%mode.eq.LSTOP_DLST .or. s%mode.eq.LSTOP_DLSTCOMP) then
             call cfg_char(trim(P)//" model climatology variable name:", scalingvarname, &
                  "dLST_climatology")
          else
             call cfg_char(trim(P)//" model climatology variable name:", scalingvarname, &
                  "LST_climatology")
          endif

          ! number of time steps (from temporal_resolution of both files)
          call LIS_getCDFattributes_irr(k, modelscalingfile, obsscalingfile, &
               s%ntimes, ngrid)
          select case (s%ntimes)
          case (1, 12, 365, 366)
             s%clim_nhr = 1
          case (24, 288)
             s%clim_nhr = 24
          case default
             write(LIS_logunit,*) '[ERR] '//trim(P)//' Neighbor Anomaly Scaling: '//&
                  'temporal_resolution must be 1, 12, 365, 366, 24 or 288, got ', s%ntimes
             call LIS_endrun()
          end select
          s%clim_nseas = s%ntimes / s%clim_nhr
          if (s%clim_nhr.eq.24 .and. s%mode.ne.LSTOP_INST) then
             write(LIS_logunit,*) '[ERR] '//trim(P)//' Neighbor Anomaly Scaling: '//&
                  'hour-resolving climatologies (24, 288) are only valid for the '//&
                  '"instantaneous" aggregation'
             call LIS_endrun()
          endif
          if (s%clim_nhr.eq.1 .and. s%mode.eq.LSTOP_INST) then
             write(LIS_logunit,*) '[WARN] '//trim(P)//' Neighbor Anomaly Scaling with '//&
                  '"instantaneous" LST and a climatology without local hour: '//&
                  'the diurnal cycle is not accounted for'
          endif

          allocate(s%nbr_clim(LIS_rc%obs_ngrid(k), s%ntimes))
          allocate(s%model_clim(LIS_rc%obs_ngrid(k), s%ntimes))
          s%nbr_clim = LIS_rc%udef
          s%model_clim = LIS_rc%udef
          call read_IrrAnomalyAndClimData(n, k, s%ntimes, LIS_rc%obs_ngrid(k), &
               modelscalingfile, nbrvarname, s%nbr_clim, &
               obsscalingfile, scalingvarname, s%model_clim)
          write(LIS_logunit,*) '[INFO] '//trim(P)//' Neighbor Anomaly Scaling: ', &
               s%clim_nseas, ' seasonal steps x ', s%clim_nhr, ' local hours; neighbor: ', &
               trim(modelscalingfile), ' (', trim(nbrvarname), '); model: ', &
               trim(obsscalingfile), ' (', trim(scalingvarname), ')'

       elseif (LIS_rc%dascaloption(k).ne."none") then
          call cfg_int(trim(P)//" use scaled standard deviation model:", s%useSsdevScal, 0)
          call cfg_char_req(trim(P)//" model CDF file:", modelscalingfile)
          call cfg_char_req(trim(P)//" observation CDF file:", obsscalingfile)
          if (s%mode.eq.LSTOP_DLST .or. s%mode.eq.LSTOP_DLSTCOMP) then
             call cfg_char(trim(P)//" CDF variable name:", scalingvarname, "dLST")
          else
             call cfg_char(trim(P)//" CDF variable name:", scalingvarname, "LST")
          endif

          if (LIS_rc%dascaloption(k).eq."CDF matching" .or. &
               LIS_rc%dascaloption(k).eq."Normal deviate scaling") then
             call cfg_int(trim(P)//" number of bins in the CDF:", s%nbins, 100)
             call LIS_getCDFattributes(k, modelscalingfile, s%ntimes, ngrid)

             allocate(s%model_mu(LIS_rc%obs_ngrid(k), s%ntimes))
             allocate(s%model_sigma(LIS_rc%obs_ngrid(k), s%ntimes))
             allocate(s%obs_mu(LIS_rc%obs_ngrid(k), s%ntimes))
             allocate(s%obs_sigma(LIS_rc%obs_ngrid(k), s%ntimes))
             call LIS_readMeanSigmaData(n, k, s%ntimes, LIS_rc%obs_ngrid(k), &
                  modelscalingfile, scalingvarname, s%model_mu, s%model_sigma)
             call LIS_readMeanSigmaData(n, k, s%ntimes, LIS_rc%obs_ngrid(k), &
                  obsscalingfile, scalingvarname, s%obs_mu, s%obs_sigma)

             if (LIS_rc%dascaloption(k).eq."CDF matching") then
                allocate(s%model_xrange(LIS_rc%obs_ngrid(k), s%ntimes, s%nbins))
                allocate(s%obs_xrange(LIS_rc%obs_ngrid(k), s%ntimes, s%nbins))
                allocate(s%model_cdf(LIS_rc%obs_ngrid(k), s%ntimes, s%nbins))
                allocate(s%obs_cdf(LIS_rc%obs_ngrid(k), s%ntimes, s%nbins))
                call LIS_readCDFdata(n, k, s%nbins, s%ntimes, LIS_rc%obs_ngrid(k), &
                     modelscalingfile, scalingvarname, s%model_xrange, s%model_cdf)
                call LIS_readCDFdata(n, k, s%nbins, s%ntimes, LIS_rc%obs_ngrid(k), &
                     obsscalingfile, scalingvarname, s%obs_xrange, s%obs_cdf)
             endif
          else
             write(LIS_logunit,*) '[ERR] '//trim(P)//' supports the scaling options '//&
                  '"none", "CDF matching", "Normal deviate scaling" and '//&
                  '"Neighbor Anomaly Scaling"'
             call LIS_endrun()
          endif
       endif

       !---------------------------------------------------------------
       ! observation state
       !---------------------------------------------------------------
       call ESMF_AttributeSet(OBS_State(n), "Data Update Status", .false., rc=status)
       call LIS_verify(status)
       call ESMF_AttributeSet(OBS_State(n), "Data Update Time", -99.0, rc=status)
       call LIS_verify(status)
       call ESMF_AttributeSet(OBS_State(n), "Data Assimilate Status", .false., rc=status)
       call LIS_verify(status)
       call ESMF_AttributeSet(OBS_State(n), "Number Of Observations", &
            LIS_rc%obs_ngrid(k), rc=status)
       call LIS_verify(status)

       write(unit=temp, fmt='(i2.2)') 1
       read(unit=temp, fmt='(2a1)') vid

       obsField(n) = ESMF_FieldCreate(arrayspec=realarrspec, &
            grid=LIS_obsVecGrid(n,k), name="Observation"//vid(1)//vid(2), rc=status)
       call LIS_verify(status)

       !---------------------------------------------------------------
       ! perturbations (spatially uniform standard deviation)
       !---------------------------------------------------------------
       write(LIS_logunit,*) '[INFO] Opening attributes for observations ', &
            trim(LIS_rc%obsattribfile(k))
       ftn = LIS_getNextUnitNumber()
       open(ftn, file=trim(LIS_rc%obsattribfile(k)), status='old')
       read(ftn,*)
       read(ftn,*) LIS_rc%nobtypes(k)
       read(ftn,*)
       allocate(vname(LIS_rc%nobtypes(k)))
       allocate(varmax(LIS_rc%nobtypes(k)))
       allocate(varmin(LIS_rc%nobtypes(k)))
       do i = 1, LIS_rc%nobtypes(k)
          read(ftn, fmt='(a40)') vname(i)
          read(ftn, *) varmin(i), varmax(i)
          write(LIS_logunit,*) '[INFO] ', vname(i), varmin(i), varmax(i)
       enddo
       call LIS_releaseUnitNumber(ftn)

       allocate(ssdev(LIS_rc%obs_ngrid(k)))

       if (trim(LIS_rc%perturb_obs(k)).ne."none") then
          allocate(obs_pert%vname(1))
          allocate(obs_pert%perttype(1))
          allocate(obs_pert%ssdev(1))
          allocate(obs_pert%stdmax(1))
          allocate(obs_pert%zeromean(1))
          allocate(obs_pert%tcorr(1))
          allocate(obs_pert%xcorr(1))
          allocate(obs_pert%ycorr(1))
          allocate(obs_pert%ccorr(1,1))

          call LIS_readPertAttributes(1, LIS_rc%obspertAttribfile(k), obs_pert)
          s%ssdev_inp = obs_pert%ssdev(1)
          ssdev = obs_pert%ssdev(1)
          write(LIS_logunit,*) '[INFO] observation perturbation size for '//trim(P)//':', &
               s%ssdev_inp

          pertField(n) = ESMF_FieldCreate(arrayspec=pertArrSpec, &
               grid=LIS_obsEnsOnGrid(n,k), name="Observation"//vid(1)//vid(2), rc=status)
          call LIS_verify(status)

          call ESMF_FieldGet(pertField(n), localDE=0, farrayPtr=obs_temp, rc=status)
          call LIS_verify(status)
          obs_temp(:,:) = 0

          call ESMF_AttributeSet(pertField(n), "Perturbation Type", &
               obs_pert%perttype(1), rc=status)
          call LIS_verify(status)
          if (LIS_rc%obs_ngrid(k).gt.0) then
             call ESMF_AttributeSet(pertField(n), "Standard Deviation", &
                  ssdev, itemCount=LIS_rc%obs_ngrid(k), rc=status)
             call LIS_verify(status)
          endif
          call ESMF_AttributeSet(pertField(n), "Std Normal Max", &
               obs_pert%stdmax(1), rc=status)
          call LIS_verify(status)
          call ESMF_AttributeSet(pertField(n), "Ensure Zero Mean", &
               obs_pert%zeromean(1), rc=status)
          call LIS_verify(status)
          call ESMF_AttributeSet(pertField(n), "Temporal Correlation Scale", &
               obs_pert%tcorr(1), rc=status)
          call LIS_verify(status)
          call ESMF_AttributeSet(pertField(n), "X Correlation Scale", &
               obs_pert%xcorr(1), rc=status)
          call ESMF_AttributeSet(pertField(n), "Y Correlation Scale", &
               obs_pert%ycorr(1), rc=status)
          call ESMF_AttributeSet(pertField(n), "Cross Correlation Strength", &
               obs_pert%ccorr(1,:), itemCount=1, rc=status)

          call ESMF_StateAdd(OBS_Pert_State(n), (/pertField(n)/), rc=status)
          call LIS_verify(status)
       endif

       deallocate(vname, varmax, varmin, ssdev)

       call ESMF_StateAdd(OBS_State(n), (/obsField(n)/), rc=status)
       call LIS_verify(status, "Adding observation field failed")

       end associate
    enddo

    tmp8 = 0.0d0
    ival = 0
  end subroutine GOESLST_setup

!------------------------------------------------------------------------
! GOES-R ABI fixed grid navigation (GOES-R PUG L1b, vol. 3, sec. 5.1.2.8)
!------------------------------------------------------------------------

  ! view zenith angle (deg) at a ground point given the satellite-to-point
  ! vector (sx,sy,sz) in the satellite frame (earth center at (H,0,0))
  real function goes_vza(g, sx, sy, sz)
    type(goes_geom), intent(in) :: g
    real*8, intent(in) :: sx, sy, sz
    real*8 :: nx, ny, nz, nn, vx, vy, vz, vv, cosv
    nx = (sx - g%hsat) / g%req**2
    ny = sy / g%req**2
    nz = sz / g%rpol**2
    nn = sqrt(nx*nx + ny*ny + nz*nz)
    vx = -sx; vy = -sy; vz = -sz
    vv = sqrt(vx*vx + vy*vy + vz*vz)
    cosv = (nx*vx + ny*vy + nz*vz) / (nn * vv)
    cosv = max(-1.0d0, min(1.0d0, cosv))
    goes_vza = real(acos(cosv) * 180.0d0 / 3.14159265358979d0)
  end function goes_vza

  ! scan angles (rad) -> geodetic lat/lon (deg)
  subroutine goes_inverse(g, x, y, lat, lon, vza, ok)
    type(goes_geom), intent(in) :: g
    real*8, intent(in)   :: x, y
    real,   intent(out)  :: lat, lon, vza
    logical, intent(out) :: ok
    real*8, parameter :: r2d = 180.0d0 / 3.14159265358979d0
    real*8 :: a, b, c, disc, rs, sx, sy, sz, ratio
    ratio = (g%req / g%rpol)**2
    a = sin(x)**2 + cos(x)**2 * (cos(y)**2 + ratio * sin(y)**2)
    b = -2.0d0 * g%hsat * cos(x) * cos(y)
    c = g%hsat**2 - g%req**2
    disc = b*b - 4.0d0*a*c
    if (disc.lt.0.0d0) then
       ok = .false.
       lat = -9999.0; lon = -9999.0; vza = 999.0
       return
    endif
    ok = .true.
    rs = (-b - sqrt(disc)) / (2.0d0*a)
    sx = rs * cos(x) * cos(y)
    sy = -rs * sin(x)
    sz = rs * cos(x) * sin(y)
    lat = real(atan(ratio * sz / sqrt((g%hsat - sx)**2 + sy**2)) * r2d)
    lon = real(g%lon0 - atan(sy / (g%hsat - sx)) * r2d)
    if (lon.gt.180.0)  lon = lon - 360.0
    if (lon.lt.-180.0) lon = lon + 360.0
    vza = goes_vza(g, sx, sy, sz)
  end subroutine goes_inverse

  ! geodetic lat/lon (deg) -> scan angles (rad)
  subroutine goes_forward(g, lat, lon, x, y, vza, ok)
    type(goes_geom), intent(in) :: g
    real,    intent(in)  :: lat, lon
    real*8,  intent(out) :: x, y
    real,    intent(out) :: vza
    logical, intent(out) :: ok
    real*8, parameter :: d2r = 3.14159265358979d0 / 180.0d0
    real*8 :: phi, dlam, phic, e2, rc, sx, sy, sz
    phi = dble(lat) * d2r
    dlam = dble(lon) - g%lon0
    if (dlam.gt.180.0d0)  dlam = dlam - 360.0d0
    if (dlam.lt.-180.0d0) dlam = dlam + 360.0d0
    dlam = dlam * d2r
    phic = atan((g%rpol / g%req)**2 * tan(phi))
    e2 = (g%req**2 - g%rpol**2) / g%req**2
    rc = g%rpol / sqrt(1.0d0 - e2 * cos(phic)**2)
    sx = g%hsat - rc * cos(phic) * cos(dlam)
    sy = -rc * cos(phic) * sin(dlam)
    sz = rc * sin(phic)
    ok = g%hsat * (g%hsat - sx) .ge. sy*sy + (g%req / g%rpol)**2 * sz*sz
    if (.not.ok) then
       x = 0.0d0; y = 0.0d0; vza = 999.0
       return
    endif
    y = atan(sz / sx)
    x = asin(-sy / sqrt(sx*sx + sy*sy + sz*sz))
    vza = goes_vza(g, sx, sy, sz)
  end subroutine goes_forward

!BOP
! !ROUTINE: goes_setup_geometry
! \label{goes_setup_geometry}
!
! !DESCRIPTION:
!  Builds the mapping between GOES pixels and the processor local LIS
!  observation grid for one satellite. Recomputed only if the fixed grid
!  of the files changes (e.g. G17 -> G18, or a different sector).
!EOP
  subroutine goes_setup_geometry(n, k, s, isat, nx, ny, xr, yr, lon0, hsat, req, rpol)
    use LIS_coreMod, only : LIS_rc
    use LIS_logMod,  only : LIS_logunit
    use LIS_DAobservationsMod, only : LIS_obs_domain
    integer, intent(in)              :: n, k, isat, nx, ny
    type(GOESLST_dec), intent(inout) :: s
    real*8, intent(in)               :: xr(nx), yr(ny)
    real*8, intent(in)               :: lon0, hsat, req, rpol

    integer :: i, j, p, c, r, idx, nmapped
    real    :: lat, lon, vza, col, row
    real*8  :: x, y
    logical :: ok

    associate(g => s%geom(isat))

    if (g%valid) then
       if (g%nx.eq.nx .and. g%ny.eq.ny .and. abs(g%x1 - xr(1)).lt.1.0d-7 .and. &
            abs(g%y1 - yr(1)).lt.1.0d-7 .and. abs(g%lon0 - lon0).lt.1.0d-6) return
       write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': GOES fixed grid changed for ', &
            'satellite ', isat, ', recomputing geometry'
       if (allocated(g%pix2cell))  deallocate(g%pix2cell)
       if (allocated(g%pix_vza))   deallocate(g%pix_vza)
       if (allocated(g%cell_npix)) deallocate(g%cell_npix)
       if (allocated(g%cell2pix))  deallocate(g%cell2pix)
       if (allocated(g%cell_vza))  deallocate(g%cell_vza)
    endif

    g%nx = nx
    g%ny = ny
    g%x1 = xr(1)
    g%y1 = yr(1)
    g%dx = (xr(nx) - xr(1)) / dble(nx - 1)
    g%dy = (yr(ny) - yr(1)) / dble(ny - 1)
    g%lon0 = lon0
    g%hsat = hsat
    g%req = req
    g%rpol = rpol

    nmapped = 0
    if (s%regrid.eq.REGRID_AVERAGE) then
       allocate(g%pix2cell(nx*ny))
       allocate(g%pix_vza(nx*ny))
       allocate(g%cell_npix(s%ncell))
       g%pix2cell = 0
       g%pix_vza = 999.0
       g%cell_npix = 0
       do j = 1, ny
          y = yr(j)
          do i = 1, nx
             x = xr(i)
             p = i + (j-1)*nx
             call goes_inverse(g, x, y, lat, lon, vza, ok)
             if (.not.ok) cycle
             g%pix_vza(p) = vza
             call latlon_to_ij(LIS_obs_domain(n,k)%lisproj, lat, lon, col, row)
             c = nint(col)
             r = nint(row)
             if (c.ge.1 .and. c.le.LIS_rc%obs_lnc(k) .and. &
                  r.ge.1 .and. r.le.LIS_rc%obs_lnr(k)) then
                idx = c + (r-1)*LIS_rc%obs_lnc(k)
                g%pix2cell(p) = idx
                g%cell_npix(idx) = g%cell_npix(idx) + 1
                nmapped = nmapped + 1
             endif
          enddo
       enddo
    else
       allocate(g%cell2pix(s%ncell))
       allocate(g%cell_vza(s%ncell))
       g%cell2pix = 0
       g%cell_vza = 999.0
       do r = 1, LIS_rc%obs_lnr(k)
          do c = 1, LIS_rc%obs_lnc(k)
             idx = c + (r-1)*LIS_rc%obs_lnc(k)
             if (LIS_obs_domain(n,k)%gindex(c,r).eq.-1) cycle
             call goes_forward(g, LIS_obs_domain(n,k)%lat(idx), &
                  LIS_obs_domain(n,k)%lon(idx), x, y, vza, ok)
             if (.not.ok) cycle
             i = nint((x - g%x1) / g%dx) + 1
             j = nint((y - g%y1) / g%dy) + 1
             if (i.ge.1 .and. i.le.nx .and. j.ge.1 .and. j.le.ny) then
                g%cell2pix(idx) = i + (j-1)*nx
                g%cell_vza(idx) = vza
                nmapped = nmapped + 1
             endif
          enddo
       enddo
    endif
    ! pixel window needed by this processor (pixels within the view
    ! zenith limit that map to a local cell)
    g%i0 = nx + 1; g%i1 = 0; g%j0 = ny + 1; g%j1 = 0
    if (s%regrid.eq.REGRID_AVERAGE) then
       do p = 1, nx*ny
          if (g%pix2cell(p).le.0) cycle
          if (g%pix_vza(p).gt.s%max_vza) cycle
          i = mod(p-1, nx) + 1
          j = (p-1) / nx + 1
          g%i0 = min(g%i0, i); g%i1 = max(g%i1, i)
          g%j0 = min(g%j0, j); g%j1 = max(g%j1, j)
       enddo
    else
       do idx = 1, s%ncell
          p = g%cell2pix(idx)
          if (p.le.0) cycle
          if (g%cell_vza(idx).gt.s%max_vza) cycle
          i = mod(p-1, nx) + 1
          j = (p-1) / nx + 1
          g%i0 = min(g%i0, i); g%i1 = max(g%i1, i)
          g%j0 = min(g%j0, j); g%j1 = max(g%j1, j)
       enddo
    endif
    g%usable = g%i1.ge.g%i0 .and. g%j1.ge.g%j0
    if (.not.g%usable) then
       g%i0 = 1; g%i1 = 0; g%j0 = 1; g%j1 = 0
    endif

    g%valid = .true.
    write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': geometry for satellite ', isat, &
         ' (lon0 ', lon0, ', ', nx, 'x', ny, '): ', nmapped, ' mapped pixels/cells'
    if (g%usable) then
       write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': satellite ', isat, &
            ' pixel window x ', g%i0, '-', g%i1, ' y ', g%j0, '-', g%j1
    else
       write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': satellite ', isat, &
            ' has no usable pixels for this processor (view zenith limit or ', &
            'no overlap); its pixel data will not be read here'
    endif
    end associate
  end subroutine goes_setup_geometry

!BOP
! !ROUTINE: goes_read_file
! \label{goes_read_file}
!
! !DESCRIPTION:
!  Reads one GOES ABI LSTC file, applies the quality control and maps the
!  valid LST onto the local LIS observation grid (cellval, cellvza).
!EOP
  subroutine goes_read_file(n, k, s, isat, fname, cellval, cellvza, tmid, ok)
#if(defined USE_NETCDF3 || defined USE_NETCDF4)
    use netcdf
#endif
    use LIS_coreMod, only : LIS_rc
    use LIS_logMod
    integer, intent(in)              :: n, k, isat
    type(GOESLST_dec), intent(inout) :: s
    character(len=*), intent(in)     :: fname
    real, intent(out)                :: cellval(s%ncell)
    real, intent(out)                :: cellvza(s%ncell)
    real*8, intent(out)              :: tmid
    logical, intent(out)             :: ok

    integer              :: nid, ios, dimid, varid, nx, ny, i, p, idx
    integer              :: ni, nj, nw, ii, jj, w
    integer, allocatable :: xraw(:), yraw(:)
    real*8,  allocatable :: xr(:), yr(:)
    integer, allocatable :: lst(:), dqf(:), pqi(:)
    integer, allocatable :: buf2d(:,:)
    real,    allocatable :: lstk(:)
    real                 :: xsc, xof, ysc, yof, lsc, lof
    real*8               :: hpp, req, rpol, lon0, tgoes
    real,    allocatable :: csum(:), cvza(:)
    integer, allocatable :: ccnt(:)
    integer              :: nvalid, ncellv
    integer              :: cloud, surf
    logical              :: has_pqi       ! .true. for algorithm v02 (PQI present)
    logical, save        :: warned_v01 = .false.
    real                 :: vza

    ok = .false.
    cellval = LIS_rc%udef
    cellvza = 999.0
    tmid = 0.0d0
#if(defined USE_NETCDF3 || defined USE_NETCDF4)
    ios = nf90_open(path=trim(fname), mode=NF90_NOWRITE, ncid=nid)
    if (ios.ne.NF90_NOERR) then
       write(LIS_logunit,*) '[WARN] '//trim(s%prefix)//': could not open ', trim(fname)
       return
    endif

    call LIS_verify(nf90_inq_dimid(nid, "x", dimid), 'GOES LST: no x dimension')
    call LIS_verify(nf90_inquire_dimension(nid, dimid, len=nx), 'GOES LST: x dim')
    call LIS_verify(nf90_inq_dimid(nid, "y", dimid), 'GOES LST: no y dimension')
    call LIS_verify(nf90_inquire_dimension(nid, dimid, len=ny), 'GOES LST: y dim')

    allocate(xraw(nx), yraw(ny), xr(nx), yr(ny))
    call LIS_verify(nf90_inq_varid(nid, "x", varid), 'GOES LST: x')
    call LIS_verify(nf90_get_var(nid, varid, xraw), 'GOES LST: get x')
    call LIS_verify(nf90_get_att(nid, varid, "scale_factor", xsc), 'GOES LST: x scale')
    call LIS_verify(nf90_get_att(nid, varid, "add_offset", xof), 'GOES LST: x offset')
    call LIS_verify(nf90_inq_varid(nid, "y", varid), 'GOES LST: y')
    call LIS_verify(nf90_get_var(nid, varid, yraw), 'GOES LST: get y')
    call LIS_verify(nf90_get_att(nid, varid, "scale_factor", ysc), 'GOES LST: y scale')
    call LIS_verify(nf90_get_att(nid, varid, "add_offset", yof), 'GOES LST: y offset')
    xr = dble(xraw) * dble(xsc) + dble(xof)
    yr = dble(yraw) * dble(ysc) + dble(yof)

    call LIS_verify(nf90_inq_varid(nid, "goes_imager_projection", varid), &
         'GOES LST: goes_imager_projection')
    call LIS_verify(nf90_get_att(nid, varid, "perspective_point_height", hpp), &
         'GOES LST: perspective_point_height')
    call LIS_verify(nf90_get_att(nid, varid, "semi_major_axis", req), &
         'GOES LST: semi_major_axis')
    call LIS_verify(nf90_get_att(nid, varid, "semi_minor_axis", rpol), &
         'GOES LST: semi_minor_axis')
    call LIS_verify(nf90_get_att(nid, varid, "longitude_of_projection_origin", lon0), &
         'GOES LST: longitude_of_projection_origin')

    ! scan mid time, seconds since 2000-01-01 12:00 UTC
    call LIS_verify(nf90_inq_varid(nid, "t", varid), 'GOES LST: t')
    call LIS_verify(nf90_get_var(nid, varid, tgoes), 'GOES LST: get t')
    tmid = tgoes + 43200.0d0

    ! geometry first: it defines the pixel window this processor needs
    call goes_setup_geometry(n, k, s, isat, nx, ny, xr, yr, lon0, &
         hpp + req, req, rpol)

    associate(g => s%geom(isat))

    if (.not.g%usable) then
       ! nothing to read for this processor (the scan time is still known,
       ! so the timing of the aggregation is not affected)
       ios = nf90_close(nid)
       deallocate(xraw, yraw, xr, yr)
       ok = .true.
       return
    endif

    ! LST, DQF and PQI are (y,x) in the file, i.e. (nx,ny) in Fortran. Only
    ! the window (i0:i1, j0:j1) is read; window index w = ii + (jj-1)*ni
    ! corresponds to the full-disk pixel p = (i0+ii-1) + (j0+jj-2)*nx.
    ni = g%i1 - g%i0 + 1
    nj = g%j1 - g%j0 + 1
    nw = ni * nj
    allocate(lst(nw), dqf(nw), pqi(nw), lstk(nw), buf2d(ni,nj))
    call LIS_verify(nf90_inq_varid(nid, "LST", varid), 'GOES LST: LST')
    ios = nf90_get_var(nid, varid, buf2d, start=(/g%i0,g%j0/), count=(/ni,nj/))
    call LIS_verify(ios, 'GOES LST: get LST: '//trim(nf90_strerror(ios))//' in '//trim(fname))
    lst = reshape(buf2d, (/nw/))
    ios = nf90_get_att(nid, varid, "scale_factor", lsc)
    if (ios.ne.NF90_NOERR) lsc = 0.0025
    ios = nf90_get_att(nid, varid, "add_offset", lof)
    if (ios.ne.NF90_NOERR) lof = 190.0
    call LIS_verify(nf90_inq_varid(nid, "DQF", varid), 'GOES LST: DQF')
    ios = nf90_get_var(nid, varid, buf2d, start=(/g%i0,g%j0/), count=(/ni,nj/))
    call LIS_verify(ios, 'GOES LST: get DQF: '//trim(nf90_strerror(ios))//' in '//trim(fname))
    dqf = reshape(buf2d, (/nw/))
    ! PQI only exists in algorithm v02 files (from 2021 day 231, ~18 UTC, on);
    ! algorithm v01 files carry a bit-packed DQF instead
    has_pqi = nf90_inq_varid(nid, "PQI", varid).eq.NF90_NOERR
    if (has_pqi) then
       ios = nf90_get_var(nid, varid, buf2d, start=(/g%i0,g%j0/), count=(/ni,nj/))
       call LIS_verify(ios, 'GOES LST: get PQI: '//trim(nf90_strerror(ios))//' in '//trim(fname))
       pqi = reshape(buf2d, (/nw/))
    else
       pqi = 0
       if (.not.warned_v01) then
          write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': algorithm v01 file (no PQI), ', &
               'using bit-packed DQF; no snow/ice or probably-clear information ', &
               'available, snow is screened by the LSM obs QC only'
          warned_v01 = .true.
       endif
    endif
    deallocate(buf2d)
    ios = nf90_close(nid)

    !------------------------------------------------------------------
    ! pixel QC. ushort values may come back negative if read as signed.
    !------------------------------------------------------------------
    nvalid = 0
    do w = 1, nw
       lstk(w) = LIS_rc%udef
       if (lst(w).lt.0)  lst(w) = lst(w) + 65536
       if (dqf(w).lt.0)  dqf(w) = dqf(w) + 65536
       if (pqi(w).lt.0)  pqi(w) = pqi(w) + 65536
       if (lst(w).eq.65535 .or. lst(w).lt.9200 .or. lst(w).gt.61200) cycle
       if (dqf(w).eq.65535) cycle
       if (.not.has_pqi) then
          ! algorithm v01 DQF bits: 2 invalid input, 4 cloudy,
          ! 8 degraded (local zenith angle threshold exceeded),
          ! 16 water surface, 32 LST out of range; 0 = good retrieval.
          if (iand(dqf(w), 2+4+16+32).ne.0) cycle
          ! degraded large-view-angle retrievals only if maximum DQF >= 1
          if (iand(dqf(w), 8).ne.0 .and. s%max_dqf.lt.1) cycle
       else
          ! algorithm v02: DQF 0 high, 1 medium, 2 low quality, 3 no retrieval
          if (dqf(w).gt.s%max_dqf) cycle
          if (pqi(w).eq.65535) cycle
          ! cloud condition (bits 3-4): 0 clear, 4 probably clear, 8/12 cloudy
          cloud = iand(pqi(w), 12)
          if (cloud.eq.8 .or. cloud.eq.12) cycle
          if (cloud.eq.4 .and. s%accept_prob_clear.eq.0) cycle
          ! input data bad/missing, AOD out of range or missing
          if (iand(pqi(w), 16).ne.0) cycle
          if (iand(pqi(w), 32).ne.0) cycle
          ! surface type (bits 7-8): 128 inland water, 192 coastal.
          ! NOTE: the file metadata says 0 = land, 64 = snow/ice, but in the
          ! actual v02 data (G16/G17/G18, 2021-2023) the two are swapped:
          ! snow-free land is flagged 64 (~100% of pixels in summer) and
          ! snow-covered land is flagged 0 (e.g. High Sierra in winter).
          surf = iand(pqi(w), 192)
          if (surf.eq.128 .or. surf.eq.192) cycle
          if (surf.eq.0 .and. s%exclude_snow.eq.1) cycle
          ! large view angle flag
          if (iand(pqi(w), 2048).ne.0) cycle
       endif
       lstk(w) = real(lst(w)) * lsc + lof
       if (lstk(w).lt.230.0 .or. lstk(w).gt.345.0) then
          lstk(w) = LIS_rc%udef
          cycle
       endif
       nvalid = nvalid + 1
    enddo

    !------------------------------------------------------------------
    ! map to the LIS observation grid
    !------------------------------------------------------------------
    ncellv = 0
    if (s%regrid.eq.REGRID_AVERAGE) then
       allocate(csum(s%ncell), cvza(s%ncell), ccnt(s%ncell))
       csum = 0.0
       cvza = 0.0
       ccnt = 0
       do jj = 1, nj
          do ii = 1, ni
             w = ii + (jj-1)*ni
             if (lstk(w).eq.LIS_rc%udef) cycle
             p = (g%i0 + ii - 1) + (g%j0 + jj - 2) * nx
             idx = g%pix2cell(p)
             if (idx.le.0) cycle
             if (g%pix_vza(p).gt.s%max_vza) cycle
             csum(idx) = csum(idx) + lstk(w)
             cvza(idx) = cvza(idx) + g%pix_vza(p)
             ccnt(idx) = ccnt(idx) + 1
          enddo
       enddo
       do idx = 1, s%ncell
          if (ccnt(idx).gt.0) then
             if (real(ccnt(idx)).ge.s%min_valid_frac * real(g%cell_npix(idx))) then
                cellval(idx) = csum(idx) / real(ccnt(idx))
                cellvza(idx) = cvza(idx) / real(ccnt(idx))
                ncellv = ncellv + 1
             endif
          endif
       enddo
       deallocate(csum, cvza, ccnt)
    else
       do idx = 1, s%ncell
          p = g%cell2pix(idx)
          if (p.le.0) cycle
          vza = g%cell_vza(idx)
          if (vza.gt.s%max_vza) cycle
          ii = mod(p-1, nx) + 1 - g%i0 + 1
          jj = (p-1) / nx + 1 - g%j0 + 1
          w = ii + (jj-1)*ni
          if (lstk(w).eq.LIS_rc%udef) cycle
          cellval(idx) = lstk(w)
          cellvza(idx) = vza
          ncellv = ncellv + 1
       enddo
    endif
    end associate

    write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': read ', trim(fname), &
         ' valid pixels ', nvalid, ' valid cells ', ncellv
    deallocate(xraw, yraw, xr, yr, lst, dqf, pqi, lstk)
    ok = .true.
#endif
  end subroutine goes_read_file

!BOP
! !ROUTINE: goes_find_files
! \label{goes_find_files}
!
! !DESCRIPTION:
!  Finds the files of one satellite whose scan start time is within the
!  current model time step (now - ts, now]. The glob is done on the master
!  processor and the list is broadcast.
!EOP
  subroutine goes_find_files(s, isat, now, nfiles, fnames)
    use LIS_coreMod, only : LIS_rc, LIS_masterproc
    use LIS_logMod
#if (defined SPMD)
    use LIS_mpiMod
#endif
    type(GOESLST_dec), intent(in)  :: s
    integer, intent(in)            :: isat
    real*8,  intent(in)            :: now
    integer, intent(out)           :: nfiles
    character(len=512), intent(out):: fnames(10)

    integer, external  :: goes_lst_create_filelist
    character(len=512) :: pattern, line
    character(len=4)   :: cyr
    character(len=3)   :: cdoy
    character(len=2)   :: chr
    integer            :: ih, nh, hkey(2), day, y, m, d, doy, hr
    integer            :: ftn, ios, rc, ip, yy, ddd, hh, mm, ss, ierr
    real*8             :: tstart, tlo
    character(len=64)  :: listfile

    nfiles = 0
    fnames = ''
    tlo = now - dble(LIS_rc%ts)

    if (LIS_masterproc) then
       hkey(1) = floor(now / 3600.0d0)
       hkey(2) = floor((tlo + 1.0d0) / 3600.0d0)
       nh = 1
       if (hkey(2).ne.hkey(1)) nh = 2
       write(listfile, '(a,i1,a)') 'GOES_LST_filelist_', isat, '.dat'
       do ih = 1, nh
          day = floor(dble(hkey(ih)) / 24.0d0)
          hr = hkey(ih) - day*24
          call LSTop_civil_from_days(day, y, m, d, doy)
          write(cyr, '(i4.4)') y
          write(cdoy, '(i3.3)') doy
          write(chr, '(i2.2)') hr
          pattern = trim(s%dir(isat))//'/'//cyr//'/'//cdoy//'/OR_ABI-L2-LSTC-*_s'// &
               cyr//cdoy//chr//'*.nc'
          rc = goes_lst_create_filelist(trim(pattern)//char(0), trim(listfile)//char(0))
          if (rc.ne.0) then
             write(LIS_logunit,*) '[WARN] '//trim(s%prefix)//': glob error for ', trim(pattern)
          endif
          ftn = LIS_getNextUnitNumber()
          open(ftn, file=trim(listfile), status='old', iostat=ios)
          do while (ios.eq.0)
             read(ftn, '(a)', iostat=ios) line
             if (ios.ne.0) exit
             ip = index(line, '_s', back=.true.)
             if (ip.le.0) cycle
             read(line(ip+2:ip+14), '(i4,i3,i2,i2,i2)', iostat=ierr) yy, ddd, hh, mm, ss
             if (ierr.ne.0) cycle
             tstart = LSTop_epoch_seconds(yy, 1, 1, hh, mm, ss) + dble(ddd-1)*86400.0d0
             if (tstart.gt.tlo .and. tstart.le.now) then
                if (nfiles.lt.10) then
                   nfiles = nfiles + 1
                   fnames(nfiles) = line
                endif
             endif
          enddo
          close(ftn)
          call LIS_releaseUnitNumber(ftn)
       enddo
    endif
#if (defined SPMD)
    call MPI_Bcast(nfiles, 1, MPI_INTEGER, 0, LIS_mpi_comm, ierr)
    call MPI_Bcast(fnames, 512*10, MPI_CHARACTER, 0, LIS_mpi_comm, ierr)
#endif
  end subroutine goes_find_files

!------------------------------------------------------------------------
! aggregation helpers on the ring buffer
!------------------------------------------------------------------------

  ! value at target time T for cell idx (interpolated or nearest)
  subroutine sample_at(s, idx, ttgt, ok, val, nt, keys, w)
    use LIS_coreMod, only : LIS_rc
    type(GOESLST_dec), intent(in) :: s
    integer, intent(in)  :: idx
    real*8,  intent(in)  :: ttgt
    logical, intent(out) :: ok
    real,    intent(out) :: val
    integer, intent(out) :: nt
    integer, intent(out) :: keys(2)
    real,    intent(out) :: w(2)
    integer :: sl, ib, ia, inr
    real*8  :: t, tb, ta, dbest
    real    :: f

    ok = .false.
    val = LIS_rc%udef
    nt = 0
    ib = 0; ia = 0; inr = 0
    tb = -1.0d30; ta = 1.0d30; dbest = 1.0d30
    do sl = 1, s%nslot
       if (s%obs_key(sl).eq.NOKEY) cycle
       if (s%obs_val(idx,sl).eq.LIS_rc%udef) cycle
       t = s%obs_time(idx,sl)
       if (t.le.ttgt .and. t.gt.tb) then
          tb = t; ib = sl
       endif
       if (t.ge.ttgt .and. t.lt.ta) then
          ta = t; ia = sl
       endif
       if (abs(t - ttgt).lt.dbest) then
          dbest = abs(t - ttgt); inr = sl
       endif
    enddo

    if (s%match.eq.MATCH_INTERP) then
       if (ib.eq.0 .or. ia.eq.0) return
       if (ib.eq.ia) then
          ok = .true.
          val = s%obs_val(idx,ib)
          nt = 1
          keys(1) = s%obs_key(ib); w(1) = 1.0
          return
       endif
       if (ta - tb .gt. s%max_gap) return
       f = real((ttgt - tb) / (ta - tb))
       ok = .true.
       val = (1.0 - f) * s%obs_val(idx,ib) + f * s%obs_val(idx,ia)
       nt = 2
       keys(1) = s%obs_key(ib); w(1) = 1.0 - f
       keys(2) = s%obs_key(ia); w(2) = f
    else
       if (inr.eq.0) return
       if (dbest.gt.s%match_tol) return
       ok = .true.
       val = s%obs_val(idx,inr)
       nt = 1
       keys(1) = s%obs_key(inr); w(1) = 1.0
    endif
  end subroutine sample_at

  ! mean of the valid hourly values with ws <= t < we for cell idx
  subroutine window_mean(s, idx, ws, we, ok, val, nt, keys, w)
    use LIS_coreMod, only : LIS_rc
    type(GOESLST_dec), intent(in) :: s
    integer, intent(in)  :: idx
    real*8,  intent(in)  :: ws, we
    logical, intent(out) :: ok
    real,    intent(out) :: val
    integer, intent(out) :: nt
    integer, intent(out) :: keys(:)
    real,    intent(out) :: w(:)
    integer :: sl, i
    real*8  :: t

    ok = .false.
    val = LIS_rc%udef
    nt = 0
    do sl = 1, s%nslot
       if (s%obs_key(sl).eq.NOKEY) cycle
       if (s%obs_val(idx,sl).eq.LIS_rc%udef) cycle
       t = s%obs_time(idx,sl)
       if (t.ge.ws .and. t.lt.we .and. nt.lt.size(keys)) then
          nt = nt + 1
          keys(nt) = s%obs_key(sl)
          w(nt) = s%obs_val(idx,sl)    ! temporarily the value
       endif
    enddo
    if (nt.lt.max(1, s%min_hours)) then
       nt = 0
       return
    endif
    val = 0.0
    do i = 1, nt
       val = val + w(i) / real(nt)
       w(i) = 1.0 / real(nt)
    enddo
    ok = .true.
  end subroutine window_mean

!------------------------------------------------------------------------
! Neighbor Anomaly Scaling helpers
!------------------------------------------------------------------------

  ! climatology time index for local solar day dd and local solar hour hr
  ! (hr is used only for hour-resolving climatologies)
  integer function nbr_clim_index(s, dd, hr)
    type(GOESLST_dec), intent(in) :: s
    integer, intent(in) :: dd, hr
    integer :: y, m, d, doy, is
    call LSTop_civil_from_days(dd, y, m, d, doy)
    select case (s%clim_nseas)
    case (12)
       is = m
    case (365)
       is = min(doy, 365)
    case (366)
       is = doy
    case default
       is = 1
    end select
    if (s%clim_nhr.eq.24) then
       nbr_clim_index = (is - 1) * 24 + min(max(hr, 0), 23) + 1
    else
       nbr_clim_index = is
    endif
  end function nbr_clim_index

  ! shift model_clim - nbr_clim for obs grid point gid at (dd, hr);
  ! LIS_rc%udef if either climatology is undefined
  real function nbr_offset(s, gid, dd, hr)
    use LIS_coreMod, only : LIS_rc
    type(GOESLST_dec), intent(in) :: s
    integer, intent(in) :: gid, dd, hr
    integer :: it
    real    :: vn, vm
    nbr_offset = LIS_rc%udef
    it = nbr_clim_index(s, dd, hr)
    vn = s%nbr_clim(gid, it)
    vm = s%model_clim(gid, it)
    if (vn.eq.LIS_rc%udef .or. vm.eq.LIS_rc%udef) return
    if (vn.ne.vn .or. vm.ne.vm) return          ! NaN
    nbr_offset = vm - vn
  end function nbr_offset

  ! local solar hour (0-23) of time t at longitude lon
  integer function local_solar_hour(t, lon)
    real*8, intent(in) :: t
    real,   intent(in) :: lon
    real*8 :: tl
    tl = t + dble(lon) * 240.0d0
    local_solar_hour = int((tl - floor(tl / 86400.0d0) * 86400.0d0) / 3600.0d0)
    local_solar_hour = min(max(local_solar_hour, 0), 23)
  end function local_solar_hour

!BOP
! !ROUTINE: read_GOESLST
! \label{read_GOESLST}
!
! !INTERFACE:
  subroutine read_GOESLST(n, k, OBS_State, OBS_Pert_State)
! !USES:
    use LIS_coreMod
    use LIS_logMod
    use LIS_timeMgrMod
    use LIS_dataAssimMod
    use LIS_DAobservationsMod
#if (defined SPMD)
    use LIS_mpiMod
#endif
    implicit none
! !ARGUMENTS:
    integer, intent(in) :: n
    integer, intent(in) :: k
    type(ESMF_State)    :: OBS_State
    type(ESMF_State)    :: OBS_Pert_State
!
! !DESCRIPTION:
!  Called every model time step. Processes the GOES files of the current
!  time step, updates the hourly buffer and creates observations for the
!  cells whose aggregation window has completed.
!EOP
    real*8                 :: now, ttgt, t1, t2, sr, noon, ss, sr2, noon2, ss2
    real*8                 :: ws, we, tready
    integer                :: isat, ifl, nfiles, idx, c, r, gid, sl, key
    integer                :: dd, dl, i, nd, status, p, t, ndrop, nobs
    character(len=512)     :: fnames(10)
    real, allocatable      :: cellval(:), cellvza(:)
    real*8                 :: tmid, progress
    logical                :: ok, ok1, ok2, solar_ok, solar_ok2, ready
    real                   :: val, v1, v2, lat, lon
    integer                :: nt, nt1, nt2
    integer, allocatable   :: keys(:)
    real,    allocatable   :: w(:)
    integer                :: k1(2), k2(2), kk(4)
    real                   :: w1(2), w2(2), ww(4)
    integer, allocatable   :: comp_pending(:)
    integer, allocatable   :: days(:)
    real                   :: obs_current(LIS_rc%obs_lnc(k), LIS_rc%obs_lnr(k))
    real                   :: obs_unscaled(LIS_rc%obs_ngrid(k))
    real                   :: ssdev(LIS_rc%obs_ngrid(k))
    integer                :: gidarr(LIS_rc%obs_ngrid(k))
    integer                :: assimflag(LIS_rc%obs_ngrid(k))
    real, pointer          :: obsl(:)
    type(ESMF_Field)       :: varfield, pertfield
    integer                :: fnd
    logical                :: data_upd, data_upd_flag_local
    logical                :: data_upd_flag(LIS_npes)
    integer                :: timeidx
    integer                :: nbc, nbc_undef, nbc_range
    real*8                 :: sum_off

    associate(s => GOESLST_struc(n,k))

    now = LSTop_now_seconds()

    !------------------------------------------------------------------
    ! 1. let the LSM sample its skin temperature for this hour
    !------------------------------------------------------------------
    if (LSTop_model_sample_due(n,k)) then
       call lsmdadiagnosevars(trim(LIS_rc%lsm)//"+"//trim(s%obsid)//char(0), n)
    endif

    !------------------------------------------------------------------
    ! 2. process the files of this time step
    !------------------------------------------------------------------
    s%newobs = .false.
    allocate(cellval(s%ncell), cellvza(s%ncell))
    do isat = 1, NSAT
       if (.not.s%use_sat(isat)) cycle
       call goes_find_files(s, isat, now, nfiles, fnames)
       do ifl = 1, nfiles
          call goes_read_file(n, k, s, isat, fnames(ifl), cellval, cellvza, tmid, ok)
          if (.not.ok) cycle
          s%last_scan(isat) = max(s%last_scan(isat), tmid)
          key = LSTop_hourkey(tmid, s%sample_minute)
          sl = modulo(key, s%nslot) + 1
          if (s%obs_key(sl).ne.key) then
             s%obs_key(sl) = key
             s%obs_val(:,sl) = LIS_rc%udef
             s%obs_vza(:,sl) = 999.0
             s%obs_time(:,sl) = tmid
          endif
          ! East/West merge: smaller view zenith angle wins
          do idx = 1, s%ncell
             if (cellval(idx).eq.LIS_rc%udef) cycle
             if (s%obs_val(idx,sl).eq.LIS_rc%udef .or. &
                  cellvza(idx).lt.s%obs_vza(idx,sl)) then
                s%obs_val(idx,sl) = cellval(idx)
                s%obs_vza(idx,sl) = cellvza(idx)
                s%obs_time(idx,sl) = tmid
                s%newobs(idx) = .true.
                s%newkey(idx) = key
             endif
          enddo
       enddo
    enddo
    deallocate(cellval, cellvza)

    ! scan progress: latest scan time seen by all active satellites
    progress = 1.0d30
    do isat = 1, NSAT
       if (s%use_sat(isat)) progress = min(progress, s%last_scan(isat))
    enddo

    !------------------------------------------------------------------
    ! 3. aggregation
    !------------------------------------------------------------------
    call LSTop_reset_terms(n, k)
    obs_current = LIS_rc%udef
    s%bc_off = LIS_rc%udef
    allocate(keys(s%maxterm), w(s%maxterm))
    allocate(comp_pending(s%ncell))
    comp_pending = -huge(1)

    do r = 1, LIS_rc%obs_lnr(k)
       do c = 1, LIS_rc%obs_lnc(k)
          gid = LIS_obs_domain(n,k)%gindex(c,r)
          if (gid.eq.-1) cycle
          idx = c + (r-1)*LIS_rc%obs_lnc(k)
          lat = LIS_obs_domain(n,k)%lat(idx)
          lon = LIS_obs_domain(n,k)%lon(idx)

          if (s%mode.eq.LSTOP_INST) then
             if (s%newobs(idx)) then
                sl = modulo(s%newkey(idx), s%nslot) + 1
                obs_current(c,r) = s%obs_val(idx,sl)
                keys(1) = s%newkey(idx); w(1) = 1.0
                call LSTop_set_terms(n, k, gid, 1, keys(1:1), w(1:1))
                if (s%nbr_anom) s%bc_off(idx) = nbr_offset(s, gid, &
                     LSTop_local_day(s%obs_time(idx,sl), lon), &
                     local_solar_hour(s%obs_time(idx,sl), lon))
             endif
             cycle
          endif

          dl = LSTop_local_day(now, lon)
          do dd = dl-1, dl
             if (dd.le.s%last_day(idx)) cycle

             ! event window start (ws), target/end (ttgt) and readiness
             call LSTop_solar_times(lat, lon, dd, sr, noon, ss, solar_ok)
             select case (s%mode)
             case (LSTOP_SNAPSHOT)
                ttgt = dble(dd)*86400.0d0 - dble(lon)*240.0d0 + &
                     dble(s%snap_hr)*3600.0d0 + dble(s%snap_mn)*60.0d0
                ws = ttgt - s%max_gap
                we = ttgt
             case (LSTOP_DLST, LSTOP_DLSTCOMP)
                t1 = sr + s%off1
                t2 = noon - s%off2
                ttgt = t2
                ws = t1 - s%max_gap
                we = t2
             case (LSTOP_DAILYMEAN)
                ws = dble(dd)*86400.0d0 - dble(lon)*240.0d0
                we = ws + 86400.0d0
                ttgt = we
             case (LSTOP_DAYMEAN)
                ws = sr
                we = ss
                ttgt = we
             case (LSTOP_NIGHTMEAN)
                call LSTop_solar_times(lat, lon, dd+1, sr2, noon2, ss2, solar_ok2)
                solar_ok = solar_ok .and. solar_ok2
                ws = ss
                we = sr2
                ttgt = we
             end select

             if (s%match.eq.MATCH_NEAREST .and. &
                  (s%mode.eq.LSTOP_SNAPSHOT .or. s%mode.eq.LSTOP_DLST .or. &
                  s%mode.eq.LSTOP_DLSTCOMP)) then
                tready = ttgt + s%match_tol
             else
                tready = ttgt
             endif
             ! ready once the scan after tready has been seen by all
             ! satellites, or 2 hours after tready at the latest
             ready = (progress.ge.tready) .or. (now.ge.tready + 7200.0d0)
             if (.not.ready) exit

             s%last_day(idx) = dd
             ! skip events that started before the run (incomplete buffer)
             if (ws.lt.s%run_start) cycle

             select case (s%mode)
             case (LSTOP_SNAPSHOT)
                call sample_at(s, idx, ttgt, ok, val, nt, k1, w1)
                if (ok) then
                   obs_current(c,r) = val
                   call LSTop_set_terms(n, k, gid, nt, k1(1:nt), w1(1:nt))
                   if (s%nbr_anom) s%bc_off(idx) = nbr_offset(s, gid, dd, -1)
                endif

             case (LSTOP_DLST, LSTOP_DLSTCOMP)
                ok = solar_ok .and. (t1.lt.t2)
                if (ok) then
                   call sample_at(s, idx, t1, ok1, v1, nt1, k1, w1)
                   call sample_at(s, idx, t2, ok2, v2, nt2, k2, w2)
                   ok = ok1 .and. ok2
                endif
                if (ok) then
                   val = v2 - v1
                   nt = 0
                   do i = 1, nt2
                      nt = nt + 1; kk(nt) = k2(i); ww(nt) = w2(i)
                   enddo
                   do i = 1, nt1
                      nt = nt + 1; kk(nt) = k1(i); ww(nt) = -w1(i)
                   enddo
                   if (val.lt.s%valid_min .or. val.gt.s%valid_max) ok = .false.
                endif
                if (s%mode.eq.LSTOP_DLST) then
                   if (ok) then
                      obs_current(c,r) = val
                      call LSTop_set_terms(n, k, gid, nt, kk(1:nt), ww(1:nt))
                      if (s%nbr_anom) s%bc_off(idx) = nbr_offset(s, gid, dd, -1)
                   endif
                else
                   if (ok) then
                      sl = modulo(dd, s%comp_days) + 1
                      s%dval(idx,sl) = val
                      s%dday(idx,sl) = dd
                      call LSTop_set_daily_terms(n, k, gid, dd, nt, kk(1:nt), ww(1:nt))
                   endif
                   comp_pending(idx) = dd
                endif

             case (LSTOP_DAILYMEAN, LSTOP_DAYMEAN, LSTOP_NIGHTMEAN)
                if (solar_ok .or. s%mode.eq.LSTOP_DAILYMEAN) then
                   call window_mean(s, idx, ws, we, ok, val, nt, keys, w)
                   if (ok) then
                      obs_current(c,r) = val
                      call LSTop_set_terms(n, k, gid, nt, keys(1:nt), w(1:nt))
                      if (s%nbr_anom) s%bc_off(idx) = nbr_offset(s, gid, dd, -1)
                   endif
                endif
             end select
          enddo
       enddo
    enddo

    !------------------------------------------------------------------
    ! composite of daily Delta LST
    !------------------------------------------------------------------
    if (s%mode.eq.LSTOP_DLSTCOMP) then
       call LSTop_model_daily(n, k)
       allocate(days(s%comp_days))
       do r = 1, LIS_rc%obs_lnr(k)
          do c = 1, LIS_rc%obs_lnc(k)
             gid = LIS_obs_domain(n,k)%gindex(c,r)
             if (gid.eq.-1) cycle
             idx = c + (r-1)*LIS_rc%obs_lnc(k)
             if (comp_pending(idx).eq.-huge(1)) cycle
             nd = 0
             val = 0.0
             do dd = comp_pending(idx) - s%comp_days + 1, comp_pending(idx)
                sl = modulo(dd, s%comp_days) + 1
                if (s%dday(idx,sl).eq.dd .and. s%dval(idx,sl).ne.LIS_rc%udef) then
                   nd = nd + 1
                   days(nd) = dd
                   val = val + s%dval(idx,sl)
                endif
             enddo
             if (nd.ge.max(1, s%comp_min_days)) then
                obs_current(c,r) = val / real(nd)
                call LSTop_set_composite_days(n, k, gid, nd, days(1:nd))
                ! the shift is linear, so the composite of the shifted daily
                ! values is the composite plus the mean daily shift
                if (s%nbr_anom) then
                   s%bc_off(idx) = 0.0
                   do i = 1, nd
                      v1 = nbr_offset(s, gid, days(i), -1)
                      if (v1.eq.LIS_rc%udef) then
                         s%bc_off(idx) = LIS_rc%udef
                         exit
                      endif
                      s%bc_off(idx) = s%bc_off(idx) + v1 / real(nd)
                   enddo
                endif
             endif
          enddo
       enddo
       deallocate(days)
    endif
    deallocate(keys, w, comp_pending)

    !------------------------------------------------------------------
    ! drop observations without model counterpart (e.g. after restart)
    !------------------------------------------------------------------
    ndrop = 0
    nobs = 0
    do r = 1, LIS_rc%obs_lnr(k)
       do c = 1, LIS_rc%obs_lnc(k)
          gid = LIS_obs_domain(n,k)%gindex(c,r)
          if (gid.eq.-1) cycle
          if (obs_current(c,r).eq.LIS_rc%udef) cycle
          if (obs_current(c,r).lt.s%valid_min .or. obs_current(c,r).gt.s%valid_max) then
             obs_current(c,r) = LIS_rc%udef
             cycle
          endif
          if (.not.LSTop_model_terms_available(n, k, gid)) then
             obs_current(c,r) = LIS_rc%udef
             ndrop = ndrop + 1
          else
             nobs = nobs + 1
          endif
       enddo
    enddo
    if (nobs.gt.0 .or. ndrop.gt.0) then
       write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//': ', nobs, &
            ' observations created, ', ndrop, ' dropped (no model samples)'
    endif

    obs_unscaled = LIS_rc%udef
    do r = 1, LIS_rc%obs_lnr(k)
       do c = 1, LIS_rc%obs_lnc(k)
          gid = LIS_obs_domain(n,k)%gindex(c,r)
          if (gid.ne.-1) obs_unscaled(gid) = obs_current(c,r)
       enddo
    enddo
    fnd = 0
    if (nobs.gt.0) fnd = 1

    !------------------------------------------------------------------
    ! 4. scaling
    !------------------------------------------------------------------
    if (LIS_rc%dascaloption(k).eq."CDF matching" .and. fnd.ne.0) then
       call LIS_rescale_with_CDF_matching(n, k, s%nbins, s%ntimes, &
            s%valid_max, s%valid_min, s%model_xrange, s%obs_xrange, &
            s%model_cdf, s%obs_cdf, obs_current)
    elseif (LIS_rc%dascaloption(k).eq."Normal deviate scaling" .and. fnd.ne.0) then
       call LIS_rescale_with_normal_deviate_scaling(n, k, s%ntimes, &
            s%model_mu, s%model_sigma, s%obs_mu, s%obs_sigma, obs_current)
    elseif (s%nbr_anom .and. fnd.ne.0) then
       ! y* = y - nbr_clim + model_clim, shift set per cell in step 3
       nbc = 0; nbc_undef = 0; nbc_range = 0
       sum_off = 0.0d0
       do r = 1, LIS_rc%obs_lnr(k)
          do c = 1, LIS_rc%obs_lnc(k)
             gid = LIS_obs_domain(n,k)%gindex(c,r)
             if (gid.eq.-1) cycle
             if (obs_current(c,r).eq.LIS_rc%udef) cycle
             idx = c + (r-1)*LIS_rc%obs_lnc(k)
             if (s%bc_off(idx).eq.LIS_rc%udef) then
                obs_current(c,r) = LIS_rc%udef
                nbc_undef = nbc_undef + 1
                cycle
             endif
             val = obs_current(c,r) + s%bc_off(idx)
             if (val.lt.s%valid_min .or. val.gt.s%valid_max) then
                obs_current(c,r) = LIS_rc%udef
                nbc_range = nbc_range + 1
                cycle
             endif
             obs_current(c,r) = val
             nbc = nbc + 1
             sum_off = sum_off + dble(s%bc_off(idx))
          enddo
       enddo
       if (nbc.gt.0) sum_off = sum_off / dble(nbc)
       write(LIS_logunit,*) '[INFO] '//trim(s%prefix)//' Neighbor Anomaly Scaling: ', &
            nbc, ' corrected (mean shift ', real(sum_off), '), ', nbc_undef, &
            ' dropped (undefined climatology), ', nbc_range, ' dropped (out of range)'
    endif

    !------------------------------------------------------------------
    ! 5. observation state
    !------------------------------------------------------------------
    call ESMF_StateGet(OBS_State, "Observation01", varfield, rc=status)
    call LIS_verify(status, 'Error: StateGet Observation01')
    call ESMF_FieldGet(varfield, localDE=0, farrayPtr=obsl, rc=status)
    call LIS_verify(status, 'Error: FieldGet')

    obsl = LIS_rc%udef
    do r = 1, LIS_rc%obs_lnr(k)
       do c = 1, LIS_rc%obs_lnc(k)
          gid = LIS_obs_domain(n,k)%gindex(c,r)
          if (gid.ne.-1) obsl(gid) = obs_current(c,r)
       enddo
    enddo

    call lsmdaqcobsstate(trim(LIS_rc%lsm)//"+"//trim(s%obsid)//char(0), n, k, OBS_State)
    call LIS_checkForValidObs(n, k, obsl, fnd, obs_current)

    data_upd_flag_local = (fnd.ne.0)
    data_upd_flag = .false.
#if (defined SPMD)
    call MPI_ALLGATHER(data_upd_flag_local, 1, MPI_LOGICAL, data_upd_flag(:), &
         1, MPI_LOGICAL, LIS_mpi_comm, status)
#else
    data_upd_flag(1) = data_upd_flag_local
#endif
    data_upd = any(data_upd_flag)

    if (data_upd) then
       do t = 1, LIS_rc%obs_ngrid(k)
          gidarr(t) = t
          if (obsl(t).ne.LIS_rc%udef) then
             assimflag(t) = 1
          else
             assimflag(t) = 0
          endif
       enddo

       call ESMF_AttributeSet(OBS_State, "Data Update Status", .true., rc=status)
       call LIS_verify(status)

       if (LIS_rc%obs_ngrid(k).gt.0) then
          call ESMF_AttributeSet(varfield, "Grid Number", gidarr, &
               itemCount=LIS_rc%obs_ngrid(k), rc=status)
          call LIS_verify(status)
          call ESMF_AttributeSet(varfield, "Assimilation Flag", assimflag, &
               itemCount=LIS_rc%obs_ngrid(k), rc=status)
          call LIS_verify(status)
          call ESMF_AttributeSet(varfield, "Unscaled Obs", obs_unscaled, &
               itemCount=LIS_rc%obs_ngrid(k), rc=status)
          call LIS_verify(status, 'Error in setting Unscaled Obs attribute')
       endif

       if (LIS_rc%dascaloption(k).ne."none" .and. s%useSsdevScal.eq.1 .and. &
            trim(LIS_rc%perturb_obs(k)).ne."none" .and. allocated(s%obs_sigma)) then
          call ESMF_StateGet(OBS_Pert_State, "Observation01", pertfield, rc=status)
          call LIS_verify(status, 'Error: StateGet Observation01')
          if (s%ntimes.eq.12) then
             timeidx = LIS_rc%mo
          else
             timeidx = 1
          endif
          do t = 1, LIS_rc%obs_ngrid(k)
             if (s%obs_sigma(t,timeidx).gt.0 .and. &
                  s%obs_sigma(t,timeidx).ne.LIS_rc%udef .and. &
                  s%model_sigma(t,timeidx).ne.LIS_rc%udef) then
                ssdev(t) = s%ssdev_inp * s%model_sigma(t,timeidx) / s%obs_sigma(t,timeidx)
                if (ssdev(t).lt.0.01) ssdev(t) = 0.01
             else
                ssdev(t) = s%ssdev_inp
             endif
          enddo
          if (LIS_rc%obs_ngrid(k).gt.0) then
             call ESMF_AttributeSet(pertfield, "Standard Deviation", ssdev, &
                  itemCount=LIS_rc%obs_ngrid(k), rc=status)
             call LIS_verify(status)
          endif
       endif
    else
       call ESMF_AttributeSet(OBS_State, "Data Update Status", .false., rc=status)
       call LIS_verify(status)
    endif

    end associate
    p = 0
  end subroutine read_GOESLST

!BOP
! !ROUTINE: write_GOESLSTobs
! \label{write_GOESLSTobs}
!
! !INTERFACE:
  subroutine write_GOESLSTobs(n, k, OBS_State)
! !USES:
    use LIS_coreMod
    use LIS_logMod
    use LIS_fileIOMod
    use LIS_historyMod
    use LIS_DAobservationsMod, only : LIS_writevar_gridded_obs
    implicit none
    integer, intent(in) :: n
    integer, intent(in) :: k
    type(ESMF_State)    :: OBS_State
!
! !DESCRIPTION:
!  Writes the (rescaled) observations to DAOBS/YYYYMM/LISDAOBS_<time>.a<k>.d<n>.1gs4r
!EOP
    type(ESMF_Field)    :: obsField
    logical             :: data_update
    real, pointer       :: observations(:)
    character*200       :: obsname
    character(len=12)   :: cdate1
    character(len=10)   :: cda, cdn
    integer             :: ftn, status

    call ESMF_AttributeGet(OBS_State, "Data Update Status", data_update, rc=status)
    call LIS_verify(status)

    if (data_update) then
       call ESMF_StateGet(OBS_State, "Observation01", obsField, rc=status)
       call LIS_verify(status)
       call ESMF_FieldGet(obsField, localDE=0, farrayPtr=observations, rc=status)
       call LIS_verify(status)

       if (LIS_masterproc) then
          write(unit=cdate1, fmt='(i4.4, i2.2, i2.2, i2.2, i2.2)') &
               LIS_rc%yr, LIS_rc%mo, LIS_rc%da, LIS_rc%hr, LIS_rc%mn
          write(unit=cda, fmt='(a2,i2.2)') '.a', k
          write(unit=cdn, fmt='(a2,i2.2)') '.d', n
          obsname = trim(LIS_rc%odir)//'/DAOBS/'//cdate1(1:6)//&
               '/LISDAOBS_'//cdate1//trim(cda)//trim(cdn)//'.1gs4r'
          ftn = LIS_getNextUnitNumber()
          call LIS_create_output_directory('DAOBS')
          open(ftn, file=trim(obsname), form='unformatted')
       endif

       call LIS_writevar_gridded_obs(ftn, n, k, observations)

       if (LIS_masterproc) then
          call LIS_releaseUnitNumber(ftn)
       endif
    endif
  end subroutine write_GOESLSTobs

end module GOESLST_Mod
