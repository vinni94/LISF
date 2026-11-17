!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.5
!
! Copyright (c) 2024 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
!BOP
! !ROUTINE: noahmp401_qc_LSTobs
! \label{noahmp401_qc_LSTobs}
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation
!
! !INTERFACE:
subroutine noahmp401_qc_LSTobs(n, k, OBS_State)
! !USES:
  use ESMF
  use LIS_coreMod
  use LIS_logMod,  only : LIS_verify
  use LIS_constantsMod, only : LIS_CONST_TKFRZ
  use LIS_DAobservationsMod
  use noahmp401_lsmMod

  implicit none
! !ARGUMENTS:
  integer, intent(in)      :: n
  integer, intent(in)      :: k
  type(ESMF_State)         :: OBS_State
!
! !DESCRIPTION:
!  Model based screening of LST / Delta LST observations: observations are
!  rejected where the model (ensemble mean) has snow, frozen ground or
!  canopy/ground temperature below freezing, or rainfall in the current
!  time step (same thresholds as the Noah-MP soil moisture DA).
!EOP
  type(ESMF_Field)         :: obsField
  real, pointer            :: lstobs(:)
  integer                  :: t, status
  real                     :: stc1(LIS_rc%npatch(n,LIS_rc%lsm_index))
  real                     :: rainf_obs(LIS_rc%obs_ngrid(k))
  real                     :: sneqv_obs(LIS_rc%obs_ngrid(k))
  real                     :: sca_obs(LIS_rc%obs_ngrid(k))
  real                     :: tg_obs(LIS_rc%obs_ngrid(k))
  real                     :: stc1_obs(LIS_rc%obs_ngrid(k))

  call ESMF_StateGet(OBS_State, "Observation01", obsField, rc=status)
  call LIS_verify(status, "ESMF_StateGet failed in noahmp401_qc_LSTobs")
  call ESMF_FieldGet(obsField, localDE=0, farrayPtr=lstobs, rc=status)
  call LIS_verify(status, "ESMF_FieldGet failed in noahmp401_qc_LSTobs")

  do t = 1, LIS_rc%npatch(n,LIS_rc%lsm_index)
     stc1(t) = noahmp401_struc(n)%noahmp401(t)%tslb(1)
  enddo

  call LIS_convertPatchSpaceToObsSpace(n, k, LIS_rc%lsm_index, &
       noahmp401_struc(n)%noahmp401(:)%prcp, rainf_obs)
  call LIS_convertPatchSpaceToObsSpace(n, k, LIS_rc%lsm_index, &
       noahmp401_struc(n)%noahmp401(:)%sneqv, sneqv_obs)
  call LIS_convertPatchSpaceToObsSpace(n, k, LIS_rc%lsm_index, &
       noahmp401_struc(n)%noahmp401(:)%snowc, sca_obs)
  call LIS_convertPatchSpaceToObsSpace(n, k, LIS_rc%lsm_index, &
       noahmp401_struc(n)%noahmp401(:)%tg, tg_obs)
  call LIS_convertPatchSpaceToObsSpace(n, k, LIS_rc%lsm_index, &
       stc1, stc1_obs)

  do t = 1, LIS_rc%obs_ngrid(k)
     if (lstobs(t).ne.LIS_rc%udef) then
        if (rainf_obs(t).gt.3E-6) then
           lstobs(t) = LIS_rc%udef
        elseif (sneqv_obs(t).gt.0.001) then
           lstobs(t) = LIS_rc%udef
        elseif (sca_obs(t).gt.0.0001) then
           lstobs(t) = LIS_rc%udef
        elseif (stc1_obs(t).le.LIS_CONST_TKFRZ) then
           lstobs(t) = LIS_rc%udef
        elseif (tg_obs(t).le.LIS_CONST_TKFRZ) then
           lstobs(t) = LIS_rc%udef
        endif
     endif
  enddo

end subroutine noahmp401_qc_LSTobs
