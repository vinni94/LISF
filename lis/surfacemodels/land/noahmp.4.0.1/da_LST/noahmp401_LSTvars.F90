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
!
! !DESCRIPTION:
!  State vector routines for absolute LST assimilation into Noah-MP 4.0.1
!  ("GOES LST" observation set). The state vector consists of the four
!  temperatures that control the radiometric surface temperature:
!
!     "Ground Temperature"          noahmp401(t)%tg
!     "Vegetation Temperature"      noahmp401(t)%tv
!     "Canopy Air Temperature"      noahmp401(t)%tah
!     "Soil Temperature Layer 1"    noahmp401(t)%tslb(1)
!
!  These names (in this order) must be listed in the DA state attributes
!  file, with physically sensible Min/Max values (e.g. 200 and 350 K).
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation
!
!EOP

module noahmp401_LSTvars_names
  implicit none
  integer, parameter :: NLSTVARS = 4
  character(len=40), parameter :: lstvar_names(NLSTVARS) = (/ &
       "Ground Temperature                      ", &
       "Vegetation Temperature                  ", &
       "Canopy Air Temperature                  ", &
       "Soil Temperature Layer 1                " /)
contains
  subroutine get_lstvar_ptr(State, i, ptr, routine)
    use ESMF
    use LIS_logMod, only : LIS_verify
    type(ESMF_State)          :: State
    integer, intent(in)       :: i
    real, pointer             :: ptr(:)
    character(len=*), intent(in) :: routine
    type(ESMF_Field)          :: fld
    integer                   :: status
    call ESMF_StateGet(State, trim(lstvar_names(i)), fld, rc=status)
    call LIS_verify(status, 'ESMF_StateGet failed for '//trim(lstvar_names(i))//&
         ' in '//routine)
    call ESMF_FieldGet(fld, localDE=0, farrayPtr=ptr, rc=status)
    call LIS_verify(status, 'ESMF_FieldGet failed for '//trim(lstvar_names(i))//&
         ' in '//routine)
  end subroutine get_lstvar_ptr
end module noahmp401_LSTvars_names

subroutine noahmp401_getLSTvars(n, LSM_State)
  use ESMF
  use LIS_coreMod, only : LIS_rc
  use noahmp401_lsmMod
  use noahmp401_LSTvars_names
  implicit none
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
  real, pointer          :: v1(:), v2(:), v3(:), v4(:)
  integer                :: t

  call get_lstvar_ptr(LSM_State, 1, v1, 'noahmp401_getLSTvars')
  call get_lstvar_ptr(LSM_State, 2, v2, 'noahmp401_getLSTvars')
  call get_lstvar_ptr(LSM_State, 3, v3, 'noahmp401_getLSTvars')
  call get_lstvar_ptr(LSM_State, 4, v4, 'noahmp401_getLSTvars')
  do t = 1, LIS_rc%npatch(n,LIS_rc%lsm_index)
     v1(t) = noahmp401_struc(n)%noahmp401(t)%tg
     v2(t) = noahmp401_struc(n)%noahmp401(t)%tv
     v3(t) = noahmp401_struc(n)%noahmp401(t)%tah
     v4(t) = noahmp401_struc(n)%noahmp401(t)%tslb(1)
  enddo
end subroutine noahmp401_getLSTvars

subroutine noahmp401_setLSTvars(n, LSM_State)
  use ESMF
  use LIS_coreMod, only : LIS_rc
  use noahmp401_lsmMod
  use noahmp401_LSTvars_names
  implicit none
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
  real, pointer          :: v1(:), v2(:), v3(:), v4(:)
  integer                :: t

  call get_lstvar_ptr(LSM_State, 1, v1, 'noahmp401_setLSTvars')
  call get_lstvar_ptr(LSM_State, 2, v2, 'noahmp401_setLSTvars')
  call get_lstvar_ptr(LSM_State, 3, v3, 'noahmp401_setLSTvars')
  call get_lstvar_ptr(LSM_State, 4, v4, 'noahmp401_setLSTvars')
  do t = 1, LIS_rc%npatch(n,LIS_rc%lsm_index)
     noahmp401_struc(n)%noahmp401(t)%tg      = v1(t)
     noahmp401_struc(n)%noahmp401(t)%tv      = v2(t)
     noahmp401_struc(n)%noahmp401(t)%tah     = v3(t)
     noahmp401_struc(n)%noahmp401(t)%tslb(1) = v4(t)
  enddo
end subroutine noahmp401_setLSTvars

subroutine noahmp401_qcLST(n, LSM_State)
  use ESMF
  use LIS_coreMod, only : LIS_rc
  use LIS_logMod,  only : LIS_verify
  use noahmp401_LSTvars_names
  implicit none
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
  type(ESMF_Field)       :: fld
  real, pointer          :: v(:)
  real                   :: vmax, vmin
  integer                :: i, t, status

  do i = 1, NLSTVARS
     call ESMF_StateGet(LSM_State, trim(lstvar_names(i)), fld, rc=status)
     call LIS_verify(status, 'ESMF_StateGet failed in noahmp401_qcLST')
     call ESMF_FieldGet(fld, localDE=0, farrayPtr=v, rc=status)
     call LIS_verify(status, 'ESMF_FieldGet failed in noahmp401_qcLST')
     call ESMF_AttributeGet(fld, "Max Value", vmax, rc=status)
     call LIS_verify(status, 'Max Value missing in noahmp401_qcLST')
     call ESMF_AttributeGet(fld, "Min Value", vmin, rc=status)
     call LIS_verify(status, 'Min Value missing in noahmp401_qcLST')
     do t = 1, LIS_rc%npatch(n,LIS_rc%lsm_index)
        if (v(t).gt.vmax) v(t) = vmax
        if (v(t).lt.vmin) v(t) = vmin
     enddo
  enddo
end subroutine noahmp401_qcLST

subroutine noahmp401_updateLSTvars(n, LSM_State, LSM_Incr_State)
  use ESMF
  use LIS_coreMod, only : LIS_rc
  use noahmp401_LSTvars_names
  implicit none
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
  type(ESMF_State)       :: LSM_Incr_State
  real, pointer          :: v(:), dv(:)
  integer                :: i, t

  do i = 1, NLSTVARS
     call get_lstvar_ptr(LSM_State, i, v, 'noahmp401_updateLSTvars')
     call get_lstvar_ptr(LSM_Incr_State, i, dv, 'noahmp401_updateLSTvars')
     do t = 1, LIS_rc%npatch(n,LIS_rc%lsm_index)
        v(t) = v(t) + dv(t)
     enddo
  enddo
end subroutine noahmp401_updateLSTvars

subroutine noahmp401_scale_LST(n, LSM_State)
  use ESMF
  implicit none
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
end subroutine noahmp401_scale_LST

subroutine noahmp401_descale_LST(n, LSM_State, LSM_Incr_State)
  use ESMF
  implicit none
  integer, intent(in)    :: n
  type(ESMF_State)       :: LSM_State
  type(ESMF_State)       :: LSM_Incr_State
end subroutine noahmp401_descale_LST
