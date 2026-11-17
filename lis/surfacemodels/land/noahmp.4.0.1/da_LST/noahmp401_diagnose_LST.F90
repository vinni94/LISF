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
! !ROUTINE: noahmp401_diagnose_LST
! \label{noahmp401_diagnose_LST}
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation
!
! !INTERFACE:
subroutine noahmp401_diagnose_LST(n)
! !USES:
  use LIS_coreMod, only : LIS_rc
  use LIS_LSTobsOpMod, only : LSTop_model_sample_due, LSTop_model_store
  use noahmp401_lsmMod

  implicit none
! !ARGUMENTS:
  integer, intent(in) :: n
!
! !DESCRIPTION:
!  Stores the Noah-MP radiometric surface temperature (trad) once per hour
!  (at the configured sampling minute) for every LST observation set, so
!  that aggregated LST observations (e.g. morning LST rise) can be compared
!  with the model at the same hours. Called by the GOES LST reader every
!  time step.
!EOP
  integer :: k, t
  real    :: trad(LIS_rc%npatch(n,LIS_rc%lsm_index))

  do k = 1, LIS_rc%ndas
     if (LSTop_model_sample_due(n,k)) then
        do t = 1, LIS_rc%npatch(n,LIS_rc%lsm_index)
           trad(t) = noahmp401_struc(n)%noahmp401(t)%trad
        enddo
        call LSTop_model_store(n, k, trad)
     endif
  enddo

end subroutine noahmp401_diagnose_LST
