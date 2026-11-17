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
! !ROUTINE: noahmp401_getLSTpred
! \label{noahmp401_getLSTpred}
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation
!
! !INTERFACE:
subroutine noahmp401_getLSTpred(n, k, obs_pred)
! !USES:
  use LIS_coreMod, only : LIS_rc
  use LIS_LSTobsOpMod, only : LSTop_model_pred

  implicit none
! !ARGUMENTS:
  integer, intent(in) :: n
  integer, intent(in) :: k
  real                :: obs_pred(LIS_rc%obs_ngrid(k),LIS_rc%nensem(n))
!
! !DESCRIPTION:
!  Model equivalent of the (aggregated) LST observation: the weighted sum
!  of the buffered hourly Noah-MP trad samples, using the same hours and
!  weights as the observation (absolute LST, means, snapshot, morning LST
!  rise or its multi-day composite).
!EOP

  call LSTop_model_pred(n, k, obs_pred)

end subroutine noahmp401_getLSTpred
