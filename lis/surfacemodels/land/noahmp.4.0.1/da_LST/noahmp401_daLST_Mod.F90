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
! !MODULE: noahmp401_daLST_Mod
!
! !DESCRIPTION:
!  Initialization of Noah-MP 4.0.1 land surface temperature data
!  assimilation:
!   - noahmp401_daLST_init  : absolute LST ("GOES LST"); the state vector
!                             consists of skin/canopy/soil temperatures
!   - noahmp401_dadLST_init : morning LST rise ("GOES dLST"); the state
!                             vector is soil moisture (da_soilm routines)
!  Both register the LSM with the LST observation operator
!  (LIS_LSTobsOpMod), which buffers hourly samples of the Noah-MP
!  radiometric surface temperature (trad).
!
! !REVISION HISTORY:
!  17 Nov 2026: Vinayak Huggannavar; initial implementation
!
!EOP
module noahmp401_daLST_Mod

  use LIS_coreMod, only : LIS_rc
  use LIS_LSTobsOpMod, only : LSTop_model_register

  implicit none

  PRIVATE

  public :: noahmp401_daLST_init
  public :: noahmp401_dadLST_init

contains

  subroutine noahmp401_daLST_init(k)
    integer :: k
    integer :: n
    do n = 1, LIS_rc%nnest
       call LSTop_model_register(n, k)
    enddo
  end subroutine noahmp401_daLST_init

  subroutine noahmp401_dadLST_init(k)
    use noahmp401_dasoilm_Mod, only : noahmp401_dasoilm_init
    integer :: k
    integer :: n
    call noahmp401_dasoilm_init(k)
    do n = 1, LIS_rc%nnest
       call LSTop_model_register(n, k)
    enddo
  end subroutine noahmp401_dadLST_init

end module noahmp401_daLST_Mod
