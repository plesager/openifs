!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!>
!! \filename 
!! mo_advection.f90
!!
!! \belongs_to
!!  HAMMOZ
!!
!!  SPDX-License-Identifier: BSD-3-Clause
!! Copyright (c) 2021 hammoz
!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE mo_advection

  IMPLICIT NONE

  PUBLIC

  INTEGER, PARAMETER :: no_advection    = 0
  INTEGER :: iadvec
  !INTEGER :: tpcore
  INTEGER, PARAMETER :: tpcore = 3 !from ECHAM
  
END MODULE mo_advection
