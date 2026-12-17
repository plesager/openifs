! (C) Copyright 2026- KNMI.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
MODULE MO_RAD_DOUBLECALL

! ╭────────────────────────────────────────────────────────────────────────────╮
! │ Purpose :                                                                  │
! │ -------                                                                    │
! │   Double call of the radiation scheme: in RADINTG, RADIATION_SCHEME is     │
! │   called a second time with all aerosol set to zero. The net fluxes at    │
! │   the top of the atmosphere (TOA) and at the surface, and the surface     │
! │   downward fluxes, of this second call are accumulated in extra 2D fields │
! │   (SD_X2), in the same way as the standard accumulated radiative fluxes,  │
! │   with the same corrections: local surface albedo (RADINTG), solar zenith │
! │   angle, Manners update and surface scaling, and longwave skin            │
! │   temperature update (RADHEATN), each applied with the increment of the   │
! │   first call, next to the first call's correction.                        │
! │   The model itself only uses the first call (with aerosol), whose fluxes  │
! │   are in the standard output fields (TSR, TTR, TSRC, TTRC, SSR, STR,      │
! │   SSRC, STRC, SSRD, STRD, SSRDC, STRDC).                                  │
! │   The difference gives the instantaneous radiative effect of the aerosol  │
! │   (aerosol-radiation interaction only: clouds and cloud droplet radii are │
! │   the same in both calls).                                                │
! │                                                                            │
! │ Switch :                                                                   │
! │ ------                                                                     │
! │   LRAD_DOUBLECALL (namelist NAERAD), default .FALSE.                       │
! │                                                                            │
! │ Output fields (accumulated from the start of the run, J m-2) :             │
! │ ------------                                                               │
! │   The NDC_RAD=12 fields are the LAST 12 extra 2D fields (SD_X2), i.e. the  │
! │   fields NVXTR2-11 ... NVXTR2 (namelist NAMDPHY). GRIB codes and names     │
! │   are set with NVEXTR2GB and CVEXTR2 (namelist NAMPHYDS).                   │
! │      1 TOA net SW,                no aerosol                               │
! │      2 TOA net LW,                no aerosol                               │
! │      3 TOA net SW, clear sky,     no aerosol                               │
! │      4 TOA net LW, clear sky,     no aerosol                               │
! │      5 surface net SW,            no aerosol                               │
! │      6 surface net LW,            no aerosol                               │
! │      7 surface net SW, clear sky, no aerosol                               │
! │      8 surface net LW, clear sky, no aerosol                               │
! │      9 surface downward SW,            no aerosol (as SSRD)                │
! │     10 surface downward LW,            no aerosol (as STRD)                │
! │     11 surface downward SW, clear sky, no aerosol (as SSRDC)               │
! │     12 surface downward LW, clear sky, no aerosol (as STRDC)               │
! │   Net fluxes are net downward (positive into the Earth system), as        │
! │   TSR/TTR. Upward surface fluxes are downward minus net.                  │
! │                                                                            │
! │ Interface :                                                                │
! │ ---------                                                                  │
! │   RAD_DOUBLECALL_SETUP  from RADINTG, before the radiation loop (checks    │
! │                         and allocation, done once)                         │
! │   The fluxes are handled next to those of the first call: stored in       │
! │   RDC_RAD in RADINTG (with PTRSO/PEMTD), updated every time step in       │
! │   RADHEATN (with PFRSO/PFRTH) and accumulated in RADFLUX_LAYER.           │
! │                                                                            │
! │ Author :                                                                   │
! │ -------                                                                    │
! │   2026-12, KNMI                                                            │
! ╰────────────────────────────────────────────────────────────────────────────╯

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK,  ONLY: LHOOK, DR_HOOK, JPHOOK

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Switch (namelist NAERAD)
!     ------------------------------------------------------------------
LOGICAL :: LRAD_DOUBLECALL = .FALSE.

!     ------------------------------------------------------------------
!*    Fields
!     ------------------------------------------------------------------
! Number of fields: TOA and surface net SW, LW, SW clear sky, LW clear sky,
! then surface downward SW, LW, SW clear sky, LW clear sky, in this order
! (see above). In RADINTG they are the fields IDCALL ... IDCALL+NDC_RAD-1 of
! the radiation buffer.
INTEGER(KIND=JPIM), PARAMETER :: NDC_RAD = 12

! Shortwave fields (kept as transmissivity)
LOGICAL, PARAMETER :: LDC_SW(NDC_RAD) = (/ &
 & .TRUE., .FALSE., .TRUE., .FALSE., .TRUE., .FALSE., .TRUE., .FALSE., &
 & .TRUE., .FALSE., .TRUE., .FALSE. /)

! Short names, for the printout
CHARACTER(LEN=11), PARAMETER :: CDC_NAME(NDC_RAD) = (/ &
 & 'TSR_NOAER  ', 'TTR_NOAER  ', 'TSRC_NOAER ', 'TTRC_NOAER ', &
 & 'SSR_NOAER  ', 'STR_NOAER  ', 'SSRC_NOAER ', 'STRC_NOAER ', &
 & 'SSRD_NOAER ', 'STRD_NOAER ', 'SSRDC_NOAER', 'STRDC_NOAER' /)

! The fields are the extra 2D fields NDC_X2OFF+1 ... NDC_X2OFF+NDC_RAD
INTEGER(KIND=JPIM) :: NDC_X2OFF = 0

! SW transmissivity / LW net flux (W m-2) without aerosol at the last
! radiation time step, on the model grid, stored in RADINTG next to PTRSO and
! PEMTD: (NPROMA*NGPBLKS, NDC_RAD), indexed by the grid point (as PTRSO)
REAL(KIND=JPRB), ALLOCATABLE :: RDC_RAD(:,:)

CONTAINS

!=============================================================================
SUBROUTINE RAD_DOUBLECALL_SETUP(KULOUT, KPROMA, KGPBLKS, KVXTR2, LDEXTRAFIELDS, LDPRE2017RAD)

! Checks, allocation and printout. Called from RADINTG before the radiation
! loop (outside OpenMP); does something only the first time.

INTEGER(KIND=JPIM), INTENT(IN) :: KULOUT
INTEGER(KIND=JPIM), INTENT(IN) :: KPROMA        ! NPROMA
INTEGER(KIND=JPIM), INTENT(IN) :: KGPBLKS       ! NGPBLKS
INTEGER(KIND=JPIM), INTENT(IN) :: KVXTR2        ! NVXTR2, number of extra 2D fields
LOGICAL,            INTENT(IN) :: LDEXTRAFIELDS ! LEXTRAFIELDS, uses extra 2D fields 1-6
LOGICAL,            INTENT(IN) :: LDPRE2017RAD  ! LUSEPRE2017RAD

INTEGER(KIND=JPIM) :: JF
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (ALLOCATED(RDC_RAD)) RETURN

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_SETUP',0,ZHOOK_HANDLE)

IF (LDPRE2017RAD) THEN
  CALL ABOR1('RAD_DOUBLECALL_SETUP: LRAD_DOUBLECALL is only implemented for ecRad (LUSEPRE2017RAD=.FALSE.)')
ENDIF

! The fields are the last NDC_RAD extra 2D fields
NDC_X2OFF = KVXTR2 - NDC_RAD
IF (NDC_X2OFF < 0) THEN
  WRITE(UNIT=KULOUT,FMT='(A,I3,A,I3)') 'LRAD_DOUBLECALL needs at least ',NDC_RAD, &
       & ' extra 2D fields (NAMDPHY:NVXTR2), NVXTR2 = ',KVXTR2
  CALL ABOR1('RAD_DOUBLECALL_SETUP: NVXTR2 too small')
ENDIF
IF (LDEXTRAFIELDS .AND. NDC_X2OFF < 6) THEN
  CALL ABOR1('RAD_DOUBLECALL_SETUP: LEXTRAFIELDS uses extra 2D fields 1-6, set NVXTR2 >= 18')
ENDIF

ALLOCATE(RDC_RAD(KPROMA*KGPBLKS, NDC_RAD))
RDC_RAD(:,:) = 0.0_JPRB

WRITE(UNIT=KULOUT,FMT='(A)') ' LRAD_DOUBLECALL: radiation called a second time without aerosol,'
WRITE(UNIT=KULOUT,FMT='(A)') ' accumulated fluxes without aerosol (J m-2) in the extra 2D fields:'
DO JF = 1, NDC_RAD
  WRITE(UNIT=KULOUT,FMT='(''   extra 2D field '',I3,'' : '',A)') NDC_X2OFF+JF, CDC_NAME(JF)
ENDDO

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE RAD_DOUBLECALL_SETUP

END MODULE MO_RAD_DOUBLECALL
