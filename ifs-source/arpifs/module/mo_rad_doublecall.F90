! (C) Copyright 2026- KNMI.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
MODULE MO_RAD_DOUBLECALL

! ╭────────────────────────────────────────────────────────────────────────────╮
! │ Purpose :                                                                  │
! │ -------                                                                    │
! │   Double call of the radiation scheme: in RADINTG, RADIATION_SCHEME is     │
! │   called a second time with all aerosol set to zero. The net fluxes at    │
! │   the top of the atmosphere (TOA) and at the surface of this second call  │
! │   are accumulated in extra 2D fields (SD_X2), in the same way as the      │
! │   standard accumulated radiative fluxes: shortwave fluxes are kept as     │
! │   transmissivities at the radiation time step and multiplied by the       │
! │   incoming solar flux of the current time step; longwave fluxes are kept  │
! │   constant between two calls to the radiation scheme. The model itself    │
! │   only uses the first call (with aerosol), whose fluxes are in the        │
! │   standard output fields (TSR, TTR, TSRC, TTRC, SSR, STR, SSRC, STRC).    │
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
! │   The NDC_RAD=8 fields are the LAST 8 extra 2D fields (SD_X2), i.e. the    │
! │   fields NVXTR2-7 ... NVXTR2 (namelist NAMDPHY). GRIB codes and names      │
! │   are set with NVEXTR2GB and CVEXTR2 (namelist NAMPHYDS).                   │
! │      1 TOA net SW,                no aerosol                               │
! │      2 TOA net LW,                no aerosol                               │
! │      3 TOA net SW, clear sky,     no aerosol                               │
! │      4 TOA net LW, clear sky,     no aerosol                               │
! │      5 surface net SW,            no aerosol                               │
! │      6 surface net LW,            no aerosol                               │
! │      7 surface net SW, clear sky, no aerosol                               │
! │      8 surface net LW, clear sky, no aerosol                               │
! │   Fluxes are net downward (positive into the Earth system), as TSR/TTR.    │
! │                                                                            │
! │ Interface :                                                                │
! │ ---------                                                                  │
! │   RAD_DOUBLECALL_SETUP  from RADINTG, before the radiation loop (checks    │
! │                         and allocation, done once)                         │
! │   RAD_DOUBLECALL_STORE  from RADINTG, output loop (fluxes on model grid)   │
! │   RAD_DOUBLECALL_ACCUM  from CALLPAR, every time step after RADFLUX_LAYER  │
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
! in this order (see above). In RADINTG they are the fields
! IDCALL ... IDCALL+NDC_RAD-1 of the radiation buffer.
INTEGER(KIND=JPIM), PARAMETER :: NDC_RAD = 8

! Shortwave fields (kept as transmissivity)
LOGICAL, PARAMETER :: LDC_SW(NDC_RAD) = (/ &
 & .TRUE., .FALSE., .TRUE., .FALSE., .TRUE., .FALSE., .TRUE., .FALSE. /)

! Short names, for the printout
CHARACTER(LEN=10), PARAMETER :: CDC_NAME(NDC_RAD) = (/ &
 & 'TSR_NOAER ', 'TTR_NOAER ', 'TSRC_NOAER', 'TTRC_NOAER', &
 & 'SSR_NOAER ', 'STR_NOAER ', 'SSRC_NOAER', 'STRC_NOAER' /)

! The fields are the extra 2D fields NDC_X2OFF+1 ... NDC_X2OFF+NDC_RAD
INTEGER(KIND=JPIM) :: NDC_X2OFF = 0

! SW transmissivity / LW net flux (W m-2) without aerosol at the last
! radiation time step, on the model grid: (NPROMA, NDC_RAD, NGPBLKS)
REAL(KIND=JPRB), ALLOCATABLE :: RDC_RAD(:,:,:)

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
  CALL ABOR1('RAD_DOUBLECALL_SETUP: LEXTRAFIELDS uses extra 2D fields 1-6, set NVXTR2 >= 14')
ENDIF

ALLOCATE(RDC_RAD(KPROMA, NDC_RAD, KGPBLKS))
RDC_RAD(:,:,:) = 0.0_JPRB

WRITE(UNIT=KULOUT,FMT='(A)') ' LRAD_DOUBLECALL: radiation called a second time without aerosol,'
WRITE(UNIT=KULOUT,FMT='(A)') ' accumulated net fluxes without aerosol (J m-2) in the extra 2D fields:'
DO JF = 1, NDC_RAD
  WRITE(UNIT=KULOUT,FMT='(''   extra 2D field '',I3,'' : '',A)') NDC_X2OFF+JF, CDC_NAME(JF)
ENDDO

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE RAD_DOUBLECALL_SETUP

!=============================================================================
SUBROUTINE RAD_DOUBLECALL_STORE(KGLOBEG, KIL, KPROMA, PRII0, PAMU0, PFLX)

! Store the net fluxes without aerosol of one block of the output loop of
! RADINTG (model grid): SW divided by the TOA incident solar flux of the
! radiation call (transmissivity, as PTRSO), LW unchanged (as PEMTD).
! KGLOBEG is the index of the first point of the block on the model grid;
! the data are stored in NPROMA blocks as used by the physics.

INTEGER(KIND=JPIM), INTENT(IN) :: KGLOBEG          ! first grid point of the block
INTEGER(KIND=JPIM), INTENT(IN) :: KIL              ! number of points in the block
INTEGER(KIND=JPIM), INTENT(IN) :: KPROMA           ! NPROMA
REAL(KIND=JPRB),    INTENT(IN) :: PRII0            ! solar constant (ZRII0 in RADINTG)
REAL(KIND=JPRB),    INTENT(IN) :: PAMU0(:)         ! cosine of solar zenith angle (KIL)
REAL(KIND=JPRB),    INTENT(IN) :: PFLX(:,:)        ! net fluxes (KIL, NDC_RAD), W m-2

INTEGER(KIND=JPIM) :: JL, JF, IGLO, IBL, IJL
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_STORE',0,ZHOOK_HANDLE)

DO JL = 1, KIL
  IGLO = KGLOBEG + JL - 1
  IBL  = (IGLO-1)/KPROMA + 1
  IJL  = IGLO - (IBL-1)*KPROMA
  DO JF = 1, NDC_RAD
    IF (LDC_SW(JF)) THEN
      RDC_RAD(IJL,JF,IBL) = MAX(0.0_JPRB, MIN(1.0_JPRB, PFLX(JL,JF)/(PRII0*PAMU0(JL))))
    ELSE
      RDC_RAD(IJL,JF,IBL) = PFLX(JL,JF)
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_STORE',1,ZHOOK_HANDLE)

END SUBROUTINE RAD_DOUBLECALL_STORE

!=============================================================================
SUBROUTINE RAD_DOUBLECALL_ACCUM(KIDIA, KFDIA, KBL, PTSPHY, PINCSR, PSD_X2)

! Accumulate the net fluxes without aerosol in the extra 2D fields, every
! time step, in the same way as the standard accumulated fluxes: the SW
! fluxes are the transmissivity of the last radiation call times the TOA
! incident solar flux of the current time step (PINCSR, as in RADHEATN); the
! LW fluxes are those of the last radiation call.

INTEGER(KIND=JPIM), INTENT(IN)    :: KIDIA, KFDIA
INTEGER(KIND=JPIM), INTENT(IN)    :: KBL             ! NPROMA block index
REAL(KIND=JPRB),    INTENT(IN)    :: PTSPHY          ! physics time step (s)
REAL(KIND=JPRB),    INTENT(IN)    :: PINCSR(:)       ! TOA incident solar flux (W m-2)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSD_X2(:,:)     ! extra 2D fields

INTEGER(KIND=JPIM) :: JL, JF, IFLD
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! Nothing to accumulate before the first call to the radiation scheme
IF (.NOT. ALLOCATED(RDC_RAD)) RETURN

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_ACCUM',0,ZHOOK_HANDLE)

DO JF = 1, NDC_RAD
  IFLD = NDC_X2OFF + JF
  IF (LDC_SW(JF)) THEN
    DO JL = KIDIA, KFDIA
      PSD_X2(JL,IFLD) = PSD_X2(JL,IFLD) + PINCSR(JL)*RDC_RAD(JL,JF,KBL)*PTSPHY
    ENDDO
  ELSE
    DO JL = KIDIA, KFDIA
      PSD_X2(JL,IFLD) = PSD_X2(JL,IFLD) + RDC_RAD(JL,JF,KBL)*PTSPHY
    ENDDO
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('MO_RAD_DOUBLECALL:RAD_DOUBLECALL_ACCUM',1,ZHOOK_HANDLE)

END SUBROUTINE RAD_DOUBLECALL_ACCUM

END MODULE MO_RAD_DOUBLECALL
