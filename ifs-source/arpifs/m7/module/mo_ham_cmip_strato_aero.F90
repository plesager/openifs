! (C) Copyright 2026- FMI.
! (C) Copyright 2026- KNMI.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
MODULE MO_HAM_CMIP_STRATO_AERO

! ╭────────────────────────────────────────────────────────────────────────────╮
! │ Purpose :                                                                  │
! │ -------                                                                    │
! │   CMIP6/CMIP7 stratospheric aerosol forcing for the HAM-M7 aerosol scheme. │
! │   Everything related to the CMIP stratospheric aerosols is collected here: │
! │     - namelist switches (read from NAERAD in SUECRAD)                       │
! │     - dimensions, data type and data (YREAEROSTRAT)                         │
! │     - set-up, initialisation, reading, interpolation and the coupling to   │
! │       the M7 optical properties                                            │
! │                                                                            │
! │ Interface :                                                                │
! │ ---------                                                                  │
! │   CMIP_STRATO_AERO_DEFAULTS  from SUECRAD (before reading NAERAD)           │
! │   CMIP_STRATO_AERO_CHECK     from SUECRAD (after reading NAERAD)            │
! │   CMIP_STRATO_AERO_PRINT     from SUECRAD                                   │
! │   CMIP_STRATO_AERO_INIT      from CNT4, after HAMM7_INIT (as HAM optics);   │
! │                              also reads the data of the first month         │
! │   CMIP_STRATO_AERO_READ      from UPDTIM (new data at each new month)       │
! │   CMIP_STRATO_TROPOPAUSE     from CMIP_STRATO_AERO_PROCESS and from         │
! │                              HAMM7_INTERFACE (stratospheric diagnostics)    │
! │   CMIP_STRATO_AERO_OPTICS    from HAMM7_INTERFACE, on the time step before  │
! │                              radiation, under the same condition as HAM_RAD │
! │                                                                            │
! │ Method :                                                                   │
! │ ------                                                                     │
! │   The CMIP forcing (AOD, AAOD, REFAOD in the SW; AAOD in the LW) is read   │
! │   once per month, interpolated horizontally to the model grid (only when   │
! │   new data have been read, cached per NPROMA block), interpolated in time  │
! │   and set to zero below the tropopause (WMO lapse-rate criterion). Above   │
! │   the tropopause the M7 optical properties (PAER_TAU, PAER_SSA, PAER_ASYM, │
! │   PAER_TAU_LW) are replaced by the CMIP ones; below the tropopause the M7  │
! │   values are kept. The result is passed to ecRad through the M7 path.      │
! │   SSA and asymmetry are returned as plain (not optical-depth weighted)     │
! │   values, following the M7 convention.                                     │
! │                                                                            │
! │ Author :                                                                   │
! │ -------                                                                    │
! │   M.Menegoz for EC-EARTH 2017                                              │
! │   A.Laakso for EC-EARTH4/OIFS 2022, OIFS48 2025 CMIP6 and CMIP7            │
! │                                                                            │
! │ Modifications :                                                            │
! │ -------------                                                              │
! │   2026-11 : collected in one module (from cmip_strato_aero.F90,            │
! │             cmip_strato_aero_interp.F90, cmip_strato_aero_process.F90,     │
! │             yoerad.F90, yoeaerop.F90, model_physics_aerosol_mod.F90,       │
! │             suecrad.F90 and radiation_scheme.F90); computed in             │
! │             HAMM7_INTERFACE and merged into the M7 optical properties.     │
! ╰────────────────────────────────────────────────────────────────────────────╯

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK,  ONLY: LHOOK, DR_HOOK, JPHOOK

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Switches (namelist NAERAD) and flags
!     ------------------------------------------------------------------
! LCMIP_STRATAER_CMIP6 : use CMIP6 stratospheric aerosol forcing
! LCMIP_STRATAER_CMIP7 : use CMIP7 stratospheric aerosol forcing
! LCMIP_STRATAER_BCKGD : use the climatological (background) forcing only
! CCMIP_STRAT_FULL     : file with the time-resolved forcing
! CCMIP_STRAT_FULL_CLIM: file with the climatological forcing (CMIP7)
CHARACTER(LEN=500) :: CCMIP_STRAT_FULL      = ''
CHARACTER(LEN=500) :: CCMIP_STRAT_FULL_CLIM = ''
LOGICAL :: LCMIP_STRATAER_CMIP6 = .FALSE.
LOGICAL :: LCMIP_STRATAER_CMIP7 = .FALSE.
LOGICAL :: LCMIP_STRATAER_BCKGD = .FALSE.

! LCMIP_STRAT_INITDONE  : CMIP_STRATO_AERO_INIT has been called
! LSTRATAERO_UPDATED(:) : per NPROMA block, new data have been read and
!                         need to be interpolated to the model grid
LOGICAL :: LCMIP_STRAT_INITDONE = .FALSE.
LOGICAL, ALLOCATABLE :: LSTRATAERO_UPDATED(:)

!     ------------------------------------------------------------------
!*    Dimensions
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: STRATO_CMIP_NLAT = 36
INTEGER(KIND=JPIM), PARAMETER :: STRATO_CMIP_NSB = 14
INTEGER(KIND=JPIM), PARAMETER :: STRATO_CMIP_NTB = 16
INTEGER(KIND=JPIM), PARAMETER :: STRATO_CMIP_NMONTH = 3
REAL(KIND=JPRB), DIMENSION(STRATO_CMIP_NLAT):: STRATO_CMIP_LAT
REAL(KIND=JPRB), DIMENSION(STRATO_CMIP_NSB) :: STRATO_CMIP_SB
REAL(KIND=JPRB), DIMENSION(STRATO_CMIP_NTB) :: STRATO_CMIP_TB
INTEGER(KIND=JPIM) :: STRATO_CMIP_NALT  = 0
INTEGER(KIND=JPIM) :: STRATO_FIRSTYEAR  = 0
INTEGER(KIND=JPIM) :: STRATO_LASTYEAR   = 0
INTEGER(KIND=JPIM) :: STRATO_CMIP_NTIME = 0

REAL(KIND=JPRB) :: CHECK_SUN_MEAN = -9999._JPRB, CHECK_EARTH_MEAN = -9999._JPRB

!     ------------------------------------------------------------------
!*    Data type and data
!     ------------------------------------------------------------------
TYPE:: TEAEROCMIPSTRAT
   REAL(KIND=JPRB), PUBLIC, ALLOCATABLE, DIMENSION(:) :: STRATO_CMIP_ALT
   REAL(KIND=JPRB), PUBLIC, ALLOCATABLE, DIMENSION(:,:,:,:) :: AOD_SUN, AAOD_SUN, REFAOD_SUN
   REAL(KIND=JPRB), PUBLIC, ALLOCATABLE, DIMENSION(:,:,:,:) :: AAOD_EARTH
   REAL(KIND=JPRB), PUBLIC, ALLOCATABLE, DIMENSION(:,:,:) :: AOD_SUN_MEAN, AAOD_SUN_MEAN, REFAOD_SUN_MEAN
   REAL(KIND=JPRB), PUBLIC, ALLOCATABLE, DIMENSION(:,:,:) :: AAOD_EARTH_MEAN
   ! Stratospheric aerosol optical properties on the model grid (NPROMA blocks)
   REAL(KIND=JPRB), ALLOCATABLE, PUBLIC :: STRAT_AOD(:,:,:,:,:)
   REAL(KIND=JPRB), ALLOCATABLE, PUBLIC :: STRAT_AAOD(:,:,:,:,:)
   REAL(KIND=JPRB), ALLOCATABLE, PUBLIC :: STRAT_REFAOD(:,:,:,:,:)
   REAL(KIND=JPRB), ALLOCATABLE, PUBLIC :: STRAT_AAOD_LW(:,:,:,:,:)
END TYPE TEAEROCMIPSTRAT

TYPE(TEAEROCMIPSTRAT) :: YREAEROSTRAT  !! cmip6 and cmip7 stratospheric aerosols

CONTAINS

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_DEFAULTS

! Default values of the namelist switches. Called from SUECRAD before NAERAD
! is read.

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_DEFAULTS',0,ZHOOK_HANDLE)

LCMIP_STRATAER_BCKGD=.FALSE.
LCMIP_STRATAER_CMIP6=.FALSE.
LCMIP_STRATAER_CMIP7=.FALSE.
CCMIP_STRAT_FULL=''
CCMIP_STRAT_FULL_CLIM=''

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_DEFAULTS',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_AERO_DEFAULTS

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_CHECK(KULOUT, CDAERO_SCHEME, KAEROOPT, KTSW)

! Consistency checks of the namelist switches. Called from SUECRAD after
! NAERAD is read. CMIP stratospheric aerosols are only implemented for
! HAM-M7 with HAM optics (NAEROOPT=2).

INTEGER(KIND=JPIM), INTENT(IN) :: KULOUT
CHARACTER(LEN=*),   INTENT(IN) :: CDAERO_SCHEME
INTEGER(KIND=JPIM), INTENT(IN) :: KAEROOPT
INTEGER(KIND=JPIM), INTENT(IN) :: KTSW

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_CHECK',0,ZHOOK_HANDLE)

IF (LCMIP_STRATAER_CMIP7 .AND. LCMIP_STRATAER_CMIP6) THEN
  WRITE(UNIT=KULOUT,FMT='(A)')&
       & 'Only one of CMIP6 or CMIP7 Stratospheric Aerosols can be used, not both!'
  CALL ABOR1('CMIP_STRATO_AERO_CHECK: ABORT')
ENDIF

IF (LCMIP_STRATAER_CMIP6 .OR. LCMIP_STRATAER_CMIP7) THEN
  IF (TRIM(CDAERO_SCHEME) /= "hamm7") THEN
    WRITE(UNIT=KULOUT,FMT='(A)')&
         & 'CMIP6/CMIP7 Stratospheric Aerosols are only implemented for AERO_SCHEME="hamm7"'
    CALL ABOR1('CMIP_STRATO_AERO_CHECK: ABORT')
  ENDIF
  IF (KAEROOPT /= 2) THEN
    WRITE(UNIT=KULOUT,FMT='(A)')&
         & 'CMIP6/CMIP7 Stratospheric Aerosols require HAM optics (NAEROOPT=2)'
    CALL ABOR1('CMIP_STRATO_AERO_CHECK: ABORT')
  ENDIF
  IF (KTSW /= STRATO_CMIP_NSB) THEN
    WRITE(UNIT=KULOUT,FMT='(A,I3,A,I3)')&
         & 'CMIP6/CMIP7 Stratospheric Aerosols: NTSW = ',KTSW,' /= STRATO_CMIP_NSB = ',STRATO_CMIP_NSB
    CALL ABOR1('CMIP_STRATO_AERO_CHECK: ABORT')
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_CHECK',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_AERO_CHECK

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_PRINT(KULOUT)

! Print the namelist switches. Called from SUECRAD.

INTEGER(KIND=JPIM), INTENT(IN) :: KULOUT

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_PRINT',0,ZHOOK_HANDLE)

! CMIP stratospheric aerosols
WRITE(UNIT=KULOUT,FMT='('' LCMIP_STRATAER_BCKGD = '',L5)') LCMIP_STRATAER_BCKGD
WRITE(UNIT=KULOUT,FMT='('' LCMIP_STRATAER_CMIP6 = '',L5)') LCMIP_STRATAER_CMIP6
WRITE(UNIT=KULOUT,FMT='('' LCMIP_STRATAER_CMIP7 = '',L5)') LCMIP_STRATAER_CMIP7

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_PRINT',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_AERO_PRINT

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_INIT(YDMODEL, KPROMA, KGPBLKS, KLEV)

! Initialisation of the CMIP stratospheric aerosols: allocation of the data
! and of the per-block cache on the model (physics) grid, and the time range
! of the dataset. Called from CNT4 after HAMM7_INIT, i.e. after the HAM
! optics (HAM_RAD_INITIALIZE) are initialised.
! The data of the current month are read here, so that they are available
! independently of the order of the UPDTIM calls in CNT4 (in a restart run
! UPDTIM is called once before HAMM7_INIT).

USE YOMLUN,     ONLY: NULOUT
USE TYPE_MODEL, ONLY: MODEL

TYPE(MODEL),        INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM), INTENT(IN) :: KPROMA   ! NPROMA
INTEGER(KIND=JPIM), INTENT(IN) :: KGPBLKS  ! NGPBLKS
INTEGER(KIND=JPIM), INTENT(IN) :: KLEV     ! NFLEVG

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_INIT',0,ZHOOK_HANDLE)

IF (LCMIP_STRATAER_CMIP6 .OR. LCMIP_STRATAER_CMIP7) THEN

  ASSOCIATE(YDAERSTRAT => YREAEROSTRAT)

  ! Interpolated optical properties, cached per block of the model grid
  ALLOCATE(YDAERSTRAT%STRAT_AOD    (KPROMA, KLEV, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH, KGPBLKS))
  ALLOCATE(YDAERSTRAT%STRAT_AAOD   (KPROMA, KLEV, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH, KGPBLKS))
  ALLOCATE(YDAERSTRAT%STRAT_REFAOD (KPROMA, KLEV, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH, KGPBLKS))
  ALLOCATE(YDAERSTRAT%STRAT_AAOD_LW(KPROMA, KLEV, STRATO_CMIP_NTB, STRATO_CMIP_NMONTH, KGPBLKS))
  YDAERSTRAT%STRAT_AOD(:,:,:,:,:)     = 0.0_JPRB
  YDAERSTRAT%STRAT_AAOD(:,:,:,:,:)    = 0.0_JPRB
  YDAERSTRAT%STRAT_REFAOD(:,:,:,:,:)  = 0.0_JPRB
  YDAERSTRAT%STRAT_AAOD_LW(:,:,:,:,:) = 0.0_JPRB

  ALLOCATE(LSTRATAERO_UPDATED(KGPBLKS))
  LSTRATAERO_UPDATED(:) = .FALSE.

  ! Data as read from file (on the model levels)
  STRATO_CMIP_NALT=KLEV
  ALLOCATE(YDAERSTRAT%STRATO_CMIP_ALT(STRATO_CMIP_NALT))
  ALLOCATE(YDAERSTRAT%AOD_SUN   (STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH))
  ALLOCATE(YDAERSTRAT%AAOD_SUN  (STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH))
  ALLOCATE(YDAERSTRAT%REFAOD_SUN(STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH))
  ALLOCATE(YDAERSTRAT%AAOD_EARTH(STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NTB, STRATO_CMIP_NMONTH))
  ALLOCATE(YDAERSTRAT%AOD_SUN_MEAN   (STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NSB))
  ALLOCATE(YDAERSTRAT%AAOD_SUN_MEAN  (STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NSB))
  ALLOCATE(YDAERSTRAT%REFAOD_SUN_MEAN(STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NSB))
  ALLOCATE(YDAERSTRAT%AAOD_EARTH_MEAN(STRATO_CMIP_NALT, STRATO_CMIP_NLAT, STRATO_CMIP_NTB))
  YDAERSTRAT%AOD_SUN(:,:,:,:)    = 0.0_JPRB
  YDAERSTRAT%AAOD_SUN(:,:,:,:)   = 0.0_JPRB
  YDAERSTRAT%REFAOD_SUN(:,:,:,:) = 0.0_JPRB
  YDAERSTRAT%AAOD_EARTH(:,:,:,:) = 0.0_JPRB

  YDAERSTRAT%AOD_SUN_MEAN=CHECK_SUN_MEAN
  YDAERSTRAT%AAOD_SUN_MEAN=CHECK_SUN_MEAN
  YDAERSTRAT%REFAOD_SUN_MEAN=CHECK_SUN_MEAN
  YDAERSTRAT%AAOD_EARTH_MEAN=CHECK_EARTH_MEAN

  END ASSOCIATE

  IF (LCMIP_STRATAER_CMIP6) THEN
    STRATO_FIRSTYEAR = 1850
    STRATO_LASTYEAR = 2014
    STRATO_CMIP_NTIME = 1980
  ENDIF
  IF (LCMIP_STRATAER_CMIP7) THEN
    STRATO_FIRSTYEAR = 1750
    STRATO_LASTYEAR = 2023
    STRATO_CMIP_NTIME = 3288
  ENDIF

  LCMIP_STRAT_INITDONE = .TRUE.
  WRITE(NULOUT,'(A,I4,A,I4)') 'CMIP_STRATO_AERO_INIT: stratospheric aerosol forcing for the years ', &
       & STRATO_FIRSTYEAR, ' - ', STRATO_LASTYEAR

  ! Read the data of the current month
  CALL CMIP_STRATO_AERO_READ(YDMODEL, YDMODEL%YRML_DYN%YRDYNA)

ENDIF

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_AERO_INIT

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_READ(YDMODEL,YDDYNA)

!     PURPOSE.
!     --------
!     Read stratospheric aerosol from CMIP6/CMIP7

!     INTERFACE.
!     ----------
!     CALL *CMIP_STRATO_AERO_READ* FROM *UPDTIM*

!     AUTHOR.
!     -------
!     M.Ménégoz for EC-EARTH 2017
!     A.Laakso for EC-EARTH4/OIFS 2022
!     A.Laakso for OIFS48 2025 CMIP6 and CMIP7

!     Reading the CMIP stratospheric aerosol dataset.
!     The vertical interpolation of this data is done off-line.

!     Horizontal and time interpolation are done in
!     CMIP_STRATO_AERO_INTERP and CMIP_STRATO_AERO_PROCESS

!     The data is read with a broadcast approach.
!     Forcing in the SW (AOD_SUN, AAOD_SUN, REF_AOD_SUN) and in the LW
!     (AAOD_EARTH)

!     Note: The code has not been tested in longer simulations, especially at the threshold year
!     of historical and future climatological aerosols.
!     Please contact anton.laakso@fmi.fi if you experience any issues.

!     MODIFICATIONS.
!     --------------
!     2026-11 : moved into MO_HAM_CMIP_STRATO_AERO (was CMIP_STRATO_AERO).
!               First called from CMIP_STRATO_AERO_INIT. Returns without
!               reading if called before the initialisation (first UPDTIM
!               call of a restart run); the data are then read in the init.

!---------------------------------------------------------------------

! Modules
USE NETCDF
USE PARKIND1, ONLY: JPIM, JPIB, JPRB, JPRD
USE YOMLUN,   ONLY: NULOUT, NULERR
USE YOMDYNA,  ONLY: TDYNA
USE YOMCT0,   ONLY: LNF
USE YOMCT2,   ONLY: NSTAR2
USE YOMCST,   ONLY: RDAY
USE YOMRIP0,  ONLY: NINDAT
USE YOMMP0,     ONLY: MYPROC
USE MPL_MODULE, ONLY: MPL_BROADCAST
USE TYPE_MODEL, ONLY: MODEL

IMPLICIT NONE

TYPE(MODEL), INTENT(INOUT) :: YDMODEL
TYPE(TDYNA), INTENT(IN)    :: YDDYNA
! Local variables
INTEGER                      :: IUNIT,FORC_MONTH
INTEGER(KIND=JPIM)           :: ILAT, ILEV, ILON, IMONTH,IB, JLEV
INTEGER(KIND=JPIM)           :: ISTADD, IJ0, IM0, IA0, IDAY, IMON, IMODYR, ILMOIS(12)
INTEGER(KIND=JPIB)           :: ITIME, IZT
INTEGER(KIND=JPIM)           :: IYR1, IMV1
INTEGER(KIND=JPIM), SAVE     :: IMONOLD=-999
INTEGER(KIND=JPIM), PARAMETER :: ITAG = 98684
INTEGER(KIND=JPIM), PARAMETER :: RPRC = 1

CHARACTER (LEN=*), PARAMETER :: LAT_NAME='latitude'
CHARACTER (LEN=*), PARAMETER :: ALT_NAME='altitude'
CHARACTER (LEN=*), PARAMETER :: TIME_NAME='month'
CHARACTER (LEN=*), PARAMETER :: SB_NAME='solar_bands'
CHARACTER (LEN=*), PARAMETER :: TB_NAME='terrestrial_bands'
INTEGER :: LAT_VARID, ALT_VARID, TIME_VARID, SB_VARID, TB_VARID, IOS
LOGICAL :: LLOPEN, LLSTRAT, LLOPENC,LLSTRATC

! Triplets of variable for SW and only absorption for LW (because IFS
! is currently not considering aerosol scattering in the LW):

CHARACTER (LEN=*), PARAMETER :: AOD_SUN_NAME='AOD_sun'
INTEGER :: AOD_SUN_VARID
REAL(KIND=JPRB), ALLOCATABLE :: AOD_SUN_ORIG(:,:,:,:)

CHARACTER (LEN=*), PARAMETER :: AAOD_SUN_NAME='AAOD_sun'
INTEGER :: AAOD_SUN_VARID
REAL(KIND=JPRB), ALLOCATABLE :: AAOD_SUN_ORIG(:,:,:,:)

CHARACTER (LEN=*), PARAMETER :: REFAOD_SUN_NAME='REFAOD_sun'
INTEGER :: REFAOD_SUN_VARID
REAL(KIND=JPRB), ALLOCATABLE :: REFAOD_SUN_ORIG(:,:,:,:)

CHARACTER (LEN=*), PARAMETER :: AAOD_EARTH_NAME='AAOD_earth'
INTEGER :: AAOD_EARTH_VARID
REAL(KIND=JPRB), ALLOCATABLE :: AAOD_EARTH_ORIG(:,:,:,:)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! Read the nectdf data with an adequate format and order.
INTEGER, DIMENSION(4) :: START, FINAL, FINAL_LW, FINAL_MEAN, FINAL_LW_MEAN

#include "abor1.intfb.h"
#include "updcal.intfb.h"
#include "fcttim.func.h"

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_READ',0,ZHOOK_HANDLE)

! The data arrays are allocated in CMIP_STRATO_AERO_INIT (called from CNT4
! after HAMM7_INIT), which also does the first read. In a restart run UPDTIM
! is called once before that; nothing is done in that call.
IF (.NOT. LCMIP_STRAT_INITDONE) THEN
  IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_READ',1,ZHOOK_HANDLE)
  RETURN
ENDIF

ASSOCIATE(YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE(NSTADD=>YDRIP%NSTADD, TSTEP=>YDRIP%TSTEP)

ASSOCIATE(YDAERSTRAT => YREAEROSTRAT)

ASSOCIATE(&
  & AOD_SUN=>YDAERSTRAT%AOD_SUN,AAOD_SUN=>YDAERSTRAT%AAOD_SUN,REFAOD_SUN=>YDAERSTRAT%REFAOD_SUN, &
  & AOD_SUN_MEAN=>YDAERSTRAT%AOD_SUN_MEAN, AAOD_SUN_MEAN=>YDAERSTRAT%AAOD_SUN_MEAN,REFAOD_SUN_MEAN=>YDAERSTRAT%REFAOD_SUN_MEAN, &
  & AAOD_EARTH_MEAN=>YDAERSTRAT%AAOD_EARTH_MEAN, AAOD_EARTH=>YDAERSTRAT%AAOD_EARTH&
  )

! Number of steps since start of integration
IF(.NOT.LNF.AND.NSTADD == 0) THEN ! is restart
  IF (YDDYNA%LTWOTL) THEN
    IZT=NINT(TSTEP*(REAL(NSTAR2,JPRB)+0.5_JPRB), KIND=JPIB)
  ELSE
    ITIME=NINT(TSTEP, KIND=JPIB)
    IZT=ITIME*INT(NSTAR2, KIND=JPIB)
  ENDIF
  ISTADD=INT(IZT/NINT(RDAY, KIND=JPIB), KIND=JPIM)
ELSE
  ISTADD=NSTADD
ENDIF

IJ0=NDD(NINDAT)
IM0=NMM(NINDAT)
IA0=NCCAA(NINDAT)
CALL UPDCAL(IJ0,IM0,IA0,ISTADD,IDAY,IMON,IMODYR,ILMOIS,NULOUT)

! Open the file only if we begin a new month and I am the master process
NEWMONTH: IF (IMON/=IMONOLD) THEN
  IMONOLD=IMON
   
  ROOT: IF (MYPROC==RPRC) THEN

    ! Forcing file includes 1980 months since 1850-01 for CMIP6, and 3288 months starting on 1750-01 for CMIP7
    FORC_MONTH=(IMODYR-STRATO_FIRSTYEAR)*12+IMON
    !WRITE(NULOUT,'(A,I4,A,I4,A,I4)') 'CMIP_STRATO_AERO: FORCING MONTH NB= ', FORC_MONTH, '/', STRATO_CMIP_NTIME, ', starting from the year ', STRATO_FIRSTYEAR
    !WRITE(NULOUT,*) 'CCMIP_STRAT_FULL: ',TRIM(CCMIP_STRAT_FULL)

    ! Check on transient file
    LLOPEN=.FALSE.
    IOS= 0
    INQUIRE(FILE=CCMIP_STRAT_FULL,IOSTAT=IOS,EXIST=LLSTRAT,OPENED=LLOPEN)
    LLSTRAT = LLSTRAT .AND. (IOS == 0) .AND. .NOT.LLOPEN

    IF (.NOT.LLSTRAT) THEN
      WRITE(NULERR,'('' ERROR IN CMIP_STRATO_AERO.F90 :'',&
       & '' THE FORCING FILE IS NOT AVAILABLE OR ALREADY OPENED !'')')
      CALL ABOR1('CMIP_STRATO_AERO')
    ENDIF

    ! Any available month except 1st or last
    AVAIL: IF (IMODYR>=STRATO_FIRSTYEAR .AND. IMODYR<=STRATO_LASTYEAR .AND. .NOT. LCMIP_STRATAER_BCKGD .AND. FORC_MONTH/=1 .AND. FORC_MONTH/=STRATO_CMIP_NTIME) THEN

      WRITE(NULOUT,'(A,I4,A,I4,A,I4)') 'CMIP_STRATO_AERO [1]: GETTING FORCING FOR MONTH NB= ', FORC_MONTH, '/', STRATO_CMIP_NTIME, ', starting from the year ', STRATO_FIRSTYEAR
      WRITE(NULOUT,FMT='('' CCMIP_STRAT_FULL = '',A)') TRIM(CCMIP_STRAT_FULL)

      START=(/1, 1, 1, FORC_MONTH-1/)
      FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NMONTH/)
      FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NMONTH/)

      ! Allocate temporary arrays
      ALLOCATE(AOD_SUN_ORIG   (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NMONTH))
      ALLOCATE(AAOD_SUN_ORIG  (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NMONTH))
      ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NMONTH))
      ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NMONTH))

      ! Initialise arrays:
      AOD_SUN_ORIG(:,:,:,:)=0._JPRB
      AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
      REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
      AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

      ! OPEN NETCDF FILE
      CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL,NF90_NOWRITE,IUNIT) )

      ! Reading latitudes needed for the interpolation.
      CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
      CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

      ! READ 4-D FIELDS
      CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
      CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

      CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
      CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

      CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
      CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

      CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
      CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

      ! CLOSE NETCDF FILE
      CALL CHECK( NF90_CLOSE(IUNIT) )

      ! Fill the data for the current month and reorder the arrays
      DO ILEV=1,STRATO_CMIP_NALT
        JLEV=STRATO_CMIP_NALT-ILEV+1
        DO ILAT=1,STRATO_CMIP_NLAT
          ! SW parameters
          DO IB=1,STRATO_CMIP_NSB
            ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)
            DO IMONTH=1,STRATO_CMIP_NMONTH

              AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH)
              AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH)
              REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH)

            ENDDO
          ENDDO
          ! LW parameter
          DO IB=1,STRATO_CMIP_NTB
            DO IMONTH=1,STRATO_CMIP_NMONTH
              AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMONTH)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      DEALLOCATE(AOD_SUN_ORIG   )
      DEALLOCATE(AAOD_SUN_ORIG  )
      DEALLOCATE(REFAOD_SUN_ORIG)
      DEALLOCATE(AAOD_EARTH_ORIG)

    ! Special cases of 1st and last available month
    ELSE IF (.NOT. LCMIP_STRATAER_BCKGD .AND. (FORC_MONTH==1 .OR. FORC_MONTH==STRATO_CMIP_NTIME)) THEN
      IF(LCMIP_STRATAER_CMIP6) THEN
        WRITE(NULOUT,'(A,I4,A,I4,A,I4)') 'CMIP_STRATO_AERO [2]: GETTING FORCING FOR MONTH NB= ', FORC_MONTH, '/', STRATO_CMIP_NTIME, ', starting from the year ', STRATO_FIRSTYEAR
        WRITE(NULOUT,*)'CMIP_STRATO_AERO [1] computing CMIP6 climatological stratospheric forcing'

        START=(/1, 1, 1, 1/)
        FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME/)
        FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME/)

        ! Allocate temporary arrays
        ALLOCATE(AOD_SUN_ORIG (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))
        ALLOCATE(AAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))
        ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))
        ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))

        ! Initialise arrays:
        AOD_SUN_ORIG(:,:,:,:)=0._JPRB
        AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
        REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
        AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

        ! OPEN NETCDF FILE
        CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL,NF90_NOWRITE,IUNIT) )

        ! Reading latitudes needed for the interpolation.
        CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

        ! READ 4-D FIELDS
        CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

        CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

        CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

        CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

        ! CLOSE NETCDF FILE
        CALL CHECK( NF90_CLOSE(IUNIT) )
 
        ! Climatology computed on-line. Transition between climatological and time-resolved stratospheric forcing
        DO ILEV=1,STRATO_CMIP_NALT
          JLEV=STRATO_CMIP_NALT-ILEV+1
          DO ILAT=1,STRATO_CMIP_NLAT
            ! SW parameters
            DO IB=1,STRATO_CMIP_NSB

              AOD_SUN_MEAN(ILEV,ILAT,IB)=SUM(AOD_SUN_ORIG(IB,ILAT,JLEV,:))/STRATO_CMIP_NTIME
              AAOD_SUN_MEAN(ILEV,ILAT,IB)=SUM(AAOD_SUN_ORIG(IB,ILAT,JLEV,:))/STRATO_CMIP_NTIME
              REFAOD_SUN_MEAN(ILEV,ILAT,IB)=SUM(REFAOD_SUN_ORIG(IB,ILAT,JLEV,:))/STRATO_CMIP_NTIME

              IF (FORC_MONTH==1) THEN

                AOD_SUN(ILEV,ILAT,IB,1)=AOD_SUN_MEAN(ILEV,ILAT,IB)
                AAOD_SUN(ILEV,ILAT,IB,1)=AAOD_SUN_MEAN(ILEV,ILAT,IB)
                REFAOD_SUN(ILEV,ILAT,IB,1)=REFAOD_SUN_MEAN(ILEV,ILAT,IB)

                DO IMONTH=2,STRATO_CMIP_NMONTH
                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH-1)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH-1)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH-1)
                ENDDO

              ELSE IF (FORC_MONTH==STRATO_CMIP_NTIME) THEN

                AOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AOD_SUN_MEAN(ILEV,ILAT,IB)
                AAOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AAOD_SUN_MEAN(ILEV,ILAT,IB)
                REFAOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=REFAOD_SUN_MEAN(ILEV,ILAT,IB)
                DO IMONTH=1,STRATO_CMIP_NMONTH-1
                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,STRATO_CMIP_NTIME+IMONTH-2)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,STRATO_CMIP_NTIME+IMONTH-2)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,STRATO_CMIP_NTIME+IMONTH-2)
                ENDDO

              ENDIF
            ENDDO

            ! LW parameters
            DO IB=1,STRATO_CMIP_NTB
              AAOD_EARTH_MEAN(ILEV,ILAT,IB)=SUM(AAOD_EARTH_ORIG(IB,ILAT,JLEV,:))/STRATO_CMIP_NTIME
              IF (FORC_MONTH==1) THEN
                AAOD_EARTH(ILEV,ILAT,IB,1)=AAOD_EARTH_MEAN(ILEV,ILAT,IB)
                DO IMONTH=2,STRATO_CMIP_NMONTH
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMONTH-1)
                ENDDO
              ELSE IF (FORC_MONTH==STRATO_CMIP_NTIME) THEN
                AAOD_EARTH(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AAOD_EARTH_MEAN(ILEV,ILAT,IB)
                DO IMONTH=1,STRATO_CMIP_NMONTH-1
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,STRATO_CMIP_NTIME+IMONTH-2)
                ENDDO
              ENDIF
            ENDDO

          ENDDO
        ENDDO

        DEALLOCATE(AOD_SUN_ORIG   )
        DEALLOCATE(AAOD_SUN_ORIG  )
        DEALLOCATE(REFAOD_SUN_ORIG)
        DEALLOCATE(AAOD_EARTH_ORIG)

      ELSEIF (LCMIP_STRATAER_CMIP7) THEN

        ! Check on climatology file
        WRITE(NULOUT,*) 'CMIP7 CCMIP_STRAT_FULL_CLIM: ',TRIM(CCMIP_STRAT_FULL_CLIM)
        LLOPENC=.FALSE.
        IOS= 0
        INQUIRE(FILE=CCMIP_STRAT_FULL_CLIM,IOSTAT=IOS,EXIST=LLSTRATC,OPENED=LLOPENC)
        LLSTRATC = LLSTRATC .AND. (IOS == 0) .AND. .NOT.LLOPENC

        IF (.NOT.LLSTRATC) THEN
          WRITE(NULERR,'('' ERROR IN CMIP_STRATO_AERO.F90 :'',&
           & '' THE CMIP7 CLIMATOLOGICAL FORCING FILE IS NOT AVAILABLE !'')')
          CALL ABOR1('CMIP_STRATO_AERO')
        ENDIF
        
        WRITE(NULOUT,'(A,I4,A,I4,A,I4)') 'CMIP_STRATO_AERO [2]: GETTING FORCING FOR MONTH NB= ', FORC_MONTH, '/', STRATO_CMIP_NTIME, ', starting from the year ', STRATO_FIRSTYEAR
        WRITE(NULOUT,*) 'CCMIP_STRAT_FULL: ',TRIM(CCMIP_STRAT_FULL)
        
        IF (FORC_MONTH==1) THEN
          START=(/1, 1, 1, 1/)
          FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2/)
          FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2/)

          ! Allocate temporary arrays
          ALLOCATE(AOD_SUN_ORIG (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))
          ALLOCATE(AAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))
          ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))
          ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))

          ! Initialise arrays:
          AOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

          ! OPEN NETCDF FILE
          CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL,NF90_NOWRITE,IUNIT) )

          ! Reading latitudes needed for the interpolation.
          CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

          ! READ 4-D FIELDS
          CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

          ! CLOSE NETCDF FILE
          CALL CHECK( NF90_CLOSE(IUNIT) )

          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           

                DO IMONTH=2,STRATO_CMIP_NMONTH

                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH-1)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH-1)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH-1)

                ENDDO
              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB 
                DO IMONTH=2,STRATO_CMIP_NMONTH
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMONTH-1)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          DEALLOCATE(AOD_SUN_ORIG   )
          DEALLOCATE(AAOD_SUN_ORIG  )
          DEALLOCATE(REFAOD_SUN_ORIG)
          DEALLOCATE(AAOD_EARTH_ORIG)

          !Climatological file
          START=(/1, 1, 1, 12/)
          FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12/)
          FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12/)

          ! Allocate temporary arrays
          ALLOCATE(AOD_SUN_ORIG (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))
          ALLOCATE(AAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))
          ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))
          ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))

          ! Initialise arrays:
          AOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

          ! OPEN NETCDF FILE
          CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL_CLIM,NF90_NOWRITE,IUNIT) )

          ! Reading latitudes needed for the interpolation.
          CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

          ! READ 4-D FIELDS
          CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

          ! CLOSE NETCDF FILE
          CALL CHECK( NF90_CLOSE(IUNIT) )
          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           



                AOD_SUN(ILEV,ILAT,IB,1)=AOD_SUN_ORIG(IB,ILAT,JLEV,1)
                AAOD_SUN(ILEV,ILAT,IB,1)=AAOD_SUN_ORIG(IB,ILAT,JLEV,1)
                REFAOD_SUN(ILEV,ILAT,IB,1)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,1)    

              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB 

                AAOD_EARTH(ILEV,ILAT,IB,1)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,1)     
              ENDDO
            ENDDO
          ENDDO
          DEALLOCATE(AOD_SUN_ORIG   )
          DEALLOCATE(AAOD_SUN_ORIG  )
          DEALLOCATE(REFAOD_SUN_ORIG)
          DEALLOCATE(AAOD_EARTH_ORIG)

        !December 2023
        ELSEIF (FORC_MONTH==STRATO_CMIP_NTIME) THEN
          START=(/1, 1, 1, STRATO_CMIP_NTIME-1/)
          FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME/)
          FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME/)

          ! Allocate temporary arrays
          ALLOCATE(AOD_SUN_ORIG (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))
          ALLOCATE(AAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))
          ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))
          ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,2))

          ! Initialise arrays:
          AOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

          ! OPEN NETCDF FILE
          CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL,NF90_NOWRITE,IUNIT) )

          ! Reading latitudes needed for the interpolation.
          CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

          ! READ 4-D FIELDS
          CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

          ! CLOSE NETCDF FILE
          CALL CHECK( NF90_CLOSE(IUNIT) )

          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           

                DO IMONTH=1,STRATO_CMIP_NMONTH-1

                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMONTH)

                ENDDO
              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB 
                DO IMONTH=1,STRATO_CMIP_NMONTH-1
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMONTH)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          DEALLOCATE(AOD_SUN_ORIG   )
          DEALLOCATE(AAOD_SUN_ORIG  )
          DEALLOCATE(REFAOD_SUN_ORIG)
          DEALLOCATE(AAOD_EARTH_ORIG)

          !Climatological file
          START=(/1, 1, 1, 1/)
          FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1/)
          FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1/)

          ! Allocate temporary arrays
          ALLOCATE(AOD_SUN_ORIG (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))
          ALLOCATE(AAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))
          ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))
          ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,1))

          ! Initialise arrays:
          AOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

          ! OPEN NETCDF FILE
          CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL_CLIM,NF90_NOWRITE,IUNIT) )

          ! Reading latitudes needed for the interpolation.
          CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

          ! READ 4-D FIELDS
          CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

          ! CLOSE NETCDF FILE
          CALL CHECK( NF90_CLOSE(IUNIT) )
          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           



                AOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,1)
                AAOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,1)
                REFAOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,1)    

              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB 

                AAOD_EARTH(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,1)     
              ENDDO
            ENDDO
          ENDDO
          DEALLOCATE(AOD_SUN_ORIG   )
          DEALLOCATE(AAOD_SUN_ORIG  )
          DEALLOCATE(REFAOD_SUN_ORIG)
          DEALLOCATE(AAOD_EARTH_ORIG)

        ENDIF ! 1st or last month of CMIP7
      ENDIF   ! CMIP6 or CMIP7

    ELSE ! PURE CLIMATOLOGY CASES  (IMODYR<1850/1750 .OR. IMODYR>2014/2023 .OR. LCMIP_STRATAER_BCKGD)
      
      CMIP: IF(LCMIP_STRATAER_CMIP6) THEN
        
        IF (MINVAL(AOD_SUN_MEAN)==CHECK_SUN_MEAN .OR. MINVAL(AAOD_SUN_MEAN)==CHECK_SUN_MEAN &
             & .OR. MINVAL(REFAOD_SUN_MEAN)==CHECK_SUN_MEAN .OR. MINVAL(AAOD_EARTH_MEAN)==CHECK_EARTH_MEAN) THEN
     
          WRITE(NULOUT,*)'CMIP_STRATO_AERO [2] computing CMIP6 climatological stratospheric forcing'

          START=(/1, 1, 1, 1/)
          FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME/)
          FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME/)

          ! Allocate temporary arrays
          ALLOCATE(AOD_SUN_ORIG (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))
          ALLOCATE(AAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))
          ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))
          ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,STRATO_CMIP_NTIME))

          ! Initialise arrays:
          AOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
          AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

          ! OPEN NETCDF FILE
          CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL,NF90_NOWRITE,IUNIT) )

          ! Reading latitudes needed for the interpolation.
          CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

          ! READ 4-D FIELDS
          CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL ) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

          CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
          CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

          ! CLOSE NETCDF FILE
          CALL CHECK( NF90_CLOSE(IUNIT) )

          ! Climatology computed on-line, only once
          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                AOD_SUN_MEAN(JLEV,ILAT,IB)=SUM(AOD_SUN_ORIG(IB,ILAT,ILEV,:))/STRATO_CMIP_NTIME
                AAOD_SUN_MEAN(JLEV,ILAT,IB)=SUM(AAOD_SUN_ORIG(IB,ILAT,ILEV,:))/STRATO_CMIP_NTIME
                REFAOD_SUN_MEAN(JLEV,ILAT,IB)=SUM(REFAOD_SUN_ORIG(IB,ILAT,ILEV,:))/STRATO_CMIP_NTIME
              ENDDO
              ! LW parameters
              DO IB=1,STRATO_CMIP_NTB
                AAOD_EARTH_MEAN(JLEV,ILAT,IB)=SUM(AAOD_EARTH_ORIG(IB,ILAT,ILEV,:))/STRATO_CMIP_NTIME
              ENDDO
            ENDDO
          ENDDO

          DEALLOCATE(AOD_SUN_ORIG   )
          DEALLOCATE(AAOD_SUN_ORIG  )
          DEALLOCATE(REFAOD_SUN_ORIG)
          DEALLOCATE(AAOD_EARTH_ORIG)

        ENDIF

        WRITE(NULOUT,*)'CMIP_STRATO_AERO: using CMIP6 climatological stratospheric forcing'
        DO IMONTH=1,STRATO_CMIP_NMONTH
          ! SW parameters
          AOD_SUN(:,:,:,IMONTH)=AOD_SUN_MEAN(:,:,:)
          AAOD_SUN(:,:,:,IMONTH)=AAOD_SUN_MEAN(:,:,:)
          REFAOD_SUN(:,:,:,IMONTH)=REFAOD_SUN_MEAN(:,:,:)
          ! LW parameters
          AAOD_EARTH(:,:,:,IMONTH)=AAOD_EARTH_MEAN(:,:,:)
        ENDDO

      ELSEIF (LCMIP_STRATAER_CMIP7) THEN

        WRITE(NULOUT,*) 'CMIP_STRATO_AERO: Reading CMIP7 climatological stratospheric forcing (3 months)'
        WRITE(NULOUT,FMT='('' CMIP7 CCMIP_STRAT_FULL_CLIM = '',A)') TRIM(CCMIP_STRAT_FULL_CLIM)
        LLOPENC=.FALSE.
        IOS= 0
        INQUIRE(FILE=CCMIP_STRAT_FULL_CLIM,IOSTAT=IOS,EXIST=LLSTRATC,OPENED=LLOPENC)
        LLSTRATC = LLSTRATC .AND. (IOS == 0) .AND. .NOT.LLOPENC

        IF (.NOT.LLSTRATC) THEN
          WRITE(NULERR,'('' ERROR IN CMIP_STRATO_AERO.F90 :'',&
               & '' THE CMIP7 CLIMATOLOGICAL FORCING FILE IS NOT AVAILABLE OR ALREADY OPENED !'')')
          CALL ABOR1('CMIP_STRATO_AERO')
        ENDIF

        !Climatological file for CMIP7 - All months are readed
        START=(/1, 1, 1, 1/)
        FINAL=(/STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12/)
        FINAL_LW=(/STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12/)

        ! Allocate temporary arrays
        ALLOCATE(AOD_SUN_ORIG   (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12))
        ALLOCATE(AAOD_SUN_ORIG  (STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12))
        ALLOCATE(REFAOD_SUN_ORIG(STRATO_CMIP_NSB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12))
        ALLOCATE(AAOD_EARTH_ORIG(STRATO_CMIP_NTB,STRATO_CMIP_NLAT,STRATO_CMIP_NALT,12))

        ! Initialise arrays:
        AOD_SUN_ORIG(:,:,:,:)=0._JPRB
        AAOD_SUN_ORIG(:,:,:,:)=0._JPRB
        REFAOD_SUN_ORIG(:,:,:,:)=0._JPRB
        AAOD_EARTH_ORIG(:,:,:,:)=0._JPRB

        ! OPEN NETCDF FILE
        CALL CHECK( NF90_OPEN(CCMIP_STRAT_FULL_CLIM,NF90_NOWRITE,IUNIT) )

        ! Reading latitudes needed for the interpolation.
        CALL CHECK( NF90_INQ_VARID(IUNIT, LAT_NAME, LAT_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, LAT_VARID, STRATO_CMIP_LAT) )

        ! READ 4-D FIELDS
        CALL CHECK( NF90_INQ_VARID(IUNIT, AOD_SUN_NAME, AOD_SUN_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, AOD_SUN_VARID, AOD_SUN_ORIG, START, FINAL) )

        CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_SUN_NAME, AAOD_SUN_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_SUN_VARID, AAOD_SUN_ORIG, START, FINAL) )

        CALL CHECK( NF90_INQ_VARID(IUNIT, REFAOD_SUN_NAME, REFAOD_SUN_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, REFAOD_SUN_VARID, REFAOD_SUN_ORIG, START, FINAL) )

        CALL CHECK( NF90_INQ_VARID(IUNIT, AAOD_EARTH_NAME, AAOD_EARTH_VARID) )
        CALL CHECK( NF90_GET_VAR(IUNIT, AAOD_EARTH_VARID, AAOD_EARTH_ORIG, START, FINAL_LW) )

        ! CLOSE NETCDF FILE
        CALL CHECK( NF90_CLOSE(IUNIT) )

        ! Fill the data for the current month and reorder the arrays
        IF (IMON==1)THEN
          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           
                AOD_SUN(ILEV,ILAT,IB,1)=AOD_SUN_ORIG(IB,ILAT,JLEV,12)
                AAOD_SUN(ILEV,ILAT,IB,1)=AAOD_SUN_ORIG(IB,ILAT,JLEV,12)
                REFAOD_SUN(ILEV,ILAT,IB,1)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,12)
                DO IMONTH=2,STRATO_CMIP_NMONTH

                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)

                ENDDO
              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB
                AAOD_EARTH(ILEV,ILAT,IB,1)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,12)
                DO IMONTH=2,STRATO_CMIP_NMONTH
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                ENDDO
              ENDDO
            ENDDO
          ENDDO

        ELSEIF(IMON==12) THEN
          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           

                DO IMONTH=1,STRATO_CMIP_NMONTH-1

                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)

                ENDDO
                AOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,1)
                AAOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,1)
                REFAOD_SUN(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,1)
              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB

                DO IMONTH=1,STRATO_CMIP_NMONTH-1
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                ENDDO
                AAOD_EARTH(ILEV,ILAT,IB,STRATO_CMIP_NMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,1)
              ENDDO
            ENDDO
          ENDDO

        ELSE 
          DO ILEV=1,STRATO_CMIP_NALT
            JLEV=STRATO_CMIP_NALT-ILEV+1
            DO ILAT=1,STRATO_CMIP_NLAT
              ! SW parameters
              DO IB=1,STRATO_CMIP_NSB
                ! We keep three months to make a smoothed forcing (linear interpolation along the axis time)           
                DO IMONTH=1,STRATO_CMIP_NMONTH

                  AOD_SUN(ILEV,ILAT,IB,IMONTH)=AOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                  AAOD_SUN(ILEV,ILAT,IB,IMONTH)=AAOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                  REFAOD_SUN(ILEV,ILAT,IB,IMONTH)=REFAOD_SUN_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)

                ENDDO
              ENDDO
              ! LW parameter
              DO IB=1,STRATO_CMIP_NTB
                DO IMONTH=1,STRATO_CMIP_NMONTH
                  AAOD_EARTH(ILEV,ILAT,IB,IMONTH)=AAOD_EARTH_ORIG(IB,ILAT,JLEV,IMON-2+IMONTH)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF !IMON
        DEALLOCATE(AOD_SUN_ORIG   )
        DEALLOCATE(AAOD_SUN_ORIG  )
        DEALLOCATE(REFAOD_SUN_ORIG)
        DEALLOCATE(AAOD_EARTH_ORIG)
      ENDIF CMIP
    ENDIF AVAIL
  ENDIF ROOT
  
  CALL BROADCAST_AER_CMIP_PROP
  ! In effect it means "need remapping" (per block, see CMIP_STRATO_AERO_OPTICS)
  LSTRATAERO_UPDATED(:) = .TRUE.

ENDIF NEWMONTH
END ASSOCIATE
END ASSOCIATE
END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_READ',1,ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE CHECK(STATUS)
    INTEGER, INTENT ( IN) :: STATUS
    IF(STATUS /= NF90_NOERR) THEN
      CALL ABOR1('CMIP_STRATO_AERO_READ: '//TRIM(NF90_STRERROR(STATUS)))
    END IF
  END SUBROUTINE CHECK

!--------------------------------------------------------------------------------------------------------------

  SUBROUTINE BROADCAST_AER_CMIP_PROP

    REAL(KIND=JPHOOK) :: ZHOOK_HANDLE_B

    IF (LHOOK) CALL DR_HOOK('BROADCAST_AER_CMIP_PROP',0,ZHOOK_HANDLE_B)

    CALL MPL_BROADCAST(YREAEROSTRAT%AOD_SUN,    KTAG=ITAG+1,KROOT=RPRC,CDSTRING='AER_CMIP_PROP-1: ')
    CALL MPL_BROADCAST(YREAEROSTRAT%AAOD_SUN,   KTAG=ITAG+2,KROOT=RPRC,CDSTRING='AER_CMIP_PROP-2: ')
    CALL MPL_BROADCAST(YREAEROSTRAT%REFAOD_SUN, KTAG=ITAG+3,KROOT=RPRC,CDSTRING='AER_CMIP_PROP-3: ')
    CALL MPL_BROADCAST(YREAEROSTRAT%AAOD_EARTH, KTAG=ITAG+4,KROOT=RPRC,CDSTRING='AER_CMIP_PROP-4: ')
    CALL MPL_BROADCAST(STRATO_CMIP_LAT,         KTAG=ITAG+5,KROOT=RPRC,CDSTRING='AER_CMIP_PROP-5: ')

    IF (LHOOK) CALL DR_HOOK('BROADCAST_AER_CMIP_PROP',1,ZHOOK_HANDLE_B)

  END SUBROUTINE BROADCAST_AER_CMIP_PROP

END SUBROUTINE CMIP_STRATO_AERO_READ

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_INTERP &
&(KIDIA, KFDIA, KLON ,KLEV,         &
& KRINT, KSHIFT,                    &
& PAPRS, PGELAM, PSINLAT,           &
& STRATAOD, STRATAAOD, STRATREFAOD, &
& STRATAAOD_LW)

!     PURPOSE.
!     --------

!     INTERFACE.
!     ----------
!     CALL *CMIP_STRATO_AERO_INTERP* FROM *CMIP_STRATO_AERO_OPTICS*

!     AUTHOR.
!     -------
!     M.Ménégoz for EC-EARTH 2017
!     A.Laakso for EC-EARTH4/OIFS 2022
!
!     Horizontal interpolation of the stratospheric aerosol CMIP
!     dataset. The data need to have the correct vertical resolution.
!     The vertical interpolation is done off-line.
!     The horizontal interpolation id done on-line.
!     In the SW, the triplet (AOD, AAOD, REFAOD) is used
!     In the LW, only AAOD is used, since only the aerosol absorption
!     is taken into account in IFS (aerosol scattering neglected in
!     the LW in IFS)

!     MODIFICATIONS.
!     --------------
!     2026-11 : moved into MO_HAM_CMIP_STRATO_AERO

!---------------------------------------------------------------------

!--- inherited types, functions and data
USE PARKIND1, ONLY: JPIM, JPRB, JPRD
USE YOMLUN,   ONLY: NULOUT, NULERR
USE YOMCST,   ONLY: RPI
USE YOMMP0,   ONLY: MYPROC

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)  :: KLON
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)  :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)  :: KRINT
INTEGER(KIND=JPIM),INTENT(IN)  :: KSHIFT
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAPRS(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PGELAM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PSINLAT(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT) :: STRATAOD(KLON,KLEV,STRATO_CMIP_NSB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(OUT) :: STRATAAOD(KLON,KLEV,STRATO_CMIP_NSB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(OUT) :: STRATREFAOD(KLON,KLEV,STRATO_CMIP_NSB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(OUT) :: STRATAAOD_LW(KLON,KLEV,STRATO_CMIP_NTB,STRATO_CMIP_NMONTH)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), PARAMETER :: RPRC = 1

REAL(KIND=JPRB) :: ZSTRATAOD(KLON,KLEV)
REAL(KIND=JPRB) :: ZSTRATAAOD(KLON,KLEV)
REAL(KIND=JPRB) :: ZSTRATREFAOD(KLON,KLEV)
REAL(KIND=JPRB) :: ZSTRATAAOD_LW(KLON,KLEV)

REAL(KIND=JPRB) :: ZAOD_SUN(STRATO_CMIP_NALT, STRATO_CMIP_NLAT)
REAL(KIND=JPRB) :: ZAAOD_SUN(STRATO_CMIP_NALT, STRATO_CMIP_NLAT)
REAL(KIND=JPRB) :: ZREFAOD_SUN(STRATO_CMIP_NALT, STRATO_CMIP_NLAT)
REAL(KIND=JPRB) :: ZAAOD_EARTH(STRATO_CMIP_NALT, STRATO_CMIP_NLAT)

REAL(KIND=JPRB) :: ZLAT(KLON)
REAL(KIND=JPRB) :: ZGLAT(KLON)
REAL(KIND=JPRB) :: ZGLON(KLON)
REAL(KIND=JPRB) :: ZRPI
INTEGER(KIND=JPIM) :: IMONTH, ILEV
INTEGER(KIND=JPIM) :: JN, JL, JK

!---executable procedure
IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_INTERP',0,ZHOOK_HANDLE)

ASSOCIATE(&
    & YDAERSTRAT        => YREAEROSTRAT &
    )

ASSOCIATE(&
  & AOD_SUN=>YDAERSTRAT%AOD_SUN,AAOD_SUN=>YDAERSTRAT%AAOD_SUN, &
  & AAOD_EARTH=>YDAERSTRAT%AAOD_EARTH,STRATO_CMIP_ALT=>YDAERSTRAT%STRATO_CMIP_ALT,&
  & REFAOD_SUN=>YDAERSTRAT%REFAOD_SUN&
    )

  STRATAOD(KIDIA:KFDIA,:,:,:)=0._JPRB   
  STRATAAOD(KIDIA:KFDIA,:,:,:)=0._JPRB 
  STRATREFAOD(KIDIA:KFDIA,:,:,:)=0._JPRB 
  STRATAAOD_LW(KIDIA:KFDIA,:,:,:)=0._JPRB 
  ZAOD_SUN   (:,:) = 0._JPRB
  ZAAOD_SUN  (:,:) = 0._JPRB
  ZREFAOD_SUN(:,:) = 0._JPRB
  ZAAOD_EARTH(:,:) = 0._JPRB

  ZSTRATAOD(KIDIA:KFDIA,:)=0._JPRB
  ZSTRATAAOD(KIDIA:KFDIA,:)=0._JPRB
  ZSTRATREFAOD(KIDIA:KFDIA,:)=0._JPRB
  ZSTRATAAOD_LW(KIDIA:KFDIA,:)=0._JPRB

  ZRPI=1.0_JPRB/RPI
  DO JL=KIDIA,KFDIA
    ZLAT(JL) = ASIN(PSINLAT(JL))
    ZGLAT(JL)= ZLAT(JL) * 180._JPRB*ZRPI
    ZGLON(JL)= PGELAM(JL) * 180._JPRB*ZRPI  
  END DO

  IF (MYPROC==RPRC) WRITE(NULOUT,*) 'Interpolating stratospheric aerosol optical properties'

  DO JN=1,STRATO_CMIP_NSB
    DO IMONTH=1,STRATO_CMIP_NMONTH
      IF (STRATO_CMIP_NALT == KLEV) THEN
        ! No vertical regridding, therefore no conversion to intensive properties
        ZAOD_SUN(:,:)=AOD_SUN(:,:,JN,IMONTH)
        ZAAOD_SUN(:,:)=AAOD_SUN(:,:,JN,IMONTH)
        ZREFAOD_SUN(:,:)=REFAOD_SUN(:,:,JN,IMONTH)
      ELSE
        WRITE(NULERR,*) 'MITKA', STRATO_CMIP_NALT, KLEV
        CALL ABOR1('Number of levels of stratospheric aerosol CMIP forcing unequal to model resolution!')
      ENDIF

      CALL INTERPOLATE_STRATAERO(KIDIA, KFDIA, KLON, KLEV, KRINT, KSHIFT, &
                         &  PGELAM, PSINLAT, STRATO_CMIP_LAT, &
                         &  PAPRS, ZAOD_SUN, ZSTRATAOD )

      CALL INTERPOLATE_STRATAERO(KIDIA, KFDIA, KLON, KLEV, KRINT, KSHIFT, &
                         &  PGELAM, PSINLAT, STRATO_CMIP_LAT, &
                         &  PAPRS, ZAAOD_SUN, ZSTRATAAOD )

      CALL INTERPOLATE_STRATAERO(KIDIA, KFDIA, KLON, KLEV, KRINT, KSHIFT, &
                         &  PGELAM, PSINLAT, STRATO_CMIP_LAT, &
                         &  PAPRS, ZREFAOD_SUN, ZSTRATREFAOD)
 
      DO JL=KIDIA,KFDIA,KRINT
        STRATAOD(JL,:,JN,IMONTH)=ZSTRATAOD(JL,:)
        STRATAAOD(JL,:,JN,IMONTH)=ZSTRATAAOD(JL,:)
        STRATREFAOD(JL,:,JN,IMONTH)=ZSTRATREFAOD(JL,:)
      END DO

    END DO
  END DO

  DO JN=1,STRATO_CMIP_NTB
    DO IMONTH=1,STRATO_CMIP_NMONTH
      IF (STRATO_CMIP_NALT == KLEV) THEN
        ! No vertical regridding, therefore no conversion to intensive properties
        ZAAOD_EARTH(:,:)=AAOD_EARTH(:,:,JN,IMONTH)
      ELSE
        CALL ABOR1('Number of levels of stratospheric aerosol CMIP forcing unequal to model resolution!')
      ENDIF

      CALL INTERPOLATE_STRATAERO(KIDIA, KFDIA, KLON, KLEV, KRINT, KSHIFT, &
                         &  PGELAM, PSINLAT, STRATO_CMIP_LAT, &
                         &  PAPRS, ZAAOD_EARTH, ZSTRATAAOD_LW )

      DO JL=KIDIA,KFDIA,KRINT
        STRATAAOD_LW(JL,:,JN,IMONTH)=ZSTRATAAOD_LW(JL,:)
      END DO
    END DO
  END DO
  
END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_INTERP',1,ZHOOK_HANDLE)


CONTAINS

  !--------------------------------------------------------------------------------------------------------------
  SUBROUTINE INTERPOLATE_STRATAERO(KIDIA, KFDIA, KLON, KLEV, KRINT, KSHIFT, &
                        &  PGELAM, PSINLAT, PSTRATO_CMIP_LAT, &
                        &  PAPRS, PIN_FIELD, POUT_FIELD )

USE YOMHOOK, ONLY    : LHOOK, DR_HOOK
USE YOMLUN,  ONLY    : NULOUT
USE YOMCST,  ONLY : RPI 
!---subroutine interface
INTEGER(KIND=JPIM), INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN) :: KLON
INTEGER(KIND=JPIM), INTENT(IN) :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)  :: KRINT 
INTEGER(KIND=JPIM),INTENT(IN)  :: KSHIFT 
REAL(KIND=JPRB), INTENT(IN) :: PGELAM(KLON)
REAL(KIND=JPRB), INTENT(IN) :: PSINLAT(KLON)
REAL(KIND=JPRB), INTENT(IN) :: PSTRATO_CMIP_LAT(STRATO_CMIP_NLAT)
REAL(KIND=JPRB), INTENT(IN) :: PIN_FIELD(STRATO_CMIP_NALT,STRATO_CMIP_NLAT)
REAL(KIND=JPRB), INTENT(IN) :: PAPRS(KLON,KLEV+1) 

REAL(KIND=JPRB), INTENT(OUT) :: POUT_FIELD(KLON,KLEV)
!---local data
INTEGER(KIND=JPIM) :: IINLA1(KLON), IINLA2(KLON)
INTEGER(KIND=JPIM) :: IINLO1(KLON), IINLO2(KLON)
INTEGER(KIND=JPIM) :: IL, JL, JLR, JK 
INTEGER(KIND=JPIM) :: INLA1, INLA2, INLO1, INLO2, ILEV, INLA

REAL(KIND=JPRB) :: ZSILAT(KLON)
REAL(KIND=JPRB) :: ZLON(KLON)
REAL(KIND=JPRB) :: ZNLO1(KLON)
REAL(KIND=JPRB) :: ZNLO2(KLON)

REAL(KIND=JPRB) :: ZGELAM(KLON)
REAL(KIND=JPRB) :: ZAER1, ZAER2,ZRPI, Z2PI, ZZRPI
REAL(KIND=JPRB) :: ZAERLEV1, ZAERLEV2 

REAL(KIND=JPRB) :: ZSINT

REAL(KIND=JPRB) :: ZSINR(STRATO_CMIP_NLAT)
REAL(KIND=JPRB) :: ZGRIDR, ZLATR, ZDLONR

!---local data
REAL(KIND=JPRB) :: ZOUT_FIELD(KLON, STRATO_CMIP_NALT)
REAL(KIND=JPRB) :: ZP_STR_LEV(KLON, STRATO_CMIP_NALT)
REAL(KIND=JPRB) :: ZINFIELD(KLON, STRATO_CMIP_NALT)
REAL(KIND=JPRB) :: ZPRE(KLON)

REAL(KIND=JPRB) :: ZRRR
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
POUT_FIELD(:,:)=0._JPRB
!ZOUT_FIELD(:,:)=0._JPRB
IINLA1(:)=0
IINLA2(:)=0
ZSILAT(:)=0._JPRB
ZAER1=0._JPRB
!---executable procedure
IF (LHOOK) CALL DR_HOOK('INTERPOLATE_STRATAERO',0, ZHOOK_HANDLE)

!================================================================================================
!
ZRPI=RPI/180.0_JPRB
Z2PI=2._JPRB*RPI
ZZRPI=180._JPRB/RPI
ZSINR(:) = SIN(ZRPI*PSTRATO_CMIP_LAT(:))

!-- latitudinal interpolation
IL=KSHIFT
DO JL=KIDIA,KFDIA,KRINT 
  IL=IL+1
  IINLA1(IL)=0
  IINLA2(IL)=0
  ZSILAT(IL)=-9999._JPRB
  ZSINT=PSINLAT(JL)
  IF (ZSINT <= ZSINR(1)) THEN
    INLA=1
    IINLA1(IL)=1
    IINLA2(IL)=1
    ZSILAT(IL)=0._JPRB
  ENDIF
  IF (ZSINT >= ZSINR(STRATO_CMIP_NLAT)) THEN
    INLA=STRATO_CMIP_NLAT
    IINLA1(IL)=STRATO_CMIP_NLAT
    IINLA2(IL)=STRATO_CMIP_NLAT
    ZSILAT(IL)=0._JPRB
  ENDIF

  DO JLR=1,STRATO_CMIP_NLAT-1

    IF (ZSINT >= ZSINR(JLR) .AND. ZSINT < ZSINR(JLR+1)) THEN
      INLA=JLR
      IINLA1(IL)=JLR
      IINLA2(IL)=JLR+1
      ZSILAT(IL)=(ZSINT-ZSINR(INLA))/(ZSINR(INLA+1)-ZSINR(INLA))
    ENDIF
    
  ENDDO

  !IF (INLA == 0) THEN 
  IF (IINLA1(IL) == 0 .OR. IINLA2(IL) == 0) THEN
    CALL ABOR1(' Problem with lat. interpolation in in CMIP_strato_aero_interp!')
  ENDIF
ENDDO

DO JK=1,STRATO_CMIP_NALT
  !-- compute interpolated field
  IL=KSHIFT
  DO JL=KIDIA,KFDIA, KRINT
    IL=IL+1
    INLA1=IINLA1(IL)
    INLA2=IINLA2(IL)

    ZAER1=PIN_FIELD(JK,INLA1) &
         & +ZSILAT(IL)*(PIN_FIELD(JK,INLA2)-PIN_FIELD(JK,INLA1))
    POUT_FIELD(IL,JK)=ZAER1

  END DO
END DO         ! JK (vertical loop)
     
!================================================================================================
! DO JL=KIDIA,KFDIA, KRINT
!   POUT_FIELD(JL,:) = ZOUT_FIELD(JL,:)
! END DO

!================================================================================================ 

IF (LHOOK) CALL DR_HOOK('INTERPOLATE_STRATAERO',1,ZHOOK_HANDLE)
END SUBROUTINE INTERPOLATE_STRATAERO
  !--------------------------------------------------------------------------------------------------------------

END SUBROUTINE CMIP_STRATO_AERO_INTERP

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_PROCESS                      &
&(YDMODEL, KIDIA , KFDIA , KLON , KLEV,                   &
& KRINT , KSHIFT,                                         &
& KINDAT,KSTADD,                                          &
& PAPF, PAPRS , ZPT, ZPTH, PGELAM,                        &
& STRATAOD_M, STRATAAOD_M, STRATREFAOD_M, STRATAAOD_LW_M, &
& STRATAOD , STRATAAOD , STRATREFAOD, STRATAAOD_LW, TROPOPAUSE )

!     PURPOSE.
!     --------

!     INTERFACE.
!     ----------
!     CALL *CMIP_STRATO_AERO_PROCESS* FROM *CMIP_STRATO_AERO_OPTICS*

!     AUTHOR.
!     -------
!     M.Ménégoz for EC-EARTH 2017
!     A.Laakso for EC-EARTH4/OIFS 2022
!
!     Time interpolation of the stratospheric aerosol CMIP dataset
!     Remove the aerosols located below the tropopause and above 10
!     hPa. (WMO criteria based on the vertical lapse rate temperature)

!     MODIFICATIONS.
!     --------------
!     2026-11 : moved into MO_HAM_CMIP_STRATO_AERO

!---------------------------------------------------------------------

USE YOMCT0   , ONLY : LNF
USE YOMCT2   , ONLY : NSTAR2
USE YOMCST   , ONLY : RDAY
USE YOMLUN   , ONLY : NULOUT
USE PARKIND1 , ONLY : JPIM, JPIB, JPRB, JPRD !JBRD needed for fcttim.func
USE TYPE_MODEL, ONLY: MODEL

! For the tropopause criteria:
USE YOMCST   , ONLY : RD, RG

IMPLICIT NONE

!     -----------------------------------------------------------------
!       ARGUMENTS.
!      -------------
TYPE(MODEL),       INTENT(IN) :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN) :: KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KRINT !Alaak: not used
INTEGER(KIND=JPIM),INTENT(IN) :: KSHIFT !Alaak: not used
INTEGER(KIND=JPIM),INTENT(IN) :: KINDAT
INTEGER(KIND=JPIM),INTENT(IN) :: KSTADD
REAL(KIND=JPRB)   ,INTENT(IN) :: PAPF(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN) :: PAPRS(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(IN) :: ZPT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN) :: ZPTH(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(IN) :: PGELAM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN) :: STRATAOD_M(KLON,KLEV,STRATO_CMIP_NSB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(IN) :: STRATAAOD_M(KLON,KLEV,STRATO_CMIP_NSB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(IN) :: STRATREFAOD_M(KLON,KLEV,STRATO_CMIP_NSB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(IN) :: STRATAAOD_LW_M(KLON,KLEV,STRATO_CMIP_NTB,STRATO_CMIP_NMONTH)
REAL(KIND=JPRB)   ,INTENT(OUT):: STRATAOD(KLON,KLEV,STRATO_CMIP_NSB)
REAL(KIND=JPRB)   ,INTENT(OUT):: STRATAAOD(KLON,KLEV,STRATO_CMIP_NSB)
REAL(KIND=JPRB)   ,INTENT(OUT):: STRATREFAOD(KLON,KLEV,STRATO_CMIP_NSB)
REAL(KIND=JPRB)   ,INTENT(OUT):: STRATAAOD_LW(KLON,KLEV,STRATO_CMIP_NTB)
INTEGER(KIND=JPIM),INTENT(OUT):: TROPOPAUSE(KLON)

!     -----------------------------------------------------------------
!       LOCAL ARRAYS.
!      -------------

INTEGER(KIND=JPIB) :: ITIME, IZT
INTEGER(KIND=JPIM) :: ISTADD
INTEGER(KIND=JPIM) :: IMV1, IMV2, IYR1, IYR2, INYR, INDY, INMN, IT1, IT2, IMP1, IMP2
INTEGER(KIND=JPIM) :: ILMO(12)
INTEGER(KIND=JPIM) :: IDY0,IMN0,IYR0
INTEGER(KIND=JPIM) :: JK,JL
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPHOOK)  :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: RVOLCDEC

!---included functions
#include "fcttim.func.h"
#include "updcal.intfb.h"

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_PROCESS',0,ZHOOK_HANDLE)

ASSOCIATE(&
  &LTWOTL=>YDMODEL%YRML_DYN%YRDYNA%LTWOTL,&
  &YDRIP=>YDMODEL%YRML_GCONF%YRRIP &
  )

STRATAOD    (KIDIA:KFDIA,:,:) = 0.0_JPRB
STRATAAOD   (KIDIA:KFDIA,:,:) = 0.0_JPRB
STRATREFAOD (KIDIA:KFDIA,:,:) = 0.0_JPRB
STRATAAOD_LW(KIDIA:KFDIA,:,:) = 0.0_JPRB

! Time interpolation
! Assume monthly means valid at 0Z on the 16th of each month
! and interpolate linearly

! prepare monthly weights
IF(.NOT.LNF.AND.KSTADD == 0) THEN
  ! IN CASE OF RESTART:
  IF (LTWOTL) THEN
    IZT=NINT(YDRIP%TSTEP*(REAL(NSTAR2,JPRB)+0.5_JPRB), KIND=JPIB)
   ELSE
     ITIME=NINT(YDRIP%TSTEP, KIND=JPIB)
     IZT=ITIME*INT(NSTAR2, KIND=JPIB)
  ENDIF
  ISTADD=INT(IZT/NINT(RDAY, KIND=JPIB), KIND=JPIM)
 ELSE
  ISTADD=KSTADD ! NUMBER OF DAYS SINCE START OF THE MODEL
ENDIF

IYR0=NCCAA(KINDAT)
IMN0=NMM(KINDAT)
IDY0=NDD(KINDAT)

CALL UPDCAL(IDY0,IMN0,IYR0, ISTADD, INDY,INMN,INYR, ILMO, NULOUT)

! Assume monthly means valid at 0Z on the 16th of each month
! and interpolate linearly (daily values)

IF(INDY >= 16) THEN
  ! Month to consider to apply the interpolation
  IMP1=2
  IMP2=3
  !
  IMV1=INMN
  IMV2=1+MOD(INMN,12)
  IYR1=INYR
  IF(IMV1 /= 12) THEN
    IYR2=INYR
   ELSE
    IYR2=INYR+1
  ENDIF
  IT1=16
  IT2=16+ILMO(IMV1)
 ELSE
  ! Month to consider to apply the interpolation
  IMP1=1
  IMP2=2
  !
  IMV1=1+MOD(INMN+10,12)
  IMV2=INMN
  IF(IMV1 /= 12) THEN
    IYR1=INYR
   ELSE
    IYR1=INYR-1
  ENDIF
  IYR2=INYR
  IT1=16-ILMO(IMV1)
  IT2=16
ENDIF

! Weights
ZW1=REAL(IT2-INDY,JPRB)/REAL(IT2-IT1,JPRB)
ZW2=1.0_JPRB-ZW1

! Interpolation and application of the RVOLCDEC factor (2-year
! exponential decay if NVOLCSTOP different from 99999999)
! --ALaakso: no exponential decay, RVOLCDEC is set to 1
RVOLCDEC=1
STRATAOD    (KIDIA:KFDIA,:,:) = RVOLCDEC*(ZW1*STRATAOD_M    (KIDIA:KFDIA,:,:,IMP1) + ZW2*STRATAOD_M    (KIDIA:KFDIA,:,:,IMP2))
STRATAAOD   (KIDIA:KFDIA,:,:) = RVOLCDEC*(ZW1*STRATAAOD_M   (KIDIA:KFDIA,:,:,IMP1) + ZW2*STRATAAOD_M   (KIDIA:KFDIA,:,:,IMP2))
STRATREFAOD (KIDIA:KFDIA,:,:) = RVOLCDEC*(ZW1*STRATREFAOD_M (KIDIA:KFDIA,:,:,IMP1) + ZW2*STRATREFAOD_M (KIDIA:KFDIA,:,:,IMP2))
STRATAAOD_LW(KIDIA:KFDIA,:,:) = RVOLCDEC*(ZW1*STRATAAOD_LW_M(KIDIA:KFDIA,:,:,IMP1) + ZW2*STRATAAOD_LW_M(KIDIA:KFDIA,:,:,IMP2))

! Computing the tropopause level (WMO lapse-rate criterion, 100 hPa if it
! fails) and removing the stratospheric forcing that is located below it
CALL CMIP_STRATO_TROPOPAUSE(KIDIA, KFDIA, KLON, KLEV, PAPF, PAPRS, ZPT, ZPTH, TROPOPAUSE)
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF (JK >= TROPOPAUSE(JL)) THEN
      STRATAOD(JL,JK,:)=0.0_JPRB
      STRATAAOD(JL,JK,:)=0.0_JPRB
      STRATREFAOD(JL,JK,:)=0.0_JPRB
      STRATAAOD_LW(JL,JK,:)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_PROCESS',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_AERO_PROCESS

!=============================================================================
SUBROUTINE CMIP_STRATO_TROPOPAUSE(KIDIA, KFDIA, KLON, KLEV, PAPF, PAPRS, PT, PTH, KTROPOPAUSE)

! Tropopause level: the highest model level (smallest index) that is in the
! troposphere, i.e. levels 1 ... KTROPOPAUSE-1 are in the stratosphere.
! WMO lapse-rate criterion; 100 hPa if the criterion fails.
! Used by CMIP_STRATO_AERO_PROCESS and by HAMM7_INTERFACE for the
! stratospheric aerosol optical diagnostics.

USE YOMCST, ONLY : RD, RG

INTEGER(KIND=JPIM),INTENT(IN)  :: KIDIA, KFDIA, KLON, KLEV
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAPF(KLON,KLEV)      ! full-level pressure
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAPRS(KLON,KLEV+1)   ! half-level pressure
REAL(KIND=JPRB)   ,INTENT(IN)  :: PT(KLON,KLEV)        ! full-level temperature
REAL(KIND=JPRB)   ,INTENT(IN)  :: PTH(KLON,KLEV+1)     ! half-level temperature
INTEGER(KIND=JPIM),INTENT(OUT) :: KTROPOPAUSE(KLON)

INTEGER(KIND=JPIM) :: JK, JL, JLEV
REAL(KIND=JPRB)    :: ZSIG, LAPSE_RATE, LAPSE_RATE_MEAN, DZ
REAL(KIND=JPRB)    :: ZTRPAUS(KLON), ZPAPHD(KLON)
LOGICAL            :: LTEST(KLON)
REAL(KIND=JPHOOK)  :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_TROPOPAUSE',0,ZHOOK_HANDLE)

DO JL=KIDIA,KFDIA
  ZTRPAUS(JL)=0.1_JPRB
  ZPAPHD(JL)=1.0_JPRB/PAPRS(JL,KLEV+1)
ENDDO

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! According to the WMO (1975), the tropopause is defined as the lowest
! level at which the lapse-rate decreases to 2°C/km or less, provided
! that the average lapse-rate between this level and all higher levels
! within 2 km does not exceed 2°C/km.(see Reichler et al.,2003)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
LTEST(:)=.FALSE.

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    ! As in cloudsc.F90, the pressure level is normalized by the
    ! surface pressure before checking that the level is located on
    ! the tropopause altitude.
    ZSIG=PAPF(JL,JK)*ZPAPHD(JL)
    IF (PAPF(JL,JK)>7500._JPRB.AND.PAPF(JL,JK)<55000._JPRB) THEN
      ! The lapse rate is computed for each layer (here we use the gas
      ! equation and the hydrostatic approximation):
      LAPSE_RATE=(PTH(JL,JK+1)-PTH(JL,JK))/(PAPRS(JL,JK+1)-PAPRS(JL,JK))*PAPF(JL,JK)/PT(JL,JK)*RG/RD
      IF (LAPSE_RATE <= 0.002_JPRB) THEN
        DZ=0
        JLEV=JK
        DO WHILE (DZ <= 2000_JPRB) ! Compute the delta(P) corresponding to 2km
          DZ=DZ+(PAPF(JL,JLEV)-PAPF(JL,JLEV-1))/PAPRS(JL,JLEV)*PTH(JL,JLEV)*RD/RG
          JLEV=JLEV-1
        END DO
        LAPSE_RATE_MEAN=(PT(JL,JK)-PT(JL,JLEV))/DZ ! Lapse rate over 2 km
        IF (LAPSE_RATE_MEAN <= 0.002_JPRB) THEN
          ZTRPAUS(JL)=MAX(ZSIG,ZTRPAUS(JL)) ! We kep the lowest value that fit the two conditions
          LTEST(JL)=.TRUE.
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDDO

! Use default tropopause at 100 hPa in case the above tropopause criteria fails
KTROPOPAUSE(KIDIA:KFDIA)=KLEV
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZSIG=PAPF(JL,JK)*ZPAPHD(JL)
    IF ((LTEST(JL) .AND. ZSIG>ZTRPAUS(JL)) .OR. &
    &   (.NOT.LTEST(JL) .AND. PAPF(JL,JK)>10000._JPRB)) THEN
      KTROPOPAUSE(JL)=MIN(KTROPOPAUSE(JL),JK)
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_TROPOPAUSE',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_TROPOPAUSE

!=============================================================================
SUBROUTINE CMIP_STRATO_AERO_OPTICS                         &
&(YDMODEL, KIDIA, KFDIA, KLON, KLEV, KBLK,                  &
& PAPRS, PAPF, PT, PTH, PGELAM, PSINLAT,                    &
& PAER_TAU, PAER_SSA, PAER_ASYM, PAER_TAU_LW)

!     PURPOSE.
!     --------
!     Merge the CMIP6/CMIP7 stratospheric aerosol optical properties into
!     the M7 aerosol optical properties used by the radiation scheme.

!     INTERFACE.
!     ----------
!     CALL *CMIP_STRATO_AERO_OPTICS* FROM *HAMM7_INTERFACE*, on the time
!     step before the radiation call and under the same condition as HAM_RAD
!     (NAEROOPT=2).

!     METHOD.
!     -------
!     1. Horizontal interpolation of the forcing to the model grid, only if
!        new data have been read (cached per NPROMA block).
!     2. Time interpolation and removal of the forcing below the tropopause.
!     3. Above the tropopause the M7 optical properties are replaced by the
!        CMIP ones; below the tropopause the M7 values are kept.
!        SW: tau = AOD, ssa = (AOD-AAOD)/AOD, g = REFAOD/(AOD-AAOD)
!        (REFAOD is the asymmetry factor weighted by the scattering optical
!        depth). LW: absorption only, tau = AAOD.
!        CMIP6 SW bands are reordered: IFS band 1..13 = CMIP6 band 2..14,
!        IFS band 14 = CMIP6 band 1. CMIP7 bands are in the IFS order.

!     AUTHOR.
!     -------
!     2026-11, based on the stratospheric aerosol part of RADIATION_SCHEME
!     (A.Laakso)

!---------------------------------------------------------------------

USE TYPE_MODEL, ONLY: MODEL
USE YOMRIP0,    ONLY: NINDAT

IMPLICIT NONE

TYPE(MODEL),       INTENT(IN)    :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA, KFDIA, KLON, KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLK                 ! NPROMA block index
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,KLEV+1)   ! half-level pressure
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPF(KLON,KLEV)      ! full-level pressure
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)        ! full-level temperature
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTH(KLON,KLEV+1)     ! half-level temperature
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KLON)         ! longitude
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLAT(KLON)        ! sine of latitude
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAER_TAU(KLON,KLEV,STRATO_CMIP_NSB)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAER_SSA(KLON,KLEV,STRATO_CMIP_NSB)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAER_ASYM(KLON,KLEV,STRATO_CMIP_NSB)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAER_TAU_LW(KLON,KLEV,STRATO_CMIP_NTB)

REAL(KIND=JPRB) :: ZAODSTRAT_M    (KLON,KLEV, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH)
REAL(KIND=JPRB) :: ZAAODSTRAT_M   (KLON,KLEV, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH)
REAL(KIND=JPRB) :: ZREFAODSTRAT_M (KLON,KLEV, STRATO_CMIP_NSB, STRATO_CMIP_NMONTH)
REAL(KIND=JPRB) :: ZAAODSTRAT_LW_M(KLON,KLEV, STRATO_CMIP_NTB, STRATO_CMIP_NMONTH)
REAL(KIND=JPRB) :: ZAODSTRAT      (KLON,KLEV, STRATO_CMIP_NSB)
REAL(KIND=JPRB) :: ZAAODSTRAT     (KLON,KLEV, STRATO_CMIP_NSB)
REAL(KIND=JPRB) :: ZREFAODSTRAT   (KLON,KLEV, STRATO_CMIP_NSB)
REAL(KIND=JPRB) :: ZAAODSTRAT_LW  (KLON,KLEV, STRATO_CMIP_NTB)
INTEGER(KIND=JPIM) :: ITROPPAUSE(KLON)

REAL(KIND=JPRB) :: ZTAU, ZSCAT
INTEGER(KIND=JPIM) :: JL, JK, JB, ISB

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_OPTICS',0,ZHOOK_HANDLE)

IF (.NOT. LCMIP_STRAT_INITDONE) THEN
  CALL ABOR1('CMIP_STRATO_AERO_OPTICS: CMIP_STRATO_AERO_INIT has not been called')
ENDIF

ASSOCIATE(YDAERSTRAT => YREAEROSTRAT)

! 1. Horizontal interpolation, only if new data have been read
IF (LSTRATAERO_UPDATED(KBLK)) THEN

  CALL CMIP_STRATO_AERO_INTERP (KIDIA, KFDIA, KLON, KLEV, 1, 0,       &
                        &     PAPRS, PGELAM, PSINLAT,                  &
                        &     ZAODSTRAT_M, ZAAODSTRAT_M, ZREFAODSTRAT_M, ZAAODSTRAT_LW_M)

  YDAERSTRAT%STRAT_AOD    (KIDIA:KFDIA,:,:,:,KBLK) = ZAODSTRAT_M    (KIDIA:KFDIA,:,:,:)
  YDAERSTRAT%STRAT_AAOD   (KIDIA:KFDIA,:,:,:,KBLK) = ZAAODSTRAT_M   (KIDIA:KFDIA,:,:,:)
  YDAERSTRAT%STRAT_REFAOD (KIDIA:KFDIA,:,:,:,KBLK) = ZREFAODSTRAT_M (KIDIA:KFDIA,:,:,:)
  YDAERSTRAT%STRAT_AAOD_LW(KIDIA:KFDIA,:,:,:,KBLK) = ZAAODSTRAT_LW_M(KIDIA:KFDIA,:,:,:)

  ! This block is up to date until new data are read
  LSTRATAERO_UPDATED(KBLK) = .FALSE.
ELSE
  ! no new data, use the last computed values
  ZAODSTRAT_M    (KIDIA:KFDIA,:,:,:) = YDAERSTRAT%STRAT_AOD    (KIDIA:KFDIA,:,:,:,KBLK)
  ZAAODSTRAT_M   (KIDIA:KFDIA,:,:,:) = YDAERSTRAT%STRAT_AAOD   (KIDIA:KFDIA,:,:,:,KBLK)
  ZREFAODSTRAT_M (KIDIA:KFDIA,:,:,:) = YDAERSTRAT%STRAT_REFAOD (KIDIA:KFDIA,:,:,:,KBLK)
  ZAAODSTRAT_LW_M(KIDIA:KFDIA,:,:,:) = YDAERSTRAT%STRAT_AAOD_LW(KIDIA:KFDIA,:,:,:,KBLK)
ENDIF

! 2. Time interpolation and removal of the data below the tropopause
CALL CMIP_STRATO_AERO_PROCESS (YDMODEL, KIDIA, KFDIA, KLON, KLEV, 1, 0,          &
                     &     NINDAT, YDMODEL%YRML_GCONF%YRRIP%NSTADD,              &
                     &     PAPF, PAPRS, PT, PTH, PGELAM,                         &
                     &     ZAODSTRAT_M, ZAAODSTRAT_M, ZREFAODSTRAT_M, ZAAODSTRAT_LW_M, &
                     &     ZAODSTRAT, ZAAODSTRAT, ZREFAODSTRAT, ZAAODSTRAT_LW, ITROPPAUSE)

! 3. Above the tropopause, replace the M7 optical properties by the CMIP ones
DO JL = KIDIA, KFDIA
  DO JK = 1, ITROPPAUSE(JL)-1

    ! SW
    DO JB = 1, STRATO_CMIP_NSB
      IF (LCMIP_STRATAER_CMIP6) THEN
        ! IFS wavelength intervals 1..14 as defined in SUSRTAER correspond
        ! to 2..14,1 in the CMIP6 forcing
        ISB = JB + 1
        IF (JB == STRATO_CMIP_NSB) ISB = 1
      ELSE
        ! CMIP7 wavelengths are already in the right order
        ISB = JB
      ENDIF
      ZTAU  = ZAODSTRAT(JL,JK,ISB)
      ZSCAT = ZAODSTRAT(JL,JK,ISB) - ZAAODSTRAT(JL,JK,ISB)
      PAER_TAU(JL,JK,JB) = ZTAU
      IF (ZTAU > 0.0_JPRB) THEN
        PAER_SSA(JL,JK,JB) = ZSCAT / ZTAU
      ELSE
        PAER_SSA(JL,JK,JB) = 0.0_JPRB
      ENDIF
      IF (ZSCAT > 0.0_JPRB) THEN
        PAER_ASYM(JL,JK,JB) = ZREFAODSTRAT(JL,JK,ISB) / ZSCAT
      ELSE
        PAER_ASYM(JL,JK,JB) = 0.0_JPRB
      ENDIF
    ENDDO

    ! LW, only absorption
    DO JB = 1, STRATO_CMIP_NTB
      PAER_TAU_LW(JL,JK,JB) = ZAAODSTRAT_LW(JL,JK,JB)
    ENDDO

  ENDDO
ENDDO

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('MO_HAM_CMIP_STRATO_AERO:CMIP_STRATO_AERO_OPTICS',1,ZHOOK_HANDLE)

END SUBROUTINE CMIP_STRATO_AERO_OPTICS

END MODULE MO_HAM_CMIP_STRATO_AERO
