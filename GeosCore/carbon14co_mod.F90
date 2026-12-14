!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: carbon14co_mod.F90
!
! !DESCRIPTION: Applies OH loss and radioactive decay to carbon-14 monoxide
!  and its tagged tracers.
!
! !INTERFACE:
!
MODULE Carbon14CO_Mod
!
! !USES:
!
  USE PRECISION_MOD    ! For GEOS-Chem Precision (fp)

  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC  :: Chem14CO

!EOP
!------------------------------------------------------------------------------
!BOC
CONTAINS
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Chem14CO
!
! !DESCRIPTION: Applies OH oxidation and radioactive decay to total 14CO and
!  source-tagged 14CO tracers using their shared OH field.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Chem14CO( Input_Opt, State_Chm, State_Grid, State_Met, State_Diag, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE HCO_Utilities_GC_Mod, ONLY : HCO_GC_EvalFld
    USE Input_Opt_Mod,        ONLY : OptInput
    USE Species_Mod,          ONLY : SpcConc
    USE State_Chm_Mod,        ONLY : ChmState
    USE State_Diag_Mod,       ONLY : DgnState
    USE State_Grid_Mod,       ONLY : GrdState
    USE State_Met_Mod,        ONLY : MetState
    USE Time_Mod,             ONLY : Get_TS_Chem
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt        ! Input options
    TYPE(GrdState), INTENT(IN)    :: State_Grid       ! Grid state
    TYPE(MetState), INTENT(IN)    :: State_Met        ! Meteorology state
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    TYPE(DgnState), INTENT(INOUT) :: State_Diag ! History diagnostics        ! Chemistry state
!
! !OUTPUT PARAMETERS:
!
    INTEGER, INTENT(OUT)          :: RC               ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: I, J, L, S, TotalID
    REAL(fp) :: DtChem
    REAL(fp) :: Global_OH(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(f8) :: Rate(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(f8) :: Survival(State_Grid%NX,State_Grid%NY,State_Grid%NZ)
    REAL(f8) :: KLO1, KLO2, KHI1, KHI2, XYRAT1, XYRAT2
    REAL(f8) :: BLOG1, BLOG2, FEXP1, FEXP2, KCO1, KCO2
    REAL(f8) :: Temp, NumDen, M0, M1, C14O_Lost
    REAL(f8) :: OHLossRate, NetRate, Exposure, MeanMass
    REAL(f8) :: ColumnMass, ColumnOH, ColumnDecay
    LOGICAL :: ArchiveBudget
    REAL(f8), PARAMETER :: K_14C = 3.8394d-12

    TYPE(SpcConc), POINTER :: Spc(:)

    RC = GC_SUCCESS
    DtChem = Get_TS_Chem()
    Spc => State_Chm%Species
    CALL HCO_GC_EvalFld( Input_Opt, State_Grid, 'GLOBAL_OH', Global_OH, RC )
    IF ( RC /= GC_SUCCESS ) THEN
       CALL GC_Error( 'Cannot retrieve GLOBAL_OH from HEMCO!', RC, &
                      ' -> at Chem14CO (in GeosCore/carbon14co_mod.F90)' )
       RETURN
    ENDIF

    ! Only total 14CO uses the column budget diagnostics. Keep its
    ! vertical accumulation in the existing order.
    TotalID = 0
    ArchiveBudget = State_Diag%Archive_Carbon14COBurden .OR. &
                    State_Diag%Archive_Carbon14COOHLoss .OR. &
                    State_Diag%Archive_Carbon14CODecay
    IF ( ArchiveBudget ) THEN
       DO S = 1, State_Chm%nSpecies
          IF ( State_Chm%SpcData(S)%Info%Name == '14CO' ) TotalID = S
       ENDDO
    ENDIF

    ! Share the pressure-dependent rate and unscaled survival factor across
    ! tracers. One team handles the rates and each independent tracer row.
    !$OMP PARALLEL DEFAULT(SHARED)                                         &
    !$OMP PRIVATE(I,J,L,S,Temp,NumDen,KLO1,KLO2,KHI1,KHI2,XYRAT1,XYRAT2,    &
    !$OMP         BLOG1,BLOG2,FEXP1,FEXP2,KCO1,KCO2,M0,M1,C14O_Lost,    &
    !$OMP         OHLossRate,NetRate,Exposure,MeanMass,                     &
    !$OMP         ColumnMass,ColumnOH,ColumnDecay)
    !$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX
       Temp   = State_Met%T(I,J,L)
       NumDen = State_Met%AIRNUMDEN(I,J,L)

       ! OH + CO -[M]-> HOCO
       KLO1   = 5.9d-33 * (300d0/Temp)**( 1.0d0)
       KHI1   = 1.1d-12 * (300d0/Temp)**(-1.3d0)
       XYRAT1 = KLO1 * NumDen / KHI1
       BLOG1  = LOG10(XYRAT1)
       FEXP1  = 1d0 / (1d0 + BLOG1*BLOG1)
       KCO1   = KLO1 * NumDen * 0.6**FEXP1 / (1d0 + XYRAT1)

       ! OH + CO -[M]-> H + CO2
       KLO2   = 1.5d-13 * (300d0/Temp)**( 0.0d0)
       KHI2   = 2.1d+09 * (300d0/Temp)**(-6.1d0)
       XYRAT2 = KLO2 * NumDen / KHI2
       BLOG2  = LOG10(XYRAT2)
       FEXP2  = 1d0 / (1d0 + BLOG2*BLOG2)
       KCO2   = KLO2 * 0.6**FEXP2 / (1d0 + XYRAT2)
       Rate(I,J,L) = KCO1 + KCO2
       OHLossRate = Rate(I,J,L) * REAL(Global_OH(I,J,L),f8)
       NetRate = OHLossRate + K_14C
       Survival(I,J,L) = EXP( -(NetRate * DtChem) )
    ENDDO
    ENDDO
    ENDDO
    !$OMP END DO

    !$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
    DO S = 1, State_Chm%nSpecies
    DO J = 1, State_Grid%NY
       IF ( S == TotalID ) THEN
          DO I = 1, State_Grid%NX
             ColumnMass  = 0.0_f8
             ColumnOH    = 0.0_f8
             ColumnDecay = 0.0_f8
             DO L = 1, State_Grid%NZ
                OHLossRate = Rate(I,J,L) * REAL(Global_OH(I,J,L),f8)
                NetRate = OHLossRate + K_14C
                Exposure = NetRate * DtChem
                M0 = Spc(S)%Conc(I,J,L)
                M1 = M0 * Survival(I,J,L)
                C14O_Lost = M0 - M1
                Spc(S)%Conc(I,J,L) = M0 - C14O_Lost

                ! Integrate each rate against the same evolving mass.
                ! Use the series near zero to avoid cancellation.
                IF ( ABS(Exposure) < 1.0e-5_f8 ) THEN
                   MeanMass = M0 * ( 1.0_f8 - Exposure/2.0_f8 + Exposure**2/6.0_f8 )
                ELSE
                   MeanMass = C14O_Lost / Exposure
                ENDIF
                ColumnMass  = ColumnMass + Spc(S)%Conc(I,J,L)
                ColumnOH    = ColumnOH + OHLossRate * MeanMass
                ColumnDecay = ColumnDecay + K_14C * MeanMass
             ENDDO
             IF ( State_Diag%Archive_Carbon14COBurden ) State_Diag%Carbon14COBurden(I,J) = ColumnMass
             IF ( State_Diag%Archive_Carbon14COOHLoss ) State_Diag%Carbon14COOHLoss(I,J) = ColumnOH
             IF ( State_Diag%Archive_Carbon14CODecay ) State_Diag%Carbon14CODecay(I,J) = ColumnDecay
          ENDDO
       ELSE
          DO L = 1, State_Grid%NZ
          DO I = 1, State_Grid%NX
             M0 = Spc(S)%Conc(I,J,L)
             M1 = M0 * Survival(I,J,L)
             C14O_Lost = M0 - M1
             Spc(S)%Conc(I,J,L) = M0 - C14O_Lost
          ENDDO
          ENDDO
       ENDIF
    ENDDO
    ENDDO
    !$OMP END DO
    !$OMP END PARALLEL

    NULLIFY( Spc )

  END SUBROUTINE Chem14CO
!EOC

END MODULE Carbon14CO_Mod
