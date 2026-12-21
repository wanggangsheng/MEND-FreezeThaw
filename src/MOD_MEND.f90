MODULE MOD_MEND  
    ! File:   TMEND.F90
    ! Author: GANGSHENG WANG @ ORNL
    ! Updated: April 28, 2015
    ! Created on February 26, 2013, 11:02 AM
    ! Updated on 7/15/2015
#ifdef USE_MPI
    USE mpi
#endif

    USE MOD_MEND_TYPE
    USE MOD_USRFS
    IMPLICIT NONE

    PRIVATE:: subMEND_INI
    PRIVATE:: subMEND_output
    PRIVATE:: subMEND_output_rate
    PRIVATE:: subMEND_RUN
    PRIVATE:: subMEND
    PRIVATE:: subMEND_PAR
    PRIVATE:: subMEND_CPOOL_UPDATE1
    PRIVATE:: subMEND_NPOOL_UPDATE1
    PRIVATE:: subMEND_CN_UPDATE0
    PRIVATE:: subMEND_CN_UPDATE
    PRIVATE:: sOUT_OPT_VAR_Extract
    PRIVATE:: fCN_UPDATE
    
    PUBLIC :: sINP_Read
    PUBLIC :: sOUT_Day2Mon
    PUBLIC :: sOUT_OPT
    PUBLIC :: sOUT_ALL_tscale
    PUBLIC :: sCOFI_PAR
    PUBLIC :: sSOBOL_VAR_Read
    PUBLIC :: sSOBOL_VAR_OBJ0
    PUBLIC :: sSOBOL_VAR_OBJ
    PUBLIC :: subMEND_Files_Open
    PUBLIC :: subMEND_Files_Close
    

    PUBLIC:: fMEND_OBJ
    PUBLIC:: fV_MM     !!Michaelis-Menten Kinetics
    PUBLIC:: sAdsorption      !!adsorption-desorption
    
    PUBLIC:: fTArrhenius
    PUBLIC:: fTArh0
    PUBLIC:: fTArh
    PUBLIC:: fT_Linear
    PUBLIC:: fT_CUE
    PUBLIC:: fTAG
    PUBLIC:: fTQ10
    PUBLIC:: fTQ10_MEND
    
    PUBLIC:: fSWP2SWC
    PUBLIC:: fSWC2SWP
    PUBLIC:: fSWP0
    PUBLIC:: fSWP
    PUBLIC:: fSWP_Death
    PUBLIC:: fSWP_OPT
    PUBLIC:: fSWP_CLM
    PUBLIC:: fSWPsat
    PUBLIC:: fSWP_A2D
    PUBLIC:: fSWP_D2A
    PUBLIC:: fALT_DEC
    PUBLIC:: fALT_A2D
    PUBLIC:: fALT_D2A !qss:2024/02/02
    PUBLIC:: fWFP_PieceWise0
    PUBLIC:: fWFP_PieceWise
    PUBLIC:: fO2_CONC
    PUBLIC:: fO2_scalar
    PUBLIC:: fracDOM
    PUBLIC:: KSWC
    PUBLIC:: fracNO3_Leaching
    PUBLIC:: fNLimit_MB
    PUBLIC:: fpH
    PUBLIC:: fpH0
    PUBLIC:: fPermil
    PUBLIC:: subFreezeThawFront_Generate
    
    PUBLIC:: fTort
    PUBLIC:: subDiffusivity
    PUBLIC:: fPa
    PUBLIC:: fDCair
    PUBLIC:: fNOxAir
    PUBLIC:: fGasEfflux
    
CONTAINS
    !!----------------------------------------------------------------------------
    !! [1] MEND MODEL: INITILIZATION, MODEL, RUN CONTROL, COMPUTATION OF OBF
    !! [2] MODEL KINETICS
    !! [3] SOIL TEMPERATURE SCALAR
    !! [4] SOIL WATER SCALAR
    !! [5] SOIL pH SCALAR
    !! [6] ISOTOPES
    !! [7] OUTPUT PROCESSING: VARIABLE EXTRACTION, TIME SCALE CONVERSION
    !!----------------------------------------------------------------------------

    !=============================================================================
    !MEND: Microbial-Enzyme Decomposition (Decomposition, Nitrification, & Denitrification))
    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_INI(sINI)
        !model initialization

        !!ARGUMENTS:
        TYPE(sMEND_INI), intent(inout) :: sINI
    
        !!LOCAL VARIABLES:
        TYPE(sMEND_INP):: sINP
        !    INTEGER nObs_time, nObs_var, nObs_col != nSoil*nSubstrate*nObs_var  !# of columns in observation data file

        INTEGER i, j, k, lp
        INTEGER ifobs
        REAL(8) frISO(const_nISO) !!, frISOadd(const_nISO)
        REAL(8) frac(3), CN_DOM, rCN_LIG2LAB  !!rCN_LIG2LAB = CN_LIGNIN/CN_LABILE

        CHARACTER(len = 100) sRead!!propName(nProp) !name of 10 properties
        !    INTEGER iRead  !!iTemp
        REAL(8) rRead  !!rTemp
    
        if(sINI%iModel.eq.3) then !!Sobol analysis
            CALL subMEND_Files_Open(sINI)
        end if
        sINI%iError = 0  !! sINI%iError <0  indicates mass balance error
        ifobs = 2  !! file unit number
        !
        !    !!READ observations for model calibration
        lp = 0
        do i=1,sINI%nVARopt
            j = sINI%VARopt_int(i,1)
            sRead = trim(sINI%dirinp)//trim(sINI%VARfile(j))
            open(unit = ifobs, file = sRead, status = 'old')
            read(ifobs,*)
            read(ifobs,*)
            do k=1,sINI%VARopt_int(i,2)
                lp = lp + 1
                read(ifobs,*)sINI%dOBS_opt(lp,1:2)
                sINI%dOBS_opt(lp,3) = i
            end do
            close(ifobs)
        end do
    
        !    do i=1,sINI%nOBS_tot
        !        print*,sINI%dOBS_opt(i,1:2)
        !    end do

        !
        frISO(2) = const_Rstd(1)/(1d0 + const_Rstd(1)) !standard ratio of C14/C12 - 1e-12
        frISO(1) = 1d0 - frISO(2) !e.g., C12

        !
        !! sINP%CPOOL
        !    sINI % soilDepth    = sINI%dINI(1)  !![cm], soil depth
        sINI % fTexture     = (/sINI%dINI(2),1.d0-sINI%dINI(2)-sINI%dINI(3),sINI%dINI(3)/) !!fraction of SAND, SILT, CLAY
        sINI % CN_MB_avg    = sINI%dINI(4)
        sINI % CN_MB_min    = sINI%dINI(5)
        sINI % CN_MB_max    = sINI%dINI(6)
        sINI % CN_ENZP      = (/sINI%dINI(7), sINI%dINI(8)/)
        sINI % CN_ENZM      = sINI%dINI(9)
        !!fQOM = sINI%dINI(10)
    
        !carbon pools
        sINP % CPOOL % POM = sINI%dINI(12) * (/sINI%LCI0, 1.d0 - sINI%LCI0/) ![mg C/g soil],Particulate Organic Carbon, size of {} determined by nPOM, !(/DBLE(0.958), DBLE(2.290)/)  !reshape((/DBLE(0.958), DBLE(2.290)/),shape(sINP%CPOOL%POM))
        sINP % CPOOL % MOM = sINI%dINI(13)*(1.d0 - sINI%dINI(10)) ![mg C/g soil],Mineral Associate Organic Carbon  !DBLE(27.868)
        sINP % CPOOL % QOM = sINI%dINI(13) * sINI%dINI(10) ![mg C/g soil],adsorbed phase of DOM  !DBLE(0.100)
        sINP % CPOOL % DOMT = sINI%dINI(14) ![mg C/g soil],Dissolved Organic Carbon     !DBLE(0.210)
        if(sINI%iKinetics.eq.10) then
            sINP % CPOOL % DOM = 0.25d0*sINP % CPOOL % DOMT ![mg C/g soil],Dissolved Organic Carbon     !DBLE(0.210)
        else
            sINP % CPOOL % DOM = sINP % CPOOL % DOMT
        end if
        sINP % CPOOL % DOMS = sINP % CPOOL % DOMT - sINP % CPOOL % DOM ![mg C/g soil],Dissolved Organic Carbon     !DBLE(0.210)
        sINP % CPOOL % MB  = sINI%dINI(15) ![mg C/g soil],Microbial Biomass Carbon  !DBLE(0.640)
        sINP % CPOOL % MBA = sINP % CPOOL % MB * sINI % r0 ![mg C/g soil],Active Microbial Biomass Carbon  !DBLE(0.640)
        sINP % CPOOL % MBD = sINP % CPOOL % MB * (1.d0 - sINI % r0) ![mg C/g soil],Active Microbial Biomass Carbon  !DBLE(0.640)
        sINP % CPOOL % ENZP= (/sINI%dINI(16),sINI%dINI(17)/)!!(/1.1d-3, 1.1d-3/) ![mg C/g soil],ENZyme for POM        !reshape((/DBLE(1.1d-3),DBLE(1.1d-3)/),shape(sINP%CPOOL%ENZP))
        sINP % CPOOL % ENZM= sINI%dINI(18) !!1.4d-3 ![mg C/g soil],Enzyme for MAOC
        sINP % CPOOL % ENZNm = 0.d0
        sINP % MNPOOL % CO2 = 0.d0 ![mg C/g soil],CO2 in the soil
        CALL subMEND_CPOOL_UPDATE1(sINP % CPOOL)
    
        IF(.not.sINI%Carbon_only) THEN
            !!CN_SOM = sINI%dINI(19)
            !!CN_POM = sINI%dINI(20)
            !!CN_MOM = sINI%dINI(21)
            CN_DOM = sINI%dINI(22)
            !!CN_MB = sINI%dINI(23)
            !!COMPUTE CN_POM1 = rRead
            frac = (/sINP % CPOOL % POM(1)/(sINI%dINI(13)+sINI%dINI(12)),&
                sINP % CPOOL % POM(2)/(sINI%dINI(13)+sINI%dINI(12)), &
                sINI%dINI(13)/(sINI%dINI(13)+sINI%dINI(12))/)
            rRead = frac(1)/(1.D0/sINI%dINI(19) - frac(3)/sINI%dINI(21) - frac(2)/const_CN_Cellulose)
        
            sINP % NPOOL % POM(1)= sINP % CPOOL % POM(1)/rRead !!sINI%dINI(20)  !!lignin
            sINP % NPOOL % POM(2)= sINP % CPOOL % POM(2)/const_CN_Cellulose  !!cellulose
            sINP % NPOOL % MOM   = sINP % CPOOL % MOM/sINI%dINI(21)
            sINP % NPOOL % QOM   = sINP % CPOOL % QOM/sINI%dINI(21)
            sINP % NPOOL % DOM   = sINP % CPOOL % DOM/sINI%dINI(22)
            sINP % NPOOL % DOMS   = sINP % CPOOL % DOMS/sINI%dINI(22)
            sINP % NPOOL % DOMT   = sINP % CPOOL % DOMT/sINI%dINI(22)
            sINP % NPOOL % MBA   = sINP % CPOOL % MBA/sINI%dINI(23)
            sINP % NPOOL % MBD   = sINP % CPOOL % MBD/sINI%dINI(23)
            sINP % NPOOL % ENZP  = sINP % CPOOL % ENZP/sINI % CN_ENZP
            sINP % NPOOL % ENZM  = sINP % CPOOL % ENZM/sINI % CN_ENZM

            sINP % MNPOOL % NH4     = 0.5d0*sINI%dINI(24)
            sINP % MNPOOL % NH4ads  = 0.5d0*sINI%dINI(24)
            sINP % MNPOOL % NO3  = sINI%dINI(25)
        
            sINP % MNPOOL % NO2 = 0.1d0*sINP % MNPOOL % NO3
            sINP % MNPOOL % NO = 0.05d0*sINP % MNPOOL % NO3
            sINP % MNPOOL % N2O = sINP % MNPOOL % NO
            sINP % MNPOOL % N2 = 1d-2 !!sINP % MNPOOL % NO
        
            rRead = sINP % MNPOOL % NH4 + sINP % MNPOOL % NO3 + sINP % MNPOOL % NO2 &
                + sINP % MNPOOL % NO + sINP % MNPOOL % N2O + sINP % MNPOOL % N2
            rRead = rRead/(sum(sINP % NPOOL % POM) + sINP % NPOOL % MOM)
            sINP % CPOOL % ENZNmt = rRead*(sum(sINP % CPOOL % ENZP) + sINP % CPOOL % ENZM)
            sINP % CPOOL % ENZNm = sINP % CPOOL % ENZNmt/const_nENZNm
            sINP % NPOOL % ENZNm = sINP % CPOOL % ENZNm/sINI % CN_ENZM
        
            CALL subMEND_CPOOL_UPDATE1(sINP % CPOOL)  !!2019-04-28
            CALL subMEND_NPOOL_UPDATE1(sINP % NPOOL, sINP % MNPOOL)
            CALL subMEND_CN_UPDATE0(sINP % CPOOL, sINP % NPOOL, sINP%MNPOOL, sINP % CN)
            sINP%CN0 = sINP % CN  !! Initial C:N Values

            !!COMPUTE CN_LITT(3), CN_WOOD(2), CN_ROOT(3)
            rCN_LIG2LAB = sINI%dINI(26)

            sINI % CN_LITT(2) = const_CN_Cellulose
            sINI % CN_WOOD(2) = const_CN_Cellulose
            sINI % CN_ROOT(2) = const_CN_Cellulose

            !        sINI % CN_LITT(1) = frac(1)/(1.D0/sINI%CN_LITT_avg - frac(3)/sINI % CN_LITT(3) - frac(2)/sINI % CN_LITT(2))
            frac = sINI%SIN_frac
            sINI % CN_LITT(3) = (frac(1)/rCN_LIG2LAB + frac(3))/(1.D0/sINI%CN_LITT_avg - frac(2)/sINI % CN_LITT(2))
            sINI % CN_LITT(1) = sINI % CN_LITT(3)*rCN_LIG2LAB

            rRead = sum(sINI%SIN_other(1,:))
            if(rRead.lt.1.D-20) then
                frac = 1.D0/3
            else
                frac = sINI%SIN_other(1,:)/rRead
            end if
            sINI % CN_WOOD(3) = (frac(1)/rCN_LIG2LAB + frac(3))/(1.D0/sINI%CN_WOOD_avg - frac(2)/sINI % CN_WOOD(2))
            sINI % CN_WOOD(1) = sINI % CN_WOOD(3)*rCN_LIG2LAB

            rRead = sum(sINI%SIN_other(2,:))
            if(rRead.lt.1.D-20) then
                frac = 1.D0/3
            else
                frac = sINI%SIN_other(2,:)/rRead
            end if

            sINI % CN_ROOT(3) = (frac(1)/rCN_LIG2LAB + frac(3))/(1.D0/sINI%CN_ROOT_avg - frac(2)/sINI % CN_ROOT(2))
            sINI % CN_ROOT(1) = sINI % CN_ROOT(3)*rCN_LIG2LAB
        
        !!! moved to MEND_IN.F90, because it will result in SIN_NH4 or SIN_NO3 divided by soilDepth repeatedly during multiple runs (e.g., parameter optimization)
        !!!----------------------------------------------------------------------------------------------
        !!!        sINI%SIN_NH4 = sINI%SIN_NH4/sINI%soilDepth  !!convert [mg N/cm2/h] to [mg N/cm3/h]
        !!!        sINI%SIN_NO3 = sINI%SIN_NO3/sINI%soilDepth  !!convert [mg N/cm2/h] to [mg N/cm3/h]
        !!!----------------------------------------------------------------------------------------------
        
        !        print*,sINI%SIN_NH4(1:5)
        !        print*,sINI%SIN_NO3(1:5)
        !        print*,sINI % CN_LITT
        !        print*,sINI % CN_WOOD
        !        print*,sINI % CN_ROOT
        !        print*,"debug"
        END IF !!IF(.not.sINI%Carbon_only)


        !!ISOTOPE:
        !    do j = 1, const_nPOM
        !        sINP % CPOOLIFR % POM(j) = frISO
        !        sINP % CPOOLIFR % ENZP(j) = frISO
        !
        !        sINP % CPOOLI % POM(j) = sINP % CPOOLIFR % POM(j) * sINP % CPOOL % POM(j)
        !        sINP % CPOOLI % ENZP(j) = sINP % CPOOLIFR % ENZP(j) * sINP % CPOOL % ENZP(j)
        !
        !!!        sINP % CADDI % POMadd(j) = sINP % CADD % POMadd(j) * frISOadd
        !    end do
        !
        !!!    sINP % CADDI % DOMadd = sINP % CADD % DOMadd * frISOadd
        !
        !    sINP % CPOOLIFR % MOM = frISO
        !    sINP % CPOOLIFR % ENZM = frISO
        !    sINP % CPOOLIFR % QOM = frISO
        !    sINP % CPOOLIFR % DOM = frISO
        !    sINP % CPOOLIFR % MB = frISO
        !    sINP % CPOOLIFR % MBA = frISO
        !    sINP % CPOOLIFR % MBD = frISO
        !    sINP % CPOOLIFR % CO2 = frISO

        !     print*, "C12 added = ",sINP%CADDI(1)
        !     print*, "C14 added = ",sINP%CADDI(2)

        !    sINP % CPOOLI % MOM = sINP % CPOOLIFR % MOM * sINP % CPOOL % MOM
        !    sINP % CPOOLI % ENZM = sINP % CPOOLIFR % ENZM * sINP % CPOOL % ENZM
        !    sINP % CPOOLI % QOM = sINP % CPOOLIFR % QOM * sINP % CPOOL % QOM
        !    sINP % CPOOLI % DOM = sINP % CPOOLIFR % DOM * sINP % CPOOL % DOM
        !    sINP % CPOOLI % MB = sINP % CPOOLIFR % MB * sINP % CPOOL % MB
        !    sINP % CPOOLI % MBA = sINP % CPOOLIFR % MBA * sINP % CPOOL % MBA
        !    sINP % CPOOLI % MBD = sINP % CPOOLIFR % MBD * sINP % CPOOL % MBD
        !    sINP % CPOOLI % CO2 = sINP % CPOOLIFR % CO2 * sINP % CPOOL % CO2


        !    do j = 1, const_nISO
        !        sINP % CPOOLI(j) % SOM  = sum(sINP % CPOOLI(j) % POM) &
        !        &                       + sINP % CPOOLI(j) % MOM + sINP % CPOOLI(j) % QOM
        !    end do
        !    sINP % CPOOLIFR % SOM = sINP % CPOOLI % SOM/sINP % CPOOL % SOM
        !
        !    do j = 1, const_nISO - 1
        !        do k = 1, const_nPOM
        !            sINP % CPOOLI_SIG(j) % POM(k) = &
        !            & fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % POM(k), sINP % CPOOLI(j + 1) % POM(k))
        !            sINP % CPOOLI_SIG(j) % ENZP(k) = &
        !            & fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % ENZP(k), sINP % CPOOLI(j + 1) % ENZP(k))
        !        end do
        !
        !        sINP % CPOOLI_SIG(j) % MOM = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % MOM, sINP % CPOOLI(j + 1) % MOM)
        !        sINP % CPOOLI_SIG(j) % QOM = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % QOM, sINP % CPOOLI(j + 1) % QOM)
        !        sINP % CPOOLI_SIG(j) % MB = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % MB, sINP % CPOOLI(j + 1) % MB)
        !        sINP % CPOOLI_SIG(j) % MBA = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % MBA, sINP % CPOOLI(j + 1) % MBA)
        !        sINP % CPOOLI_SIG(j) % MBD = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % MBD, sINP % CPOOLI(j + 1) % MBD)
        !        sINP % CPOOLI_SIG(j) % DOM = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % DOM, sINP % CPOOLI(j + 1) % DOM)
        !        sINP % CPOOLI_SIG(j) % ENZM = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % ENZM, sINP % CPOOLI(j + 1) % ENZM)
        !        sINP % CPOOLI_SIG(j) % CO2 = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % CO2, sINP % CPOOLI(j + 1) % CO2)
        !        sINP % CPOOLI_SIG(j) % SOM = fPermil(0, const_Rstd(j), sINP % CPOOLI(1) % SOM, sINP % CPOOLI(j + 1) % SOM)
        !    end do !j = 1, const_nISO - 1

        if (sINI % iModel .eq. 0 .or. sINI % iModel .eq. 3) then !output results for model simulation
            !        write(sINI%iFout_VAR_hour, '(i10,13e20.3,13e20.3,13e20.3)') &
            !                    0, sINP % CPOOL,sINP % CPOOLI(1),sINP % CPOOLI(2)
            write(sINI%iFout_VAR_hour, '(i10,200e20.3)') &
                0, sINP % CPOOL, sINP%MNPOOL, sINP%NPOOL, sINP%CN !!,sINP % CPOOLI(1),sINP % CPOOLI(2)
        end if


        sINI % sINP = sINP
    !    DEALLOCATE(dINI)
    END !!subroutine subMEND_INI

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_INI_Read(dINI,sFile_INI)
        !model initialization

        !!ARGUMENTS:
        REAL(8), ALLOCATABLE :: dINI(:)
        CHARACTER(LEN=*) sFile_INI
    
        !!LOCAL VARIABLES:
        INTEGER nProp !# of soil properties
        INTEGER j !!i, j, k, lp
        INTEGER ifini !!, ifobs

        CHARACTER(len = 100) sRead!!propName(nProp) !name of 10 properties
        INTEGER iRead  !!iTemp

        ifini = 1
        open(unit = ifini, file = sFile_INI, status = 'old')
        read(ifini, *) sRead, nProp
        read(ifini, *) sRead !!Line-2
        read(ifini, *) sRead !!Line-3: head: !!ID	Property	 Value
    
        ALLOCATE(dINI(nProp))
   
        do j = 1, nProp
            read(ifini, *) iRead, sRead, dINI(j)
        end do
        close(ifini)
    END !!SUBROUTINE subMEND_INI_READ

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_CPOOL_UPDATE1(CPOOL)
        !!ARGUMENTS:
        TYPE(sMEND_POOL), intent(inout) :: CPOOL

        CPOOL % MB  = CPOOL % MBA + CPOOL % MBD
        CPOOL % ENZD = sum(CPOOL%ENZP) + CPOOL%ENZM
    
        CPOOL % ENZNmt = sum(CPOOL%ENZNm)
        CPOOL % ENZ = CPOOL % ENZD + CPOOL % ENZNmt
    
        !    CPOOL%DOMT = CPOOL%DOM + CPOOL%DOMS
        CPOOL % POMT = sum(CPOOL%POM)
        CPOOL % MOMT = CPOOL%MOM + CPOOL%QOM
        CPOOL % SOM = CPOOL % POMT + CPOOL % MOMT + CPOOL%DOMT
        CPOOL % TOM = CPOOL%SOM + CPOOL%MB + CPOOL%ENZ
        CPOOL % TM  = CPOOL % TOM
    END !!SUBROUTINE subMEND_POOL_UPDATE1(CPOOL)

    !-----------------------------------------------------------------------------

    SUBROUTINE subMEND_NPOOL_UPDATE1(NPOOL, MNPOOL)
        !!ARGUMENTS:
        TYPE(sMEND_POOL)    , intent(inout) :: NPOOL
        TYPE(sMEND_POOL_MN) , intent(inout) :: MNPOOL

        NPOOL % MB  = NPOOL % MBA + NPOOL % MBD
        NPOOL % ENZD = sum(NPOOL%ENZP) + NPOOL%ENZM
    
        NPOOL % POMT = sum(NPOOL%POM)
        NPOOL % MOMT = NPOOL%MOM + NPOOL%QOM
        NPOOL % SOM = NPOOL % POMT + NPOOL % MOMT + NPOOL%DOMT
    
        NPOOL % ENZNmt = sum(NPOOL%ENZNm)
        NPOOL % ENZ = NPOOL % ENZD + NPOOL % ENZNmt
    
        !    NPOOL%DOMT = NPOOL%DOM + NPOOL%DOMS
        NPOOL % TOM = NPOOL%SOM + NPOOL%MB + NPOOL%ENZ
    
        MNPOOL%NOx      = MNPOOL%NO3 + MNPOOL%NO2 + MNPOOL%NO + MNPOOL%N2O
        MNPOOL%NO32     = MNPOOL%NO3 + MNPOOL%NO2
        MNPOOL%NH4tot   = MNPOOL%NH4 + MNPOOL%NH4ads
        MNPOOL%NGas     = MNPOOL%NO + MNPOOL%N2O + MNPOOL%N2
        MNPOOL%Nmine_Free   = MNPOOL%NH4 + MNPOOL%NOx + MNPOOL%N2
        MNPOOL%Nmine_Solid  = MNPOOL%NH4tot + MNPOOL%NO32
        MNPOOL%Nmine        = MNPOOL%Nmine_Free + MNPOOL%NH4ads
    
        NPOOL % TM  = NPOOL % TOM + MNPOOL%Nmine
    END !!SUBROUTINE subMEND_POOL_UPDATE1(NPOOL)

    !-----------------------------------------------------------------------------
    REAL(8) FUNCTION fCN_UPDATE(CPOOL, NPOOL, CN0)
        !! Calculate C:N ratios in SOM pools
        REAL(8) CPOOL, NPOOL, CN0

        !! avoid CN = 0, as CN will be used later to calculate N flux = C flux/CN
        if(CPOOL.le.0.d0 .or. NPOOL.le.0.d0) then
            fCN_UPDATE = CN0
        else
            fCN_UPDATE = CPOOL/NPOOL
        end if

        RETURN
    END !!fCN_UPDATE

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_CN_UPDATE(CPOOL, NPOOL, MNPOOL, CN0, CN)
        !!ARGUMENTS:
        TYPE(sMEND_POOL), intent(in)    :: CPOOL
        TYPE(sMEND_POOL), intent(in)    :: NPOOL
        TYPE(sMEND_POOL_MN), intent(in) :: MNPOOL
        TYPE(sMEND_POOL), intent(IN)    :: CN0
        TYPE(sMEND_POOL), intent(OUT)   :: CN

        INTEGER i

        !    if(isnan(NPOOL % POM(1)).or.(NPOOL % POM(1).lt.1.0D-20)) then
        !        write(*,*)"Error:POM1:",NPOOL % POM
        !    end if
        !    if(isnan(NPOOL % POM(2)).or.(NPOOL % POM(2).lt.1.0D-20)) then
        !        write(*,*)"Error:POM2:",NPOOL % POM
        !    end if
        !
        !    if(isnan(NPOOL % QOM).or.(NPOOL % QOM.lt.1.0D-20)) then
        !        write(*,*)"Error:QOM:",NPOOL % QOM
        !    end if
    
        CN % TM     = fCN_UPDATE(CPOOL % TM, (NPOOL % TM - MNPOOL%NGas), CN0%TM)
        CN % TOM    = fCN_UPDATE(CPOOL % TOM, NPOOL % TOM, CN0%TOM)
        CN % SOM    = fCN_UPDATE(CPOOL % SOM, NPOOL % SOM, CN0%SOM)
        do i = 1, const_nPOM
            CN % POM(i)    = fCN_UPDATE(CPOOL % POM(i), NPOOL % POM(i), CN0%POM(i))
            CN % ENZP(i)   = fCN_UPDATE(CPOOL % ENZP(i), NPOOL % ENZP(i), CN0%ENZP(i))
        end do
        CN % POMT   = fCN_UPDATE(CPOOL % POMT, NPOOL % POMT, CN0%POMT)
        CN % MOMT   = fCN_UPDATE(CPOOL % MOMT, NPOOL % MOMT, CN0%MOMT)
        CN % MOM    = fCN_UPDATE(CPOOL % MOM, NPOOL % MOM, CN0%MOM)
        CN % QOM    = fCN_UPDATE(CPOOL % QOM, NPOOL % QOM, CN0%QOM)
        CN % DOM    = fCN_UPDATE(CPOOL % DOM, NPOOL % DOM, CN0%DOM)
        CN % DOMS   = CN % DOM !!CPOOL % DOMS/NPOOL % DOMS
        CN % DOMT   = CN % DOM !!CPOOL % DOMT/NPOOL % DOMT
        CN % MB     = fCN_UPDATE(CPOOL % MB, NPOOL % MB, CN0%MB)
        CN % MBA    = fCN_UPDATE(CPOOL % MBA, NPOOL % MBA, CN0%MBA)
        CN % MBD    = fCN_UPDATE(CPOOL % MBD, NPOOL % MBD, CN0%MBD)
        CN % ENZ    = fCN_UPDATE(CPOOL % ENZ, NPOOL % ENZ, CN0%ENZ)
        CN % ENZD   = fCN_UPDATE(CPOOL % ENZD, NPOOL % ENZD, CN0%ENZD)
        CN % ENZM   = fCN_UPDATE(CPOOL % ENZM, NPOOL % ENZM, CN0%ENZM)

        do i = 1, const_nENZNm
            CN % ENZNm(i)  = fCN_UPDATE(CPOOL % ENZNm(i), NPOOL % ENZNm(i), CN0%ENZNm(i))
        end do

        CN % ENZNmt = fCN_UPDATE(CPOOL % ENZNmt, NPOOL % ENZNmt, CN0%ENZNmt)
        CN % TM_err = CN % TM

    END !!SUBROUTINE subMEND_CN_UPDATE

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_CN_UPDATE0(CPOOL, NPOOL, MNPOOL,CN)
        !!ARGUMENTS:
        TYPE(sMEND_POOL), intent(in)    :: CPOOL
        TYPE(sMEND_POOL), intent(in)    :: NPOOL
        TYPE(sMEND_POOL_MN), intent(in) :: MNPOOL
        TYPE(sMEND_POOL), intent(OUT)   :: CN

        !    if(isnan(NPOOL % POM(1)).or.(NPOOL % POM(1).lt.1.0D-20)) then
        !        write(*,*)"Error:POM1:",NPOOL % POM
        !    end if
        !    if(isnan(NPOOL % POM(2)).or.(NPOOL % POM(2).lt.1.0D-20)) then
        !        write(*,*)"Error:POM2:",NPOOL % POM
        !    end if
        !
        !    if(isnan(NPOOL % QOM).or.(NPOOL % QOM.lt.1.0D-20)) then
        !        write(*,*)"Error:QOM:",NPOOL % QOM
        !    end if

        CN % TM     = CPOOL % TM/(NPOOL % TM - MNPOOL%NGas)
        CN % TOM    = CPOOL % TOM/NPOOL % TOM
        CN % SOM    = CPOOL % SOM/NPOOL % SOM
        CN % POM    = CPOOL % POM/NPOOL % POM
        CN % POMT    = CPOOL % POMT/NPOOL % POMT
        CN % MOMT    = CPOOL % MOMT/NPOOL % MOMT
        CN % MOM    = CPOOL % MOM/NPOOL % MOM
        CN % QOM    = CPOOL % QOM/NPOOL % QOM
        CN % DOM    = CPOOL % DOM/NPOOL % DOM
        CN % DOMS    = CN % DOM !!CPOOL % DOMS/NPOOL % DOMS
        CN % DOMT    = CN % DOM !!CPOOL % DOMT/NPOOL % DOMT
        CN % MB     = CPOOL % MB/NPOOL % MB
        CN % MBA    = CPOOL % MBA/NPOOL % MBA
        CN % MBD    = CPOOL % MBD/NPOOL % MBD
        CN % ENZ    = CPOOL % ENZ/NPOOL % ENZ
        CN % ENZD    = CPOOL % ENZD/NPOOL % ENZD
        CN % ENZP   = CPOOL % ENZP/NPOOL % ENZP
        CN % ENZM   = CPOOL % ENZM/NPOOL % ENZM
        CN % ENZNm  = CPOOL % ENZNm/NPOOL % ENZNm
        CN % ENZNmt  = CPOOL % ENZNmt/NPOOL % ENZNmt
        CN % TM_err = CN % TM

    END !!SUBROUTINE subMEND_CN_UPDATE

    !-----------------------------------------------------------------------------
    
    REAL(8) function fMEND_OBJ(xx, sPAR, sINI, sOUT)
        !    USE MOD_MEND
        !!ARGUMENTS:
        TYPE(sMEND_PAR), intent(inout) :: sPAR
        TYPE(sMEND_INI), intent(inOut) :: sINI
        TYPE(sMEND_OUT), intent(inOut) :: sOUT
        REAL(8)        , intent(in)    :: xx(sINI%nPar)
    
        !!LCOAL VARIABLES:
        !    TYPE(sMEND_INP) sINP
        !    REAL(8) sum1, sum2, stddev
        !    INTEGER nObj
        INTEGER ibeg, iend,i,j
    
        !    INTEGER, PARAMETER :: nSub = 2 !# of substrates for model calibration, i.e., Glucose, Starch
    
        !    do i = 1, sPAR%nPar
        !        write(*,*)'xx=',i,xx(i)
        !    end do
    
        !!Assignment of Parameter Values are moved to SUBROUTINE subMEND_PAR()
        sINI%LCI0       = xx(1) !initial LCI
        sINI%r0         = xx(2) !fraction of active biomass
        !    print*,"ok:",sINI%VARopt_int
        CALL subMEND_INI(sINI) !initialization: initial pool sizes
        CALL subMEND_RUN(xx, sPAR, sINI, sOUT)
        if (sINI%iError < 0) then
            sINI%rOBJ = dabs(const_FillValue)
            fMEND_OBJ = dabs(const_FillValue)
            return
        end if

        do i = 1, sINI%nVARopt
            j = sINI%VARopt_int(i,1)
            if(i.eq.1) then
                ibeg = 1
            else
                ibeg = sum(sINI%VARopt_int(1:(i-1),2)) + 1
            end if
            iend = sum(sINI%VARopt_int(1:i,2))
            if(sINI % iModel.eq.4) then !! MCMC
                if(trim(sINI%VARobj(j)).eq."NSEn".or.trim(sINI%VARobj(j)).eq."MARn".or.trim(sINI%VARobj(j)).eq."CORR") then
                    sINI%rOBJ(i) = fSSE_Normalize(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), 1, &
                        const_FillValue)
                else
                    sINI%rOBJ(i) = fSSE_Normalize(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), 0, &
                        const_FillValue)
                end if
            else  !!((sINI % iModel.ne.4) then !! MCMC
                if(trim(sINI%VARobj(j)).eq."NSEC") then
                    sINI%rOBJ(i) = f1NSE(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), &
                        sINI%dSIM_opt(ibeg:iend,2), const_FillValue)
                else if (trim(sINI%VARobj(j)).eq."MARE") then !! MARE
                    sINI%rOBJ(i) = sINI%VARobj_tol(j)*fMARE(sINI%VARopt_int(i,2),sINI%dOBS_opt(ibeg:iend,2),&
                        sINI%dSIM_opt(ibeg:iend,2),const_FillValue) + &
                        (1.d0-sINI%VARobj_tol(j))* f1RAVG_ratio(sINI%VARopt_int(i,2),sINI%dOBS_opt(ibeg:iend,2),&
                        sINI%dSIM_opt(ibeg:iend,2), 1.d0, const_FillValue)
                else if (trim(sINI%VARobj(j)).eq."MARt") then !! MARE with tolerance
                    sINI%rOBJ(i) = fMARE_tolerance(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), &
                        sINI%VARobj_tol(j), const_FillValue)
                else if(trim(sINI%VARobj(j)).eq."NSEn") then  !! NSEC with normalized data
                    sINI%rOBJ(i) = f1NSE_norm(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), &
                        const_FillValue)
                else if(trim(sINI%VARobj(j)).eq."MARn") then  !! MARE with normalized data
                    sINI%rOBJ(i) = fMARE_norm(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), &
                        const_FillValue)
                else if(trim(sINI%VARobj(j)).eq."CORR") then  !! Correlation Coefficient
                    sINI%rOBJ(i) = f1CORR(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), 0, &
                        const_FillValue)
                else if(trim(sINI%VARobj(j)).eq."CORl") then  !! Correlation Coefficient: log10 transformation of data
                    sINI%rOBJ(i) = f1CORR(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), 1, &
                        const_FillValue)
                else if (trim(sINI%VARobj(j)).eq."AVGr") then !! dabs(ratio-fAVG_sim/fAVG_obs)
                    sINI%rOBJ(i) = f1RAVG_ratio(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), &
                        sINI%VARobj_tol(j), const_FillValue)
                else if (trim(sINI%VARobj(j)).eq."SIGN") then !! fSIGN
                    sINI%rOBJ(i) = fSIGN(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), &
                        sINI%VARobj_tol(j), const_FillValue)
                else if (trim(sINI%VARobj(j)).eq."Rang") then !! frang
                    sINI%rOBJ(i) = fRANG(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), &
                        sINI%VARobj_tol(j), const_FillValue)
                else !!
                    Write(*,'(a11,i2,a2,a6,a50,10a6)')"ERROR! obj-",j," (",trim(sINI%VARobj(j)), &
                        ") is NOT defined in the Objective Functions: ",const_obj_name
                    STOP
                !            sINI%rOBJ(i) = fMARE(sINI%VARopt_int(i,2), sINI%dOBS_opt(ibeg:iend,2), sINI%dSIM_opt(ibeg:iend,2), const_FillValue)
                end if
            end if !! (sINI % iModel.eq.4) then !! MCMC
        end do !!i = 1, sINI%nVARopt
    
        if(sINI % iModel.eq.4) then !! MCMC
            fMEND_OBJ = fSUM(sINI%nVARopt, sINI%rOBJ, const_FillValue)
        !        fMEND_OBJ = sum(sINI%VARopt_int(1:sINI%nVARopt,2))*fSUM(sINI%nVARopt, sINI%rOBJ, const_FillValue)
        else
            fMEND_OBJ = fWAVG(sINI%nVARopt,sINI%rOBJw,sINI%rOBJ,const_FillValue)
        end if

        !    if(isnan(fMEND_OBJ)) then
        !        write(*,'(A10,2x,50A10)')"Obj",sINI%Name_PAR
        !        write(*,'(A10,50E10.2)')"NaN",sPAR
        !        STOP
        !    end if
        !    write(*,*)sINI%rOBJ
        !    write(*,*)sINI%rOBJw
        !    write(*,*)fMEND_OBJ
        RETURN
    END !!function fMEND_OBJ

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_output(sDate,ihr, sPAR, sINI, sOUT)
        !    USE MOD_MEND
        !!Hourly output for all state variables and fluxes
        !!ARGUMENTS:
        TYPE(sMEND_PAR), intent(in) :: sPAR
        TYPE(sMEND_INI), intent(in) :: sINI
        TYPE(sMEND_OUT), intent(in) :: sOUT
        CHARACTER(LEN=8),intent(in) :: sDate
        INTEGER,         intent(in) :: ihr
    
        !!LOCAL VARIABLES:
        CHARACTER(LEN=2)  str2
        CHARACTER(LEN=10) sDateHr
    
        CALL sInt2Str(ihr,2,str2)
        sDateHr = sDate//str2
        !    if (sINI%iModel .eq. 0) then
        !    write(sINI%iFout_VAR_hour, '(A10,13e20.3,13e20.3,13e20.3)') &
        !        sDateHr, sOUT % CPOOL,sOUT % CPOOLI(1),sOUT % CPOOLI(2)
        write(sINI%iFout_VAR_hour, '(A10,200e20.6)') sDateHr, sOUT % CPOOL, sOUT%MNPOOL, sOUT%NPOOL, sOUT%CN !!,sOUT % CPOOLI(1),sOUT % CPOOLI(2)
        write(sINI%iFout_FLX_hour, '(A10,200e20.6)') sDateHr, sOUT % CFLUX, sOUT%MNFLUX, sOUT%NFLUX
        write(sINI%iFout_PAR_hour, '(A10,100e20.6)') sDateHr, sPAR
    !    end if
    END !!subroutine subMEND_output

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_output_rate(sDate,ihr, sINI, sPAR, sINP, sOUT)
        !    USE MOD_MEND
        !!Hourly output for derived parameters
        !!"Hour","kPOM1","kPOM2","kMOM","kDOM","kMB","phi","rMBA"
        !!ARGUMENTS:
        TYPE(sMEND_INI), intent(in) :: sINI
        TYPE(sMEND_PAR), intent(in) :: sPAR
        TYPE(sMEND_INP), intent(in) :: sINP
        TYPE(sMEND_OUT), intent(in) :: sOUT
        CHARACTER(LEN=8),intent(in) :: sDate
        INTEGER,         intent(in) :: ihr
    
        !!LOCAL VARIABLES
        REAL(8) kSOM           !!Equivalent 1st-order decomposition rate; k=Vd*ENZP/(POM + Ks)
        REAL(8) kPOM1           !!Equivalent 1st-order decomposition rate; k=Vd*ENZP/(POM + Ks)
        REAL(8) kPOM2           !!Equivalent 1st-order decomposition rate; k=Vd*ENZP/(POM + Ks)
        REAL(8) kPOM           !!Equivalent 1st-order decomposition rate; k=Vd*ENZP/(POM + Ks)
        REAL(8) kMOM            !!Equivalent 1st-order decomposition rate; k=MOMdec/(MOM+QOM)
        REAL(8) kQOM            !!Equivalent 1st-order decomposition rate; k=Vd*ENZM/(QOM + Ks)
        REAL(8) kDOM            !!Equivalent 1st-order turnover rate of DOM; k=[(Vg+Vm)/Yg]*MB/(DOM + Ks)
        REAL(8) kMBa            !!Equivalent 1st-order turnover rate of Active Mcirobes; k=respiration_rate + mortality_rate+Enzyme_production_rate
        REAL(8) kMBa_in         !!Equivalent 1st-order assimilation rate of active microbes
        REAL(8) kMBd            !!Equivalent 1st-order turnover rate of dormant microbes
        REAL(8) kMBd_in         !!Equivalent 1st-order microbial dormancy rate
        REAL(8) kMB             !!Equivalent 1st-order turnover rate of microbes
        REAL(8) kMB_in          !!Equivalent 1st-order assimilation rate of total microbes
        REAL(8) phi             !!DOM saturation level; phi=DOM/(DOM+Ks)
        REAL(8) rMBa            !!Active Fraction of Microbes, r=MBA/MB
        REAL(8) CUE             !!Apparent Microbial Carbon Use Efficiency, CUE=[DOM_to_MBA - CO2_gmo]/DOM_to_MBA
        REAL(8) NUE             !!Apparent Nitrogen Use Efficiency, NUE=YgN
        REAL(8) rNH4            !! = NH4/NH4tot
    
        REAL(8) EA_POM(const_nPOM) !!Eyzyme Activity = Vmax * Enzyme Concentration
        REAL(8) EA_MOM
        REAL(8) EA_NFix
        REAL(8) EA_Nit
        REAL(8) EA_Denit(const_nDenit)
    
        REAL(8) kNFix           !!Equivalent 1st-order N Fixation rate = Flux/N2
        REAL(8) kNit            !!Equivalent 1st-order Nitrification rate = Flux/NH4
        REAL(8) kDenit(const_nDenit)    !!Equivalent 1st-order Denitrification rate = Flux/[NO3 or NO2 or NO or N2O]
    
    
        CHARACTER(LEN=2)  str2
        CHARACTER(LEN=10) sDateHr
    
        REAL(8), PARAMETER :: rMAX = 1.d-20

        CALL sInt2Str(ihr,2,str2)
        sDateHr = sDate//str2
    
        phi     = sINP%CPOOL%DOM/(sPAR%KsDOM+sINP%CPOOL%DOM)
        rMBa    = sINP%CPOOL%MBA/max(rMAX,sINP%CPOOL%MB)
        kDOM    = (sPAR%Vg + sPAR%Vm)/sPAR%Yg*sINP%CPOOL%MBA/(sPAR%KsDOM+sINP%CPOOL%DOM)
        kMBa    = (sPAR%Vg + sPAR%Vm)*(1.D0/sPAR%Yg - 1.D0)*phi &
            + sPAR%rMORT + (sPAR%pENZP+sPAR%pENZM) * sPAR%Vm 
        kMBa_in = (sPAR%Vg + sPAR%Vm)/sPAR%Yg*phi + sOUT%CFLUX%MBD_to_MBA/max(rMAX,sINP%CPOOL%MBA)
        kMBd_in = sOUT%CFLUX%MBA_to_MBD/max(rMAX,sINP%CPOOL%MBD)
        kMBd    = (sOUT%CFLUX%MBD_to_MBA + sOUT%MNFLUX%CO2_maintn_MBD)/max(rMAX,sINP%CPOOL%MBD)
        kMB     = (sOUT%MNFLUX%CO2_gm + sOUT%CFLUX%MBA_PM)/max(rMAX,sINP%CPOOL%MB)
        kMB_in  = sOUT%CFLUX%DOM_to_MBA/max(rMAX,sINP%CPOOL%MB)
        if (sOUT%CFLUX%DOM_to_MBA > rMAX) then
            CUE = (sOUT%CFLUX%DOM_to_MBA - sOUT%MNFLUX%CO2_gmo)/sOUT%CFLUX%DOM_to_MBA
        else
            CUE = 0.D0
        end if
        NUE     = sPAR%YgN
        rNH4    = sOUT%MNPOOL%NH4/max(rMAX,sOUT%MNPOOL%NH4tot)
    
        SELECT CASE (sINI%iKinetics)
            CASE (1,11)  !!First Order
                kPOM1 = sPAR%VdPOM(1)
                kPOM2 = sPAR%VdPOM(2)
                kMOM = sPAR%VdMOM
                kQOM = kMOM
            CASE (2)  !!Second Order
                kPOM1 = sPAR%VdPOM(1)*sINP%CPOOL%ENZP(1)
                kPOM2 = sPAR%VdPOM(2)*sINP%CPOOL%ENZP(2)
                kMOM = sPAR%VdMOM*sINP%CPOOL%ENZM
                kQOM = kMOM
            CASE DEFAULT !!M-M Kinetics, iType = 0, 10
                kSOM  = (sum(sOUT%CFLUX%POMdec_to_DOM) + sOUT%CFLUX%MOMdec)/ &
                    max(rMAX,(sINP%CPOOL%POMT + sINP%CPOOL%MOMT))
                kPOM  = sum(sOUT%CFLUX%POMdec)/max(rMAX,sINP%CPOOL%POMT)
                kPOM1 = sPAR%VdPOM(1)*sINP%CPOOL%ENZP(1)/(sPAR%KsPOM(1)+sINP%CPOOL%POM(1))
                kPOM2 = sPAR%VdPOM(2)*sINP%CPOOL%ENZP(2)/(sPAR%KsPOM(2)+sINP%CPOOL%POM(2))
                kMOM  = sOUT%CFLUX%MOMdec/max(rMAX,sINP%CPOOL%MOMT)
                kQOM  = sPAR%VdMOM*sINP%CPOOL%ENZM/(sPAR%KsMOM+sINP%CPOOL%QOM)
            
                EA_POM = sPAR%VdPOM*sINP%CPOOL%ENZP
                EA_MOM = sPAR%VdMOM*sINP%CPOOL%ENZM
                EA_NFix = sPAR%VNif*sINP%CPOOL%ENZNM(1)
                EA_Nit = sPAR%VNit*sINP%CPOOL%ENZNM(2)
                EA_Denit(1:const_nDenit) = sPAR%VDenit(1:const_nDenit)*sINP%CPOOL%ENZNM(3:(const_nDenit+2))
                
                kNFix = sOUT%MNFLUX%NFix/max(rMAX,sINP%MNPOOL%N2)           
                kNit  = sOUT%MNFLUX%Nitrif/max(rMAX,sINP%MNPOOL%NH4tot)
                kDenit(1)  = sOUT%MNFLUX%Denit(1)/max(rMAX,sINP%MNPOOL%NO3)
                kDenit(2)  = sOUT%MNFLUX%Denit(2)/max(rMAX,sINP%MNPOOL%NO2)
                kDenit(3)  = sOUT%MNFLUX%Denit(3)/max(rMAX,sINP%MNPOOL%NO)
                kDenit(4)  = sOUT%MNFLUX%Denit(4)/max(rMAX,sINP%MNPOOL%N2O)
            
        END SELECT
        !    if (sINI%iModel .eq. 0) then
        write(sINI%iFout_rate_hour, '(A10,100e20.3)') &
            sDateHr, kSOM,kPOM1,kPOM2,kPOM,kMOM,kQOM,kDOM,kMBa,kMBa_in,kMBd,kMBd_in,kMB,kMB_in,&
            phi,rMBa, CUE, NUE,rNH4,sINI%fDOM,sINI%fNO3_Leaching,sINI%VNup_VG_GPPscaler,&
            EA_POM,EA_MOM,EA_NFix,EA_Nit,EA_Denit,kNFix,kNit,kDenit, &
            sOUT%CPOOL%TM_err,sINP%CPOOL%TM,sOUT%CPOOL%TM,sOUT%CFLUX%TOTinp,sOUT%CFLUX%TOTout,&
            sINP%tmp, sINP%SWC, sINP%SWP, sINP%pH, sINP%Fdep, sINP%Tdep
    !    end if
    END !!subroutine subMEND_output_rate

    !-----------------------------------------------------------------------------
    SUBROUTINE subFreezeThawFront_Generate(sINI)
        TYPE(sMEND_INI), intent(inout) :: sINI

        INTEGER :: ndays
        INTEGER :: i, j, k
        REAL(8), ALLOCATABLE :: STP_day(:), SWC_day(:), STP_smooth(:)
        REAL(8), ALLOCATABLE :: SWC_phase(:), Fdep_final(:), Tdep_final(:)
        LOGICAL, ALLOCATABLE :: is_thaw(:)
        REAL(8) :: FT_swc_sat, FT_half_sand, FT_BD_kgm3

        if (sINI%iALT_type .eq. 0) then
            sINI%Fdep = const_FillValue
            sINI%Tdep = const_FillValue
            return
        else if (sINI%iALT_type .lt. 1 .or. sINI%iALT_type .gt. 2) then
            print*,"Freeze-thaw error: invalid iALT_type = ",sINI%iALT_type
            stop
        end if

        FT_swc_sat = sINI%porosity
        FT_half_sand = sINI%fTexture(1) / 2.d0
        !! fFT_get_kt/fFT_get_kf use the bulk-density numerical convention kg m-3.
        FT_BD_kgm3 = 2650.d0 * (1.d0 - sINI%porosity)

        if (FT_swc_sat .le. 0.d0 .or. FT_swc_sat .ge. 1.d0) then
            print*,"Freeze-thaw error: porosity must be between 0 and 1; value = ",FT_swc_sat
            stop
        end if
        if (sINI%fTexture(1) .lt. 0.d0 .or. sINI%fTexture(1) .gt. 1.d0) then
            print*,"Freeze-thaw error: Sand fraction must be between 0 and 1; value = ",sINI%fTexture(1)
            stop
        end if
        if (FT_BD_kgm3 .le. 0.d0) then
            print*,"Freeze-thaw error: derived bulk density must be positive; value (kg m-3) = ",FT_BD_kgm3
            stop
        end if

        ndays = nDaysbwDates(sINI%sDate_beg_all, sINI%sDate_end_all)
        if (ndays .le. 0) return

        ALLOCATE(STP_day(ndays), SWC_day(ndays), STP_smooth(ndays), SWC_phase(ndays))
        ALLOCATE(Fdep_final(ndays), Tdep_final(ndays), is_thaw(ndays))

        do i = 1, ndays
            k = (i - 1) * 24
            STP_day(i) = sum(sINI%STP_FT(k + 1:k + 24)) / 24.d0
            SWC_day(i) = sum(sINI%SWC(k + 1:k + 24)) / 24.d0
        end do

        CALL subFT_SmoothCentered(STP_day, 10, STP_smooth)
        CALL subFT_BuildThawMask(sINI%sDate_beg_all, STP_smooth, is_thaw)
        CALL subFT_FillPhaseMeanSWC(SWC_day, is_thaw, FT_swc_sat, SWC_phase)

        SELECT CASE (sINI%iALT_type)
        CASE (1)
            CALL subFT_ComputePermafrostFronts(STP_smooth, SWC_phase, is_thaw, &
                FT_swc_sat, FT_half_sand, FT_BD_kgm3, Fdep_final, Tdep_final)
        CASE (2)
            CALL subFT_ComputeSeasonalFronts(STP_smooth, SWC_phase, is_thaw, &
                FT_swc_sat, FT_half_sand, FT_BD_kgm3, Fdep_final, Tdep_final)
        END SELECT

        do i = 1, ndays
            do j = 1, 24
                k = (i - 1) * 24 + j
                sINI%Fdep(k) = Fdep_final(i)
                sINI%Tdep(k) = Tdep_final(i)
            end do
        end do

        DEALLOCATE(STP_day, SWC_day, STP_smooth, SWC_phase)
        DEALLOCATE(Fdep_final, Tdep_final, is_thaw)
    END !!subFreezeThawFront_Generate

    !-----------------------------------------------------------------------------
    SUBROUTINE subFT_SmoothCentered(x, window, y)
        REAL(8), intent(in) :: x(:)
        INTEGER, intent(in) :: window
        REAL(8), intent(out) :: y(size(x))

        INTEGER :: i, ibeg, iend
        INTEGER :: left_span, right_span

        left_span = (window - 1) / 2
        right_span = window - left_span - 1

        do i = 1, size(x)
            ibeg = max(1, i - left_span)
            iend = min(size(x), i + right_span)
            y(i) = sum(x(ibeg:iend)) / DBLE(iend - ibeg + 1)
        end do
    END !!subFT_SmoothCentered

    !-----------------------------------------------------------------------------
    SUBROUTINE subFT_BuildThawMask(sDate_beg, STP_day, is_thaw)
        CHARACTER(LEN=8), intent(in) :: sDate_beg
        REAL(8), intent(in) :: STP_day(:)
        LOGICAL, intent(out) :: is_thaw(size(STP_day))

        INTEGER :: n, i, iyr, imo, ida
        INTEGER :: ibeg, iend, thaw_start, thaw_end, count, candidate_end
        INTEGER, ALLOCATABLE :: years(:)
        CHARACTER(LEN=8) :: sDate

        n = size(STP_day)
        is_thaw = .false.
        if (n .le. 0) return

        ALLOCATE(years(n))
        do i = 1, n
            CALL sDate_After(i, sDate_beg, sDate)
            CALL sDate2YMD(sDate, iyr, imo, ida)
            years(i) = iyr
        end do

        !! Require seven consecutive nonnegative days after smoothing.
        ibeg = 1
        do while (ibeg .le. n)
            iend = ibeg
            do while (iend .lt. n)
                if (years(iend + 1) .ne. years(ibeg)) exit
                iend = iend + 1
            end do

            thaw_start = 0
            thaw_end = 0
            count = 0
            do i = ibeg, iend
                if (STP_day(i) .ge. 0.d0) then
                    count = count + 1
                else
                    count = 0
                end if
                if (count .eq. 7) then
                    thaw_start = i - 6
                    exit
                end if
            end do

            if (thaw_start .gt. 0) then
                count = 0
                do i = thaw_start + 1, iend
                    if (STP_day(i) .lt. 0.d0) then
                        count = count + 1
                    else
                        count = 0
                    end if
                    !! Recheck the rolling seven-day window until the 30-day minimum is met.
                    if (count .ge. 7) then
                        candidate_end = i - 6
                        if (candidate_end - thaw_start .ge. 30) then
                            thaw_end = candidate_end
                            exit
                        end if
                    end if
                end do
                if (thaw_end .eq. 0) thaw_end = iend + 1
                is_thaw(thaw_start:min(thaw_end - 1, iend)) = .true.
            end if

            ibeg = iend + 1
        end do

        DEALLOCATE(years)
    END !!subFT_BuildThawMask

    !-----------------------------------------------------------------------------
    SUBROUTINE subFT_FillPhaseMeanSWC(SWC_day, is_thaw, swc_sat, SWC_phase)
        REAL(8), intent(in) :: SWC_day(:), swc_sat
        LOGICAL, intent(in) :: is_thaw(size(SWC_day))
        REAL(8), intent(out) :: SWC_phase(size(SWC_day))

        INTEGER :: n, ibeg, iend
        REAL(8) :: swc_mean

        n = size(SWC_day)
        SWC_phase = 0.d0
        if (n .le. 0) return

        ibeg = 1
        do while (ibeg .le. n)
            iend = ibeg
            do while (iend .lt. n)
                if (.not. (is_thaw(iend + 1) .eqv. is_thaw(ibeg))) exit
                iend = iend + 1
            end do

            if (any(SWC_day(ibeg:iend) .le. 0.d0)) then
                print*,"Freeze-thaw error: SWC must be positive in phase days ",ibeg," through ",iend
                stop
            end if
            swc_mean = sum(SWC_day(ibeg:iend)) / DBLE(iend - ibeg + 1)
            if (swc_mean .gt. swc_sat) then
                print*,"Freeze-thaw error: phase-mean SWC exceeds saturation in days ",ibeg," through ",iend
                print*,"phase-mean SWC, saturated SWC = ",swc_mean,swc_sat
                stop
            end if

            SWC_phase(ibeg:iend) = swc_mean
            ibeg = iend + 1
        end do
    END !!subFT_FillPhaseMeanSWC

    !-----------------------------------------------------------------------------
    SUBROUTINE subFT_ComputeSeasonalFronts(STP_day, SWC_phase, is_thaw, swc_sat, &
        half_sand, BD_kgm3, Fdep_final, Tdep_final)
        REAL(8), intent(in) :: STP_day(:), SWC_phase(:)
        LOGICAL, intent(in) :: is_thaw(size(STP_day))
        REAL(8), intent(in) :: swc_sat, half_sand, BD_kgm3
        REAL(8), intent(out) :: Fdep_final(size(STP_day)), Tdep_final(size(STP_day))

        REAL(8), PARAMETER :: state_eps = 1.d-12
        INTEGER :: i
        REAL(8) :: DDF_state, DDT_state, DDF_thaw_start, Fdep_thaw_start
        REAL(8) :: Fdep_previous, Tdep_previous, Fdep_candidate, Tdep_candidate
        LOGICAL :: thaw_complete, phase_start

        Fdep_final = 0.d0
        Tdep_final = 0.d0
        DDF_state = 0.d0
        DDT_state = 0.d0
        DDF_thaw_start = 0.d0
        Fdep_thaw_start = 0.d0
        Fdep_previous = 0.d0
        Tdep_previous = 0.d0
        thaw_complete = .false.

        do i = 1, size(STP_day)
            if (is_thaw(i)) then
                phase_start = i .eq. 1
                if (i .gt. 1) phase_start = .not. is_thaw(i - 1)
                if (phase_start) then
                    !! Retain the winter DDF and the frozen-front depth at thaw onset.
                    DDF_thaw_start = DDF_state
                    Fdep_thaw_start = Fdep_previous
                    DDT_state = 0.d0
                    Tdep_previous = 0.d0
                    thaw_complete = DDF_thaw_start .le. state_eps .or. &
                        Fdep_thaw_start .le. state_eps
                    if (thaw_complete) then
                        DDF_state = 0.d0
                        DDT_state = 0.d0
                        Fdep_previous = 0.d0
                    end if
                end if

                if (thaw_complete) then
                    Fdep_final(i) = 0.d0
                    Tdep_final(i) = 0.d0
                else
                    !! Positive temperatures consume winter DDF and add DDT.
                    !! Negative temperatures within the detected thaw season add DDF
                    !! but do not erase the accumulated DDT.
                    DDF_state = max(0.d0, DDF_state - STP_day(i))
                    DDT_state = DDT_state + max(STP_day(i), 0.d0)

                    Fdep_candidate = Fdep_thaw_start * &
                        dsqrt(max(0.d0, DDF_state / DDF_thaw_start))
                    Tdep_candidate = fFT_ThawDepth(DDT_state, SWC_phase(i), &
                        swc_sat, half_sand, BD_kgm3)

                    Fdep_final(i) = min(Fdep_previous, Fdep_candidate)
                    Tdep_final(i) = max(Tdep_previous, Tdep_candidate)

                    if (DDF_state .le. state_eps .or. &
                        Tdep_final(i) .ge. Fdep_final(i)) then
                        DDF_state = 0.d0
                        DDT_state = 0.d0
                        Fdep_final(i) = 0.d0
                        Tdep_final(i) = 0.d0
                        thaw_complete = .true.
                    end if
                end if
            else
                phase_start = i .eq. 1
                if (i .gt. 1) phase_start = is_thaw(i - 1)
                if (phase_start) then
                    if (i .gt. 1 .and. .not. thaw_complete) then
                        print*,"Freeze-thaw error: seasonal thaw ended before the fronts met at day ",i - 1
                        stop
                    end if
                    DDF_state = 0.d0
                    DDT_state = 0.d0
                    Fdep_previous = 0.d0
                    Tdep_previous = 0.d0
                    thaw_complete = .false.
                end if

                !! Single-front freezing. Direction is constrained to downward only.
                DDF_state = max(0.d0, DDF_state - STP_day(i))
                Fdep_candidate = fFT_FrozenDepth(DDF_state, SWC_phase(i), &
                    swc_sat, half_sand, BD_kgm3)
                Fdep_final(i) = max(Fdep_previous, Fdep_candidate)
                Tdep_final(i) = 0.d0
            end if

            Fdep_previous = Fdep_final(i)
            Tdep_previous = Tdep_final(i)
        end do
    END !!subFT_ComputeSeasonalFronts

    !-----------------------------------------------------------------------------
    SUBROUTINE subFT_ComputePermafrostFronts(STP_day, SWC_phase, is_thaw, swc_sat, &
        half_sand, BD_kgm3, Fdep_final, Tdep_final)
        REAL(8), intent(in) :: STP_day(:), SWC_phase(:)
        LOGICAL, intent(in) :: is_thaw(size(STP_day))
        REAL(8), intent(in) :: swc_sat, half_sand, BD_kgm3
        REAL(8), intent(out) :: Fdep_final(size(STP_day)), Tdep_final(size(STP_day))

        REAL(8), PARAMETER :: state_eps = 1.d-12
        INTEGER :: i
        REAL(8) :: DDF_state, DDT_state, DDT_freeze_start, Tdep_freeze_start
        REAL(8) :: Fdep_previous, Tdep_previous, Fdep_candidate, Tdep_candidate
        LOGICAL :: freeze_complete, phase_start

        Fdep_final = 0.d0
        Tdep_final = 0.d0
        DDF_state = 0.d0
        DDT_state = 0.d0
        DDT_freeze_start = 0.d0
        Tdep_freeze_start = 0.d0
        Fdep_previous = 0.d0
        Tdep_previous = 0.d0
        !! If the series begins in winter, the preceding thaw state is unknown.
        !! Treat that incomplete initial phase as wholly frozen until the first thaw.
        freeze_complete = .true.

        do i = 1, size(STP_day)
            if (is_thaw(i)) then
                phase_start = i .eq. 1
                if (i .gt. 1) phase_start = .not. is_thaw(i - 1)
                if (phase_start) then
                    if (i .gt. 1 .and. .not. freeze_complete) then
                        print*,"Freeze-thaw error: permafrost freezing ended before the fronts met at day ",i - 1
                        stop
                    end if
                    DDF_state = 0.d0
                    DDT_state = 0.d0
                    Fdep_previous = 0.d0
                    Tdep_previous = 0.d0
                    freeze_complete = .false.
                end if

                !! Single-front thawing. Direction is constrained to downward only.
                DDT_state = DDT_state + max(STP_day(i), 0.d0)
                Tdep_candidate = fFT_ThawDepth(DDT_state, SWC_phase(i), &
                    swc_sat, half_sand, BD_kgm3)
                Fdep_final(i) = 0.d0
                Tdep_final(i) = max(Tdep_previous, Tdep_candidate)
            else
                if (i .eq. 1) then
                    freeze_complete = .true.
                else if (is_thaw(i - 1)) then
                    DDT_freeze_start = DDT_state
                    Tdep_freeze_start = Tdep_previous
                    DDF_state = 0.d0
                    Fdep_previous = 0.d0
                    freeze_complete = DDT_freeze_start .le. state_eps .or. &
                        Tdep_freeze_start .le. state_eps
                    if (freeze_complete) then
                        DDF_state = 0.d0
                        DDT_state = 0.d0
                        Tdep_previous = 0.d0
                    end if
                end if

                if (freeze_complete) then
                    Fdep_final(i) = 0.d0
                    Tdep_final(i) = 0.d0
                else
                    !! During freezing, negative temperature adds DDF and consumes
                    !! the residual DDT. Short warm spells reverse those degree-day
                    !! states, while the directional front constraints remain active.
                    DDF_state = max(0.d0, DDF_state - STP_day(i))
                    DDT_state = max(0.d0, DDT_state + STP_day(i))

                    Fdep_candidate = fFT_FrozenDepth(DDF_state, SWC_phase(i), &
                        swc_sat, half_sand, BD_kgm3)
                    Tdep_candidate = Tdep_freeze_start * &
                        dsqrt(max(0.d0, DDT_state / DDT_freeze_start))

                    Fdep_final(i) = max(Fdep_previous, Fdep_candidate)
                    Tdep_final(i) = min(Tdep_previous, Tdep_candidate)

                    if (DDT_state .le. state_eps .or. &
                        Fdep_final(i) .ge. Tdep_final(i)) then
                        DDF_state = 0.d0
                        DDT_state = 0.d0
                        Fdep_final(i) = 0.d0
                        Tdep_final(i) = 0.d0
                        freeze_complete = .true.
                    end if
                end if
            end if

            Fdep_previous = Fdep_final(i)
            Tdep_previous = Tdep_final(i)
        end do
    END !!subFT_ComputePermafrostFronts

    !-----------------------------------------------------------------------------
    REAL(8) FUNCTION fFT_ThawDepth(DDT, swc_ref, swc_sat, half_sand, BD_kgm3)
        REAL(8), intent(in) :: DDT, swc_ref, swc_sat, half_sand, BD_kgm3
        REAL(8), PARAMETER :: FT_th = 86400.d0
        REAL(8), PARAMETER :: FT_Lf = 3.337d5
        REAL(8), PARAMETER :: FT_density = 1000.d0
        REAL(8), PARAMETER :: FT_eps = 1.d-6
        REAL(8) :: kt

        kt = fFT_get_kt(swc_ref, swc_sat, half_sand, BD_kgm3)
        fFT_ThawDepth = 100.d0 * dsqrt(max(0.d0, 2.d0 * kt * FT_th * DDT / &
            (FT_Lf * FT_density * max(swc_ref, FT_eps))))
    END !!fFT_ThawDepth

    !-----------------------------------------------------------------------------
    REAL(8) FUNCTION fFT_FrozenDepth(DDF, swc_ref, swc_sat, half_sand, BD_kgm3)
        REAL(8), intent(in) :: DDF, swc_ref, swc_sat, half_sand, BD_kgm3
        REAL(8), PARAMETER :: FT_th = 86400.d0
        REAL(8), PARAMETER :: FT_Lf = 3.337d5
        REAL(8), PARAMETER :: FT_density = 1000.d0
        REAL(8), PARAMETER :: FT_eps = 1.d-6
        REAL(8) :: kf

        kf = fFT_get_kf(swc_ref, swc_sat, half_sand, BD_kgm3)
        fFT_FrozenDepth = 100.d0 * dsqrt(max(0.d0, 2.d0 * kf * FT_th * DDF / &
            (FT_Lf * FT_density * max(swc_ref, FT_eps))))
    END !!fFT_FrozenDepth

    !-----------------------------------------------------------------------------
    !-----------------------------------------------------------------------------
    REAL(8) FUNCTION fFT_get_kt(swc_liq, swc_sat, half_sand, BD_kgm3)
        REAL(8), intent(in) :: swc_liq, swc_sat, half_sand, BD_kgm3

        REAL(8) :: Sr, Ke, r0, solids, ksat, kdry

        Sr = min(max(swc_liq / swc_sat, 1.d-6), 1.d0)
        if (Sr .gt. 0.1d0) then
            Ke = dlog10(Sr) + 1.d0
        else
            Ke = 0.7d0 * dlog10(Sr) + 1.d0
        end if

        if (half_sand .gt. 0.2d0) then
            r0 = 2.d0
        else
            r0 = 3.d0
        end if

        solids = 7.7d0**half_sand * r0**(1.d0 - half_sand)
        ksat = solids**(1.d0 - swc_sat) * 0.57d0**swc_liq * 2.2d0**(swc_sat - swc_liq)
        kdry = (0.135d0 * BD_kgm3 + 64.7d0) / (2700.d0 - 0.947d0 * BD_kgm3)
        fFT_get_kt = (ksat - kdry) * Ke + kdry
    END !!fFT_get_kt

    !-----------------------------------------------------------------------------
    REAL(8) FUNCTION fFT_get_kf(swc_liq, swc_sat, half_sand, BD_kgm3)
        REAL(8), intent(in) :: swc_liq, swc_sat, half_sand, BD_kgm3

        REAL(8) :: Sr, Ke, r0, solids, ksat, kdry

        Sr = swc_liq / swc_sat
        Ke = Sr

        if (half_sand .gt. 0.2d0) then
            r0 = 2.d0
        else
            r0 = 3.d0
        end if

        solids = 7.7d0**half_sand * r0**(1.d0 - half_sand)
        ksat = solids**(1.d0 - swc_sat) * 0.57d0**swc_liq * 2.2d0**(swc_sat - swc_liq)
        kdry = (0.135d0 * BD_kgm3 + 64.7d0) / (2700.d0 - 0.947d0 * BD_kgm3)
        fFT_get_kf = (ksat - kdry) * Ke + kdry
    END !!fFT_get_kf

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_RUN(xx, sPAR, sINI, sOUT)
        !!ARGUMENTS:
        TYPE(sMEND_PAR), intent(inout) :: sPAR
        TYPE(sMEND_INI), intent(inout) :: sINI
        TYPE(sMEND_OUT), intent(inout) :: sOUT
        REAL(8)        , intent(in)    :: xx(sINI%nPar)
    
        !!LOCAL VARIABLES:
        TYPE(sMEND_INP) sINP
        INTEGER*4 i, k
        INTEGER j, lp, tstep, ibeg, iend, iday, jbeg !! jend
        !    INTEGER iObs_time
        REAL(8) frISOadd(const_nISO)
        INTEGER nHour,nday,nmon
        REAL(8), ALLOCATABLE:: dSIM_d(:,:)  !!daily
        REAL(8), ALLOCATABLE:: dSIM_m(:,:)  !!monthly
        INTEGER nOBS
    
        CHARACTER(len=6) sYM
        CHARACTER(len=8) sDate
        INTEGER iYYYYMM, iyr,imo,ida,ihr, iyr_end_all
        REAL(8) dSIM_h(sINI%nHour_sim,sINI%nVARopt)  !!store hourly output
        REAL(8) dSIM(24,sINI%nVARopt)  !!store hourly output
    
        character(len=200) sFile_inp
        character(len=200) sRead
        INTEGER iRead
        REAL(8) rRead(5)
    
        INTEGER iJDay
        REAL(8) SIN0,STP0,SWC0,SWP0,SpH0,SFdep0, STdep0
        REAL(8) SIN_mean(const_nHourInYear)
        REAL(8) STP_mean(const_nHourInYear)
        REAL(8) SFdep_mean(const_nHourInYear)
        REAL(8) STdep_mean(const_nHourInYear)
        REAL(8) SWC_mean(const_nHourInYear)
        REAL(8) SWP_mean(const_nHourInYear)
        REAL(8) SpH_mean(const_nHourInYear)
        REAL(8) SIN3_mean(const_nHourInYear)
    
        ! These run constants are needed before the first hourly subMEND_PAR call.
        sPAR%fINP    = xx(4)
        sPAR%rNleach = xx(42)
        sPAR%bNup_VG = xx(43)

        SIN_mean = const_FillValue
        STP_mean = const_FillValue
        SFdep_mean = const_FillValue
        STdep_mean = const_FillValue
        SWC_mean = const_FillValue
        SWP_mean = const_FillValue
        SpH_mean = const_FillValue
        SIN3_mean = const_FillValue
    
        nday = nDaysbwDates(sINI%sDate_end_all,sINI%sDate_end_sim)
        if(nday.gt.0 .and. sINI%iScenario == 1) then
            !!projection period beyond observation period (sINI%sDate_end_all)
            !!only used for sINI%iScenario == 1, i.e., 1-yr mean hourly data to drive projection run
            !!when nday < 1, do NOT need these mean hourly values
            sFile_inp = trim(sINI%dirinp)//'ITW_hour_mean.dat'
            open(unit=9001,file=sFile_inp,status='old')
            read(9001,*)sRead
            do j = 1, const_nHourInYear
                read(9001,*)sRead,SIN_mean(j),STP_mean(j),SWC_mean(j),SWP_mean(j),SpH_mean(j),sIN3_mean(j)
            end do
            close(9001)
        end if
        !!ATTENTION: use ASSOMIATE will result in subroutine invisible in Navigator
        !    ASSOMIATE(sINP => sINI%sINP)
    
        !!replace sDate_beg_all & sDate_end_all with sDate_beg_sim & sDate_end_sim
        nday = nDaysbwDates(sINI%sDate_beg_sim, sINI%sDate_end_sim)
        nmon = nMonsbwDates(sINI%sDate_beg_sim, sINI%sDate_end_sim)
        ALLOCATE(dSIM_d(nday,sINI%nVARopt*2)) !!mean & sd
        ALLOCATE(dSIM_m(nmon,sINI%nVARopt*2)) !!mean & sd
    
        !    sINI%LCI0       = xx(1) !initial LCI
        !    sINI%r0         = xx(2) !fraction of active biomass
        !
        !    CALL subMEND_INI(sINI) !initialization: initial pool sizes
    
        frISOadd(2) = 1d0/(1d0 + sINI%SIN_C12_C14) !C14
        frISOadd(1) = 1d0 - frISOadd(2)            !C12
    
        sINP = sINI%sINP

        !    print*, sINP%CPOOL
        !    print*, sINP%CPOOLI(1)
        !    print*, sINP%CPOOLI(2)

        !![10/15/2021] change to read data in file
!        jbeg = 24*(nDaysbwDates(sINI%sDate_beg_sim,sINI%sDate_beg_inp2)-1)+1
!        jend = 24*nDaysbwDates(sINI%sDate_beg_sim,sINI%sDate_end_inp2)
    
        !!Initial Step:
        sOUT % CPOOL    = sINP % CPOOL
        sOUT % NPOOL    = sINP % NPOOL
        sOUT % MNPOOL   = sINP % MNPOOL
        sOUT % CN       = sINP % CN
        !    sOUT % CPOOLI   = sINP % CPOOLI
        !    sOUT % CPOOLIFR = sINP % CPOOLIFR
    
        !    nHour = sINI % nHour
        nHour = sINI % nHour_sim
        ibeg = 24*(nDaysbwDates(sINI%sDate_beg_all,sINI%sDate_beg_sim)-1)  !!t=0 for simulation (sDate_beg_sim>=sDate_beg_all)

        !!wgs[7/12/2015]: REVERT to use ARRAY instead of READING ITW each step;
        !!wgs[7/12/2015]: REASON: improve computational efficiency since INPUTs are usually available in a couple of years
        !    sFile_inp = trim(sINI%dirout)//trim("ITW_hour.dat")
        !    open(unit = sINI%iFout_ITW_hour, file = sFile_inp, status = "old")
        !    !!skip the 1st two lines and hours before sINI%sDate_beg_sim
        !    do lp = 1, ibeg + 2
        !        read(sINI%iFout_ITW_hour,*)sRead
        !    end do
        !!wgs: END
    
        do iday = 1,nday
            CALL sDate_After(iday,sINI%sDate_beg_sim,sDate)
            if(sINI % iModel.eq.0) then
                write(*,'(a6,a10,f16.2,a,a,$)')'Date=',sDate,iday*100.0/nday,'%',cBackspace
            end if
 
            do lp = 1, 24  !!
                i = (iday - 1)*24 + lp  !!hour
                k = ibeg + i
                !
                sINP % CPOOL    = sOUT % CPOOL
                sINP % NPOOL    = sOUT % NPOOL
                sINP % MNPOOL   = sOUT % MNPOOL
                sINP % CN       = sOUT % CN
                if(.not.(sINI%Carbon_only) .and. isnan(sOUT%CN%MBA)) then
                    write(*,*)"iday; hour=", iday, lp, sOUT%CPOOL%MBA, sOUT%NPOOL%MBA, sOUT%CPOOL%DOM, sOUT%NPOOL%DOM
                    write(*,"(A10,100E10.2)")"CFLUX=",sOUT%CFLUX
                    write(*,"(A10,100E10.2)")"NFLUX=",sOUT%NFLUX
                    write(*,"(A10,100E10.2)")"MNFLUX=",sOUT%MNFLUX
                    STOP
                end if
                !            sINP % CPOOLI = sOUT % CPOOLI
                !            sINP % CPOOLIFR = sOUT % CPOOLIFR
                !        end if
            
                if(k.le.sINI%nHour) then
                    !!wgs[7/12/2015]: REVERT: use ARRAY instead of READING inputs at each step
                    !                read(sINI%iFout_ITW_hour,*)iRead,rRead(1:5)
                    !                sINP%SIN = rRead(1)
                    !                sINP%tmp = rRead(2)
                    !                sINP%SWP = rRead(4)
                    !                sINP%pH  = rRead(5)
                    !!wgs: END
                
                    sINP%GPP = sINI%SIN(k)
                    sINP%tmp = sINI%STP(k)
                    sINP%Fdep = sINI%Fdep(k)
                    sINP%Tdep = sINI%Tdep(k)
                    sINP%SWC = sINI%SWC(k)
                    sINP%SWP = sINI%SWP(k)
                    sINP%pH  = sINI%SpH(k)

                    sINP%SIN = sINI%SIN(k)*sPAR%fINP
                    sINP%SIN3 = sINI%SIN3(k)
                
                    if(sINI%iKinetics.eq.10) then
                        sINI%fDOM = fracDOM(sINP%SWC, sINI%porosity)  !! DOM = DOMT * fDOM
                    else
                        sINI%fDOM = 1.d0  !!DOM = DOMT
                    end if
                
                    !! [2019-05-10] "dexp" method works better
                    if(sINI%iGPPscaler.eq.0) then
                        sINI%VNup_VG_GPPscaler = dexp((sINP%GPP/sINI%GPPref - 1.d0) * sPAR%bNup_VG)
                    else
                        sINI%VNup_VG_GPPscaler = (sINP%GPP/sINI%GPPref) ** sPAR%bNup_VG
                    end if

                    !                sINI%fNO3_Leaching = fracNO3_Leaching(sINP%tmp, sINP%SWC,sINI%porosity,sINI%SWCFC,sINI%Ksat,sINI%Lambda,&
                    !                                                      sPAR%rNleach,sINI%soilDepth,1.d0)
                    sINI%fNO3_Leaching = fracNO3_Leaching(sINP%SWC,sINI%porosity,sINI%SWCFC,sINI%Ksat,sINI%Lambda,&
                        sPAR%rNleach,sINI%soilDepth,1.d0)
                    if (sINI%iALT_type == 1 .and. sINP%tmp < 0.d0) sINI%fNO3_Leaching = 0.d0
                
                    !!External INPUT: BEGIN
                    sOUT % CFLUX % POMadd(1) = sINP%SIN * sINI%SIN_frac(1) + sINI%SIN_other(1,1) + sINP%SIN3 * sINI%SIN3_frac(1)  !![mg POM/g soil/h], inputs to POM
                    sOUT % CFLUX % POMadd(2) = sINP%SIN * sINI%SIN_frac(2) + sINI%SIN_other(1,2) + sINP%SIN3 * sINI%SIN3_frac(2)
                    sOUT % CFLUX % DOMadd    = sINP%SIN * sINI%SIN_frac(3) + sINI%SIN_other(1,3) + sINP%SIN3 * sINI%SIN3_frac(3) !![mg DOM/g soil/h], inputs to DOM

!                    if(i.ge.jbeg.and.i.le.jend) then
!                        sOUT%CFLUX%POMadd(1) = sOUT%CFLUX%POMadd(1)+sINI%SIN_other(2,1)/DBLE(jend-jbeg+1)
!                        sOUT%CFLUX%POMadd(2) = sOUT%CFLUX%POMadd(2)+sINI%SIN_other(2,2)/DBLE(jend-jbeg+1)
!                        sOUT%CFLUX%DOMadd    = sOUT%CFLUX%DOMadd   +sINI%SIN_other(2,3)/DBLE(jend-jbeg+1)
!                    end if
                    !        write(*,*)i,sINP % CADD % POMadd(1:2),sINP % CADD % DOMadd
                
                    IF(.NOT.sINI%Carbon_only) THEN
                        sOUT % NFLUX % POMadd(1) = sINP%SIN * sINI%SIN_frac(1)/sINI%CN_LITT(1) + sINI%SIN_other(1,1)/sINI%CN_WOOD(1)  !![mg POM/g soil/h], inputs to POM
                        sOUT % NFLUX % POMadd(2) = sINP%SIN * sINI%SIN_frac(2)/sINI%CN_LITT(2) + sINI%SIN_other(1,2)/sINI%CN_WOOD(2)
                        sOUT % NFLUX % DOMadd    = sINP%SIN * sINI%SIN_frac(3)/sINI%CN_LITT(3) + sINI%SIN_other(1,3)/sINI%CN_WOOD(3)  !![mg DOM/g soil/h], inputs to DOM

                        sOUT % NFLUX % POMadd(1) = sOUT % NFLUX % POMadd(1) + sINP%SIN3 * sINI%SIN3_frac(1)/sINI%CN_ROOT(1)
                        sOUT % NFLUX % POMadd(2) = sOUT % NFLUX % POMadd(2) + sINP%SIN3 * sINI%SIN3_frac(2)/sINI%CN_ROOT(2)
                        sOUT % NFLUX % DOMadd    = sOUT % NFLUX % DOMadd    + sINP%SIN3 * sINI%SIN3_frac(3)/sINI%CN_ROOT(3)
                    
!                        if(i.ge.jbeg.and.i.le.jend) then
!                            sOUT%NFLUX%POMadd(1) = sOUT%NFLUX%POMadd(1)+sINI%SIN_other(2,1)/DBLE(jend-jbeg+1)/sINI%CN_ROOT(1)
!                            sOUT%NFLUX%POMadd(2) = sOUT%NFLUX%POMadd(2)+sINI%SIN_other(2,2)/DBLE(jend-jbeg+1)/sINI%CN_ROOT(2)
!                            sOUT%NFLUX%DOMadd    = sOUT%NFLUX%DOMadd   +sINI%SIN_other(2,3)/DBLE(jend-jbeg+1)/sINI%CN_ROOT(3)
!                        end if
                    
                        sOUT%MNFLUX%NH4_dep = sINI%SIN_NH4(k)
                        sOUT%MNFLUX%NO3_dep = sINI%SIN_NO3(k)
                        if(sOUT%MNFLUX%NH4_dep.lt.1D-10 .or. sOUT%MNFLUX%NO3_dep .lt. 1D-10) then
                            write(*,*)"Ndep=",iday,sOUT%MNFLUX%NH4_dep, sOUT%MNFLUX%NO3_dep
                            stop
                        end if
                    !                    write(*,*)iday,k,sINI%SIN_NH4(k),sINI%SIN_NO3(k),sOUT%MNFLUX%NH4_dep,sOUT%MNFLUX%NO3_dep
                    END IF
                else !! POST-DATA PERIOD: simulation period w/o input data, sINI%nHour<i<=sINI%nHour_sim
                    !!use available data to fill the missing data after the available period (>sDate_end_all)
                    CALL sDate2YMD(sINI%sDate_end_all,iyr_end_all,imo,ida)
                    CALL sDate2YMD(sDate,iyr,imo,ida)
                    !!---------------------------------------------
                    if(sINI%iScenario == 1) then
                        !!METHOD1: use 1-year mean hourly data
                        iJday = iJulianDay(iyr,imo,ida)
                        j = (iJday - 1)*24 + lp
                        sINP%GPP = SIN_mean(j)
                        SIN0 = SIN_mean(j)*sPAR%fINP + SIN3_mean(j)
                        STP0 = STP_mean(j)
                        SFdep0= SFdep_mean(j)
                        STdep0= STdep_mean(j)
                        SWC0 = SWC_mean(j)
                        SWP0 = SWP_mean(j)
                        SpH0 = SpH_mean(j)
                    !!---------------------------------------------
                    else
                        !!METHOD2: use multiple-year available data
                        j = mod(k,sINI%nHour)   !! mod(k,sINI%nHour)+1
                        if(j==0) j=sINI%nHour
                        sINP%GPP = sINI%SIN(j)
                        SIN0 = sINI%SIN(j)*sPAR%fINP + sINI%SIN3(j)
                        STP0 = sINI%STP(j)
                        SFdep0= sINI%Fdep(j)
                        STdep0= sINI%Tdep(j)
                        SWC0 = sINI%SWC(j)
                        SWP0 = sINI%SWP(j)
                        SpH0 = sINI%SpH(j)
                    !!---------------------------------------------
                    end if
                
                
                    sINP%tmp = STP0
                    sINP%Fdep = SFdep0
                    sINP%Tdep = STdep0
                    sINP%SWC = SWC0
                    sINP%SWP = SWP0
                    sINP%pH  = SpH0
                
                    if(sINI%iKinetics.eq.10) then
                        sINI%fDOM = fracDOM(sINP%SWC, sINI%porosity)  !! DOM = DOMT * fDOM
                    else
                        sINI%fDOM = 1.d0  !!DOM = DOMT
                    end if
                
                
                    !                write(*,*)sINI%delta_STP
                    !                write(*,*)sINI%delta_SWC
                    !                write(*,*)SINI % waterRetention_vg
                
                    sINP%tmp = STP0 + (iyr - iyr_end_all)*sINI%STP_delta
                
                    if(sINI%iGPPscaler.eq.0) then
                        sINI%VNup_VG_GPPscaler = dexp((sINP%GPP/sINI%GPPref - 1.d0) * sPAR%bNup_VG)
                    else
                        sINI%VNup_VG_GPPscaler = (sINP%GPP/sINI%GPPref) ** sPAR%bNup_VG
                    end if
                    !                sINI%fNO3_Leaching = fracNO3_Leaching(sINP%tmp,sINP%SWC,sINI%porosity,sINI%SWCFC,sINI%Ksat,sINI%Lambda,&
                    !                                                      sPAR%rNleach, sINI%soilDepth,1.d0)
                    sINI%fNO3_Leaching = fracNO3_Leaching(sINP%SWC,sINI%porosity,sINI%SWCFC,sINI%Ksat,sINI%Lambda,&
                        sPAR%rNleach, sINI%soilDepth,1.d0)
                    if (sINI%iALT_type == 1 .and. sINP%tmp < 0.d0) sINI%fNO3_Leaching = 0.d0
                    !                sINP%SWC = sINI%SWC(j) + (iyr - iyr_end_all)*sINI%delta_SWC
                    !                sINP%SWC = sINI%SWC(j)*(sINI%delta_SWC**(iyr - iyr_end_all))
                    !                rRead(1) = (0.5d0 + 1d0/(1d0 + dexp(sINI%SWC_logis*(iyr - iyr_end_all))))
                
                    !                rRead(1) =  (sINI%SWC_logis(1)+(1d0-sINI%SWC_logis(1))/ &
                    !                            (sINI%SWC_logis(1)+(1d0-sINI%SWC_logis(1))*dexp(sINI%SWC_logis(2)*(iyr - sINI%SIN_logis(3)))))/ &
                    !                            (sINI%SWC_logis(1)+(1d0-sINI%SWC_logis(1))/ &
                    !                            (sINI%SWC_logis(1)+(1d0-sINI%SWC_logis(1))*dexp(sINI%SWC_logis(2)*(iyr_end_all - sINI%SIN_logis(3)))))
                    !
                    rRead(1) = (1d0-(1d0-sINI%SWC_logis(1))*dexp(-sINI%SWC_logis(2)*(iyr_end_all - sINI%SWC_logis(3))))/ &
                        (1d0-(1d0-sINI%SWC_logis(1))*dexp(-sINI%SWC_logis(2)*(iyr - sINI%SWC_logis(3))))
                           
                     !! 8/21/2016, When const Soil Moisture is used, only SWP is set in mend.ini, thus we need to get const SWC first as follows
                    !                !! 12/6/2016, When const Soil Moisture is used, only SWC is set in mend.ini
                    !                           sINI%SWC(j) = fSWP2SWC(sINI%SWP(j),"MPa", &
                    !                                            SINI % waterRetention_vg(1),SINI % waterRetention_vg(2),&
                    !                                            SINI % waterRetention_vg(3),SINI % waterRetention_vg(4))
                
                    sINP%SWC = SWC0*rRead(1)
                    !                write(*,*)'SWC_logis = ',rRead(1),iyr,sINI%SWC(j),sINP%SWC
                
                    sINP%SWP = fSWC2SWP(sINP%SWC,SINI % waterRetention_vg(1),SINI % waterRetention_vg(2),&
                        SINI % waterRetention_vg(3),SINI % waterRetention_vg(4))
                
                    !!External INPUT: BEGIN; assume root input = leaf litter input
                
                    !               sOUT%CFLUX%POMadd(1) = sINI%SIN(j) * sINI%SIN_frac(1) * sINI%SIN_Multiplier !!+ sINI%SIN_other(1,1)  !![mg POM/g soil/h], inputs to POM
                    !               sOUT%CFLUX%POMadd(2) = sINI%SIN(j) * sINI%SIN_frac(2) * sINI%SIN_Multiplier !!+ sINI%SIN_other(1,2)
                    !               sOUT%CFLUX%DOMadd    = sINI%SIN(j) * sINI%SIN_frac(3) * sINI%SIN_Multiplier
                    !! update sINI%SIN_Multiplier according to the logistic equation
                    rRead(5) = (1+dexp(sINI%SIN_logis(1)-sINI%SIN_logis(2)*(iyr_end_all - sINI%SIN_logis(3))))/ &
                        (1+dexp(sINI%SIN_logis(1)-sINI%SIN_logis(2)*(iyr - sINI%SIN_logis(3))))
                    !                write(*,*)'SIN_logis = ',rRead(1), iyr, sINI%SIN_logis
                
                    !!wgs[9/27/2016]: currently only assumes linear increase in DOM fraction, needs to be modified
                    rRead(3) = min(sINI%SIN_frac(3)*2d0, sINI%SIN_frac(3) + sINI%SIN_logis(4)*(iyr - iyr_end_all))  !! new DOM fraction
                    rRead(1) = sINI%SIN_frac(1)/(sINI%SIN_frac(1) + sINI%SIN_frac(2)) * (1d0 - rRead(3))             !! new POM1 fraction
                    rRead(2) = sINI%SIN_frac(2)/(sINI%SIN_frac(1) + sINI%SIN_frac(2)) * (1d0 - rRead(3))             !! new POM2 fraction
                
                    sOUT%CFLUX%POMadd(1) = SIN0 * rRead(1) * sINI%SIN_Multiplier * rRead(5) !!+ sINI%SIN_other(1,1)  !![mg POM/g soil/h], inputs to POM
                    sOUT%CFLUX%POMadd(2) = SIN0 * rRead(2) * sINI%SIN_Multiplier * rRead(5) !!+ sINI%SIN_other(1,2)
                    sOUT%CFLUX%DOMadd    = SIN0 * rRead(3) * sINI%SIN_Multiplier * rRead(5) !!+ sINI%SIN_other(1,3)  !![mg DOM/g soil/h], inputs to DOM
                
                
                    IF(.NOT.sINI%Carbon_only) THEN
                    !![10/15/2021] SIN0 = type1 + type3; as for long-term projection, currently don't consider difference in fractions between type1 and type3 inputs
                        sOUT%NFLUX%POMadd(1) = SIN0 * sINI%SIN_frac(1) * sINI%SIN_Multiplier/sINI%CN_LITT(1) !!+ sINI%SIN_other(1,1)  !![mg POM/g soil/h], inputs to POM
                        sOUT%NFLUX%POMadd(2) = SIN0 * sINI%SIN_frac(2) * sINI%SIN_Multiplier/sINI%CN_LITT(2) !!+ sINI%SIN_other(1,2)
                        sOUT%NFLUX%DOMadd    = SIN0 * sINI%SIN_frac(3) * sINI%SIN_Multiplier/sINI%CN_LITT(3)
                    
                        sOUT%MNFLUX%NH4_dep = sINI%SIN_NH4(j)   !!TODO
                        sOUT%MNFLUX%NO3_dep = sINI%SIN_NO3(j)   !!TODO
                    END IF
                end if

                !            do j = 1, const_nPOM
                !                sINP % CADDI % POMadd(j) = sINP%CADD%POMadd(j)*frISOadd
                !            end do
                !            sINP % CADDI % DOMadd = sINP%CADD%DOMadd*frISOadd
                !!External INPUT: END

                sINI%sINP = sINP
                CALL subMEND_PAR(xx, sPAR, sINI)   !!modify parameter values by soil temperature, water potential, pH
                CALL subMEND(xx, sPAR, sINI, sOUT) !!MEND model

                if (sINI%iError < 0) return

                if (sINI % iModel .eq. 0 .or. sINI % iModel .eq. 3) then !output results for model simulation
                    CALL subMEND_output_rate(sDate,lp, sINI, sPAR, sINP, sOUT)
                    CALL subMEND_output(sDate,lp, sPAR, sINI, sOUT)
                end if

                !!Extract output variables to compare with observations
                CALL sOUT_OPT_VAR_Extract(sINI%nVARopt,24,lp,dSIM,sPAR,sOUT,sINI%VARopt_int)
                dSIM_h((iday-1)*24+lp,:) = dSIM(lp,:)   !!continuous hourly output
            end do !!lp = 1, 24
        
            !!convert hourly data to daily average data
            do j = 1,sINI%nVARopt
                dSIM_d(iday,j*2-1) = fAVG(24,dSIM(:,j),const_FillValue)
                dSIM_d(iday,j*2)   = fSTDDEV(24,dSIM(:,j),const_FillValue)
            end do
    
        end do !!iday = 1,nday
        !    close(sINI%iFout_ITW_hour)
    
        !    do i=1,nHour
        !        write(*,*)i,dSIM(i,:)
        !    end do
    
        !!convert daily to monthly average data
        do j = 1,sINI%nVARopt
            CALL sOUT_Day2Mon(nday,dSIM_d(:,j*2-1),nmon,dSIM_m(:,j*2-1:j*2),sINI%sDate_beg_sim,sINI%sDate_end_sim,2,1)
        end do
    
        if (sINI % iModel .eq. 0) then !output results for model simulation
            do i = 1,nday
                CALL sDate_After(i,sINI%sDate_beg_sim,sDate)
                write(sINI%iFout_SIM_day,'(A10,50e20.6)')sDate,dSIM_d(i,:)
            end do

            do i = 1,nmon
                CALL sYM_After(i,sINI%sDate_beg_sim(1:6),sYM)
                write(sINI%iFout_SIM_mon,'(A10,50e20.6)')sYM,dSIM_m(i,:)
            end do
            write(*,*)">>>Extracting data matching the observations on the same days or months"
        end if
        !
        !    do i = 1,nmon
        !        write(*,*)i,dSIM_m(i,:)
        !    end do


        !!Extract those data matching the observations on the same days or months
        CALL sDate2YMD(sINI%sDate_beg_sim,iyr,imo,ida)
        do j = 1,sINI%nVARopt
            i = sINI%VARopt_int(j,1)   !! Cali_varid, [10/13/2021: PROBLEM: this 'i' is NOT used later, and 'i' is assigned another value below]
            nOBS = sINI%VARopt_int(j,2)
            tstep = sINI%VARopt_int(j,3)
            if(j.eq.1) then
                jbeg = 1
            else
                jbeg = sum(sINI%VARopt_int(1:(j-1),2)) + 1
            end if
            do k =1,nOBS
                lp = jbeg+k-1
                sINI%dSIM_opt(lp,1) = sINI%dOBS_opt(lp,1)
                if(tstep.eq.0) then  !!hourly
                    iRead = int(sINI%dOBS_opt(lp,1)/100)    !!int(YYYYMMDDHH/100) = YYYYMMDD
                    write(sDate,'(I8)')iRead                !!convert to CHARACTER(len=8)
                    ihr = int(sINI%dOBS_opt(lp,1) - iRead*100)
                    i = nDaysbwDates(sINI%sDate_beg_sim, sDate)*24 - (24 - ihr)
                    sINI%dSIM_opt(lp,2) = dSIM_h(i,j)
                    sINI%dSIM_opt(lp,3) = 0.D0        !!no STANDARD DEVIATION for hourly data
                else if(tstep.eq.1) then  !!daily
                    write(sDate,'(I8)')int(sINI%dOBS_opt(lp,1))  !!convert REAL(8) to CHARACTER(len=8)
                    i = nDaysbwDates(sINI%sDate_beg_sim, sDate)
                    !                sINI%dSIM_opt(lp,1) = sINI%dOBS_opt(lp,1)
                    if(i.GE.1.and.i.LE.nday) then
                        sINI%dSIM_opt(lp,2) = dSIM_d(i,j*2-1)
                        sINI%dSIM_opt(lp,3) = dSIM_d(i,j*2)
                    end if
                else if(tstep.eq.2) then  !!monthly
                    iYYYYMM = int(sINI%dOBS_opt(lp,1))
                    i = nMonths(iyr*100+imo,iYYYYMM)
                    !                sINI%dSIM_opt(lp,1) = sINI%dOBS_opt(lp,1)
                    if(i.GE.1.and.i.LE.nmon) then
                        sINI%dSIM_opt(lp,2) = dSIM_m(i,j*2-1)
                        sINI%dSIM_opt(lp,3) = dSIM_m(i,j*2)
                    end if
                else if(tstep.eq.4) then  !!yearly
                    iend = int(sINI%dOBS_opt(lp,1)) !!year
                    ibeg = max(1,nMonths(iyr*100+imo,iend*100+1))       !!in case of: imo<>1
                    iend = min(nmon,nMonths(iyr*100+imo,iend*100+12))   !!in case of: YYYYMM_end < iend*100 + 12
                    sINI%dSIM_opt(lp,2) = fAVG((iend-ibeg+1),dSIM_m(ibeg:iend,j*2-1),const_FillValue)
                    sINI%dSIM_opt(lp,3) = fSTDDEV((iend-ibeg+1),dSIM_m(ibeg:iend,j*2-1),const_FillValue)
                else if(tstep.eq.5) then  !!mean value in the last 2 years
                    !                sINI%dSIM_opt(lp,2) = fAVG(nmon,dSIM_m(:,j*2-1),const_FillValue)
                    !                sINI%dSIM_opt(lp,3) = fSTDDEV(nmon,dSIM_m(:,j*2-1),const_FillValue)
                    !                sINI%dSIM_opt(lp,3) = fSTDDEV(nday,dSIM_d(:,j*2-1),const_FillValue)
                    !! Mean value of last 2 years
                    ibeg = max(1,int(nday-365*2))
                    iend = nday
                    sINI%dSIM_opt(lp,2) = fAVG((iend-ibeg+1),dSIM_d(ibeg:iend,j*2-1),const_FillValue)
                    sINI%dSIM_opt(lp,3) = fSTDDEV((iend-ibeg+1),dSIM_d(ibeg:iend,j*2-1),const_FillValue)
                else if(tstep.eq.6) then  !!overall mean value of last 95% data
!                    rRead(1) = max(0.9,sINI%VARobj_tol(i))
                    rRead(1) = 0.05
                    ibeg = max(1,int(nday*rRead(1)))
                    iend = nday
                    sINI%dSIM_opt(lp,2) = fAVG((iend-ibeg+1),dSIM_d(ibeg:iend,j*2-1),const_FillValue)
                    sINI%dSIM_opt(lp,3) = fSTDDEV((iend-ibeg+1),dSIM_d(ibeg:iend,j*2-1),const_FillValue)
                end if
            end do !!do k =1,nOBS
        end do !!do j = 1,sINI%nVARopt
    
        DEALLOCATE(dSIM_d)
        DEALLOCATE(dSIM_m)
    !    END ASSOMIATE
    !    do i=1,sINI%nOBS_tot
    !        write(*,*)i,sINI%dOBS_opt(i,:),sINI%dSIM_opt(i,:)
    !    end do
    END !!subroutine subMEND_RUN

    !-----------------------------------------------------------------------------

    SUBROUTINE subMEND(xx, sPAR, sINI, sOUT)
        !model components
        !    USE MOD_MEND
        !    IMPLICIT NONE
        !!ARGUMENTS:
    
        TYPE(sMEND_PAR), intent(inout)  :: sPAR
        TYPE(sMEND_INI), intent(inout)  :: sINI
        TYPE(sMEND_OUT), intent(inout)  :: sOUT
        REAL(8)        , intent(in)     :: xx(sINI%nPar)  !!used in subMEND_PAR
    
        !!LOCAL VARIABLES:
        TYPE(sMEND_INP) sINP
        TYPE(sMM_PAR) smmPAR
        TYPE(sMM_INP) smmINP

        TYPE(sSORP_PAR) sSorpPAR
        TYPE(sSORP_INP) sSorpINP
        TYPE(sSORP_OUT) sSorpOUT

        INTEGER i
        REAL(8) sumPOM, phi  !!OC1, OC2,, sumENZP
        REAL(8) frPOM(const_nPOM) !!, frENZP(const_nPOM) !!, ENZP_loss(const_nPOM) !!POMdec(const_nPOM),
        REAL(8) frMBA_to_POM(const_nPOM), frENZNm(const_nENZNm)
        REAL(8) rtp1, rtp2, rtp3, rtp4
    
        !    ASSOCIATE(sINP => sINI%sINP)
!        frMBA_to_POM = (/0.1d0, 0.9d0/)  !! 10% entering POM_Oxidative, 90% entering POM_Hydrolytic
        frMBA_to_POM = (/sPAR%frMB2POMO, 1.0 - sPAR%frMB2POMO/)  !! 8/1/2020: 100% entering POM_Oxidative, 0% entering POM_Hydrolytic

        sINP = sINI%sINP

        !    write(*,'(a15,50d10.3)')"sINP%CPOOL=",sINP%CPOOL
        !compute initial total mass of the system
        !    if(sINI%iKinetics.eq.10) then
        !        sINI%fDOM = fracDOM(sINP%SWC, sINI%porosity)  !! DOM = DOMT * fDOM
        !    else
        !        sINI%fDOM = 1.d0  !!DOM = DOMT
        !    end if
    
        sOUT%MNFLUX%Nmine_dep = sOUT%MNFLUX%NH4_dep + sOUT%MNFLUX%NO3_dep
        sOUT%CFLUX%TOTinp = sum(sOUT%CFLUX%POMadd) + sOUT%CFLUX%DOMadd
        sOUT%NFLUX%TOTinp = sum(sOUT%NFLUX%POMadd) + sOUT%NFLUX%DOMadd + sOUT%MNFLUX%Nmine_dep
    
        sOUT % CPOOL    = sINP % CPOOL
        sOUT % NPOOL    = sINP % NPOOL
        sOUT % MNPOOL   = sINP % MNPOOL
    
        sOUT % MNPOOL % Fdepth =  sINP % Fdep
        sOUT % MNPOOL % Tdepth =  sINP % Tdep !!qss:mark0303
        if (sINI%iALT_type .eq. 0) then
            sOUT % MNPOOL % ALT_scalar = const_FillValue
        else
            sOUT % MNPOOL % ALT_scalar = fALT_DEC(sOUT%MNPOOL%Fdepth, &
                sOUT%MNPOOL%Tdepth, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type) !for comparison
        end if


        !Flux 2: POM decomposition
        DO i = 1, const_nPOM
            smmINP % substrate = sINP % CPOOL % POM(i)
            smmINP % enzyme = sINP % CPOOL % ENZP(i)
            smmPAR % vm = sPAR % VdPOM(i)
            smmPAR % km = sPAR % KsPOM(i)
            sOUT%CFLUX%POMdec(i) = fV_MM(sINI%iKinetics, smmPAR, smmINP)
        
            sOUT%CFLUX%POMdec_to_MOM(i) = (1.d0 - sPAR%frPOM2DOM) * sOUT%CFLUX%POMdec(i)
        
            if(sINI%iKinetics.le.10) then
                sOUT%CFLUX%POMdec_to_DOM(i) = sPAR%frPOM2DOM*sOUT % CFLUX % POMdec(i)
            end if
        end DO!for i = 1:sINP%nPOM

        if(sINI%iKinetics.eq.11) then  !!First-Order w/o Microbes/Enzymes
            sOUT % MNFLUX % CO2_gm = sPAR%frPOM2DOM*sum(sOUT%CFLUX%POMdec)
        end if
    
        !Flux 3: MOM decomposition
        if(sINI%iKinetics.eq.10) then
            smmINP % substrate = sINP % CPOOL % QOM  !!QOM decomposition
        else
            smmINP % substrate = sINP % CPOOL % MOM  !!MOM decomposition
        end if
        smmINP % enzyme = sINP % CPOOL % ENZM
        smmPAR % vm = sPAR % VdMOM
        smmPAR % km = sPAR % KsMOM
    
        sOUT%CFLUX%MOMdec = fV_MM(sINI%iKinetics, smmPAR, smmINP) !MOM decomposition
    
        if(sINI%iKinetics.le.10) then
            sOUT % CFLUX % MOM_to_DOM = sOUT%CFLUX%MOMdec
        else if(sINI%iKinetics.eq.11) then  !!First-Order w/o Microbes/Enzymes
            sOUT % MNFLUX % CO2_gm = sOUT % MNFLUX % CO2_gm + sOUT%CFLUX%MOMdec
        end if
    
        !!------------------------------------------------------------------------
        !!MEND with MICROBES/ENZYMES: BEG
        IF(sINI%iKinetics.le.10) then
            !Flux 1: DOM uptake by MB
            smmINP % substrate = sINP % CPOOL % DOM
            smmINP % enzyme = sINP % CPOOL % MBA
            smmPAR % vm = (sPAR % Vg + sPAR % Vm)/sPAR % Yg !GROWTH + MAINTENANCE
            smmPAR % km = sPAR % KsDOM
            sOUT % CFLUX % DOM_to_MBA = fV_MM(0, smmPAR, smmINP) !&
                                 !* fALT_D2A(sOUT%MNPOOL%Fdepth, sOUT%MNPOOL%Tdepth ,sINI%soilDepth,sPAR%ALTa,sPAR%ALTb) !qss: mark0306

            !!FIRST UPDATE, used for sorption-desorption calculation
            sOUT % CPOOL % DOM = sINP % CPOOL % DOM - sOUT % CFLUX % DOM_to_MBA

            !Flux 4 & 5: Growth and Maintenance Respiration
            !emission of CO2 from soil to air NOT considered
            sOUT % MNFLUX % CO2_maintn_MBD = sPAR%VmD * sINP%CPOOL%MBD  !!Microbial Maintenance of Dormant Microbes
        
            !---------------------------------------------
            !! Calculation of CO2_growth & CO2_maintn_MBA
            !! 2 methods may result in different results under DOM-limited condition (DOC_to_MBA = DOC).
           ! if (sINI%iHR .eq. 0) then
           !     !! fraction of potential (growth/maintenance) uptake
           !     smmINP % substrate = sINP % CPOOL % DOM
           !     smmINP % enzyme = sINP % CPOOL % MBA
           !     smmPAR % vm = sPAR % Vg * (1.D0/sPAR % Yg - 1.D0)
           !     smmPAR % km = sPAR % KsDOM
           !     sOUT % MNFLUX % CO2_growth = fV_MM(0, smmPAR, smmINP)

           !      smmPAR % vm = sPAR % Vm * (1.D0/sPAR % Yg - 1.D0)
           !      sOUT % MNFLUX % CO2_maintn_MBA = fV_MM(0, smmPAR, smmINP)
           !  else 
                !! fraction of actual total uptake   !!qss: mark0201
                phi = sPAR % Vm/(sPAR % Vg + sPAR % Vm)
                sOUT % MNFLUX % CO2_growth      = sOUT % CFLUX % DOM_to_MBA * (1.D0 - sPAR % Yg) * (1.D0 - phi)
                sOUT % MNFLUX % CO2_maintn_MBA  = sOUT % CFLUX % DOM_to_MBA * (1.D0 - sPAR % Yg) * phi
            ! end if

        
            !---------------------------------------------

            sOUT % MNFLUX % CO2_maintn = sOUT % MNFLUX % CO2_maintn_MBA + sOUT % MNFLUX % CO2_maintn_MBD
            sOUT % MNFLUX % CO2_gm = sOUT%MNFLUX%CO2_growth + sOUT%MNFLUX%CO2_maintn

            !Flux 6 & 7: DOM adsorption-desorption
            sSorpINP % adsorbate = sOUT % CPOOL % DOM !!DOM has been update;  = sINP%CPOOL%DOM - sOUT%CFLUX%DOM_to_MB
            sSorpINP % adsorbent = sINP % CPOOL % QOM
            sSorpPAR % Qmax = sPAR % Qmax
            sSorpPAR % Kads = sPAR % Kads
            sSorpPAR % Kdes = sPAR % Kdes
            CALL sAdsorption(sSorpPAR, sSorpINP, sSorpOUT)
            sOUT % CFLUX % QOM_to_DOM = sSorpOUT % des
            sOUT % CFLUX % DOM_to_QOM = sSorpOUT % ads
            sOUT % CFLUX % DOM_to_QOM_net = sSorpOUT % ads_net
        
            !Flux between QOM and MOM
            if(sINI%iKinetics.eq.10) then !!QOM decomposition and MOM-QOM interaction
                sOUT % CFLUX % QOM_to_MOM = sPAR%Ku2p*sINP % CPOOL % QOM
                sOUT % CFLUX % MOM_to_QOM = sPAR%Kp2u*(sINP % CPOOL % MOM)*(1d0 - sINP % CPOOL % QOM/sPAR % Qmax)
                sOUT % CFLUX % MOM_to_QOM_net = sOUT % CFLUX % MOM_to_QOM - sOUT % CFLUX % QOM_to_MOM
            else
                sOUT % CFLUX % QOM_to_MOM = 0.d0
                sOUT % CFLUX % MOM_to_QOM = 0.d0
                sOUT % CFLUX % MOM_to_QOM_net = 0.d0
            end if

            !Flux 8: microbial mortality
            !    sOUT % CFLUX % MB_PM = sPAR % Vm * sINP % CPOOL % MBA
            !    sOUT % CFLUX % MB_mortality = (1.d0 - sPAR % pENZP - sPAR % pENZM) * sOUT % CFLUX % MB_PM
            sOUT % CFLUX % MBA_mortality= sPAR%rMORT * sINP%CPOOL%MBA
            sOUT % CFLUX % MBA_to_DOM   = sPAR % frMB2DOM * sOUT % CFLUX % MBA_mortality
            !        sOUT % CFLUX % MBA_to_POM   = (1.d0 - sPAR % frMB2DOM) * sOUT % CFLUX % MBA_mortality *
            sOUT % CFLUX % MBA_to_POM   = (1.d0 - sPAR % frMB2DOM) * sOUT % CFLUX % MBA_mortality * frMBA_to_POM  !!2019-04-19
            !Flux 9: enzyme synthesis
            sumPOM = sum(sINP % CPOOL % POM)
            if(sumPOM.le.1d-20) then
                frPOM = 0.5d0
            else
                frPOM = sINP % CPOOL % POM/sumPOM !compute the fraction of each type of POM, e%g%, lignin, cellulose
            end if

            !    sOUT % CFLUX % MB_to_ENZP = frPOM * sPAR % pENZP * sOUT % CFLUX % MB_PM
            !    sOUT % CFLUX % MB_to_ENZM = sPAR % pENZM * sOUT % CFLUX % MB_PM
            sOUT % CFLUX % MBA_to_ENZP = frPOM * sPAR % pENZP * sPAR % Vm * sINP % CPOOL % MBA
            sOUT % CFLUX % MBA_to_ENZM =         sPAR % pENZM * sPAR % Vm * sINP % CPOOL % MBA

            sOUT % CFLUX % MBA_PM = sOUT % CFLUX % MBA_mortality + sum(sOUT % CFLUX % MBA_to_ENZP) + sOUT % CFLUX % MBA_to_ENZM

            !Flux 10: enzyme turnover
            sOUT % CFLUX % ENZP_to_DOM = sPAR % rENZP * sINP % CPOOL % ENZP
            sOUT % CFLUX % ENZM_to_DOM = sPAR % rENZM * sINP % CPOOL % ENZM

            !Internal Flux: microbial dormancy and reactivation
            !        IF(sINI%Carbon_only) THEN
            phi = sINP % CPOOL % DOM/(sINP % CPOOL % DOM + sPAR % KsDOM)
            !        ELSE
            !            phi = (sINP % CPOOL % DOM/(sINP % CPOOL % DOM + sPAR % KsDOM) &
            !                  +sINP%MNPOOL%NH4/(sINP%MNPOOL%NH4 + sPAR%KsNH4_MB) &
            !                  +sINP%MNPOOL%NO3/(sINP%MNPOOL%NO3 + sPAR%KsNO3_MB))/3.D0
            !        END IF
            sOUT % CFLUX % MBA_to_MBD = (1.d0 - phi) * sPAR % VmA2D * sINP % CPOOL % MBA !&
                                !* fALT_A2D(sOUT%MNPOOL%Fdepth, sOUT%MNPOOL%Tdepth ,sINI%soilDepth,sPAR%ALTb)  !!qss: mark0306
            sOUT % CFLUX % MBD_to_MBA = phi * sPAR % VmD2A * sINP % CPOOL % MBD !&
                                !* fALT_D2A(sOUT%MNPOOL%Fdepth, sOUT%MNPOOL%Tdepth,sINI%soilDepth,sPAR%ALTa,sPAR%ALTb)  !!mark0306
    
        END IF !!IF(sINI%iKinetics.lt.10)
        sOUT % MNFLUX % CO2_gmo = sOUT % MNFLUX % CO2_gm  !!no C-overflow for Carbon-only
        !!MEND with MICROBES/ENZYMES: END
        !!------------------------------------------------------------------------
    
        !!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        !!C MASS BALANCE: BEG
        sOUT % CPOOL % POM      = sINP % CPOOL % POM + sOUT % CFLUX % POMadd - sOUT % CFLUX % POMdec + sOUT % CFLUX % MBA_to_POM !Lignin and Cellulose
        !    sOUT % CPOOL % POM(1)   = sOUT % CPOOL % POM(1) + sOUT % CFLUX % MBA_to_POM !ONLY Lignin!
        !    sOUT % CPOOL % MOM      = sINP % CPOOL % MOM + sum(sOUT % CFLUX % POMdec_to_MOM) - sOUT%CFLUX%MOMdec!!sOUT % CFLUX % MOM_to_DOM

    
        IF(sINI%iKinetics.le.10) THEN
      
            sOUT % CPOOL % ENZP     = sINP % CPOOL % ENZP + sOUT % CFLUX % MBA_to_ENZP - sOUT % CFLUX % ENZP_to_DOM
            sOUT % CPOOL % ENZM     = sINP % CPOOL % ENZM + sOUT % CFLUX % MBA_to_ENZM - sOUT % CFLUX % ENZM_to_DOM
        
            if(sINI%iKinetics.eq.10) then
                sOUT % CPOOL % MOM      = sINP % CPOOL % MOM - sOUT % CFLUX % MOM_to_QOM_net
                sOUT % CPOOL % QOM      = sINP % CPOOL % QOM + sOUT % CFLUX % DOM_to_QOM_net &
                    + sOUT % CFLUX % MOM_to_QOM_net &
                    + sum(sOUT % CFLUX % POMdec_to_MOM) - sOUT%CFLUX%MOMdec!QOM mass balance
            else !! MOM decomposition
                sOUT % CPOOL % MOM      = sINP % CPOOL % MOM - sOUT % CFLUX % MOM_to_QOM_net &
                    + sum(sOUT % CFLUX % POMdec_to_MOM) - sOUT%CFLUX%MOMdec
                sOUT % CPOOL % QOM      = sINP % CPOOL % QOM + sOUT % CFLUX % DOM_to_QOM_net &
                    + sOUT % CFLUX % MOM_to_QOM_net
            end if
                                
            sOUT % CPOOL % MB       = sINP % CPOOL % MB + sOUT % CFLUX % DOM_to_MBA &
                &                       - sOUT % MNFLUX % CO2_gm - sOUT % CFLUX % MBA_PM
        
            !! sOUT % CPOOL % MBA = rtp1
            sOUT % CPOOL % MBA      = sINP % CPOOL % MBA + sOUT % CFLUX % DOM_to_MBA &
                &                       - (sOUT % MNFLUX % CO2_growth + sOUT % MNFLUX % CO2_maintn_MBA) &
                &                       - sOUT % CFLUX % MBA_PM &
                &                       - sOUT % CFLUX % MBA_to_MBD + sOUT % CFLUX % MBD_to_MBA
        
            if(sOUT % CPOOL % MBA.lt.0.D0) then  !!11/20/2018
                sOUT % CFLUX % MBA_to_MBD = sOUT % CFLUX % MBA_to_MBD + sOUT % CPOOL % MBA
                sOUT % CPOOL % MBA = 0.D0
            end if
        
            sOUT % CPOOL % MBD      = sINP % CPOOL % MBD - sOUT % MNFLUX % CO2_maintn_MBD &
                &                       + sOUT % CFLUX % MBA_to_MBD - sOUT % CFLUX % MBD_to_MBA
        
            sOUT % CPOOL % DOMT      = sINP % CPOOL % DOMT + sOUT % CFLUX % DOMadd &
                &                       + sum(sOUT % CFLUX % POMdec_to_DOM) &
                &                       + sOUT % CFLUX % MBA_to_DOM &
                &                       + sOUT % CFLUX % MOM_to_DOM &
                &                       + sum(sOUT % CFLUX % ENZP_to_DOM) &
                &                       + sOUT % CFLUX % ENZM_to_DOM &
                &                       - sOUT % CFLUX % DOM_to_MBA &
                &                       - sOUT % CFLUX % DOM_to_QOM_net
        
        ELSE IF(sINI%iKinetics.eq.11) THEN
            sOUT % CPOOL % MOM  = sINP % CPOOL % MOM + sum(sOUT % CFLUX % POMdec_to_MOM) - sOUT%CFLUX%MOMdec + sOUT % CFLUX % DOMadd
        END IF!!IF(sINI%iKinetics.lt.10)
        
        sOUT % MNPOOL % CO2     = sINP % MNPOOL % CO2 + sOUT % MNFLUX % CO2_gmo
    
        !    rtp1 = fracDOM(sINP%SWC, sINI%porosity)
        sOUT % CPOOL % DOM  = sOUT % CPOOL % DOMT * sINI%fDOM
        sOUT % CPOOL % DOMS = sOUT % CPOOL % DOMT - sOUT % CPOOL % DOM

        sOUT % MNPOOL % MBC_SOC = sOUT % CPOOL %  MB / sOUT % CPOOL %  SOM   !2023/8/12 added
        sOUT % MNPOOL % ENZ_MBC = sOUT % CPOOL %  ENZ / sOUT % CPOOL %  MB   !2023/8/12 added
        !!C MASS BALANCE CHECK
        CALL subMEND_CPOOL_UPDATE1(sOUT%CPOOL)  !! add ENZNmt
        sOUT%CFLUX%TOTout = sOUT%MNFLUX%CO2_gmo
        sOUT%CPOOL%TM_err = (sOUT%CPOOL%TM - sINP%CPOOL%TM) - (sOUT%CFLUX%TOTinp - sOUT%CFLUX%TOTout)
    
        !Root/Autotrophic Respiration
        sOUT%MNFLUX%CO2_root = sOUT%CFLUX%TOTinp / sPAR%fINP * sPAR%fRa
        sOUT%MNFLUX%CO2_soil = sOUT%MNFLUX%CO2_root + sOUT%MNFLUX%CO2_gmo
        !    if(isnan(sOUT % CPOOL%MBA)) then
        !        write(*,'(a15,50d10.3)')"sOUT%CPOOL=",sOUT%CPOOL
        !        write(*,'(a15,50d10.3)')"sOUT%CFLUX=",sOUT%CFLUX
        !        stop
        !    end if
    
        if(dabs(sOUT%CPOOL%TM_err).gt.1.D-10.or.sOUT%CPOOL%MBA.lt.0) then
            !        print*,"Negative Microbial Biomass or Balance Check ERROR: sOUT%CPOOL%TM_err=",sOUT%CPOOL%TM_err
            sINI%iError = -11
            call subMEND_ERROR_MSG("1st Carbon Balance Check",xx, sPAR, sINI, sOUT)
            return
        !        stop
        end if
            !!C MASS BALANCE: END
            !!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    
            !!------------------------------------------------------------------------
        IF(.NOT.sINI%Carbon_only) THEN
            !!N FLUXES:BEG
            sOUT%NFLUX%POMdec           = sOUT%CFLUX%POMdec/sINP%CN%POM
            sOUT%NFLUX%POMdec_to_MOM    = sOUT%CFLUX%POMdec_to_MOM/sINP%CN%POM
            sOUT%NFLUX%POMdec_to_DOM    = sOUT%CFLUX%POMdec_to_DOM/sINP%CN%POM
            if(sINI%iKinetics.eq.10) then
                sOUT%NFLUX%MOMdec           = sOUT%CFLUX%MOMdec/sINP%CN%QOM
                sOUT%NFLUX%MOM_to_DOM       = sOUT%CFLUX%MOM_to_DOM/sINP%CN%QOM
            else
                sOUT%NFLUX%MOMdec           = sOUT%CFLUX%MOMdec/sINP%CN%MOM
                sOUT%NFLUX%MOM_to_DOM       = sOUT%CFLUX%MOM_to_DOM/sINP%CN%MOM
            end if
    
            sOUT%NFLUX%QOM_to_DOM       = sOUT%CFLUX%QOM_to_DOM/sINP%CN%QOM
            sOUT%NFLUX%DOM_to_QOM       = sOUT%CFLUX%DOM_to_QOM/sINP%CN%DOM
            sOUT%NFLUX%DOM_to_QOM_net   = sOUT%NFLUX%DOM_to_QOM - sOUT%NFLUX%QOM_to_DOM
            sOUT%NFLUX%QOM_to_MOM       = sOUT%CFLUX%QOM_to_MOM/sINP%CN%QOM
            sOUT%NFLUX%MOM_to_QOM       = sOUT%CFLUX%MOM_to_QOM/sINP%CN%MOM
            sOUT%NFLUX%MOM_to_QOM_net   = sOUT%NFLUX%MOM_to_QOM - sOUT%NFLUX%QOM_to_MOM
    
            sOUT%NFLUX%MBA_to_DOM       = sOUT%CFLUX%MBA_to_DOM/sINP%CN%MBA
            sOUT%NFLUX%MBA_to_POM       = sOUT%CFLUX%MBA_to_POM/sINP%CN%MBA
            sOUT%NFLUX%MBA_mortality    = sOUT%CFLUX%MBA_mortality/sINP%CN%MBA
            sOUT%NFLUX%MBA_to_ENZP      = sOUT%CFLUX%MBA_to_ENZP/sINI%CN_ENZP
            sOUT%NFLUX%MBA_to_ENZM      = sOUT%CFLUX%MBA_to_ENZM/sINI%CN_ENZM
            sOUT%NFLUX%MBA_PM           = sOUT%NFLUX%MBA_mortality + sum(sOUT%NFLUX%MBA_to_ENZP) + sOUT%NFLUX%MBA_to_ENZM
            sOUT%NFLUX%ENZP_to_DOM      = sOUT%CFLUX%ENZP_to_DOM/sINI%CN_ENZP
            sOUT%NFLUX%ENZM_to_DOM      = sOUT%CFLUX%ENZM_to_DOM/sINI%CN_ENZM
            sOUT%NFLUX%MBA_to_MBD       = sOUT%CFLUX%MBA_to_MBD/sINP%CN%MBA
            sOUT%NFLUX%MBD_to_MBA       = sOUT%CFLUX%MBD_to_MBA/sINP%CN%MBD
    
            !!N FLUXES: MICROBIAL UPTAKE  !!PLANT UPTAKE is IGNORED CURRENTLY
            !    rtp1 = 1.d0 + sINP%CPOOL%MBA/sPAR%KsDOM + sINP%CPOOL%DOM/sPAR%KsDOM &
            !                + sINP%MNPOOL%NH4/sPAR%KsNH4_MB + sINP%MNPOOL%NO3/sPAR%KsNO3_MB
            !!sOUT%NFLUX%DOM_to_MBA  = (sPAR%Vg + sPAR%Vm)/sPAR%Yg * sINP%CPOOL%DOM * sINP%NPOOL%MBA/(sPAR%KsDOM*rtp1)
            sOUT%NFLUX%DOM_to_MBA   = sOUT%CFLUX%DOM_to_MBA/SINP%CN%DOM
    
            !!MINERALIZATION: FIRST TIME
            !    phi = 0.5D0*(sINP%MNPOOL%NH4/(sINP%MNPOOL%NH4 + sPAR%KsNH4_MB)+sINP%MNPOOL%NO3/(sINP%MNPOOL%NO3 + sPAR%KsNO3_MB))
            !    phi = ((sINP%CN%MBA - sINI%CN_MB_min)/(sINI%CN_MB_max - sINI%CN_MB_min))**sPAR%wdie  !!higher phi means N limited

            phi = fNLimit_MB(sINP%CN%MBA,sINI%CN_MB_min,sINI%CN_MB_max,sPAR%wNUI)
            sPAR%YgN        = phi  !![5/25/2017]

            sOUT%MNFLUX%Nmn_MBA = (1.D0 - sPAR%YgN)*sOUT%NFLUX%DOM_to_MBA
            !!IMMOBILIZATION: FIRST TIME
            rtp1 = 1.d0 + sINP%MNPOOL%NH4/sPAR%KsNH4_MB + sINP%MNPOOL%NO3/sPAR%KsNO3_MB &
                + sINP%MNPOOL%NH4/sPAR%KsNH4_VG + sINP%MNPOOL%NO3/sPAR%KsNO3_VG         !!2019-04-26
            !! 2/24/2019: sPAR%VNup_MB -> sPAR%VNup_MB * phi
            !    sPAR%VNup_MB    = sPAR%VNup_MB * phi  !!5/25/2017
            ! write(*,*)sINP%MNPOOL%NH4 + sINP%MNPOOL%NO3
            rtp2 = sINP%MNPOOL%NH4/(sINP%MNPOOL%NH4 + sINP%MNPOOL%NO3)
            sOUT%MNFLUX%Nim_NH4 = sPAR%VNup_MB * rtp2 * phi * sINP%MNPOOL%NH4 &
                * sINP%NPOOL%MBA/(sPAR%KsNH4_MB*(rtp1 + sINP%NPOOL%MBA/sPAR%KsNH4_MB))
            sOUT%MNFLUX%Nim_NO3 = sPAR%VNup_MB *(1d0 - rtp2) * phi * sINP%MNPOOL%NO3 &
                * sINP%NPOOL%MBA/(sPAR%KsNO3_MB*(rtp1 + sINP%NPOOL%MBA/sPAR%KsNO3_MB))
            sOUT%MNFLUX%Nim     = sOUT%MNFLUX%Nim_NH4 + sOUT%MNFLUX%Nim_NO3
    
            !! Plant (VG) N-immobilization
            !    sINI%VNup_VG_GPPscaler = (sINP%GPP/sINI%GPPref)**sPAR%bNup_VG  !!see subMEND_RUN
            !    (sPAR%VNup_VG * sPAR%fVNup_NO3)
            sOUT%MNFLUX%Nim_NH4_VG = (sPAR%VNup_VG * sINI%VNup_VG_GPPscaler) * sINP%MNPOOL%NH4 / (sPAR%KsNH4_VG*rtp1)
            sOUT%MNFLUX%Nim_NO3_VG = (sPAR%VNup_VG * sINI%VNup_VG_GPPscaler) * sINP%MNPOOL%NO3 / (sPAR%KsNO3_VG*rtp1)
            !    sOUT%MNFLUX%Nim_NO3_VG = sPAR%VNup_VG * (0.1d0)* sINP%MNPOOL%NO3 / (sPAR%KsNO3_VG*rtp1)
            sOUT%MNFLUX%Nim_VG     = sOUT%MNFLUX%Nim_NH4_VG + sOUT%MNFLUX%Nim_NO3_VG
            !    write(*,*)sPAR%VNup_VG,sOUT%MNFLUX%Nim_VG,sOUT%MNFLUX%Nim_NH4_VG,sOUT%MNFLUX%Nim_NO3_VG
            !    stop
            !!N FLUXES:END
            !!------------------------------------------------------------------------
            !!N MASS BALANCE: BEG
            sOUT % NPOOL % POM      = sINP % NPOOL % POM + sOUT % NFLUX % POMadd - sOUT % NFLUX % POMdec + sOUT % NFLUX % MBA_to_POM !Lignin and Cellulose
            !    sOUT % NPOOL % POM(1)   = sOUT % NPOOL % POM(1) + sOUT % NFLUX % MBA_to_POM !ONLY Lignin!
            !    sOUT % NPOOL % MOM      = sINP % NPOOL % MOM + sum(sOUT % NFLUX % POMdec_to_MOM) - sOUT%NFLUX%MOMdec!!sOUT % CFLUX % MOM_to_DOM
    
            IF(sINI%iKinetics.le.10) THEN
                !        sOUT % NPOOL % MOM      = sINP % NPOOL % MOM - sOUT % NFLUX % MOM_to_QOM_net
                !        sOUT % NPOOL % QOM      = sINP % NPOOL % QOM + sOUT % NFLUX % DOM_to_QOM_net &
                !                                + sOUT % NFLUX % MOM_to_QOM_net &
                !                                + sum(sOUT % NFLUX % POMdec_to_MOM) - sOUT%NFLUX%MOMdec
                if(sINI%iKinetics.eq.10) then
                    sOUT % NPOOL % MOM      = sINP % NPOOL % MOM - sOUT % NFLUX % MOM_to_QOM_net
                    sOUT % NPOOL % QOM      = sINP % NPOOL % QOM + sOUT % NFLUX % DOM_to_QOM_net &
                        + sOUT % NFLUX % MOM_to_QOM_net &
                        + sum(sOUT % NFLUX % POMdec_to_MOM) - sOUT%NFLUX%MOMdec!QOM mass balance
                else !! MOM decomposition
                    sOUT % NPOOL % MOM      = sINP % NPOOL % MOM - sOUT % NFLUX % MOM_to_QOM_net &
                        + sum(sOUT % NFLUX % POMdec_to_MOM) - sOUT%NFLUX%MOMdec
                    sOUT % NPOOL % QOM      = sINP % NPOOL % QOM + sOUT % NFLUX % DOM_to_QOM_net &
                        + sOUT % NFLUX % MOM_to_QOM_net
                end if
                                
                sOUT % NPOOL % DOMT     = sINP % NPOOL % DOMT + sOUT % NFLUX % DOMadd &
                    &                       + sum(sOUT % NFLUX % POMdec_to_DOM) &
                    &                       + sOUT % NFLUX % MOM_to_DOM &
                    &                       + sOUT % NFLUX % MBA_to_DOM &
                    &                       + sum(sOUT % NFLUX % ENZP_to_DOM) &
                    &                       + sOUT % NFLUX % ENZM_to_DOM &
                    &                       - sOUT % NFLUX % DOM_to_MBA &
                    &                       - sOUT % NFLUX % DOM_to_QOM_net
        
                sOUT % NPOOL % ENZP     = sINP % NPOOL % ENZP + sOUT % NFLUX % MBA_to_ENZP - sOUT % NFLUX % ENZP_to_DOM
                sOUT % NPOOL % ENZM     = sINP % NPOOL % ENZM + sOUT % NFLUX % MBA_to_ENZM - sOUT % NFLUX % ENZM_to_DOM
                sOUT % NPOOL % MBA      = sINP % NPOOL % MBA + sOUT % NFLUX % DOM_to_MBA &
                    &                       - sOUT % NFLUX % MBA_PM &
                    &                       - sOUT % NFLUX % MBA_to_MBD + sOUT % NFLUX % MBD_to_MBA &
                    &                       + sOUT % MNFLUX % Nim &
                    &                       - sOUT%MNFLUX%Nmn_MBA
                sOUT % NPOOL % MBD      = sINP % NPOOL % MBD &
                    &                       + sOUT % NFLUX % MBA_to_MBD - sOUT % NFLUX % MBD_to_MBA
        
            !        if(isnan(sOUT % NPOOL % MBA)) then
            !        write(*,*)"NaN: ",sINP % NPOOL % MBA, sOUT % NFLUX % DOM_to_MBA, &
            !        &                       sOUT % NFLUX % MBA_PM,&
            !        &                       sOUT % NFLUX % MBA_to_MBD, sOUT % NFLUX % MBD_to_MBA,&
            !        &                       sOUT % MNFLUX % Nim,&
            !        &                       sOUT%MNFLUX%Nmn_MBA
            !        STOP
            !        end if
            ELSE IF(sINI%iKinetics.eq.11) THEN
                sOUT % NPOOL % MOM  = sINP % NPOOL % MOM + sum(sOUT % NFLUX % POMdec_to_MOM) - &
                    sOUT%NFLUX%MOMdec + sOUT % NFLUX % DOMadd
            END IF!!IF(sINI%iKinetics.lt.10)
    
            !!FIRST BALANCE CHECK: N: BEG
            sOUT % MNPOOL % NH4 = sINP%MNPOOL%NH4 + sOUT%MNFLUX%NH4_dep &
                - sOUT%MNFLUX%Nim_NH4 + sOUT%MNFLUX%Nmn_MBA - sOUT%MNFLUX%Nim_NH4_VG !!+ sOUT%MNFLUX%Nmn_MBD
                        
            sOUT % MNPOOL % NO3 = sINP%MNPOOL%NO3 + sOUT%MNFLUX%NO3_dep - sOUT%MNFLUX%Nim_NO3 - sOUT%MNFLUX%Nim_NO3_VG
            sOUT % MNPOOL % NH4ads = sINP % MNPOOL % NH4ads
            sOUT % MNPOOL % NO2 = sINP % MNPOOL % NO2
            sOUT % MNPOOL % NO = sINP % MNPOOL % NO
            sOUT % MNPOOL % N2O = sINP % MNPOOL % N2O
            sOUT % MNPOOL % N2 = sINP % MNPOOL % N2
    
    
            CALL subMEND_NPOOL_UPDATE1(sOUT%NPOOL, sOUT%MNPOOL)
    
            ! sOUT%NFLUX%TOTout = 0.D0
            sOUT%NFLUX%TOTout = sOUT%MNFLUX%Nim_VG
            sOUT%NPOOL%TM_err = (sOUT%NPOOL%TM - sINP%NPOOL%TM) - (sOUT%NFLUX%TOTinp - sOUT%NFLUX%TOTout)
            if(dabs(sOUT%NPOOL%TM_err).gt.1.D-8) then
                !        print*,"1ST Nitrogen Balance Check ERROR: sOUT%NPOOL%TM_err=",sOUT%NPOOL%TM_err
                sINI%iError = -12
                call subMEND_ERROR_MSG("1st Nitrogen Balance Check",xx, sPAR, sINI, sOUT)
                return
            !        stop
            end if
            !!FIRST BALANCE CHECK: N: END
            !!N MASS BALANCE: END
            !!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    
            !!CHECK MBC:MBN
            !!(1) MBD
            sOUT%MNFLUX%CO2_ovflow_MBD = 0.d0
            sOUT%MNFLUX%Nmn_MBD = 0.d0
            rtp1 = sOUT % CPOOL % MBD/sOUT % NPOOL % MBD  !!CN ratio of MBD
            if(rtp1.lt.sINI%CN_MB_min) then  !!C limited, N mineralization
                rtp2 = sOUT%CPOOL%MBD/sINI%CN_MB_min
                sOUT%MNFLUX%Nmn_MBD = sOUT%NPOOL%MBD - rtp2
                sOUT%NPOOL%MBD = rtp2
            else if(rtp1.gt.sINI%CN_MB_max) then !!N limited, overflow
                rtp2 = sOUT%NPOOL%MBD*sINI%CN_MB_max
                sOUT%MNFLUX%CO2_ovflow_MBD = sOUT%CPOOL%MBD - rtp2
                sOUT%CPOOL%MBD = rtp2
            end if
    
            !!(2) MBA: STEP1
            sOUT%MNFLUX%CO2_ovflow_MBA = 0.d0
            !    sOUT%MNFLUX%Nmn_MBA = 0.d0
            if (sOUT % NPOOL % MBA .le. 0) then
                rtp1 = sINP % CN0 % MBA
            else
                rtp1 = sOUT % CPOOL % MBA/sOUT % NPOOL % MBA  !!CN ratio of MBA
            end if

            if(rtp1.lt.sINI%CN_MB_min) then  !!C limited, N mineralization
                rtp2 = sOUT%CPOOL%MBA/sINI%CN_MB_min
                !        sOUT%MNFLUX%Nmn_MBA = sOUT%NPOOL%MBA - rtp2
                sOUT%MNFLUX%Nmn_MBA = sOUT%MNFLUX%Nmn_MBA + (sOUT%NPOOL%MBA - rtp2)
                sOUT%NPOOL%MBA = rtp2
            else if(rtp1.gt.sINI%CN_MB_max) then !!N limited, N IMMOBILIZATION + overflow
                rtp2 = sOUT%CPOOL%MBA/sINI%CN_MB_max
                rtp3 = rtp2 - sOUT%NPOOL%MBA  !!N deficit
        
                !!(2) MBA: STEP2
                sOUT%MNPOOL%NH4 = sINP%MNPOOL%NH4 + sOUT%MNFLUX%NH4_dep - sOUT%MNFLUX%Nim_NH4 - sOUT%MNFLUX%Nim_NH4_VG &
                    + sOUT%MNFLUX%Nmn_MBA + sOUT%MNFLUX%Nmn_MBD
                sOUT%MNPOOL%NO3 = sINP%MNPOOL%NO3 + sOUT%MNFLUX%NO3_dep - sOUT%MNFLUX%Nim_NO3 - sOUT%MNFLUX%Nim_NO3_VG
                rtp4 = sOUT%MNPOOL%NH4 + sOUT%MNPOOL%NO3 !!N Availability
                !!IMMOBILIZATION: SECOND TIME
                if(rtp3.le.rtp4) then !!deficit <= availability
                    sOUT%MNFLUX%Nim_NH4 = sOUT%MNFLUX%Nim_NH4 + rtp3*sOUT%MNPOOL%NH4/rtp4
                    sOUT%MNFLUX%Nim_NO3 = sOUT%MNFLUX%Nim_NO3 + rtp3*sOUT%MNPOOL%NO3/rtp4
                    sOUT%MNFLUX%Nim     = sOUT%MNFLUX%Nim_NH4 + sOUT%MNFLUX%Nim_NO3
                    sOUT%NPOOL%MBA = rtp2
                else  !!deficit > availability
                    sOUT%MNFLUX%Nim_NH4 = sOUT%MNFLUX%Nim_NH4 + sOUT%MNPOOL%NH4
                    sOUT%MNFLUX%Nim_NO3 = sOUT%MNFLUX%Nim_NO3 + sOUT%MNPOOL%NO3
                    sOUT%MNFLUX%Nim     = sOUT%MNFLUX%Nim_NH4 + sOUT%MNFLUX%Nim_NO3
                    sOUT%NPOOL%MBA = sOUT%NPOOL%MBA + rtp4  !!uptake all Mineral N
                    sOUT%MNFLUX%CO2_ovflow_MBA = sOUT%CPOOL%MBA - sOUT%NPOOL%MBA*sINI%CN_MB_max
                    sOUT%CPOOL%MBA = sOUT%NPOOL%MBA*sINI%CN_MB_max
                end if
            end if
            sOUT%MNFLUX%Nmn     = sOUT%MNFLUX%Nmn_MBD + sOUT%MNFLUX%Nmn_MBA
            sOUT%MNFLUX%Nmn_net = sOUT%MNFLUX%Nmn - sOUT%MNFLUX%Nim
            !!revisit C BALANCE
            !    CALL subMEND_CPOOL_UPDATE1(sOUT%CPOOL)  !!moved to the end of N-gas efflux
    
            sOUT % MNFLUX % CO2_ovflow  = sOUT % MNFLUX % CO2_ovflow_MBA + sOUT % MNFLUX % CO2_ovflow_MBD
            sOUT % MNFLUX % CO2_gmo = sOUT % MNFLUX % CO2_gm + sOUT % MNFLUX % CO2_ovflow
            sOUT % MNPOOL % CO2     = sINP % MNPOOL % CO2 + sOUT % MNFLUX % CO2_gmo
    
            sOUT%MNFLUX%CO2_soil = sOUT%MNFLUX%CO2_root + sOUT%MNFLUX%CO2_gmo
    
            !!N BALANCE
            sOUT % MNPOOL % NH4 = sINP%MNPOOL%NH4 + sOUT%MNFLUX%NH4_dep + sOUT%MNFLUX%Nmn_MBA + sOUT%MNFLUX%Nmn_MBD &
                - sOUT%MNFLUX%Nim_NH4 - sOUT%MNFLUX%Nim_NH4_VG
            sOUT % MNPOOL % NO3 = sINP%MNPOOL%NO3 + sOUT%MNFLUX%NO3_dep - sOUT%MNFLUX%Nim_NO3 - sOUT%MNFLUX%Nim_NO3_VG
    
            !!N-Fixation, NITRIFICATION & DENITRIFICATION
        
            sOUT%MNFLUX%NFix = sPAR%VNif * sINP%CPOOL%ENZNm(1) * sINP%MNPOOL%N2/(sPAR%KsNif +  sINP%MNPOOL%N2) &
                *(1.d0 - sINP%MNPOOL%NH4/(sPAR%KsNit +  sINP%MNPOOL%NH4))   !! 7/10/2020: Correction: should use sPAR%KsNit instead of sPAR%KsNif
            sOUT%MNFLUX%Nitrif      = sPAR%VNit * sINP%CPOOL%ENZNm(2) * sOUT%MNPOOL%NH4/(sPAR%KsNit + sOUT%MNPOOL%NH4)
    
            sOUT%MNFLUX%Denit(1)      = sPAR%VDenit(1) * sINP%CPOOL%ENZNm(3) * sOUT%MNPOOL%NO3/(sPAR%KsDenit(1) + sOUT%MNPOOL%NO3)
            sOUT%MNFLUX%Denit(2)      = sPAR%VDenit(2) * sINP%CPOOL%ENZNm(4) * sOUT%MNPOOL%NO2/(sPAR%KsDenit(2) + sOUT%MNPOOL%NO2)
            sOUT%MNFLUX%Denit(3)      = sPAR%VDenit(3) * sINP%CPOOL%ENZNm(5) * sOUT%MNPOOL%NO/(sPAR%KsDenit(3) + sOUT%MNPOOL%NO)
            sOUT%MNFLUX%Denit(4)      = sPAR%VDenit(4) * sINP%CPOOL%ENZNm(6) * sOUT%MNPOOL%N2O/(sPAR%KsDenit(4) + sOUT%MNPOOL%N2O)
    
            !    sOUT%MNFLUX%Denitrif    = sPAR%Vdenit * sOUT % MNPOOL % NO3
            phi = 1.D0 - fO2_scalar(sINI%sINP%SWC,sINI%porosity,sINI%iALT_type) !!higher SWC, lower fO2_scalar, higher phi
            !!!    sOUT%MNFLUX%Denitrif    = sOUT%MNFLUX%Denitrif + sOUT%MNFLUX%Nitrif*phi    !!Nitrifier DeNitrification !!sINI%sINP%SWC/sINI%porosity
            sOUT % MNPOOL % NH4     = sOUT % MNPOOL % NH4 + sOUT%MNFLUX%NFix - sOUT%MNFLUX%Nitrif
            sOUT % MNPOOL % NO3     = sOUT % MNPOOL % NO3 + sOUT%MNFLUX%Nitrif * (1.d0 - phi ) - sOUT%MNFLUX%Denit(1)
            sOUT % MNPOOL % NO2     = sINP % MNPOOL % NO2 + sOUT%MNFLUX%Denit(1) - sOUT%MNFLUX%Denit(2)
            sOUT % MNPOOL % NO      = sINP % MNPOOL % NO + sOUT%MNFLUX%Denit(2) - sOUT%MNFLUX%Denit(3)
            sOUT % MNPOOL % N2O     = sINP % MNPOOL % N2O  + sOUT%MNFLUX%Nitrif*phi + sOUT%MNFLUX%Denit(3) - sOUT%MNFLUX%Denit(4)
            sOUT % MNPOOL % N2      = sINP % MNPOOL % N2 + sOUT%MNFLUX%Denit(4) - sOUT%MNFLUX%NFix

            !! Total production of N-Enzymes
            !! wgs: 7/8/2020: N2 concentration is too large compared to other N-gases
!            rtp2 = (sINP%MNPOOL%Nmine_Free/sINP%NPOOL%SOM)
!            rtp2 = (sINP%MNPOOL%Nmine_Free - sINP%MNPOOL%N2)/sINP%NPOOL%SOM
            rtp2 = (sINP%MNPOOL%NH4 + sINP%MNPOOL%NO3 + sINP%MNPOOL%NO2)/sINP%NPOOL%SOM

            rtp1 = sPAR % fpENZN * rtp2 * (sum(sOUT % CFLUX % MBA_to_ENZP) + sOUT % CFLUX % MBA_to_ENZM)
    
            if(sINI%iENZN_Allocate.eq.0) then
                frENZNm(1) = sINP%MNPOOL%N2 / sINP%MNPOOL%Nmine_Free
                frENZNm(2) = sINP%MNPOOL%NH4 / sINP%MNPOOL%Nmine_Free
                frENZNm(3) = sINP%MNPOOL%NO3 / sINP%MNPOOL%Nmine_Free
                frENZNm(4) = sINP%MNPOOL%NO2 / sINP%MNPOOL%Nmine_Free
                frENZNm(5) = sINP%MNPOOL%NO / sINP%MNPOOL%Nmine_Free
                frENZNm(6) = sINP%MNPOOL%N2O / sINP%MNPOOL%Nmine_Free
            else
    
                !    rtp2 = sINP%MNPOOL%N2 / sPAR%KsNif + sINP%MNPOOL%NH4/sPAR%KsNit + sINP%MNPOOL%NO3/sPAR%KsDenit(1) &
                !         + sINP%MNPOOL%NO2/sPAR%KsDenit(2) + sINP%MNPOOL%NO/sPAR%KsDenit(3) + sINP%MNPOOL%N2O/sPAR%KsDenit(4)
     
                frENZNm(1) = sINP%MNPOOL%N2 / sPAR%KsNif
                frENZNm(2) = sINP%MNPOOL%NH4 / sPAR%KsNit
                frENZNm(3) = sINP%MNPOOL%NO3/sPAR%KsDenit(1)
                frENZNm(4) = sINP%MNPOOL%NO2/sPAR%KsDenit(2)
                frENZNm(5) = sINP%MNPOOL%NO/sPAR%KsDenit(3)
                frENZNm(6) = sINP%MNPOOL%N2O/sPAR%KsDenit(4)

                call Array_Normalize(const_nENZNm, frENZNm, const_FillValue)
            end if
    
            !!N-Enzymes production and death
            sOUT%CFLUX%MBA_to_ENZNm = frENZNm * rtp1
            sOUT%CFLUX%ENZNm_to_DOM = sPAR%rENZM * sINP%CPOOL%ENZNm
    
            sOUT%NFLUX%MBA_to_ENZNm = sOUT%CFLUX%MBA_to_ENZNm/sINI%CN_ENZM
            sOUT%NFLUX%ENZNm_to_DOM = sOUT%CFLUX%ENZNm_to_DOM/sINI%CN_ENZM
    
            !!N-Enzyme mass balance
            sOUT%CPOOL%ENZNm = sINP%CPOOL%ENZNm + sOUT%CFLUX%MBA_to_ENZNm - sOUT%CFLUX%ENZNm_to_DOM
            sOUT%NPOOL%ENZNm = sOUT%CPOOL%ENZNm/sINI%CN_ENZM
    
            !!MBA and DOM mass balance (6/17/2020: for intracellular enzymes, sOUT%CFLUX%ENZNm_to_DOM is added to MBA, instead of DOM)
!            sOUT%CPOOL%MBA = sOUT%CPOOL%MBA - sum(sOUT%CFLUX%MBA_to_ENZNm)
!            sOUT%NPOOL%MBA = sOUT%NPOOL%MBA - sum(sOUT%NFLUX%MBA_to_ENZNm)
!            sOUT%CPOOL%DOMT = sOUT%CPOOL%DOMT + sum(sOUT%CFLUX%ENZNm_to_DOM)
!            sOUT%NPOOL%DOMT = sOUT%NPOOL%DOMT + sum(sOUT%NFLUX%ENZNm_to_DOM)

            sOUT%CPOOL%MBA = sOUT%CPOOL%MBA - sum(sOUT%CFLUX%MBA_to_ENZNm) + sum(sOUT%CFLUX%ENZNm_to_DOM)
            sOUT%NPOOL%MBA = sOUT%NPOOL%MBA - sum(sOUT%NFLUX%MBA_to_ENZNm) + sum(sOUT%NFLUX%ENZNm_to_DOM)
    
            !    rtp1 = fracDOM(sINP%SWC, sINI%porosity)
            sOUT % CPOOL % DOM  = sOUT % CPOOL % DOMT * sINI%fDOM
            sOUT % CPOOL % DOMS = sOUT % CPOOL % DOMT - sOUT % CPOOL % DOM
            sOUT % NPOOL % DOM  = sOUT % NPOOL % DOMT * sINI%fDOM
            sOUT % NPOOL % DOMS = sOUT % NPOOL % DOMT - sOUT % NPOOL % DOM
            !    write(*,*)'DOMT/DOMS/DOM=',rtp1,sOUT%CPOOL%DOMT,sOUT%CPOOL%DOMS,sOUT%CPOOL%DOM
    
            !! N-Gas diffusion (efflux) from soil to air
            sOUT%MNFLUX%NO_efflux = fGasEfflux("NO",sOUT%MNPOOL%NO, sINI%porosity, 0.5d0*sINI%soilDepth, sINI%altitude, &
                sINI%SWCFC, sINI%sINP%SWC, sINI%sINP%tmp, const_DiffAir0_NOx)
            sOUT%MNFLUX%N2O_efflux = fGasEfflux("N2O",sOUT%MNPOOL%N2O, sINI%porosity, 0.5d0*sINI%soilDepth, sINI%altitude, &
                sINI%SWCFC, sINI%sINP%SWC, sINI%sINP%tmp, const_DiffAir0_NOx)
            sOUT%MNFLUX%N2_efflux = fGasEfflux("N2",sOUT%MNPOOL%N2, sINI%porosity, 0.5d0*sINI%soilDepth, sINI%altitude, &
                sINI%SWCFC, sINI%sINP%SWC, sINI%sINP%tmp, const_DiffAir0_NOx)
    
            sOUT%MNPOOL%NO = sOUT%MNPOOL%NO - sOUT%MNFLUX%NO_efflux
            sOUT%MNPOOL%N2O = sOUT%MNPOOL%N2O - sOUT%MNFLUX%N2O_efflux
            sOUT%MNPOOL%N2 = sOUT%MNPOOL%N2 - sOUT%MNFLUX%N2_efflux
    
            !! NH4 Sorption-Desorption: Langmuir Equation
            sOUT%MNPOOL%NH4tot = sOUT%MNPOOL%NH4 + sOUT%MNPOOL%NH4ads
            rtp2 = sPAR%Kba_NH4*(sOUT%MNPOOL%NH4tot - sPAR%Qmax_NH4) - 1d0
            sOUT%MNPOOL%NH4 = (rtp2 + dsqrt(rtp2*rtp2 + 4d0*sPAR%Kba_NH4*sOUT%MNPOOL%NH4tot))/(2d0*sPAR%Kba_NH4)
            sOUT%MNPOOL%NH4ads = sOUT%MNPOOL%NH4tot - sOUT%MNPOOL%NH4
    
            !!NO3 and NO2 Leaching
            !    sINI%fNO3_Leaching = fracNO3_Leaching(sINI%sINP%SWC,sINI%porosity,sINI%SWCFC,sINI%Ksat,sINI%soilDepth,1.d0)
            ! rtp1 = sINI%fNO3_Leaching
            rtp1 = 0.d0 !20250208
            sOUT%MNFLUX%NO3_Leaching = sOUT % MNPOOL % NO3 * rtp1
            sOUT%MNFLUX%NO2_Leaching = sOUT % MNPOOL % NO2 * rtp1
            sOUT%MNFLUX%NO32_Leaching = sOUT%MNFLUX%NO3_Leaching + sOUT%MNFLUX%NO2_Leaching
    
            sOUT % MNPOOL % NO3 = sOUT % MNPOOL % NO3 - sOUT%MNFLUX%NO3_Leaching
            sOUT % MNPOOL % NO2 = sOUT % MNPOOL % NO2 - sOUT%MNFLUX%NO2_Leaching
    
            !!revisit C BALANCE
            CALL subMEND_CPOOL_UPDATE1(sINP%CPOOL)  !! add ENZNmt
            CALL subMEND_CPOOL_UPDATE1(sOUT%CPOOL)
            CALL subMEND_NPOOL_UPDATE1(sOUT%NPOOL, sOUT%MNPOOL)
            !    CALL subMEND_CN_UPDATE0(sOUT % CPOOL, sOUT % NPOOL, sOUT%MNPOOL, sOUT % CN)
            CALL subMEND_CN_UPDATE(sOUT % CPOOL, sOUT % NPOOL, sOUT%MNPOOL, sINP % CN0, sOUT % CN)
    
            !!C MASS BALANCE CHECK
            sOUT%CFLUX%TOTout = sOUT%MNFLUX%CO2_gmo
            sOUT%CPOOL%TM_err = (sOUT%CPOOL%TM - sINP%CPOOL%TM) - (sOUT%CFLUX%TOTinp - sOUT%CFLUX%TOTout)
    
            if(dabs(sOUT%CPOOL%TM_err).gt.1.D-8) then
                !        print*,"2ND Carbon Balance Check ERROR: sOUT%CPOOL%TM_err=",sOUT%CPOOL%TM_err
                sINI%iError = -21
                call subMEND_ERROR_MSG("2nd Carbon Balance Check",xx, sPAR, sINI, sOUT)
                return
            !        stop
            end if
    
            !!N MASS BALANCE CHECK
            sOUT%NFLUX%TOTout = (sOUT%MNFLUX%NO_efflux + sOUT%MNFLUX%N2O_efflux + sOUT%MNFLUX%N2_efflux) &
                + sOUT%MNFLUX%Nim_VG + sOUT%MNFLUX%NO32_Leaching
            sOUT%NPOOL%TM_err = (sOUT%NPOOL%TM - sINP%NPOOL%TM) - (sOUT%NFLUX%TOTinp - sOUT%NFLUX%TOTout)
            if(dabs(sOUT%NPOOL%TM_err).gt.1.D-8) then
                !        print*,"2ND Nitrogen Balance Check ERROR: sOUT%NPOOL%TM_err=",sOUT%NPOOL%TM_err
                sINI%iError = -22
                call subMEND_ERROR_MSG("2nd Nitrogen Balance Check",xx, sPAR, sINI, sOUT)
                return
            !        stop
            end if
            !!N MASS BALANCE: END
        END IF !!IF(.NOT.sINI%Carbon_only)
        !!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    
    
    !    do j = 2, const_nISO !j = 1 for lightest isotope, e.g., C12
    !        !Isotopic components
    !
    !        sOUT % CPOOLI(j) % POM      = sINP % CPOOLI(j) % POM + sINP % CADDI(j) % POMadd &
    !        &                           - sOUT % CFLUX % POMdec * sINP % CPOOLIFR(j) % POM !Lignin and Cellulose
    !        sOUT % CPOOLI(j) % POM(1)   = sOUT % CPOOLI(j) % POM(1) &
    !        &                           + sOUT % CFLUX % MB_to_POM * sINP % CPOOLIFR(j) % MBA !ONLY Lignin!
    !        sOUT % CPOOLI(j) % MOM      = sINP % CPOOLI(j) % MOM &
    !        &                           + sum(sOUT % CFLUX % POMdec_to_MOM * sINP % CPOOLIFR(j) % POM) &
    !        &                           - sOUT % CFLUX % MOM_to_DOM * sINP % CPOOLIFR(j) % MOM
    !        sOUT % CPOOLI(j) % QOM      = sINP % CPOOLI(j) % QOM &
    !        &                           + sOUT % CFLUX % DOM_to_QOM * sINP % CPOOLIFR(j) % DOM &
    !        &                           - sOUT % CFLUX % QOM_to_DOM * sINP % CPOOLIFR(j) % QOM!QOM mass balance
    !        sOUT % CPOOLI(j) % MB      = sINP % CPOOLI(j) % MB &
    !        &                           + sOUT % CFLUX % DOM_to_MB * sINP % CPOOLIFR(j) % DOM &
    !        &                           - (sOUT % CFLUX % CO2_growth + sOUT % CFLUX % CO2_maintn + sOUT % CFLUX % MB_PM) &
    !        &                           * sINP % CPOOLIFR(j) % MBA &
    !        &                           - sOUT % CFLUX % CO2_maintn_dorm * sINP % CPOOLIFR(j) % MBD
    !        sOUT % CPOOLI(j) % MBA     = sINP % CPOOLI(j) % MBA &
    !        &                           + sOUT % CFLUX % DOM_to_MB * sINP % CPOOLIFR(j) % DOM &
    !        &                           - (sOUT % CFLUX % CO2_growth + sOUT % CFLUX % CO2_maintn + sOUT % CFLUX % MB_PM) &
    !        &                           * sINP % CPOOLIFR(j) % MBA &
    !        &                           - sOUT % CFLUX % MBA_to_MBD * sINP % CPOOLIFR(j) % MBA &
    !        &                           + sOUT % CFLUX % MBD_to_MBA * sINP % CPOOLIFR(j) % MBD
    !        sOUT % CPOOLI(j) % MBD     = sINP % CPOOLI(j) % MBD &
    !        &                           - sOUT % CFLUX % CO2_maintn_dorm * sINP % CPOOLIFR(j) % MBD &
    !        &                           + sOUT % CFLUX % MBA_to_MBD * sINP % CPOOLIFR(j) % MBA &
    !        &                           - sOUT % CFLUX % MBD_to_MBA * sINP % CPOOLIFR(j) % MBD
    !        sOUT % CPOOLI(j) % DOM      = sINP % CPOOLI(j) % DOM + sINP % CADDI(j) % DOMadd &
    !        &                           + sum(sOUT % CFLUX % POMdec_to_DOM * sINP % CPOOLIFR(j) % POM) &
    !        &                           + sOUT % CFLUX % MB_to_DOM * sINP % CPOOLIFR(j) % MBA &
    !        &                           + sOUT % CFLUX % MOM_to_DOM * sINP % CPOOLIFR(j) % MOM &
    !        &                           + sum(sOUT % CFLUX % ENZP_to_DOM * sINP % CPOOLIFR(j) % ENZP) &
    !        &                           + sOUT % CFLUX % ENZM_to_DOM * sINP % CPOOLIFR(j) % ENZM &
    !        &                           - sOUT % CFLUX % DOM_to_MB * sINP % CPOOLIFR(j) % DOM &
    !        &                           - sOUT % CFLUX % DOM_to_QOM * sINP % CPOOLIFR(j) % DOM &
    !        &                           + sOUT % CFLUX % QOM_to_DOM * sINP % CPOOLIFR(j) % QOM
    !        sOUT % CPOOLI(j) % ENZP     = sINP % CPOOLI(j) % ENZP &
    !        &                           + sOUT % CFLUX % MB_to_ENZP * sINP % CPOOLIFR(j) % MBA &
    !        &                           - sOUT % CFLUX % ENZP_to_DOM * sINP % CPOOLIFR(j) % ENZP
    !        sOUT % CPOOLI(j) % ENZM     = sINP % CPOOLI(j) % ENZM &
    !        &                           + sOUT % CFLUX % MB_to_ENZM * sINP % CPOOLIFR(j) % MBA &
    !        &                           - sOUT % CFLUX % ENZM_to_DOM * sINP % CPOOLIFR(j) % ENZM
    !        sOUT % CPOOLI(j) % CO2      = sINP % CPOOLI(j) % CO2 &
    !                                    + (sOUT % CFLUX % CO2_growth + sOUT % CFLUX % CO2_maintn) * sINP % CPOOLIFR(j) % MBA &
    !        &                           + sOUT % CFLUX % CO2_maintn_dorm * sINP % CPOOLIFR(j) % MBD
    !
    !        !!CO2_C14 or C13 flux
    !        sOUT%CO2_gm_iso             = (sOUT % CFLUX % CO2_growth + sOUT % CFLUX % CO2_maintn) * sINP%CPOOLIFR(2)%MBA &
    !        &                           + sOUT % CFLUX % CO2_maintn_dorm * sINP%CPOOLIFR(2)%MBD
    !
    !        sOUT % CPOOLI(j) % SOM      = sum(sOUT % CPOOLI(j) % POM) &
    !        &                           + sOUT % CPOOLI(j) % MOM + sOUT % CPOOLI(j) % QOM
    !
    !    end do !j = 1, const_nISO
    !
    !    !j = 1, compute the lightest isotope
    !    DO i = 1, const_nPOM
    !        sOUT % CPOOLI(1) % POM(i) = sOUT % CPOOL % POM(i) - sum(sOUT % CPOOLI(2:const_nISO) % POM(i)) !Lignin and Cellulose
    !        sOUT % CPOOLI(1) % ENZP(i) = sOUT % CPOOL % ENZP(i) - sum(sOUT % CPOOLI(2:const_nISO) % ENZP(i))
    !    END DO
    !    sOUT % CPOOLI(1) % MOM = sOUT % CPOOL % MOM - sum(sOUT % CPOOLI(2:const_nISO) % MOM)
    !    sOUT % CPOOLI(1) % QOM = sOUT % CPOOL % QOM - sum(sOUT % CPOOLI(2:const_nISO) % QOM)
    !    sOUT % CPOOLI(1) % MB = sOUT % CPOOL % MB - sum(sOUT % CPOOLI(2:const_nISO) % MB)
    !    sOUT % CPOOLI(1) % MBA = sOUT % CPOOL % MBA - sum(sOUT % CPOOLI(2:const_nISO) % MBA)
    !    sOUT % CPOOLI(1) % MBD = sOUT % CPOOL % MBD - sum(sOUT % CPOOLI(2:const_nISO) % MBD)
    !    sOUT % CPOOLI(1) % DOM = sOUT % CPOOL % DOM - sum(sOUT % CPOOLI(2:const_nISO) % DOM)
    !    sOUT % CPOOLI(1) % ENZM = sOUT % CPOOL % ENZM - sum(sOUT % CPOOLI(2:const_nISO) % ENZM)
    !    sOUT % CPOOLI(1) % CO2 = sOUT % CPOOL % CO2 - sum(sOUT % CPOOLI(2:const_nISO) % CO2)
    !    sOUT % CPOOLI(1) % SOM = sOUT % CPOOL % SOM - sum(sOUT % CPOOLI(2:const_nISO) % SOM)
    !
    !    do j = 1, const_nISO
    !        !Isotopic fractions
    !        sOUT % CPOOLIFR(j) % POM = sOUT % CPOOLI(j) % POM/sOUT % CPOOL % POM
    !        sOUT % CPOOLIFR(j) % MOM = sOUT % CPOOLI(j) % MOM/sOUT % CPOOL % MOM
    !        sOUT % CPOOLIFR(j) % QOM = sOUT % CPOOLI(j) % QOM/sOUT % CPOOL % QOM
    !        sOUT % CPOOLIFR(j) % MB = sOUT % CPOOLI(j) % MB/sOUT % CPOOL % MB
    !        sOUT % CPOOLIFR(j) % MBA = sOUT % CPOOLI(j) % MBA/sOUT % CPOOL % MBA
    !        sOUT % CPOOLIFR(j) % MBD = sOUT % CPOOLI(j) % MBA/sOUT % CPOOL % MBD
    !        sOUT % CPOOLIFR(j) % DOM = sOUT % CPOOLI(j) % DOM/sOUT % CPOOL % DOM
    !        sOUT % CPOOLIFR(j) % ENZP = sOUT % CPOOLI(j) % ENZP/sOUT % CPOOL % ENZP
    !        sOUT % CPOOLIFR(j) % ENZM = sOUT % CPOOLI(j) % ENZM/sOUT % CPOOL % ENZM
    !        sOUT % CPOOLIFR(j) % CO2 = sOUT % CPOOLI(j) % CO2/sOUT % CPOOL % CO2
    !        sOUT % CPOOLIFR(j) % SOM = sOUT % CPOOLI(j) % SOM/sOUT % CPOOL % SOM
    !
    !    end do !j = 1, const_nISO
    !
    !    !    print*, sum(sOUT%CPOOLIFR%MB)!sum(sOUT%CPOOLI(2:const_nISO)%MB),sOUT%CPOOLI(1:const_nISO)%MB
    !
    !    !Convert Isotope Concentration to Signatures [Permil]
    !    do j = 1, const_nISO - 1
    !
    !        do k = 1, const_nPOM
    !            sOUT % CPOOLI_SIG(j) % POM(k) = &
    !            & fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % POM(k), sOUT % CPOOLI(j + 1) % POM(k))
    !            sOUT % CPOOLI_SIG(j) % ENZP(k) = &
    !            & fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % ENZP(k), sOUT % CPOOLI(j + 1) % ENZP(k))
    !        end do
    !
    !        sOUT % CPOOLI_SIG(j) % MOM = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % MOM, sOUT % CPOOLI(j + 1) % MOM)
    !        sOUT % CPOOLI_SIG(j) % QOM = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % QOM, sOUT % CPOOLI(j + 1) % QOM)
    !        sOUT % CPOOLI_SIG(j) % MB = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % MB, sOUT % CPOOLI(j + 1) % MB)
    !        sOUT % CPOOLI_SIG(j) % MBA = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % MBA, sOUT % CPOOLI(j + 1) % MBA)
    !        sOUT % CPOOLI_SIG(j) % MBD = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % MBD, sOUT % CPOOLI(j + 1) % MBD)
    !        sOUT % CPOOLI_SIG(j) % DOM = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % DOM, sOUT % CPOOLI(j + 1) % DOM)
    !        sOUT % CPOOLI_SIG(j) % ENZM = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % ENZM, sOUT % CPOOLI(j + 1) % ENZM)
    !        sOUT % CPOOLI_SIG(j) % CO2 = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % CO2, sOUT % CPOOLI(j + 1) % CO2)
    !        sOUT % CPOOLI_SIG(j) % SOM = fPermil(0, const_Rstd(j), sOUT % CPOOLI(1) % SOM, sOUT % CPOOLI(j + 1) % SOM)
    !    end do !j = 1, const_nISO - 1

    
    !    END ASSOMIATE
    END !!subroutine subMEND!MEND model

    !-----------------------------------------------------------------------------
    SUBROUTINE subMEND_PAR(xx, sPAR, sINI)
        !    MEND MODEL CODE
        !    USE MOD_MEND
        !    IMPLICIT NONE
        !    REAL(8), PARAMETER :: Tref = 20.d0  !!moved to MOD_MEND_TYPE
        !    REAL(8) fTArh, fT_CUE !!FUNCTIONS
        !    REAL(8) fSWP, fSWP_OPT, fSWP_A2D, fSWP_D2A !!FUNCTIONS
        !    REAL(8) fpH  !!FUNCTIONS
        !    ATTENTION: currently the following parameters are NOT used: xx(6): KPC (=KPL), xx(16): pEM (=pEP)
        !!ARGUMENTS:
        TYPE(sMEND_PAR), intent(inout) :: sPAR
        TYPE(sMEND_INI), intent(inout) :: sINI
        REAL(8)        , intent(in)    :: xx(sINI%nPar)

        !!LOCAL VARIABLES:
        TYPE(sMEND_PAR) sPARbase  !!base PAR value = xx(:)
        REAL(8) CUE_slope,CUE_ref, SWPmin !!CUE_slope = (-0.005, -0.016)
        !    REAL(8) Vm0  !!specific maintenance rate without any modification
    
        REAL(8) tp_scalar       !!temperature scalar
        REAL(8) wp_scalar       !!INCrease with increasing wp
        REAL(8) wp_scalar_low   !!DECrease with increasing wp
        REAL(8) wp_scalar_opt   !!with increasing wp, INcrease first to OPTimal condition, then decrease
        REAL(8) pH_scalar       !!pH scalar
        REAL(8) ALT_scalar      !!mark0306
        REAL(8) ALT_scalar_low  !!mark0306
    
        REAL(8) tp
        REAL(8) wp, wfp !!wp=water matric potential, wfp= water-filled porosity
        REAL(8) pH
        REAL(8) fdep, tdep  !!mark0306
    
        CHARACTER(len=3) BIOME  !!'ASM' = arid/semiarid/mediterranean; 'MGC'=mesic grassland & cropland; 'MDF'=Mesic Deciduous Forest; 'MCF'=MEsic Conifer Forest
        CHARACTER(len=3) SOM    !!'SOD' = disturbed soil; 'SOL'=intact soil; 'LIT'=litter
        CHARACTER(len=20) sCase
    
        SWPmin = -13.86d0  !!for Microbial Mortality
    
        !    sPAR%iKinetics = sINI%iKinetics
        BIOME = trim(sINI%BIOME)
        SOM   = trim(sINI%SOM)
    
        tp = sINI%sINP%tmp
        wp = sINI%sINP%SWP
        wfp = min(1.D0,sINI%sINP%SWC/sINI%porosity)
        pH = sINI%sINP%pH
        fdep = sINI%sINP%Fdep
        tdep = sINI%sINP%Tdep
    
        !!sPARbase
        sPARbase%fRa        = xx(3)
        sPARbase%VdPOM(1)   = xx(5)
        sPARbase%VdPOM(2)   = xx(5) !!xx(4)
        sPARbase%VdMOM      = xx(5) !!xx(5)
        sPARbase%KsPOM(1)   = xx(6)
        sPARbase%KsPOM(2)   = xx(6)/xx(7)  !!xx(7)
!        sPARbase%KsPOM(2)   = 6.0
    
        if(sINI%iKinetics.eq.10) then
            sPARbase%KsMOM      = xx(6)        !! QOM decomposition
        else
            sPARbase%KsMOM      = xx(6)*xx(7)  !! MOM decomposition
!            sPARbase%KsMOM      = xx(6)*xx(7)*0.8  !! MOM decomposition,  *0.8
        end if
    
        sPARbase%frMB2POMO  = xx(8)

        sPARbase%Qmax       = xx(9)
        sPARbase%Kba        = xx(10)
        sPARbase%Kdes       = xx(11)
        sPARbase%Kads       = sPARbase%Kdes*sPARbase%Kba
        sPARbase%rENZM      = xx(12)
        sPARbase%rENZP      = sPARbase%rENZM
        sPARbase%pENZP      = xx(13)
        sPARbase%pENZM      = sPARbase%pENZP*xx(14)
        sPARbase%frPOM2DOM  = xx(15)
        sPARbase%frMB2DOM   = xx(16)
        sPARbase%Vg         = xx(17)
        sPARbase%alpha      = xx(18)
        sPARbase%Vm         = sPARbase%Vg * sPARbase%alpha/(1.D0 - sPARbase%alpha)
        sPARbase%KsDOM      = xx(19)
        sPARbase%Yg         = xx(20)
        !    sPARbase%Ygsl       = xx(21)  !!no Ygsl in sPAR
        CUE_slope           = -1.D0*xx(21)
        sPARbase%Q10        = xx(22)
        sPARbase%gamma      = xx(23)
        sPARbase%rMORT      = min(0.99D0,sPARbase%Vm*sPARbase%gamma)
        sPARbase%beta       = xx(24)
        sPARbase%VmD        = sPARbase%Vm*sPARbase%beta
        sPARbase%SWP_A2D    = xx(25)
        sPARbase%tau        = xx(26)
        sPARbase%wdorm      = xx(27)
    
        sPARbase%VNup_MB    = xx(28)
        sPARbase%KsNH4_MB   = xx(29)
        sPARbase%KsNO3_MB   = xx(30)
    
        sPARbase%Vnif       = xx(31)
        sPARbase%Vnit       = xx(32)
        sPARbase%Vdenit(1)     = xx(33) !!NO3 -> NO2
        sPARbase%Vdenit(2)     = xx(33) !!NO2 -> NO
        sPARbase%Vdenit(3)     = xx(33) !!NO -> N2O xx(34)
        sPARbase%Vdenit(4)     = xx(33) !!N2O -> N2 xx(34)
    
        sPARbase%fpENZN        = xx(34)
    
        sPARbase%KsNif       = xx(35)
        sPARbase%KsNit       = xx(36)
        sPARbase%KsDenit(1)     = xx(37) !!NO3 -> NO2
        sPARbase%KsDenit(2)     = xx(37) !!NO2 -> NO
        sPARbase%KsDenit(3)     = xx(38) !!NO -> N2O
        sPARbase%KsDenit(4)     = xx(38) !!N2O -> N2
    
        sPARbase%VNup_VG       = xx(39)  !! Vmax for Nitrogen uptake by VG: Vegetation
        sPARbase%KsNH4_VG     = xx(40) !!NH4
        sPARbase%KsNO3_VG     = xx(41) !!NO3
    
        sPARbase%wNUI      = xx(44)  !! exponent to compute nitrogen use index (NUI)
        sPAR%wNUI          = sPARbase%wNUI

        sPARbase%Qmax_NH4     = xx(45) !!NH4 adsorption capacity
        sPARbase%Kba_NH4      = xx(46) !!binding affinity
    
        sPARbase%Kp2u      = xx(47)
        sPARbase%Ku2p      = xx(48)

        sPARbase%ALTa      = xx(49)
        sPARbase%ALTb      = xx(50)  !!qss: 20241105
        sPARbase%ALTc      = xx(51)

        sPAR % frMB2POMO= sPARbase % frMB2POMO
        sPAR % Q10      = sPARbase % Q10
        sPAR % fRa        = sPARbase%fRa
        sPAR % fpENZN   = sPARbase%fpENZN

        sPAR % ALTa = sPARbase % ALTa  !!mark0202
        sPAR % ALTb = sPARbase % ALTb
        sPAR % ALTc = sPARbase % ALTc 

        !![1] DECOMPOSITION of POM1 & POM2
        sCase = "LIG"
        if(sINI%iTmp_Func.eq.0) then
            tp_scalar = fTArh(sCase, tp, const_Tref)
        else
            tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        end if
        wp_scalar_opt   = fSWP_OPT(wp)
        pH_scalar       = fpH(sCase,pH)
        if (sINI%iALT_type .eq. 0) then
            sPAR % VdPOM(1) = sPARbase % VdPOM(1)*pH_scalar*tp_scalar*wp_scalar_opt
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % VdPOM(1) = sPARbase % VdPOM(1)*pH_scalar*ALT_scalar*wp_scalar_opt
        end if
    
        sCase = "CEL"
        if(sINI%iTmp_Func.eq.0) then
            tp_scalar = fTArh(sCase, tp, const_Tref)
        else
            tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        end if
        wp_scalar = fSWP(wp, BIOME, SOM)
        pH_scalar = fpH(sCase,pH)
        if (sINI%iALT_type .eq. 0) then
            sPAR % VdPOM(2) = sPARbase % VdPOM(2)*pH_scalar*tp_scalar*wp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % VdPOM(2) = sPARbase % VdPOM(2)*pH_scalar*ALT_scalar*wp_scalar
        end if
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
    
        sPAR % KsPOM        = sPARbase % KsPOM*tp_scalar ![mg POM/cm3], half-saturation constant for conversion of POM by ENZP (/xx(6), xx(7)/)

        !![2] DECOMPOSITION of MOM
        sCase = "ENZ"
        if(sINI%iTmp_Func.eq.0) then
            tp_scalar = fTArh(sCase, tp, const_Tref)
        else
            tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        end if
        wp_scalar = fSWP(wp, BIOME, SOM)
        pH_scalar = fpH(sCase,pH)
        if (sINI%iALT_type .eq. 0) then
            sPAR % VdMOM = sPARbase % VdMOM*pH_scalar*wp_scalar*tp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % VdMOM = sPARbase % VdMOM*pH_scalar*wp_scalar*ALT_scalar
        end if

        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        sPAR % KsMOM        = sPARbase % KsMOM*tp_scalar ![mg MOM/cm3], half-saturation constant for conversion of MAOC by ENZMAOC xx(8)
        sPAR % Kp2u         = sPARbase%Kp2u*tp_scalar
        sPAR % Ku2p         = sPARbase%Ku2p*tp_scalar

        !![3] ADSORPTION-DESORPTION
        sPAR % Qmax         = sPARbase % Qmax !!xx(9) ![mg C/g soil], adsorption capacity
        sPAR % Kba          = sPARbase % Kba !!xx(10) ![mg C/g soil/h], binding affinity
    
        sCase = "Kdes"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        sPAR % Kdes         = sPARbase % Kdes*tp_scalar ![mg DOM/h],desorption rate constant  xx(11)
    
        sCase = "Kads"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        sPAR % Kads         = sPARbase % Kads*tp_scalar ![mg DOM/mg DOM/h], adsorption rate constant = Kba*Kdes
    
        !![4] ENZYME TURNOVER & PRODUCTION
        sPAR % rENZP        = sPARbase % rENZP!!(/xx(12), xx(12)/) !![1/h],turnover rate of ENZP
        sPAR % rENZM        = sPARbase % rENZM!!xx(12) !![1/h], turnover rate of ENZMAOC
        sPAR % pENZP        = sPARbase % pENZP!!xx(13) ![mg ENZP/mg MB/h], production rate of ENZP
        sPAR % pENZM        = sPARbase % pENZM!!xx(13)*xx(14) !!wgs:6/22/2015: set pENZM = xx(16)*pENZP, xx(16) ![mg ENZM/mg MB/h], production rate of ENZMAOC
    
        !![5] ALLOCATION to DOM
        sPAR % frPOM2DOM    = sPARbase % frPOM2DOM !!xx(15) ![-], fraction of decomposed POM allocated to DOM
        sPAR % frMB2DOM     = sPARbase % frMB2DOM !!xx(16) ![-], fraction of dead MB allocated to DOM
   
        !![6] MICROBIAL UPTAKE of DOM
        sCase = "DOM"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        wp_scalar = fSWP(wp, BIOME, SOM)  !!same as Cellulose-decomposition
        if (sINI%iALT_type .eq. 0) then
            sPAR % Vg = sPARbase % Vg*tp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % Vg = sPARbase % Vg*ALT_scalar
        end if

        sPAR % alpha     = sPARbase % alpha!!xx(18) ![-], alpha = Vm/(Vm + Vg) <= 0.5
    
        sCase = "MR"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        !    Vm0 = xx(17) * sPAR%alpha/(1.D0 - sPAR%alpha)
        if (sINI%iALT_type .eq. 0) then
            sPAR % Vm = sPARbase % Vm*tp_scalar
        else
            sPAR % Vm = sPARbase % Vm*ALT_scalar
        end if
     
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        sPAR % KsDOM        = sPARbase % KsDOM*tp_scalar ![mg DOM/cm3], half-saturation constant for uptake of DOM by MB  xx(19)
    
        sCase = "CUE"  !!label, no-use
        CUE_ref   = sPARbase%Yg !!xx(20)
        !    CUE_slope = -1.D0*xx(21)
        sPAR % Yg = fT_CUE(tp, const_Tref, CUE_slope, CUE_ref) ![-], carbon use efficiency in uptake of DOM by MB
    
        !![7] MICROBIAL MORTALITY
        !    sPAR%wdie = sPARbase%wdorm
        sPAR%gamma= sPARbase%gamma !!xx(23)
        !! use the same fSWP as fSWP_A2D
        !    if(sINI%iSWP_die.eq.0) then
        wp_scalar_low = fSWP_A2D(wp, sPARbase % SWP_A2D, sPARbase%wdorm)  !!negative effect  !!wdie
        ! ALT_scalar_low = fALT_A2D(fdep, tdep, sINI%soilDepth,sPAR%ALTa,sPAR%ALTb)
        !    else
        !        wp_scalar_low =  fSWP_Death(wp,SWPmin,sPAR%wdie)
        !    end if
    
        !    sPAR % rMORT = (sPAR%gamma*Vm0)*wp_scalar_low !!wgs: 6/19/2015,  !!tp_scalar
        sPAR % rMORT = sPARbase % rMORT*wp_scalar_low
       
        !![8] MICROBIAL DORMANCY & RESUSCITATION
        sPAR % beta       = sPARbase % beta !!xx(24) !beta = Vm_dormant/Vm
        sPAR % VmD        = sPARbase % VmD!!sPAR % beta*Vm0 !!*wp_scalar_low  !!<5/15/2015>
        sPAR % SWP_A2D    = sPARbase % SWP_A2D!!xx(25)
        sPAR % tau        = sPARbase % tau!!xx(26)
        sPAR % SWP_D2A    = sPARbase % tau * sPARbase % SWP_A2D
        sPAR % wdorm      = sPARbase % wdorm!!xx(27)
    
        wp_scalar     = fSWP_D2A(wp, sPAR % SWP_D2A, sPAR % wdorm)  !!positive effect, increase with increasing SWC or SWP
        wp_scalar_low = fSWP_A2D(wp, sPAR % SWP_A2D, sPAR % wdorm)  !!negative effect

        sCase = "MR"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        if (sINI%iALT_type .eq. 0) then
            sPAR % VmA2D = sPARbase%Vm*tp_scalar*wp_scalar_low
            sPAR % VmD2A = sPARbase%Vm*tp_scalar*wp_scalar
        else
            ALT_scalar = fALT_D2A(fdep, tdep, sINI%soilDepth, &
                sPAR%ALTb, sPAR%ALTc, sINI%iALT_type)
            ALT_scalar_low = fALT_A2D(fdep, tdep, sINI%soilDepth, &
                sPAR%ALTb, sPAR%ALTc, sINI%iALT_type)
            sPAR % VmA2D = sPARbase%Vm*ALT_scalar_low
            sPAR % VmD2A = sPARbase%Vm*ALT_scalar
        end if
    
        !![9] MICROBIAL UPTAKE of NH4 & NO3
        sCase = "NH4"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        if (sINI%iALT_type .eq. 0) then
            sPAR % VNup_MB = sPARbase % VNup_MB*tp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % VNup_MB = sPARbase % VNup_MB*ALT_scalar
        end if
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        sPAR % KsNH4_MB     = sPARbase % KsNH4_MB*tp_scalar ![mg N/cm3], half-saturation constant xx(29)
        sPAR % KsNO3_MB     = sPARbase % KsNO3_MB*tp_scalar ![mg N/cm3], half-saturation constant xx(30)

        
        !! N Fixation
        !!-----------------------------------------
        sCase = "NFIX"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        if (sINI%iALT_type .eq. 0) then
            sPAR%VNif = sPARbase%Vnif*tp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR%VNif = sPARbase%Vnif*ALT_scalar
        end if
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        sPAR%KsNif = sPARbase%KsNif * tp_scalar
    
    
        !![10] NITRIFICATION & DENITRIFICATION
        !!-------------------------------------------
        sCase = "NITRIF"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        wp_scalar_opt   = fWFP_PieceWise(sCase,wfp)
        if (sINI%iALT_type .eq. 0) then
            sPAR % VNit = sPARbase % Vnit*wp_scalar_opt*tp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % VNit = sPARbase % Vnit*wp_scalar_opt*ALT_scalar
        end if
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        sPAR%KsNit = sPARbase%KsNit * tp_scalar
    
        !!-------------------------------------------
        sCase = "DENITRIF_NO3"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    if(sINI%iTmp_Func.eq.0) then
        !        tp_scalar = fTArh(sCase, tp, const_Tref)
        !    else
        !        tp_scalar = fTQ10_MEND(sCase,tp, const_Tref, sPAR % Q10)
        !    end if
        wp_scalar_opt   = fWFP_PieceWise(sCase,wfp)
        if (sINI%iALT_type .eq. 0) then
            sPAR % VDenit(1) = sPARbase % VDenit(1)*wp_scalar_opt*tp_scalar
        else
            ALT_scalar = fALT_DEC(fdep, tdep, sINI%soilDepth, sPAR%ALTa, sINI%iALT_type)
            sPAR % VDenit(1) = sPARbase % VDenit(1)*wp_scalar_opt*ALT_scalar
        end if

        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        sPAR%KsDenit(1) = sPARbase%KsDenit(1) * tp_scalar
    
        !!-------------------------------------------
        sCase = "DENITRIF_NO2"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        wp_scalar_opt   = fWFP_PieceWise(sCase,wfp)
        if (sINI%iALT_type .ne. 0) tp_scalar = ALT_scalar
        sPAR % VDenit(2)   = sPARbase % VDenit(2)*tp_scalar*wp_scalar_opt
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        sPAR%KsDenit(2) = sPARbase%KsDenit(2) * tp_scalar
    
        !!-------------------------------------------
        sCase = "DENITRIF_NO"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        wp_scalar_opt   = fWFP_PieceWise(sCase,wfp)
        if (sINI%iALT_type .ne. 0) tp_scalar = ALT_scalar
        sPAR % VDenit(3)   = sPARbase % VDenit(3)*tp_scalar*wp_scalar_opt
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        sPAR%KsDenit(3) = sPARbase%KsDenit(3) * tp_scalar
    
        !!-------------------------------------------
        sCase = "DENITRIF_N2O"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        wp_scalar_opt   = fWFP_PieceWise(sCase,wfp)
        if (sINI%iALT_type .ne. 0) tp_scalar = ALT_scalar
        sPAR % VDenit(4)   = sPARbase % VDenit(4)*tp_scalar*wp_scalar_opt
    
        sCase = "Km"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        sPAR%KsDenit(4) = sPARbase%KsDenit(4) * tp_scalar
    
        !!-------------------------------------------
        sCase = "Nup_PLANT"
        tp_scalar = fTArh(sCase, tp, const_Tref)
        wp_scalar = fSWP_CLM(wp, -0.033d0)  !!use Field Capacity = -0.033 MPa
        sPAR%VNup_VG = sPARbase%VNup_VG * tp_scalar * wp_scalar
    
        sPAR%KsNH4_VG = sPARbase%KsNH4_VG * tp_scalar
        sPAR%KsNO3_VG = sPARbase%KsNO3_VG * tp_scalar
    
        !!-------------------------------------------
          !!NH4 ADSORPTION
        sPAR % Qmax_NH4         = sPARbase % Qmax_NH4 !! ![mg C/g soil], adsorption capacity
        sPAR % Kba_NH4          = sPARbase % Kba_NH4 !! ![mg C/g soil/h], binding affinity

    END !!subroutine subMEND_PAR
    !-----------------------------------------------------------------------------

    !==================================================================
    !! MODEL KINETICS
    !------------------------------------------------------------------
    REAL(8) FUNCTION fV_MM(iType, sPAR, sINP)
        !Michaelis-Menten Kinetics (Equation)
        !!ARGUMENTS:
        INTEGER,       INTENT(IN) :: iType
        TYPE(sMM_INP), INTENT(IN) :: sINP
        TYPE(sMM_PAR), INTENT(IN) :: sPAR
    
        SELECT CASE (iType)
            CASE (1,11)  !!First Order
                fV_MM = sPAR%vm * sINP%substrate
            CASE (2)  !!Second Order
                fV_MM = sPAR%vm * sINP%enzyme * sINP%substrate
            CASE DEFAULT !!M-M Kinetics, iType = 0
                fV_MM = sPAR % vm * sINP % substrate * sINP % enzyme/(sPAR % km + sINP % substrate)
        END SELECT
        fV_MM = min(fV_MM, sINP % substrate)
        return
    END !!FUNCTION fV_MM
    !------------------------------------------------------------------
    SUBROUTINE sAdsorption(sPAR, sINP, sOUT)
        !Adsorption and Desorption of DOM
        !eg: adsorbent: QOM, adsorbate: DOM
        !!ARGUMENTS:
        TYPE(sSORP_INP), INTENT(IN) :: sINP
        TYPE(sSORP_PAR), INTENT(IN) :: sPAR
        TYPE(sSORP_OUT), INTENT(OUT) :: sOUT
    
        sOUT % ads = sPAR % Kads * sINP % adsorbate * (1.d0 - sINP % adsorbent/sPAR % Qmax)
        sOUT % des = sPAR % Kdes * sINP % adsorbent/sPAR % Qmax
        if (sOUT % des > (sINP % adsorbent + sOUT % ads)) then
            sOUT % des = sINP % adsorbent + sOUT % ads
        elseif(sOUT % ads > (sINP % adsorbate + sOUT % des)) then
            sOUT % ads = sINP % adsorbate + sOUT % des
        end if
        sOUT % ads_net = sOUT % ads - sOUT % des
        return
    END !!FUNCTION sAdsorption
    !------------------------------------------------------------------

    !!=================================================================
    !! TEMPERATURE SCALAR: BEGIN
    !------------------------------------------------------------------
    REAL(8) function fTArrhenius(tmp, Ea)
        !!ARGUMENTS:
        REAL(8)tmp,Ea
        !Ea [kJ/mol]: Arrhenius activation energy
        !temp (C): temperature
        fTArrhenius = dexp(-Ea * 1d3/(const_R * (tmp + const_tmp_C2K)))
        return
    END !!function fTArrhenius
    !------------------------------------------------------------------
    REAL(8) function fTArh0(T, Tref, Ea)
        !    USE MOD_MEND
        !fTvm,[-] temperature-adjusted factor for maximum reaction rate in M-M kinetics
        !fT = 1 at T = Tref
        !Ea [KJ/mol]: Arrhenius activation energy
        !temp (C): temperature
        !!ARGUMENTS:
        REAL(8), intent(in) :: T, Tref, Ea
        REAL(8) TKref, TK
        TKref = Tref + const_tmp_C2K
        TK = T + const_tmp_C2K
        fTArh0 = dexp(Ea*1.D3/const_R * (1.d0/TKref - 1.d0/TK))
        return
    END !!function fTArh0

    !------------------------------------------------------------------
    REAL(8) function fTArh(sCase, T, Tref)
        !    USE MOD_MEND
        !fTvm,[-] temperature-adjusted factor for maximum reaction rate in M-M kinetics
        !fT = 1 at T = Tref
        !Ea [J/mol]: Arrhenius activation energy
        !temp (C): temperature
        !!ARGUMENTS:
        CHARACTER(*), intent(in) :: sCase
        REAL(8)     , intent(in) :: T, Tref
    
        !!LOCAL VARIABLES:
        REAL(8) Ea
    
        !    sCase = trim(sCase)
        SELECT CASE (trim(sCase))
            CASE ("BG")  !! Beta-glucosidase
                Ea = 42.2d0
            CASE ("CBH") !! Cellobiohydrolase
                Ea = 32.2d0
            CASE ("EG")  !! Endo-glucanase
                Ea = 34.4d0
            CASE ("PER") !! Peroxidase
                Ea = 52.9d0
            CASE ("POX") !! Phenol oxidase
                Ea = 53.1d0
            CASE ("LIG") !! Ligninases
                Ea = 53.0d0
            CASE ("CEL") !! Cellulases
                Ea = 36.3d0
            CASE ("NAG") !! N-acetylglutamate synthase
                Ea = 52.9d0
            CASE ("PAC") !! Acid phosphatases
                Ea = 36.3d0
            CASE ("PAL") !! Alkaline phosphatases
                Ea = 23.6d0
            CASE ("PHO") !! PHOSPHATASES
                Ea = 34.4d0
            CASE ("Km")  !! half-saturation constant
                Ea = 30d0
            CASE ("MR")  !! Microbial Maintenance
                Ea = 20d0
            CASE ("Kads")!! adsorption
                Ea = 5d0
            CASE ("Kdes")!! desorption
                Ea = 20d0
            CASE ("DOM") !! DOM uptake
                Ea = 47d0
            CASE DEFAULT
                Ea = 47d0
        END SELECT
        fTArh = fTArh0(T, Tref, Ea)
        return
    END !!function fTArh
    !------------------------------------------------------------------
    REAL(8) function fT_Linear(T, Tref, slope, intercept)
        !fKmT: [mg/m3], half-saturation constant in M-M kinetics (Km)modified by Temperature
        !slope: [mg/m3/C]
        !intercept: [mg/m3]
        !!ARGUMENTS:
        REAL(8), intent(in) :: T, Tref, slope, intercept
    
        fT_Linear = slope * (T - Tref) + intercept
        return
    END
    !------------------------------------------------------------------
    REAL(8) function fT_CUE(T,Tref,slope,CUEref)
        !fT_CUE: [-], half-saturation constant in M-M kinetics (Km)modified by Temperature
        !slope: [1/degree C]
        !intercept: [-]
        !! parameter values: Wang et al. (2015), ISMEJ
        !!ARGUMENTS:
        REAL(8), intent(in):: T, Tref,slope,CUEref
        !    REAL(8), PARAMETER :: Tref      = 0    !![degree C]
        !    REAL(8), PARAMETER :: slope     = -0.01
        !    REAL(8), PARAMETER :: intercept = 0.56  !! []
    
        !!LOCAL VARIABLES:
        REAL(8), PARAMETER:: CUEmax = 0.9D0
        REAL(8), PARAMETER:: CUEmin = 0.1D-1
    
        fT_CUE = fT_Linear(T, Tref, slope, CUEref)
        if(fT_CUE.gt.CUEmax) then
            fT_CUE = CUEmax
        elseif(fT_CUE.lt.CUEmin) then
            fT_CUE = CUEmin
        end if
    
        return
    END
    !------------------------------------------------------------------
    REAL(8) function fTAG(tmp)
        !Arrhenius Equation used in ECOSYS
        !Grant, et al., 1993. SBB 25, 1317-1329.
        !!ARGUMENTS:
        REAL(8) tmp
    
        !!LOCAL VARIABLES:
        REAL(8) A, S, Ha, Hdl, Hdh, b1, b2, a1, a2, a3
        A = 17.1124D0 !a parameter selected such that fmt=1 at temp = 30 C
        S = 710D0 ![J/mol/K], the change in entropy
        Ha = 57500D0 ![J/mol], energy of activation
        Hdl = 192500D0![J/mol], energy of low temperature deactivation
        Hdh = 222500D0![J/mol], energy of high temperature deactivation
        b1 = const_tmp_C2K + tmp
        b2 = const_R * b1
        a1 = dexp(A - Ha/b2)
        a2 = dexp((Hdl - S * b1)/b2)
        a3 = dexp((-Hdh + S * b1)/b2)
        fTAG = b1 * a1/(1.0D0 + a2 + a3)
        return
    END !!function fTAG

    !------------------------------------------------------------------
    REAL(8) function fTQ10(T, Tref, Q10)
        !    USE MOD_MEND
        !fTvm,[-] temperature-adjusted factor for maximum reaction rate in M-M kinetics
        !fT = 1 at T = Tref
        !temp (C): temperature
        !!ARGUMENTS:
        REAL(8), intent(in) :: T, Tref, Q10
        fTQ10 = Q10**((T-Tref)/10.D0)
        return
    END !!function fTArh0

    !------------------------------------------------------------------
    REAL(8) function fTQ10_MEND(sCase, T, Tref,Q10_base)
        !    USE MOD_MEND
        !fTvm,[-] temperature-adjusted factor for maximum reaction rate in M-M kinetics
        !fT = 1 at T = Tref
        !Q10_base: base Q10 for Ea = 47 KJ/mol/K
        !temp (C): temperature
        !!ARGUMENTS:
        CHARACTER(*), intent(in) :: sCase
        REAL(8)     , intent(in) :: T, Tref, Q10_base
    
        !!LOCAL VARIABLES:
        !    REAL(8) TKref, TK, Ea
        REAL(8) Q10, Q10_multiplier
    
        !    sCase = trim(sCase)
        SELECT CASE (trim(sCase))
            CASE ("BG")  !! Beta-glucosidase
                Q10_multiplier = 0.94d0
            CASE ("CBH") !! Cellobiohydrolase
                Q10_multiplier = 0.82d0
            CASE ("EG")  !! Endo-glucanase
                Q10_multiplier = 0.84d0
            CASE ("PER") !! Peroxidase
                Q10_multiplier = 1.08d0
            CASE ("POX") !! Phenol oxidase
                Q10_multiplier = 1.09d0
            CASE ("LIG") !! Ligninases
                Q10_multiplier = 1.08d0
            CASE ("CEL") !! Cellulases
                Q10_multiplier = 0.87d0
            CASE ("NAG") !! N-acetylglutamate synthase
                Q10_multiplier = 1.08d0
            CASE ("PAC") !! Acid phosphatases
                Q10_multiplier = 0.87d0
            CASE ("PAL") !! Alkaline phosphatases
                Q10_multiplier = 0.73d0
            CASE ("PHO") !! PHOSPHATASES
                Q10_multiplier = 0.84d0
            CASE ("Km")  !! half-saturation constant
                Q10_multiplier = 0.79d0
            CASE ("MR")  !! Microbial Maintenance
                Q10_multiplier = 0.69d0
            CASE ("Kads")!! adsorption
                Q10_multiplier = 0.57d0
            CASE ("Kdes")!! desorption
                Q10_multiplier = 0.69d0
            CASE ("DOM") !! DOM uptake
                Q10_multiplier = 1.00d0
            CASE DEFAULT
                Q10_multiplier = 1.00d0
        END SELECT
        Q10 = max(1.0d0,Q10_base*Q10_multiplier)
        fTQ10_MEND = fTQ10(T, Tref, Q10)
        return
    END !!function fTArh
    !!-----------------------------------------------------------------
    !! TEMPERATURE SCALAR: END
    !!=================================================================

    !!=================================================================
    !! pH Scalar: BEGIN
    !------------------------------------------------------------------
    Subroutine subVGparameter(SoilTexture,SWCres,SWCsat,alpha,n)
        !! Soil Water Characteristic Curve
        !! van-Genuchten parameters
        !! Tuller M, Or D (2004) Retention of water in soil and the soil water characteristic curve.
        !! Encyclopedia of soils in the environment, 4, 278-289.

        !!ARGUMENTS:
        CHARACTER(len=*) , intent(in) :: SoilTexture
        REAL(8)          , intent(out) :: SWCres,SWCsat,alpha,n
    
        !!LOCAL VARIABLES
    
        !    sCase = trim(sCase)
        SELECT CASE (trim(SoilTexture))
            CASE ("Sand")
                SWCres = 0.058
                SWCsat = 0.37
                alpha  = 0.035
                n      = 3.19
            CASE ("Loamy-Sand")
                SWCres = 0.074
                SWCsat = 0.39
                alpha  = 0.035
                n      = 2.39
            CASE ("Sandy-Loam")
                SWCres = 0.067
                SWCsat = 0.37
                alpha  = 0.021
                n      = 1.61
            CASE ("Loam")
                SWCres = 0.083
                SWCsat = 0.46
                alpha  = 0.025
                n      = 1.31
            CASE ("Silt")
                SWCres = 0.123
                SWCsat = 0.48
                alpha  = 0.006
                n      = 1.53
            CASE ("Silt-Loam")
                SWCres = 0.061
                SWCsat = 0.43
                alpha  = 0.012
                n      = 1.39
            CASE ("Sandy-Clay-Loam")
                SWCres = 0.086
                SWCsat = 0.40
                alpha  = 0.033
                n      = 1.49
            CASE ("Clay-Loam")
                SWCres = 0.129
                SWCsat = 0.47
                alpha  = 0.030
                n      = 1.37
            CASE ("Silty-Clay-Loam")
                SWCres = 0.098
                SWCsat = 0.55
                alpha  = 0.027
                n      = 1.41
            CASE ("Silty-Clay")
                SWCres = 0.163
                SWCsat = 0.47
                alpha  = 0.023
                n      = 1.39
            CASE ("Clay")
                SWCres = 0.102
                SWCsat = 0.51
                alpha  = 0.021
                n      = 1.20
            CASE DEFAULT
                SWCres = 0.095
                SWCsat = 0.45
                alpha  = 0.024
                n      = 1.66
        END SELECT
    
        return
    END !!subVGparameter
    !------------------------------------------------------------------
    !!=================================================================
    !! Soil Water Scalar: BEGIN
    !!-----------------------------------------------------------------
    REAL(8) function fSWP2SWC(SWP,SWP_units,SWCres,SWCsat,alpha,n)
        !!van-Genuchten equation
        !!convert SWP(cm) to SWC (0-1)
        !!SWP will be converted to cm
        !!ARGUMENTS:
        CHARACTER(len=*) SWP_units
        REAL(8),intent(in):: SWP,SWCres,SWCsat,alpha,n
    
        !!LOCAL VARIABLES:
        REAL(8) SWP_cm, m, eff_sat  !!effective saturation

        if (trim(SWP_units).eq."MPa") then
            SWP_cm = SWP/const_cm2MPa
        else if (trim(SWP_units).eq."bar") then  !!1 bar = 100 kPa = 0.1 MPa
            SWP_cm = SWP*0.1/const_cm2MPa
        else if (trim(SWP_units).eq."kPa") then  !!1 kPa = 1d-3 MPa
            SWP_cm = SWP*1d-3/const_cm2MPa
        else if (trim(SWP_units).eq."Pa") then  !!1 kPa = 1d-6 MPa
            SWP_cm = SWP*1d-6/const_cm2MPa
        else if (trim(SWP_units).eq."mm") then
            SWP_cm = SWP*0.1
        else if (trim(SWP_units).eq."m") then
            SWP_cm = SWP*100
        end if
    
        m = 1d0-1d0/n
    
        eff_sat = (1/(1+(alpha*dabs(SWP_cm))**n))**m
        fSWP2SWC = SWCres + (SWCsat - SWCres)*eff_sat
        return
   
    END !!function fSWP2SWC
    !!-----------------------------------------------------------------
    REAL(8) function fSWC2SWP(SWC0,SWCres,SWCsat,alpha,n)
        !!van-Genuchten equation, SWP in units of [cm], SWC is fraction (0-1)
        !!this function converts SWP [cm] to SWP [MPa]
        !!return fSWC2SWP), actually fSWC2SWP<0
        !!convert SWC(0-1) to SWP(MPa)
        !!SWC needs be converted to fraction first
        !    USE MOD_MEND
        !    IMPLICIT NONE
        REAL(8),PARAMETER::rlim = 1.01d0
        !!ARGUMENTS:
        REAL(8),intent(in):: SWC0
        REAL(8) SWCres,SWCsat,alpha,n
    
        !!LOCAL VARIABLES:
        REAL(8) SWC !!,SWPmin  !!min SWP <0
        REAL(8) m, eff_sat  !!effective saturation
    
        m = 1.d0-1.d0/n

        if (SWC0.le.SWCres*rlim) then
            !        fSWC2SWP = SWPmin
            SWC = SWCres*rlim
        else
            SWC = SWC0
        end if

        if (SWC.lt.SWCsat) then
            eff_sat = (SWC - SWCres)/(SWCsat - SWCres)
            fSWC2SWP = (1.d0/(eff_sat**(1.d0/m)) - 1.d0)**(1.d0/n)/alpha
            fSWC2SWP = -1.d0*fSWC2SWP*const_cm2MPa
            fSWC2SWP = max(-1.d6,fSWC2SWP)
        else
            fSWC2SWP = 0
        end if

        return
    END !!function fSWC2SWP
    !------------------------------------------------------------------
    REAL(8) function fSWP0(SWP,SWPmin,w)
        !Rate Scalar for Soil Water Potential (SWP)
        !Manzoni et al (2012), Ecology, 93: 930-938
        !    USE MOD_MEND
        !    IMPLICIT NONE
    
        REAL(8), PARAMETER :: SWP_FC = -0.033 ![MPa], field capacity SWP
        !!ARGUMENTS:
        REAL(8) SWP, SWPmin ![MPa]
        REAL(8) w
    
        if (SWP.lt.SWPmin) then
            fSWP0 = 0.0d0
        else if (SWP.lt.SWP_FC) then
            fSWP0 = 1-(dlog(SWP/SWP_FC)/dlog(SWPmin/SWP_FC))**w
        else
            fSWP0 = 1.0d0
        end if
        return
    END !!function fSWP0

    !------------------------------------------------------------------
    REAL(8) function fSWP(SWP,BIOME,SOM)
        !SWP Scalar for SOM (Cellulose) decomposition
        !Manzoni et al (2012), Ecology, 93: 930-938
        !!fSWP increases with increasing SWP (wetter condition)
    
        !REAL(8), PARAMETER :: SWP_FC = -0.033 ![MPa], field capacity SWP

        !!ARGUMENTS:
        REAL(8)         , intent(in) :: SWP ![MPa]
        CHARACTER(len=3), intent(in) :: BIOME  !!'ASM' = arid/semiarid/mediterranean; 'MGC'=mesic grassland & cropland; 'MDF'=Mesic Deciduous Forest; 'MCF'=MEsic Conifer Forest
        CHARACTER(len=3), intent(in) :: SOM    !!'SOD' = disturbed soil; 'SOL'=intact soil; 'LIT'=litter
    
        !!LOCAL VARIABLES:
        REAL(8) SWPmin, w ![MPa]
    
        if (trim(SOM).eq."SOD") then
            SWPmin = -1.71d0
            w      = 1.43d0
        else if (trim(SOM).eq."SOL") then
            SWPmin = -13.86d0
            w      = 1.20d0
        else if (trim(SOM).eq."LIT") then
            SWPmin = -36.49d0
            w      = 1.04d0
        end if
    
        SELECT CASE (trim(BIOME))
            CASE ("ASM")  !!Arid, Semiarid, & Mediterranean
                if (trim(SOM).eq."SOL") then
                    SWPmin = -10.95d0
                    w      = 1.26d0
                end if
            CASE ("MGC")  !!Mesic Grassland & Cropland
                if (trim(SOM).eq."SOD") then
                    SWPmin = -1.71d0
                    w      = 1.43d0
                else if (trim(SOM).eq."SOL") then
                    SWPmin = -22.61d0
                    w      = 1.11d0
                else if (trim(SOM).eq."LIT") then
                    SWPmin = -39.73d0
                    w      = 0.89d0
                end if
            CASE ("MDF")    !!Mesic Deciduous Forest
                if (trim(SOM).eq."SOL") then
                    SWPmin = -4.97d0
                    w      = 1.07d0
                else if (trim(SOM).eq."LIT") then
                    SWPmin = -29.00d0
                    w      = 1.27d0
                end if
            CASE ("MCF")    !!MEsic Conifer Forest
                if (trim(SOM).eq."SOL") then
                    SWPmin = -8.24d0
                    w      = 1.40d0
                else if (trim(SOM).eq."LIT") then
                    SWPmin = -39.85d0
                    w      = 1.06d0
                end if
            CASE DEFAULT    !!All Biome Average
                if (trim(SOM).eq."SOD") then
                    SWPmin = -1.71d0
                    w      = 1.43d0
                else if (trim(SOM).eq."SOL") then
                    SWPmin = -13.86d0
                    w      = 1.20d0
                else if (trim(SOM).eq."LIT") then
                    SWPmin = -36.49d0
                    w      = 1.04d0
                end if
        END SELECT
        fSWP = fSWP0(SWP,SWPmin,w)
        return
    END !!function fSWP
    !------------------------------------------------------------------
    REAL(8) FUNCTION fSWP_Death(SWP,SWPmin,w)
        !!SWP Scalar for Microbial Mortality
        !!fSWP_Death DEcreases with increasing SWP (wetter condition)

        !!ARGUMENTS:
        REAL(8) SWP ![MPa]
        !!ARGUMENTS:
        REAL(8) SWPmin ![MPa]
        REAL(8) w
        !    CHARACTER(len=3) BIOME  !!'ASM' = arid/semiarid/mediterranean; 'MGC'=mesic grassland & cropland; 'MDF'=Mesic Deciduous Forest; 'MCF'=MEsic Conifer Forest
        !    CHARACTER(len=3) SOM    !!'SOD' = disturbed soil; 'SOL'=intact soil; 'LIT'=litter
    
        fSWP_Death = 1.d0 - fSWP0(SWP,SWPmin,w)
        !    fSWP_Death = 1.d0 - fSWP(SWP,BIOME,SOM)
    
        return
    END !!function fSWP_MicrobeMortality
    !------------------------------------------------------------------
    REAL(8) function fSWP_OPT(SWP)
        !SWP Scalar for SOM (lignin) decomposition
        !Hansen et al (1990), DAISY Model, page 105, Eq (6-16)
        !
        !    REAL(8), PARAMETER :: SWPmin = -dexp(4.5*dlog(10d0))   !![MPa]
        !    REAL(8), PARAMETER :: SWPlow = -dexp(0.5*dlog(10d0))
        !    REAL(8), PARAMETER :: SWPhigh= -dexp(-0.5*dlog(10d0))
        !    REAL(8), PARAMETER :: SWPmax = -dexp(-2.0*dlog(10d0))
        !    !!ARGUMENTS:
        !    REAL(8) SWP ![MPa]
        !
        !    if (SWP.le.SWPmin) then
        !        fSWP_OPT = 0.0d0
        !    else if (SWP.le.SWPlow) then
        !        fSWP_OPT = 1.625-0.25*dlog10(1.0d2*dabs(SWP))
        !    else if (SWP.le.SWPhigh) then
        !        fSWP_OPT = 1.0d0
        !    else if (SWP.le.SWPmax) then
        !        fSWP_OPT = 0.6+0.4/1.5*dlog10(1.0d2*dabs(SWP))
        !    else
        !        fSWP_OPT = 0.6
        !    end if
    
        REAL(8), PARAMETER :: SWPmin = -dexp(2.5*dlog(10d0))   !![MPa]
        REAL(8), PARAMETER :: SWPlow = -dexp(-1.5*dlog(10d0))
        REAL(8), PARAMETER :: SWPhigh= -dexp(-2.5*dlog(10d0))
        REAL(8), PARAMETER :: SWPmax = -dexp(-4.0*dlog(10d0))
        !!ARGUMENTS:
        REAL(8) SWP ![MPa]
    
        if (SWP.le.SWPmin) then
            fSWP_OPT = 0.0d0
        else if (SWP.le.SWPlow) then
            fSWP_OPT = 0.625-0.25*dlog10(dabs(SWP))
        else if (SWP.le.SWPhigh) then
            fSWP_OPT = 1.0d0
        else if (SWP.le.SWPmax) then
            fSWP_OPT = (2.5+0.4*dlog10(dabs(SWP)))/1.5
        else
            fSWP_OPT = 0.6
        end if
        return
    END !!function fSWP_OPT
    !------------------------------------------------------------------
    REAL(8) function fSWP_CLM(SWP,SWPsat)
        !Rate Scalar for Soil Water Potential (SWP)
        !CLM4.5 Technical Note, page 285, Eq (15.6)
        !Andren and Paustain (1987), Orchard and Cook (1983).
    
        REAL(8), PARAMETER :: SWPmin = -10 ![MPa], lower limit for SWP control on decomposition rate
        !!ARGUMENTS:
        REAL(8) SWP, SWPsat ![MPa], saturated SWP
    
        if (SWP.lt.SWPmin) then
            fSWP_CLM = 0.0d0
        else if (SWP.le.SWPsat) then
            fSWP_CLM = dlog(SWPmin/SWP)/dlog(SWPmin/SWPsat)
        else
            fSWP_CLM = 1.0d0
        end if
        return
    END !!function fSWP_CLM
    !------------------------------------------------------------------
    REAL(8) function fWFP_PieceWise0(WFP,WFPcr,Slope,Intercept)
        !SWP Scalar for Nitrification/Denitrification
        !Muller (1999)
    
        !!ARGUMENTS:
        REAL(8) WFP ![-], water-filled porosity
        REAL(8) WFPcr(4), Slope(2), Intercept(2)
    
        if (WFP.le.WFPcr(1)) then
            fWFP_PieceWise0 = 0.0d0
        else if (WFP.le.WFPcr(2)) then
            fWFP_PieceWise0 = Intercept(1) + Slope(1)*WFP
        else if (WFP.le.WFPcr(3)) then
            fWFP_PieceWise0 = 1.0d0
        else if (WFP.le.WFPcr(4)) then
            fWFP_PieceWise0 = Intercept(2) + Slope(2)*WFP
        else
            fWFP_PieceWise0 = 0.0d0
        end if
        fWFP_PieceWise0 = max(0.d0, min(1.d0, fWFP_PieceWise0))
        return
    END !!fWFP_PieceWise0
    !------------------------------------------------------------------
    REAL(8) function fWFP_PieceWise(sCase,WFP)
        !SWP Scalar for Nitrification/Denitrification
        !Muller (1999)
    
        !!ARGUMENTS:
        CHARACTER(len=*), intent(in) :: sCase
        REAL(8) WFP ![-], water-filled porosity
    
        !!LOCAL VARIABLES:
        REAL(8) WFPcr(4), Slope(2), Intercept(2)
    
        SELECT CASE (trim(sCase))
            CASE ("NITRIF")  !!
                WFPcr = (/0.09d0, 0.54d0,0.69d0,1.00d0/)
                Slope       = (/ 2.20d0, -3.23d0/)
                Intercept   = (/-0.19d0,  3.23d0 /)
            CASE ("DENITRIF_NO3")
                WFPcr       = (/0.36d0, 1.d0, 1.d0, 1.01d0 /)
                Slope       = (/ 1.56d0, 0.d0 /)
                Intercept   = (/-0.56d0, 1.d0/)
            CASE ("DENITRIF_NO2")
                WFPcr       = (/0.4d0, 0.6d0, 0.66d0, 0.7d0/)
                Slope       = (/5.d0, -20d0/)
                Intercept   = (/-2.d0, 14d0/)
            CASE ("DENITRIF_NO")
                WFPcr       = (/ 0.1d0, 0.8d0, 0.9d0, 1.d0/)
                Slope       = (/1.43d0, -10d0/)
                Intercept   = (/-0.14d0, 10.d0/)
            CASE ("DENITRIF_N2O")
                WFPcr       = (/0.40d0, 0.85d0, 1.d0, 1.01d0/)
                Slope       = (/2.22d0, 0.d0/)
                Intercept   = (/-0.89d0,1.d0/)
            CASE DEFAULT
            
        END SELECT
    
        fWFP_PieceWise = fWFP_PieceWise0(WFP,WFPcr,Slope,Intercept)
        return
    END !!fWFP_PieceWise
    !------------------------------------------------------------------
    REAL(8) function fSWPsat(p_sand,p_clay)
        !Saturated Soil Water Potential (SWP) [MPa]
        !CLM4.5 Technical Note, page 285, Eq (15.7)
        !Cosby et al. (1984)
        !p_sand (0-100): volume % of sand
        !p_clay (0-100): volume % of clay

    
        REAL(8), PARAMETER :: SWP_base = -9.8d-5 ![MPa], base SWP
        REAL(8), PARAMETER :: a = 1.54d0
        REAL(8), PARAMETER :: b = 9.5d-3
        REAL(8), PARAMETER :: c = 6.3d-3
    
        !!ARGUMENTS:
        REAL(8) p_sand, p_clay, p_silt
    
        p_silt = 100d0 - p_sand - p_clay
        fSWPsat = SWP_base*dexp((a-b*p_sand+c*p_silt)*dlog(10d0))
        return
    END !!function fSWPsat

    !------------------------------------------------------------------
    REAL(8) function fSWP_A2D(SWP, SWP_A2D, w)
        !Soil Water Scalar for Microbial Dormancy
        !! Manzoni (2014) SBB, 73: 69-83

        !!ARGUMENTS:
        REAL(8), intent(in):: SWP_A2D !! = -0.4 [MPa],
        REAL(8), intent(in):: SWP
        REAL(8), intent(in):: w       !! = 4
    
        fSWP_A2D = dabs(SWP)**w/(dabs(SWP)**w + dabs(SWP_A2D)**w)
        !    if(ISNAN(fSWP_A2D)) then
        !        print*,"wp_scalar_low=",fSWP_A2D
        !    end if
        return
    END !!function fSWP_A2D

    !------------------------------------------------------------------
    REAL(8) function fSWP_D2A(SWP, SWP_D2A, w)
        !!Soil Water Scalar for Microbial reactivation
        !!ARGUMENTS:
        REAL(8), intent(in):: SWP_D2A !! = 1/4*SWP_A2D [MPa]
        REAL(8), intent(in):: SWP
        REAL(8), intent(in):: w       !! = 4
    
        fSWP_D2A = dabs(SWP_D2A)**w/(dabs(SWP)**w + dabs(SWP_D2A)**w)
        return
    END !!function fSWP_D2A

    !------------------------------------------------------------------
    REAL(8) function fO2_CONC(SWC,Porosity)
        !!fraction of O2 concentration in soil [m3 O2/cm3 air]
        !!Davidson et al., 2012, GCB, 18: 371-384
        !!ARGUMENTS:
        REAL(8), intent(in):: SWC
        REAL(8), intent(in):: Porosity
    
        !!LOCAL VARIABLES
        REAL(8), PARAMETER :: Dgas = 1.67D0 !!dimensionless diffusion coefficient for O2 in air
        REAL(8), PARAMETER :: frac_O2_in_air = 0.209D0
        REAL(8) AFP !!air-filled porosity
    
        AFP = max(0.D0,Porosity - SWC)
        fO2_CONC = Dgas*frac_O2_in_air*AFP**(4.D0/3.D0)
        return
    END !!function fO2_CONC
    !------------------------------------------------------------------
    REAL(8) function fO2_scalar(SWC,Porosity,iALT_type)
        integer, optional, intent(in) :: iALT_type
        !!O2 saturation level in soil
        !!Davidson et al., 2012, GCB, 18: 371-384
        !!ARGUMENTS:
        REAL(8), intent(in):: SWC
        REAL(8), intent(in):: Porosity
    
        !!LOCAL VARIABLES
        REAL(8) Ks_O2 !!half-saturation constant for O2
        REAL(8) O2_CONC !!O2 CONCENTRATION, [m3 O2/cm3 air]
        !
        Ks_O2   = fO2_CONC(0.5D0*Porosity,Porosity)
        O2_CONC = fO2_CONC(SWC,Porosity)
    
        fO2_scalar = O2_CONC/(O2_CONC + Ks_O2)
        if (present(iALT_type)) then
            if (iALT_type == 1) return
        end if
        fO2_scalar = max(fO2_scalar, 0.4d0)
        return
    END !!function fO2_scalar

    !------------------------------------------------------------------
    REAL(8) function fracDOM(SWC,SWCsat)
        !!fraction of DOM in SOLM (SOLuble OM)) [-]
        !!Davidson et al., 2012, GCB, 18: 371-384
        !!ARGUMENTS:
        REAL(8), intent(in):: SWC
        REAL(8), intent(in):: SWCsat !! Saturation
        !    REAL(8), intent(in):: exp_dissolve  !! default = 3
    
        !!LOCAL VARIABLES
        !    REAL(8), PARAMETER :: Dgas = 1.67D0 !!dimensionless diffusion coefficient for O2 in air
        !    REAL(8), PARAMETER :: frac_O2_in_air = 0.209D0
        !    REAL(8) AFP !!air-filled porosity

        fracDOM = (SWC/SWCsat)**3.d0
        fracDOM = max(fracDOM,1d-6)
        return
    END !!function fracDOM

    !------------------------------------------------------------------
    REAL(8) function KSWC(SWC,SWCsat,Ksat,Lambda)
        !!hydraulic conductivity [cm/h]
        !!Saxton, K. E. & Rawls, W. J. Soil water characteristic estimates by texture and organic matter for hydrologic solutions. Soil Science Society of America Journal 70, 1569-1578 (2006).
        !!ARGUMENTS:
        REAL(8), intent(in):: SWC,SWCsat,Ksat,Lambda
    
        !!LOCAL VARIABLES
    
        KSWC = Ksat*((SWC/SWCsat)**(3.d0+2.d0/Lambda))
        return
    END !!function KSWC
    !------------------------------------------------------------------
    !REAL(8) function fracNO3_Leaching(STP,SWC,SWCsat,SWCfc,Ksat,Lambda,rNleach,soil_depth,dt)
    REAL(8) function fracNO3_Leaching(SWC,SWCsat,SWCfc,Ksat,Lambda,rNleach,soil_depth,dt)
        !!fraction of NO3+NO2 leaching out of the study domain [-]
        !!Neitsch, S. L., Arnold, J. G., Kiniry, J. R. & Williams, J. R. Soil and Water Assessment Tool Theoretical Documentation. Version 2009. 647 (Texas Water Resources Institute, Texas A&M University System, College Station, TX, 2011).
        !! page 151
        !!ARGUMENTS:
        !    REAL(8), intent(in):: STP  !! soil temperature
        REAL(8), intent(in):: SWC, SWCsat,SWCfc,Ksat,Lambda,soil_depth,dt
        REAL(8), intent(in):: rNleach  !! additional coefficient, between 0 and 1
    
        !!LOCAL VARIABLES
        !    REAL(8), PARAMETER :: Dgas = 1.67D0 !!dimensionless diffusion coefficient for O2 in air
        !    REAL(8), PARAMETER :: frac_O2_in_air = 0.209D0
        REAL(8) SWCexcess  !!excess SW [cm]
        REAL(8) SWCperc    !!SWC percolating out of the study domain
        REAL(8) time_perc  !![h]
        REAL(8) frac_NO3_dissolved
        REAL(8) KSWC0
    
        KSWC0 = KSWC(SWC,SWCsat,Ksat,Lambda)
        KSWC0 = max(KSWC0,1.d-10)
    
        frac_NO3_dissolved = fracDOM(SWC,SWCsat)
        SWCexcess = max(0.d0,SWC-SWCfc)
    
        time_perc = (SWCsat - SWCfc)*soil_depth/Ksat
        !    time_perc = (SWCsat - SWCfc)*soil_depth/KSWC0
        !    time_perc = SWCexcess*soil_depth/KSWC0
    
        SWCperc = SWCexcess*(1.d0 - dexp(-dt/max(1.d-10,time_perc)))
    
        fracNO3_Leaching = rNleach * frac_NO3_dissolved * (SWCperc/max(SWC,1.d-4))
        !    if(STP.lt.0.d0) then !! frozen soil
        !        fracNO3_Leaching = 0.d0
        !    end if
        return
    END !!function fracNO3_Leaching
    !------------------------------------------------------------------
    REAL(8) function fNLimit_MB(MB_CN,MB_CN_min,MB_CN_max,wexp)
        !!Nitrogen limitation level of microbes
        !!higher MB_CN, higher fNLimit_MB, higher N limitation
        !!ARGUMENTS:
        REAL(8), intent(in):: MB_CN,MB_CN_min,MB_CN_max
        REAL(8), intent(in):: wexp !!exponential, >=1
    
        !!LOCAL VARIABLES
        REAL(8) CN

        if(MB_CN.gt.MB_CN_max) then
            CN = MB_CN_max
        else if(MB_CN.lt.MB_CN_min) then
            CN = MB_CN_min
        else
            CN = MB_CN
        end if
            
        !    fNLimit_MB = ((MB_CN - MB_CN_min)/(MB_CN_max - MB_CN_min))**wexp
        fNLimit_MB = ((CN - MB_CN_min)/(MB_CN_max - MB_CN_min))**wexp
    
        return
    END !!fNLimit_MB

    !!-----------------------------------------------------------------
    !! Soil Water Scalar: END
    !!=================================================================


    !!=================================================================
    !! ALT SCALAR: BEGIN !qss:2024/02/02
    !------------------------------------------------------------------
    !------------------------------------------------------------------
    REAL(8) FUNCTION fALT_DEC(Fdep,Tdep,Depth,ALTa,iALT_type) 
        !! ALT Scalar for available substrate
        !! ALTa = 0.54, ALTb = 0.15
        !! (Hayes et al., 2014, ERL, fig.2)(Liu et al., 2020, GBC, Eq.2)
        !!ARGUMENTS:
        REAL(8), intent(in):: Fdep, Tdep, Depth,ALTa
        INTEGER, intent(in):: iALT_type
        !!LOCAL VARIABLES
        REAL(8) ALT, ALT_scalar

        SELECT CASE (iALT_type)
        CASE (0)
            fALT_DEC = const_FillValue
        CASE (1)
            ALT = 0.0d0
            ALT_scalar = 0.0d0

            IF (Tdep.gt.0) THEN
                if (Fdep.eq.0) then
                    ALT = MIN(Tdep, Depth)
                else
                    ALT = MAX(Depth - Tdep, 0.0d0)
                end if
            END IF

            ALT_scalar = MIN(ALT / Depth, 1.0d0)

            fALT_DEC = MAX((ALTa + 1.0d0) * ALT_scalar / (ALTa + ALT_scalar), 0.05d0)

            if(Tdep.gt.0 .and. Fdep.gt.0) then
                ALT_scalar = min(Fdep/Depth, 1.0D0)
                fALT_DEC = max(1.0d0 - ((ALTa + 1.0d0) * ALT_scalar/(ALTa + ALT_scalar)), 0.05d0)
            endif
        CASE (2)
            ALT = Depth

            IF (Fdep.gt.0) THEN
                if (Tdep > 0) then
                    ALT = MAX(Tdep, Tdep + Depth - Fdep)
                else
                    ALT = MAX(Depth - Fdep, 0.0d0)
                end if
            END IF

            ALT_scalar = MIN(ALT / Depth, 1.0d0)

            fALT_DEC = MAX((ALTa + 1.0d0) * ALT_scalar / (ALTa + ALT_scalar), 0.15d0)

            if(Fdep.gt.0 .and. Tdep.eq.0) then
                ALT_scalar = min(Fdep/Depth, 1.0D0)
                fALT_DEC = max(1.0d0 - ((ALTa + 1.0d0) * ALT_scalar/(ALTa + ALT_scalar)), 0.15d0)
            endif
        CASE DEFAULT
            print*,"ALT error: invalid iALT_type = ",iALT_type
            stop
        END SELECT

        return
    END !!fALT_DEC
    !------------------------------------------------------------------
    REAL(8) FUNCTION fALT_A2D(Fdep,Tdep,Depth,ALTb,ALTc,iALT_type) 
        !!ALT Scalar for Microbial Dormancy
        !!fA2D=0, all  active
        !!ARGUMENTS:
        REAL(8), intent(in):: Fdep, Tdep, Depth, ALTb, ALTc
        INTEGER, intent(in):: iALT_type
        !!LOCAL VARIABLES
        REAL(8) ALT, ALT_scalar

        SELECT CASE (iALT_type)
        CASE (0)
            fALT_A2D = const_FillValue
        CASE (1)
            ALT = 0.0d0
            ALT_scalar = 0.0D0

            IF (Tdep > 0) THEN
                if (Fdep == 0) then
                    ALT = MIN(Tdep, Depth)
                else
                    ALT = MAX(Depth - Tdep, 0.0d0)
                end if
            END IF

            ALT_scalar = MIN(ALT / Depth, 1.0d0)

            fALT_A2D = max(ALTb * (1.0d0-ALT_scalar)/(ALTb + ALT_scalar), ALTc)

            if(Tdep.gt.0 .and. Fdep.gt.0) then
                ALT_scalar = min(Fdep/Depth, 1.0D0)
                fALT_A2D = max(1.0d0 - ((1.0d0 - ALT_scalar)/(ALTb + ALT_scalar)), ALTc)
            endif
        CASE (2)
            ALT = Depth

            IF (Fdep > 0) THEN
                if (Tdep > 0) then
                    ALT = MAX(Tdep, Tdep + Depth - Fdep)
                else
                    ALT = MAX(Depth - Fdep, 0.0d0)
                end if
            END IF

            ALT_scalar = MIN(ALT / Depth, 1.0d0)

            fALT_A2D = max(ALTb * (1.0d0-ALT_scalar)/(ALTb + ALT_scalar), ALTc)

            if(Fdep.gt.0 .and. Tdep.eq.0) then
                ALT_scalar = min(Fdep/Depth, 1.0D0)
                fALT_A2D = max(1.0d0 - ((1.0d0 - ALT_scalar)/(ALTb + ALT_scalar)), ALTc)
            endif
        CASE DEFAULT
            print*,"ALT error: invalid iALT_type = ",iALT_type
            stop
        END SELECT

        return
    END !!fALT_A2D
    !------------------------------------------------------------------
    REAL(8) FUNCTION fALT_D2A(Fdep,Tdep,Depth,ALTb,ALTc,iALT_type) 
        !! ALT Scalar for Microbial Reactivation
        !! (Hayes et al., 2014, ERL, fig.2)(Liu et al., 2020, GBC, Eq.2)
        !!ARGUMENTS:
        REAL(8), intent(in):: Fdep, Tdep, Depth, ALTb, ALTc
        INTEGER, intent(in):: iALT_type
        !!LOCAL VARIABLES
        REAL(8) ALT, ALT_scalar

        SELECT CASE (iALT_type)
        CASE (0)
            fALT_D2A = const_FillValue
        CASE (1)
            ALT = 0.0d0
            ALT_scalar = 0.0D0

            IF (Tdep.gt.0) THEN
                if (Fdep == 0) then
                    ALT = MIN(Tdep, Depth)
                else
                    ALT = MAX(Depth - Tdep, 0.0d0)
                end if
            END IF

            ALT_scalar = MIN(ALT / Depth, 1.0d0)

            fALT_D2A = max((ALTb + 1.d0) * ALT_scalar/(ALTb + ALT_scalar), ALTc)

            if(Fdep.gt.0 .and. Tdep.gt.0) then
                ALT_scalar = min(Fdep/Depth, 1.0D0)
                fALT_D2A = max(1.0d0-((ALTb + 1.d0) * ALT_scalar/(ALTb + ALT_scalar)), ALTc)
            endif
        CASE (2)
            ALT = Depth

            IF (Fdep.gt.0) THEN
                if (Tdep > 0) then
                    ALT = MAX(Tdep, Tdep + Depth - Fdep)
                else
                    ALT = MAX(Depth - Fdep, 0.0d0)
                end if
            END IF

            ALT_scalar = MIN(ALT / Depth, 1.0d0)

            fALT_D2A = max((ALTb + 1.d0) * ALT_scalar/(ALTb + ALT_scalar), ALTc)

            if(Fdep.gt.0 .and. Tdep.eq.0) then
                ALT_scalar = min(Fdep/Depth, 1.0D0)
                fALT_D2A = max(1.0d0-((ALTb + 1.d0) * ALT_scalar/(ALTb + ALT_scalar)), ALTc)
            endif
        CASE DEFAULT
            print*,"ALT error: invalid iALT_type = ",iALT_type
            stop
        END SELECT

        return
    END !!fALT_D2A  mark0304
    !------------------------------------------------------------------
    !! ALT Scalar: END
    !!=================================================================


    !!=================================================================
    !! pH Scalar: BEGIN
    !------------------------------------------------------------------
    REAL(8) FUNCTION fpH(sCase,pH)
        !    REAL(8) fpH0 !! function
        !!ARGUMENTS:
        CHARACTER(len=*) , intent(in) :: sCase
        REAL(8)          , intent(in) :: pH !pH value
    
        !!LOCAL VARIABLES
        REAL(8) pHopt !optimum pH
        REAL(8) pHsen !pH sensitivity
    
        !    sCase = trim(sCase)
        SELECT CASE (trim(sCase))
            CASE ("BG")  !! Beta-glucosidase
                pHopt = 5.6
                pHsen = 1.7
            CASE ("CBH") !! Cellobiohydrolase
                pHopt = 5.1
                pHsen = 2.1
            CASE ("EG")  !! Endo-glucanase
                pHopt = 5.1
                pHsen = 1.6
            CASE ("PER") !! Peroxidase
                pHopt = 4.5
                pHsen = 1.5
            CASE ("POX") !! Phenol oxidase
                pHopt = 4.1
                pHsen = 1.4
            CASE ("LIG") !! Ligninases
                pHopt = 4.2
                pHsen = 1.4
            CASE ("CEL") !! Cellulases
                pHopt = 5.3
                pHsen = 1.7
            CASE ("PAC") !! Acid phosphatases
                pHopt = 5.2
                pHsen = 1.8
            CASE ("PAL") !! Alkaline phosphatases
                pHopt = 9.5
                pHsen = 2.6
            CASE ("PHO") !! PHOSPHATASES
                pHopt = 6.0
                pHsen = 2.0
            CASE ("ENZ") !! ENZ for MOM (Mineral-Associated Organic Matter)
                pHopt = 4.8
                pHsen = 1.6
            CASE DEFAULT
                pHopt = 6.0 !!mean pH of 763 soil samples
                pHsen = 2.0
        END SELECT
    
        fpH = fpH0(pH,pHopt,pHsen)
        return
    END !!FUNCTION fpH
    !------------------------------------------------------------------
    REAL(8) FUNCTION fpH0(pH, pHopt, pHsen)
        !!ARGUMENTS:
        REAL(8), intent(in) :: pH !pH value
        REAL(8), intent(in) :: pHopt !optimum pH
        REAL(8), intent(in) :: pHsen !pH sensitivity
        fpH0 = dexp(-1d0 * ((pH - pHopt)/pHsen)**2d0)
        return
    END !!FUNCTION fpH0
    !!-----------------------------------------------------------------
    !! pH Scalar: END
    !!=================================================================

    !!=================================================================
    !! GAS DIFFUSIVITY: BEGIN
    !!-----------------------------------------------------------------
    REAL(8) FUNCTION fPa(altitude)
        !! Atmospheric Pressure (kPa)
        REAL(8), PARAMETER:: AltMax = 8200d0                         !m
    
        !!ARGUMENTS:
        REAL(8) altitude
    
        fPa = const_Pa0 * dexp(-altitude/AltMax)
        RETURN
    END ! fPa

    REAL(8) FUNCTION fDCair(DCa0, altitude, temp)
        !!diffusivity of air
        !!ARGUMENTS:
        REAL(8) DCa0, altitude, temp
    
        REAL(8) Pa
        Pa = fPa(altitude)
        fDCair = DCa0 * const_Pa0 / Pa * (((const_tmp_C2K + temp) / const_tmp_C2K)**1.75d0)
    END ! fDCair

    REAL(8) FUNCTION fTort(x)
        !!ARGUMENTS:
        REAL(8), intent(in) :: x
    
        !!LOCAL VARIABLES:
        REAL(8) dTort
    
        dTort = -0.599 + 1.442 * x - 5.93 * x *x + 14.08 * (x**3D0) - 15.34 * (x**4D0) + 6.248 * (x**5D0)
        fTort = dexp(dTort)
        return
    END

    SUBROUTINE subDiffusivity(sPAR, sINP, sOUT)
        !!units of diffusivity: m2/h
        !!ARGUMENTS:
        TYPE(sDIFFUSIVITY_PAR),intent(in):: sPAR
        TYPE(sDIFFUSIVITY_INP),intent(in):: sINP
        TYPE(sDIFFUSIVITY_OUT),intent(out):: sOUT
    
        !!LOCAL VARIABLES:
        INTEGER i
        REAL(8) AFPPoroIn, AFPPoroEx, SWC
        REAL(8) dtmp1, dtmp2, dtmp3
        
        sOUT%PoroIn = sPAR%SWCFC
        sOUT%PoroEx = sPAR%Poro - sOUT%PoroIn
        
        SWC = min(sINP%SWC, sPAR%Poro)
        
        if (SWC < sPAR%SWCFC) then
            sOUT%AFPIn = sPAR%SWCFC - SWC
            sOUT%AFPEx = sOUT%PoroEx
        else
            sOUT%AFPIn = 0
            sOUT%AFPEx = sOUT%PoroEx - (SWC - sPAR%SWCFC)
        END IF

        sOUT%AFP = sOUT%AFPIn + sOUT%AFPEx
        sOUT%x(2) = sOUT%PoroEx
        if (SWC < sOUT%PoroIn) THEN
            sOUT%x(1) = (sOUT%PoroIn - SWC) / (1.0D0 - sOUT%PoroEx)
            sOUT%x(3) = sOUT%PoroEx
        else
            sOUT%x(1) = 0
            sOUT%x(3) = sPAR%Poro - SWC
        END IF

        DO i=1,3
            sOUT%y(i) = fTort(sOUT%x(i))
        END DO

        AFPPoroIn = sOUT%AFPIn / sOUT%PoroIn
        AFPPoroEx = sOUT%AFPEx / sOUT%PoroEx
        
        !        if(sINP%SWC>sPAR%Poro) then
        !        write(*,*)SWC,sINP%SWC,sPAR%SWCFC,sPAR%Poro,sOUT%AFPIn, sOUT%PoroIn,sOUT%AFPEx, sOUT%PoroEx,AFPPoroIn,AFPPoroEx
        !        write(*,*)sOUT%x
        !        write(*,*)sOUT%y
        !!        stop
        !        end if
      
        dtmp1 = (AFPPoroIn**2D0) * (dabs(AFPPoroIn - sOUT%PoroEx)**(2 * sOUT%y(1))) &
            * (1.0D0 - (sOUT%PoroEx**(2 * sOUT%y(2)))) &
            * (sOUT%AFPEx - (sOUT%AFPEx**(2 * sOUT%y(3))))
        
        dtmp2 = (AFPPoroIn**2D0) * ((AFPPoroIn - sOUT%PoroEx)**2D0) &
            * (1.0 - (sOUT%PoroEx**(2 * sOUT%y(2)))) &
            + (sOUT%AFPEx - (sOUT%AFPEx**(2 * sOUT%y(3))))
        
        dtmp3 = (AFPPoroEx**2D0) * (sOUT%AFPEx**(2 * sOUT%y(3)))
        !
        sOUT%DCratio = dtmp1 / max(dtmp2,1d-20) + dtmp3
        sOUT%DCs = sOUT%DCratio * sPAR%DCa
        
    END  !!fDiffusivity

    REAL(8) FUNCTION fNOxAir(Ngas, Altitude, Temperature)
        !! unit of NOxAir: g N m-3
        !!ARGUMENTS:
        CHARACTER(len=*) , intent(in) :: Ngas
        REAL(8), intent(in) :: AltiTude, Temperature
    
        !!LOCAL VARIABLES:
        INTEGER nN
        REAL(8) Pressure, VolAir, NOxAir_ppb, MolMass
    
        Pressure = fPa(Altitude)*1000 !!kPa->Pa
        VolAir = 1.d0
        SELECT CASE (trim(Ngas))
            CASE ("NO")
                NOxAir_ppb = 0.1
                nN=1
                MolMass = 14.d0
            CASE ("N2O")
                NOxAir_ppb = 310
                nN=2
                MolMass = 14.d0
            CASE ("N2") !!in fact, it is not 0, but very high,however, during denitrification, N2 represents the final product and cannot be reduced further, it is therefore assumed that all N2 produced is potentially available for emission from soil.
                NOxAir_ppb = 78.09d7  !!78.09%
                nN=2
                MolMass = 14.d0
            CASE DEFAULT !!CO2
                NOxAir_ppb = 4d5  !!400 ppm = 0.04%
                nN=1
                MolMass = 12.d0
        END SELECT

        fNOxAir = NOxAir_ppb * 1e-9 * Pressure * VolAir / (const_R * (Temperature + const_tmp_C2K)) * MolMass * nN
        
    END !! FUNCTION fNOxAir


    !!Gas diffusion
    REAL(8) FUNCTION fGasEfflux(Ngas,Gas_Conc_Soil,Porosity, Diff_dist,Altitude, SWCFC, SWC, Temperature, DiffAir0)
        !! mg C/cm3/h
        !!ARGUMENTS:
        CHARACTER(len=*) , intent(in) :: Ngas
        REAL(8), intent(in):: Gas_Conc_Soil,Porosity, Diff_dist, Altitude, SWC, SWCFC, Temperature, DiffAir0
        !!                       mg N/m3    cm3/cm3   ,   cm,       m        m3/m3, oC       ,m2/h
    
        !!LOCAL VARIABLES:
        REAL(8) DiffAir, DiffSoil, Gas_Conc_Air,fGasEfflux_unit_area  !!pressure,
        TYPE(sDIFFUSIVITY) sDIFF
        !        sPar.DiffNAir0 = new double[] {0,0,0.05148,0.05148, 0.05148};  //[m2 h-1],diffusivity at NTP (0 C, 101.3kPa)
        
        !    pressure = fPa(Altitude) !!kPa
        Gas_Conc_Air = fNOxAir(Ngas, Altitude, Temperature) * 0.001  !!g N/m3 = 0.001 mg N/cm3
    
        !    porosity = 1-BulkDensity/2.65d0  !! BD = g soil/cm3
        DiffAir = fDCair(DiffAir0, Altitude, Temperature)
    
        sDIFF%PAR%Poro = Porosity
        sDIFF%PAR%SWCFC = SWCFC
        sDIFF%PAR%DCa = DiffAir
    
        sDIFF%INP%SWC = SWC
        call subDiffusivity(sDIFF%PAR, sDIFF%INP, sDIFF%OUT)
    
        DiffSoil = sDIFF%OUT%DCs !! m2/h
        fGasEfflux_unit_area = DiffSoil * (Gas_Conc_Soil - Gas_Conc_Air) / Diff_Dist * 1d4  !! mg-N/cm2/h
        fGasEfflux = fGasEfflux_unit_area/(2d0*Diff_Dist)  !! convert to per unit volume: mg-N/cm3/h
    
        if(fGasEfflux > 0 ) then  !! emission from soil to air
            fGasEfflux = min(fGasEfflux, Gas_Conc_Soil)
        end if
        RETURN
    END !!fGasEfflux
    !!-----------------------------------------------------------------
    !! GAS DIFFUSIVITY: END
    !!=================================================================

    !!=================================================================
    !! ISOTOPES: BEGIN
    !!-----------------------------------------------------------------
    REAL(8) FUNCTION fPermil(iOpt, Rstd, iso1, iso2)
        !Convert isotope concentration to signature/abundance [‰]
        !Rastetter et al. 2005. Ecological Applications 15, 1772-1782.
        !!ARGUMENTS:
        INTEGER, intent(in) :: iOpt !option, 0-input concentration of both iso1 and iso2, otherwise, iso2 = ratio of iso2/iso1
        REAL(8), intent(in) :: Rstd !standard ratio of iso2/iso1, e.g., C14/C12 = 1d-12, C13/C12 = 0.0112372
        REAL(8), intent(in) :: iso1 !concentration of iso1
        REAL(8), intent(in) :: iso2 !concentration of iso2, or iso2/iso1
        if (iOpt .eq. 0) then
            fPermil = ((iso2/iso1)/Rstd - 1d0) * 1000d0
        else
            fPermil = (iso2/Rstd - 1d0) * 1000d0
        end if
        return
    END !!FUNCTION fPermil
    !!-----------------------------------------------------------------
    !! ISOTOPES: END
    !!=================================================================

    !!=================================================================
    !! OUTPUT PROCESSING: BEGIN
    !!-----------------------------------------------------------------
    SUBROUTINE sOUT_OPT_VAR_Extract(nVAR,nHour,iHour,dSIM,sPAR,sOUT,VARopt_int)
        !!EXTRACT hourly output for opt RESPONSE VARIABLES
        !!ARGUMENTS:
        INTEGER, intent(in)     :: nVAR
        INTEGER, intent(in)     :: iHour,nHour
        INTEGER, intent(in)     :: VARopt_int(nVAR,3)
        REAL(8), intent(out)    :: dSIM(nHour,nVAR)
        !    Real(8) CO2_ISO_inp  !!cumulative CO2 isotope (e.g., C14 or C13) at the beginning of the time-step
        !    REAL(8), intent(in)     :: vENZ(2)      !!specific ENZ activity, ligninase & cellulase
        TYPE(sMEND_PAR),intent(in):: sPAR
        TYPE(sMEND_OUT),intent(in):: sOUT
    
        !!LOCAL VARIABLES:
        INTEGER j,k
    
        do j = 1,nVAR
            k = VARopt_int(j,1)
            select case (k)  !!see "MEND.ini"
                case (1)    !!CO2, 1st obj = NSEC
                    dSIM(iHour,j) = sOUT%MNFLUX%CO2_gmo
                case (2)    !!CO2_ISO,e.g., C14_CO2
                    dSIM(iHour,j) = sOUT%MNFLUX%CO2_root
                !                dSIM(iHour,j) = sOUT%CPOOLI(2)%CO2 - CO2_ISO_inp!!sINP%CPOOLI(2)%CO2
                case (3)    !!Rs: soil respiration
                    dSIM(iHour,j) = sOUT%MNFLUX%CO2_soil
                case (4)    !!MBC
                    dSIM(iHour,j) = sOUT%CPOOL%MB
                case (5)    !!CO2, 2nd obj = AVGr
                    !                dSIM(iHour,j) = sOUT%CPOOL%DOM
                    dSIM(iHour,j) = sOUT%MNFLUX%CO2_gmo
                case (6)    !!SOM, !!2/7/2019: actually using TOM=POM+MOM+DOM+MB+ENZ
                    dSIM(iHour,j) = sOUT%CPOOL%TOM
                !            case (7)    !!SOM_ISO
                !                dSIM(iHour,j) = sOUT%CPOOLI(2)%SOM
                case (8)    !!ENZ_MOM, ENZ Activity = ENZ concentration*specific enzyme activity
                    dSIM(iHour,j) = sOUT%CPOOL%ENZM*sPAR%VdMOM
                case (9)    !!ENZ_LIG, ENZ Activity = ENZ concentration*specific enzyme activity
                    dSIM(iHour,j) = sOUT%CPOOL%ENZP(1)*sPAR%VdPOM(1)
                case (10)   !!ENZ_CEL, ENZ Activity
                    dSIM(iHour,j) = sOUT%CPOOL%ENZP(2)*sPAR%VdPOM(2)
                case (11)    !!SOM_CN, !!2/7/2019: actually using TOM=POM+MOM+DOM+MB+ENZ
                    dSIM(iHour,j) = sOUT%CN%TOM
                case (12)    !!MB_CN
                    dSIM(iHour,j) = sOUT%CN%MB
                case (13)    !! percent of MOC = MOC/SOC  !!7/26/2020
                    dSIM(iHour,j) = sOUT%CPOOL%MOMT/(sOUT%CPOOL%POMT + sOUT%CPOOL%MOMT)
                case (14)    !!NH4
                    dSIM(iHour,j) = sOUT%MNPOOL%NH4tot
                case (15)    !!NO3
                    dSIM(iHour,j) = sOUT%MNPOOL%NO3
                case (16)    !!Nmine = NH4 + NO3
                    dSIM(iHour,j) = sOUT%MNPOOL%NO32
                case (17)    !!ENZC_LIG, ENZ concentration
                    dSIM(iHour,j) = sOUT%CPOOL%ENZP(1)
                case (18)   !!ENZC_CEL,
                    dSIM(iHour,j) = sOUT%CPOOL%ENZP(2)
                case (19)   !!ENZC_MOM,
                    dSIM(iHour,j) = sOUT%CPOOL%ENZM
                case (20)   !!ENZ-Carbon for all mineral-N enzymes
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNmt
                case (21)   !!all mineral N excluding N-gases
                    dSIM(iHour,j) = sOUT%MNPOOL%Nmine_Solid
                case (22)   !!gross N mineralization
                    dSIM(iHour,j) = sOUT%MNFLUX%NFix
                case (23)   !!net N mineralization
                    dSIM(iHour,j) = sOUT%MNFLUX%Nmn_net
                case (24)   !!plant N uptake/immobilization
                    dSIM(iHour,j) = sOUT%MNFLUX%Nim_VG
                case (25)   !!Nitrification rate
                    dSIM(iHour,j) = sOUT%MNFLUX%Nitrif
                case (26)   !!Denitrification rate
                    dSIM(iHour,j) = sOUT%MNFLUX%Denit(1)
                case (27)   !!N2O efflux
                    dSIM(iHour,j) = sOUT%MNFLUX%N2O_efflux
                case (28)   !!N2O+ NOefflux
                    dSIM(iHour,j) = sOUT%MNFLUX%N2O_efflux + sOUT%MNFLUX%NO_efflux
                case (29)   !!Enzyme concentration for nitrogen fixation
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(1)
                case (30)   !!Enzyme concentration for nitrification
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(2)
                case (31)   !!Enzyme concentration for denitrification NO3 - NO2
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(3)
                case (32)   !!Enzyme concentration for denitrification NO2 - NO
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(4)
                case (33)   !!Enzyme concentration for denitrification NO - N2O
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(5)
                case (34)   !!Enzyme concentration for denitrification N2O - N2
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(6)
                case (35)   !!ENZ activity for nitrogen fixation
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(1)*sPAR%Vnif
                case (36)   !!ENZ activity for nitrification
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(2)*sPAR%Vnit
                case (37)   !!ENZ activity for denitrification NO3-NO2
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(3)*sPAR%Vdenit(1)
                case (38)   !!ENZ activity for denitrification NO2-NO
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(4)*sPAR%Vdenit(2)
                case (39)   !!ENZ activity for denitrification NO-N2O
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(5)*sPAR%Vdenit(3)
                case (40)   !!ENZ activity for denitrification N2O-N2
                    dSIM(iHour,j) = sOUT%CPOOL%ENZNm(6)*sPAR%Vdenit(4)
                case (41)   !!Active fraction of microbes
                    dSIM(iHour,j) = sOUT%CPOOL%MBA/max(sOUT%CPOOL%MB,1d-6)
                case (42)   !!Total enzyme concerntrations
                    dSIM(iHour,j) = sOUT%CPOOL%ENZD
                case (45)   !!MBC/SOC                       !2023/8/12 added
                    dSIM(iHour,j) = sOUT%MNPOOL%MBC_SOC     !2023/8/12 added
                case (46)   !!ENZ/MBC                       !2023/8/12 added
                    dSIM(iHour,j) = sOUT%MNPOOL%ENZ_MBC     !2023/8/12 added
                case default
                    dSIM(iHour,j) = sOUT%MNFLUX%CO2_gmo
            end select
        end do
    
    END !!subroutine sOUT_OPT_VAR_Extract
    !!-----------------------------------------------------------------
    SUBROUTINE sOUT_OPT(nh,dSIM_h,nt,dSIM_t,sDate_beg,sDate_end,tstep,flag_avg)
        !!convert hourly data to any time step
        !!dSIM_h(nh):hourly data
        !!sDate_beg: YYYYMMDD, beginning date
        !!tstep = 1(daily),2(monthly),3(seasonal),4(yearly)
        !!flag_avg = 1(average), 0(hourly data at the end of tstep)
        !!ARGUMENTS:
        INTEGER nh, nt, tstep, flag_avg
        REAL(8) dSIM_h(nh)
        REAL(8) dSIM_t(nt,2)  !!mean & sd
        CHARACTER(len=8) sDate_beg,sDate_end
    
        !!LOCAL VARIABLES:
        INTEGER iyr0, imo0, ida0, iyr, imo
        INTEGER nda_in_ym
        INTEGER i,j, nhr,nda,nmo, ibeg, iend,nbe
    
        nda = nDaysbwDates(sDate_beg,sDate_end)
        nmo = nMonsbwDates(sDate_beg,sDate_end)
        nhr = nda*24
        if(nh.ne.nhr) then
            write(*,*)"Error: nRow<>nHour in 'sOUT_OPT'"
        end if
    
        CALL sDate2YMD(sDate_beg,iyr0,imo0,ida0)
    
        select case (tstep)
            case (1) !!daily
                do i = 1,nda
                    ibeg=(i-1)*24+1
                    iend=i*24
                    nbe = iend - ibeg + 1
                    if(flag_avg.eq.1) then
                        dSIM_t(i,1) = fAVG2(nh,dSIM_h,ibeg,iend,const_FillValue)
                    !                    write(*,*)i,dSIM_t(i)
                    else
                        dSIM_t(i,1) = dSIM_h(iend)
                    end if
                    dSIM_t(i,2) = fSTDDEV(nbe,dSIM_h(ibeg:iend),const_FillValue)
                end do
            case (2) !!monthly
                iyr = iyr0
                imo = imo0
                nda = 0
                do j=1,nmo
                    !                write(*,*)'iyr,imo = ',iyr,imo
                    nda_in_ym = nDaysofMon(iyr,imo)
                    ibeg = nda*24+1
                    iend = (nda + nda_in_ym)*24
                    nbe = iend-ibeg+1
                    nda = nda + nda_in_ym
                    if(flag_avg.eq.1) then
                        dSIM_t(j,1) = fAVG2(nh,dSIM_h,ibeg,iend,const_FillValue)
                    else
                        dSIM_t(j,1) = dSIM_h(iend)
                    end if
                    dSIM_t(j,2) = fSTDDEV(nbe,dSIM_h(ibeg:iend),const_FillValue)
                    imo = imo + 1
                    if(imo.le.12) then
                        iyr = iyr
                    else
                        iyr = iyr+1
                        imo = 1
                    end if
                end do
            !        case(3) !!seasonal
            !
            !        case(4) !!yearly
            
            case default
        
        end select
    END !!subroutine sOUT_OPT

    !!-----------------------------------------------------------------
    SUBROUTINE sOUT_Day2Mon(nday,dSIM_d,nt,dSIM_t,sDate_beg,sDate_end,tstep,flag_avg)
        !!convert daily data to any time step
        !!dSIM_d(nday):daily data
        !!sDate_beg: YYYYMMDD, beginning date
        !!tstep = 1(daily),2(monthly),3(seasonal),4(yearly)
        !!flag_avg = 1(average), 0(hourly data at the end of tstep)
        !!ARGUMENTS:
        INTEGER nday, nt, tstep, flag_avg
        REAL(8) dSIM_d(nday)
        REAL(8) dSIM_t(nt,2)  !!mean & sd
        CHARACTER(len=8) sDate_beg,sDate_end
    
        !!LOCAL VARIABLES:
        INTEGER iyr0, imo0, ida0, iyr, imo
        INTEGER nda_in_ym
        INTEGER j,nda,nmo, ibeg, iend,nbe
    
        nda = nDaysbwDates(sDate_beg,sDate_end)
        nmo = nMonsbwDates(sDate_beg,sDate_end)
        !    nhr = nda*24
        if(nday.ne.nda) then
            write(*,*)"Error: nRow<>nday in 'sOUT_Day2Mon'"
        end if
    
        CALL sDate2YMD(sDate_beg,iyr0,imo0,ida0)
    
        select case (tstep)
            !        case (1) !!daily
            !            do i = 1,nda
            !                ibeg=(i-1)*24+1
            !                iend=i*24
            !                nbe = iend - ibeg + 1
            !                if(flag_avg.eq.1) then
            !                    dSIM_t(i,1) = fAVG2(nh,dSIM_h,ibeg,iend,const_FillValue)
            !!                    write(*,*)i,dSIM_t(i)
            !                else
            !                    dSIM_t(i,1) = dSIM_h(iend)
            !                end if
            !                dSIM_t(i,2) = fSTDDEV(nbe,dSIM_h(ibeg:iend),const_FillValue)
            !            end do
            case (2) !!monthly
                iyr = iyr0
                imo = imo0
                nda = 0
                do j=1,nmo
                    !                write(*,*)'iyr,imo = ',iyr,imo
                    nda_in_ym = nDaysofMon(iyr,imo)
                    ibeg = nda+1
                    iend = nda + nda_in_ym
                    nbe = nda_in_ym
                    nda = nda + nda_in_ym
                    if(flag_avg.eq.1) then
                        dSIM_t(j,1) = fAVG2(nday,dSIM_d,ibeg,iend,const_FillValue)
                    else
                        dSIM_t(j,1) = dSIM_d(iend)
                    end if
                    dSIM_t(j,2) = fSTDDEV(nbe,dSIM_d(ibeg:iend),const_FillValue)
                    imo = imo + 1
                    if(imo.le.12) then
                        iyr = iyr
                    else
                        iyr = iyr+1
                        imo = 1
                    end if
                end do
            !        case(3) !!seasonal
            !
            !        case(4) !!yearly
            
            case default
        
        end select
    END !!subroutine sOUT_OPT

    !!-----------------------------------------------------------------
    SUBROUTINE sCOFI_PAR(nPAR, PAR_names, sFile_in,sFile_out, nSA)
        INTEGER,        intent(in)  :: nPAR
        CHARACTER(*),   intent(in)  :: PAR_names(nPAR)
        CHARACTER(*),   intent(in)  :: sFile_in, sFile_out
        INTEGER,        intent(out) :: nSA


        INTEGER iFpar0, iFpar, eof, id

        real(8) fObj0,fObj_cr(2)  !!upper and lower bound for COFI
        real(8) xx(nPAR)
        CHARACTER(len=10)sRead1
        CHARACTER(len=200)format100, format101
        CHARACTER(len=1000)sRead

        write(format101,*)"(a10,",nPar,"(a15))"
        write(format100,*)"(f10.4,",nPAR,"(f15.8))"
        iFpar0 = 301
        iFpar = 302
        open(unit = iFpar0, file = trim(sFile_in), status = 'old')
        open(unit = iFpar, file = trim(sFile_out), status = 'unknown')

        read(iFpar0, *)sRead,fObj_cr(1:2)  !!Critical Objective Function Value
        write(iFpar,'(A20,2f10.4)')sRead,fObj_cr(1:2)
        write(*,'(A20,2f10.4)')sRead,fObj_cr(1:2)
        read(iFpar0, '(2A10,A)')sRead1,sRead1,sRead      !!field names
        write(iFpar,format101)sRead1,PAR_names(1:nPAR)
        !! fOBJ            LF0             r0           fINP             VP
        nSA = 0  !!number of lines of PAR
        DO
            read(iFpar0, *, iostat = eof) id, fObj0,xx(1:nPAR)

            IF (eof < 0) THEN !end of file has reached
                EXIT
            ELSE IF (eof > 0) THEN !input error
                print*,">>>Skip this Line!"
            ELSE
                IF(fObj0.le.fObj_cr(1).and.fObj0.gt.fObj_cr(2)) then  !!fObj = rRead(1)
                    nSA = nSA+1
                    write(iFpar, format100)fObj0,xx
                !                ELSE
                !                    print*,">>>Skip this Line!"
                END IF
            END IF
        END DO
        close(iFpar0)
        close(iFpar)
    END !!SUBROUTINE sCOFI_PAR

    !!-----------------------------------------------------------------

    !!END !!SUBROUTINE sCOFI_PAR


    !!-----------------------------------------------------------------
    SUBROUTINE sSOBOL_VAR_OBJ0(sFile_t0,sFile_t,nRow_skip,nVAR,sDate_beg,sDate_end,tstep,var_names,fobj)
        !!Calculate objective function values for Sobol Sensitivity analysis
        !!sFile_t0: file name for data from parameter median/mean
        !!sFile_t: file name for data from a parameter sample
        !!nRow_skip: >=2, first nRow to be skipped: 1st-row: time period; 2nd-row: head; >=3rd-row: others, e.g., values at t=0
        !!nday: # of days
        !!nVAR: # of variables (columns) in datafile
        !!nh: # of hours
        !!dSIM_h(nh):hourly data
        !!sDate_beg: YYYYMMDD, beginning date
        !!tstep = 1(daily),2(monthly),3(seasonal),4(yearly)
        !!flag_avg = 1(average), 0(hourly data at the end of tstep)
        !!ARGUMENTS:
        INTEGER nRow_skip,nVAR,tstep !!flag_avg !!nh, nt,
        CHARACTER(len=*)sFile_t0,sFile_t
        CHARACTER(len=8) sDate_beg,sDate_end
        CHARACTER(len=3000)var_names
        REAL(8) fobj(nVAR)

        !!LOCAL VARIABLES:
        !    INTEGER iyr0, imo0, ida0, iyr, imo, iyear,imonth,iday
        !    INTEGER nda_in_ym
        INTEGER i,j
        INTEGER nda,nmo,nyr,nbe
        INTEGER ip1,ip2
        !    CHARACTER(LEN=10) sDateHr
        CHARACTER(len=8) sDate
        !    CHARACTER(len=6) sYM
        CHARACTER(len=3000)sRead1 !!,sRead2
        !    CHARACTER(len=200)format1
        REAL(8), ALLOCATABLE:: dSIM_t0(:,:)
        REAL(8), ALLOCATABLE:: dSIM_t(:,:) !!days in 1 month, at most = 31, hours in 1 month, at most =24*31
        !    REAL(8), DIMENSION(366,nVAR)::dSIM_h3 !!days in 1 year, at most =366, hours in 1 year, at most =366*24
        !    REAL(8), DIMENSION(nVAR)   ::dSIM_t
        !    dSIM_t0 = const_FillValue
        !    dSIM_t = const_FillValue
        !    dSIM_h3 = const_FillValue
        !    dSIM_t = const_FillValue

        ip1 = 901
        ip2 = 902

        !    write(format1,*)"(i10,",nVAR,"(e20.6))"
        !    if(tstep.eq.4) then !!yearly
        !        write(format1,*)"(I10,",nVAR,"(e20.6))"
        !    else
        !        write(format1,*)"(A10,",nVAR,"(e20.6))"
        !    end if
        !
        !    open(ip2,file=sFile_t,status='unknown')

        nda = nDaysbwDates(sDate_beg,sDate_end)
        nmo = nMonsbwDates(sDate_beg,sDate_end)
        nyr = nYearsbwDates(sDate_beg,sDate_end)
        !    nhr = nda*24
        !    if(nh.ne.nhr) then
        !        write(*,*)"Error: nRow<>nHour in 'sOUT_OPT'"
        !    end if
        !
        !    CALL sDate2YMD(sDate_beg,iyr0,imo0,ida0)
        open(ip1,file=sFile_t0,status='old')
        open(ip2,file=sFile_t,status='old')
        read(ip1,'(a)')sRead1      !1st line: time period
        read(ip2,'(a)')sRead1      !1st line: time period
        read(ip1,'(a10,a)')sRead1,var_names  !2nd line: head
        read(ip2,'(a)')sRead1  !2nd line: head
        !    if(tstep.eq.1) then
        !        write(ip2,'(a10,a)')"Day",sRead2
        !    elseif(tstep.eq.2) then
        !        write(ip2,'(a10,a)')"Mon",sRead2
        !    elseif(tstep.eq.4) then
        !        write(ip2,'(a10,a)')"Year",sRead2
        !    end if

        do i=1,nRow_skip-2
            read(ip1,'(a)')sRead1
            read(ip2,'(a)')sRead1
        end do

        select case (tstep)
            case (1) !!daily
                if(nda > 0) then
                    nbe = nda
                end if

            case (2) !!monthly
                if(nmo > 0) then
                    nbe = nmo
                end if !!(nmo>0)

            case(4) !!yearly
                if(nyr>0) then
                    nbe = nyr
                end if !!if(nyr > 0)

            case default

        end select

        if (nbe >0) then
            ALLOCATE(dSIM_t0(nbe,nVAR))
            ALLOCATE(dSIM_t(nbe,nVAR))
            do i = 1,nbe
                read(ip1,*)sDate,dSIM_t0(i,1:nVAR)
                read(ip2,*)sDate,dSIM_t(i,1:nVAR)
            end do

            do j = 1,nVAR
                fobj(j) = fMSE(nbe, dSIM_t0(:,j), dSIM_t(:,j), 0, const_FillValue)  !!fMSE_Normalize()
            end do
        else
            fobj(1:nVAR) = const_FillValue
        end if
        close(ip1)
        close(ip2)

        DEALLOCATE(dSIM_t0)
        DEALLOCATE(dSIM_t)

    END !!subroutine sSOBOL_VAR_OBJ0


    !!-----------------------------------------------------------------
    SUBROUTINE sSOBOL_VAR_OBJ(itype,xx, sPAR, sINI, sOUT, sFile_in,sFile_out, &
        nRow_skip, tstep,flag_avg, &
        nPAR, nVAR, nt,dSIM_t0,Sobol_obj)
        !!Calculate objective function values for Sobol Sensitivity analysis
        !!itype = 0: calculate and return daily VARiables (dSIM_t0)
        !!itype = 1: calculate and return daily VARiables, then calculate Sobol Objective function values (Sobol_obj)
        !!sFile_in: hourly variables data
        !!sFile_out: daily variables data
        !!nRow_skip: >=2, first nRow to be skipped: 1st-row: time period; 2nd-row: head; >=3rd-row: others, e.g., values at t=0
        !!nday: # of days
        !!nVAR: # of variables (columns) in datafile
        !!nh: # of hours
        !!dSIM_h(nh):hourly data
        !!sDate_beg: YYYYMMDD, beginning date
        !!tstep = 1(daily),2(monthly),3(seasonal),4(yearly)
        !!flag_avg = 1(average), 0(hourly data at the end of tstep)
        !!ARGUMENTS:
        TYPE(sMEND_PAR), intent(inout) :: sPAR
        TYPE(sMEND_INI), intent(inout) :: sINI
        TYPE(sMEND_OUT), intent(inout) :: sOUT

        REAL(8), intent(in) :: xx(nPAR)
        REAL(8), intent(out):: Sobol_obj(nVAR)

        INTEGER itype, nPAR, nVAR, nt
        INTEGER nRow_skip,tstep, flag_avg !!nh, nt,
        CHARACTER(len=*)sFile_in,sFile_out
        !    CHARACTER(len=8) sDate_beg,sDate_end

        INTEGER j
        !    CHARACTER(len=3000)var_names
        REAL(8) fobj
        REAL(8) dSIM_t0(nt,nVAR)
        REAL(8) dSIM_t(nt,nVAR)

        fObj = fMEND_OBJ(xx, sPAR, sINI, sOUT)
        !                write(*,*)"pid=",pid,fObj,sINI%iError
        CALL subMEND_Files_Close(sINI)

        if (sINI%iError < 0) then
            if(itype.eq.0) then
                dSIM_t0 = dabs(const_FillValue)
            else
                Sobol_obj = dabs(const_FillValue)
            end if
        else
            CALL sOUT_ALL_tscale(sFile_in,sFile_out,nRow_skip,nVAR,&
                sINI%sDate_beg_sim,sINI%sDate_end_sim,tstep,flag_avg)
            CALL system('gzip -f '//sFile_in)

            CALL sSOBOL_VAR_Read(dSIM_t,sFile_out,nRow_skip,nt,nVAR)
            if(itype.eq.0) then
                dSIM_t0 = dSIM_t
            else
                do j = 1,nVAR
                    Sobol_obj(j) = fMSE(nt, dSIM_t0(:,j), dSIM_t(:,j), 0, const_FillValue)  !!fMSE_Normalize()
                end do
            end if
        end if !!(sINI%iError < 0)
    END !!SUBROUTINE sSOBOL_VAR_OBJ
    !!-----------------------------------------------------------------
    SUBROUTINE sSOBOL_VAR_Read(dSIM_t,sFile_t,nRow_skip,nRow,nVAR)
        !!Read Output VARiables for Sobol Sensitivity analysis
        !!dSIM_t(nRow,nVAR): data read from sFilt_t
        !!sFile_t: file name for data from a parameter sample
        !!nRow_skip: >=2, first nRow to be skipped: 1st-row: time period; 2nd-row: head; >=3rd-row: others, e.g., values at t=0
        !!nday: # of days
        !!nVAR: # of variables (columns) in datafile
        !!nh: # of hours
        !!dSIM_h(nh):hourly data
        !!sDate_beg: YYYYMMDD, beginning date
        !!tstep = 1(daily),2(monthly),3(seasonal),4(yearly)
        !!var_names: variable names in the 1st line
        !!ARGUMENTS:
        REAL(8), intent(out)    :: dSIM_t(nRow,nVAR)
        INTEGER, intent(in)     :: nRow_skip,nRow,nVAR
        CHARACTER(len=*), intent(in)     :: sFile_t
        !    CHARACTER(len=3000), intent(out)     :: var_names

        !!LOCAL VARIABLES:
        INTEGER i
        INTEGER ip2
        CHARACTER(len=8) sDate
        CHARACTER(len=3000)sRead1

        ip2 = 902

        open(ip2,file=sFile_t,status='old')
        read(ip2,'(a)')sRead1      !1st line: time period
        read(ip2,'(a)')sRead1  !2nd line: head

        do i=1,nRow_skip-2
            read(ip2,'(a)')sRead1
        end do

        if (nRow >0) then
            do i = 1,nRow
                read(ip2,*)sDate,dSIM_t(i,1:nVAR)
            end do
        else
            dSIM_t(:,:) = const_FillValue
        end if

        close(ip2)

    END !!subroutine sSOBOL_VAR_Read

    !!-----------------------------------------------------------------
    SUBROUTINE sOUT_ALL_tscale(sFile_hour,sFile_t,nRow_skip,nVAR,sDate_beg,sDate_end,tstep,flag_avg)
        !!convert hourly data to any time step
        !!sFile_hour: file name with hourly data
        !!nRow_skip: >=2, first nRow to be skipped: 1st-row: time period; 2nd-row: head; >=3rd-row: others, e.g., values at t=0
        !!nday: # of days
        !!nVAR: # of variables (columns) in datafile
        !!nh: # of hours
        !!dSIM_h(nh):hourly data
        !!sDate_beg: YYYYMMDD, beginning date
        !!tstep = 1(daily),2(monthly),3(seasonal),4(yearly)
        !!flag_avg = 1(average), 0(hourly data at the end of tstep)
        !!ARGUMENTS:
        INTEGER nRow_skip,nVAR,tstep, flag_avg !!nh, nt,
        CHARACTER(len=*)sFile_hour,sFile_t
        CHARACTER(len=8) sDate_beg,sDate_end
        !    REAL(8) dSIM_h(nh)
        !    REAL(8) dSIM_t(nt,2)  !!mean & sd
    
        !!LOCAL VARIABLES:
        INTEGER iyr0, imo0, ida0, iyr, imo !!, iyear, imonth, iday
        INTEGER nda_in_ym
        INTEGER i,j
        INTEGER nda,nmo,nyr, ibeg, iend,nbe !!nhr
        INTEGER ip1,ip2
        CHARACTER(LEN=10) sDateHr
        CHARACTER(len=8) sDate
        CHARACTER(len=6) sYM
        CHARACTER(len=3000)sRead1,sRead2
        CHARACTER(len=200)format1
        REAL(8), DIMENSION(24,nVAR)::dSIM_h1
        REAL(8), DIMENSION(31,nVAR)::dSIM_h2 !!days in 1 month, at most = 31, hours in 1 month, at most =24*31
        REAL(8), DIMENSION(366,nVAR)::dSIM_h3 !!days in 1 year, at most =366, hours in 1 year, at most =366*24
        REAL(8), DIMENSION(nVAR)   ::dSIM_t
        dSIM_h1 = const_FillValue
        dSIM_h2 = const_FillValue
        dSIM_h3 = const_FillValue
        dSIM_t = const_FillValue
    
        ip1 = 901
        ip2 = 902

        !    write(format1,*)"(i10,",nVAR,"(e20.6))"
        if(tstep.eq.4) then !!yearly
            write(format1,*)"(I10,",nVAR,"(e20.6))"
        else
            write(format1,*)"(A10,",nVAR,"(e20.6))"
        end if
    
        !    write(*,*)'sFile_t=',sFile_t
        open(ip2,file=sFile_t,status='unknown')
    
        nda = nDaysbwDates(sDate_beg,sDate_end)
        nmo = nMonsbwDates(sDate_beg,sDate_end)
        nyr = nYearsbwDates(sDate_beg,sDate_end)
        !    nhr = nda*24
        !    if(nh.ne.nhr) then
        !        write(*,*)"Error: nRow<>nHour in 'sOUT_OPT'"
        !    end if
        !
        CALL sDate2YMD(sDate_beg,iyr0,imo0,ida0)
        open(ip1,file=sFile_hour,status='old')
        read(ip1,'(a)')sRead1      !1st line: time period
        write(ip2,'(a)')sRead1
        read(ip1,'(a10,a)')sRead1,sRead2  !2nd line: head
        if(tstep.eq.1) then
            write(ip2,'(a10,a)')"Day",sRead2
        elseif(tstep.eq.2) then
            write(ip2,'(a10,a)')"Mon",sRead2
        elseif(tstep.eq.4) then
            write(ip2,'(a10,a)')"Year",sRead2
        end if
    
        do i=1,nRow_skip-2
            read(ip1,'(a)')sRead1
            write(ip2,'(a)')sRead1
        end do
    
        select case (tstep)
            case (1) !!convert hourly to daily
                if(nda > 0) then
                    do i = 1,nda
                        ibeg = 1
                        iend = 24
                        nbe = iend - ibeg + 1
                        do j=1,24 !!24 hours in 1 day
                            read(ip1,*)sDateHr,dSIM_h1(j,1:nVAR)
                        end do
                        do j=1,nVAR
                            if(flag_avg.eq.1) then
                                dSIM_t(j) = fAVG2(iend,dSIM_h1(:,j),ibeg,iend,const_FillValue)
                            !                    write(*,*)i,dSIM_t(i)
                            else
                                dSIM_t(j) = dSIM_h1(iend,j)
                            end if
                        end do
                        CALL sDate_After(i,sDate_beg,sDate)
                        write(ip2,format1)sDate,dSIM_t
                    end do
                end if !! nda > 0
            case (2) !!convert daily to monthly
                if(nmo > 0) then
                    iyr = iyr0
                    imo = imo0
                    nda = 0
                    do i=1,nmo
                        nda_in_ym = nDaysofMon(iyr,imo)
                        !                write(*,*)'iyr,imo,nday = ',iyr,imo,nda_in_ym
                        ibeg = 1
                        !                    iend = nda_in_ym*24
                        iend = nda_in_ym
                        do j = ibeg,iend
                            read(ip1,*)sDate,dSIM_h2(j,1:nVAR)
                        end do
                        do j=1,nVAR
                            if(flag_avg.eq.1) then
                                dSIM_t(j) = fAVG2(iend,dSIM_h2(:,j),ibeg,iend,const_FillValue)
                            else
                                dSIM_t(j) = dSIM_h2(iend,j)
                            end if
                        end do
                        imo = imo + 1
                        if(imo.le.12) then
                            iyr = iyr
                        else
                            iyr = iyr+1
                            imo = 1
                        end if
                        CALL sYM_After(i,sDate_beg(1:6),sYM)
                        write(ip2,format1)sYM,dSIM_t
                    end do
                end if !!(nmo>0)
            !        case(3) !!seasonal
            !
            case(4) !!convert daily to yearly
                if(nyr>0) then
                    do i=1,nyr
                        iyr = iyr0 + i -1
                        ibeg = 1
                        if(i.eq.1) then
                            call sYMD2Date(iyr, 12, 31, sDate)
                            iend = nDaysbwDates(sDate_beg, sDate)
                        else if(i.eq.nyr) then
                            call sYMD2Date(iyr, 1, 1, sDate)
                            iend = nDaysbwDates(sDate, sDate_end)
                        else !! 1<i<nyr
                            iend = nDaysofYear(iyr)
                        end if
                    
                        do j = ibeg,iend
                            read(ip1,*)sDate,dSIM_h3(j,1:nVAR)
                        end do
                    
                        do j=1,nVAR
                            if(flag_avg.eq.1) then
                                dSIM_t(j) = fAVG2(iend,dSIM_h3(:,j),ibeg,iend,const_FillValue)
                            else
                                dSIM_t(j) = dSIM_h3(iend,j)
                            end if
                        end do
                        write(ip2,format1)iyr,dSIM_t
                    end do !!do i=1,nyr
                end if !!if(nyr > 0)
            
            case default
        
        end select
        close(ip1)
        close(ip2)
    END !!subroutine sOUT_ALL_tscale
    !!-----------------------------------------------------------------
    SUBROUTINE sOUT_tscale(sINI,sDate_beg,sDate_end)
        !!Convert OUTPUTS from HOURLY to DAILY & MONTHLY for all state variables & fluxes
        !!ARGUMENTS:
        !    CHARACTER(LEN = *)dirout
        TYPE(sMEND_INI), intent(in) :: sINI
        CHARACTER(LEN = 8), intent(in) :: sDate_beg,sDate_end
    
        !!LOCAL VARIABLES:
        CHARACTER(LEN = 200) sFile_inp, sFile_out_day, sFile_out_mon, sFile_out_year
        INTEGER nRow_skip, nVAR, tstep,flag_avg, nstr
        CHARACTER(len=8) file_day, file_mon
        CHARACTER(len=9) file_year
    
        file_day = "day.out"
        file_mon = "mon.out"
        file_year = "year.out"

        print*,""
        print*,">>>Convert OUTPUTs from Hourly to Daily-Monthly-Yearly: BEG"
    
        print*,">>>[1] STATE VARIABLEs:"
        sFile_inp = sINI%sFile_VAR_hour
        nstr = len(trim(sFile_inp)) - 8
        sFile_out_day = sFile_inp(1:nstr)//file_day
        sFile_out_mon = sFile_inp(1:nstr)//file_mon
        sFile_out_year = sFile_inp(1:nstr)//file_year

        !    nRow_skip=3; nVAR=const_nPOOL*(const_nISO+1); tstep=1; flag_avg=1
        nRow_skip=3; nVAR=const_nPOOL*3 + const_nPOOL_MN; tstep=1; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_inp,sFile_out_day,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
        CALL system('gzip -f '//sFile_inp)
    
        nRow_skip=3; nVAR=const_nPOOL*3 + const_nPOOL_MN; tstep=2; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_mon,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        nRow_skip=3; nVAR=const_nPOOL*3 + const_nPOOL_MN; tstep=4; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_year,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        print*,">>>[2] FLUXes:"
        sFile_inp = sINI%sFile_FLX_hour
        nstr = len(trim(sFile_inp)) - 8
        sFile_out_day = sFile_inp(1:nstr)//file_day
        sFile_out_mon = sFile_inp(1:nstr)//file_mon
        sFile_out_year = sFile_inp(1:nstr)//file_year

        nRow_skip=2; nVAR=const_nFLUX*2 + const_nFLUX_MN; tstep=1; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_inp,sFile_out_day,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
        CALL system('gzip -f '//sFile_inp)
    
        nRow_skip=2; nVAR=const_nFLUX*2 + const_nFLUX_MN; tstep=2; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_mon,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        nRow_skip=2; nVAR=const_nFLUX*2 + const_nFLUX_MN; tstep=4; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_year,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        print*,">>>[3] PARAMETERs:"
        sFile_inp = sINI%sFile_PAR_hour
        nstr = len(trim(sFile_inp)) - 8
        sFile_out_day = sFile_inp(1:nstr)//file_day
        sFile_out_mon = sFile_inp(1:nstr)//file_mon
        sFile_out_year = sFile_inp(1:nstr)//file_year
        nRow_skip=2; nVAR=const_nPAR; tstep=1; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_inp,sFile_out_day,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
        CALL system('gzip -f '//sFile_inp)
    
        nRow_skip=2; nVAR=const_nPAR; tstep=2; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_mon,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
        !
        nRow_skip=2; nVAR=const_nPAR; tstep=4; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_year,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        print*,">>>[4] DERIVED RATEs:"
        sFile_inp = sINI%sFile_RATE_hour
        nstr = len(trim(sFile_inp)) - 8
        sFile_out_day = sFile_inp(1:nstr)//file_day
        sFile_out_mon = sFile_inp(1:nstr)//file_mon
        sFile_out_year = sFile_inp(1:nstr)//file_year
        nRow_skip=2; nVAR=const_nRATE; tstep=1; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_inp,sFile_out_day,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
        CALL system('gzip -f '//sFile_inp)
    
        nRow_skip=2; nVAR=const_nRATE; tstep=2; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_mon,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        nRow_skip=2; nVAR=const_nRATE; tstep=4; flag_avg=1
        CALL sOUT_ALL_tscale(sFile_out_day,sFile_out_year,nRow_skip,nVAR, sDate_beg, sDate_end,tstep,flag_avg)
    
        print*,">>>Convert OUTPUTs from Hourly to Daily-Monthly-Yearly: END"

    END !!subroutine sOUT_tscale

    !!-----------------------------------------------------------------
    SUBROUTINE subMEND_Files_Open(sINI)
        TYPE(sMEND_INI), intent(inout) :: sINI

        INTEGER i
        character(len=200)  :: sfilename_full
        !      character(len=3)  :: spid
        !
        !      CALL sInt2Str(sINI%pid,3,spid)

        sfilename_full = trim(sINI%dirout)//"MCMC.out"
        open(unit=sINI%iFout_mcmc,file=sfilename_full,status='unknown')

        sfilename_full = trim(sINI%dirout)//'SIM_obs.out'
        open(unit = sINI%iFout_SIM_obs, file = sfilename_full, status = 'unknown')
        write(sINI%iFout_SIM_obs,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_SIM_obs,'(2a5,a15,3a20)')"ID","VAR","Date","OBS_avg","SIM_avg","SIM_sd"

        sfilename_full = trim(sINI%dirout)//'SIM_day.out'
        open(unit = sINI%iFout_SIM_day, file = sfilename_full, status = 'unknown')  !!daily simulation output; see MOD_MEND::subMEND_RUN()
        write(sINI%iFout_SIM_day,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_SIM_day,'(a10,a50)')"Day","AVG & STDDEV for VAR[1:n]"

        sfilename_full = trim(sINI%dirout)//'SIM_mon.out'
        open(unit = sINI%iFout_SIM_mon, file = sfilename_full, status = 'unknown')  !!daily simulation output; see MOD_MEND::subMEND_RUN()
        write(sINI%iFout_SIM_mon,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_SIM_mon,'(a10,a50)')"Mon","AVG & STDDEV for VAR[1:n]"

        !      sINI%sFile_VAR_hour = trim(sINI%dirout)//spid//"_VAR_hour.out"
        open(unit = sINI%iFout_VAR_hour, file = trim(sINI%sFile_VAR_hour), status = 'unknown')
        write(sINI%iFout_VAR_hour,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_VAR_hour,'(a10,200a20)')"Hour",(trim(sINI%Name_POOL(i))//"_C",i=1,const_nPOOL), &
            (trim(sINI%Name_MNPOOL(i)),i=1,const_nPOOL_MN), &
            (trim(sINI%Name_POOL(i))//"_N",i=1,const_nPOOL), &
            (trim(sINI%Name_POOL(i))//"_CN",i=1,const_nPOOL)

        !      sINI%sFile_FLX_hour = trim(sINI%dirout)//"FLX_hour.out"
        open(unit = sINI%iFout_FLX_hour, file = trim(sINI%sFile_FLX_hour), status = 'unknown')
        write(sINI%iFout_FLX_hour,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_FLX_hour,'(a10,200a20)')"Hour",(trim(sINI%Name_FLUX(i))//"_C",i=1,const_nFLUX), &
            (trim(sINI%Name_MNFLUX(i)),i=1,const_nFLUX_MN), &
            (trim(sINI%Name_FLUX(i))//"_N",i=1,const_nFLUX)

        !      sINI%sFile_RATE_hour = trim(sINI%dirout)//"RATE_hour.out"
        open(unit = sINI%iFout_rate_hour, file = trim(sINI%sFile_RATE_hour), status = 'unknown')
        write(sINI%iFout_RATE_hour,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_RATE_hour,'(a10,100a20)')"Hour",(trim(sINI%Name_RATE(i)),i=1,const_nRATE)

        !      sINI%sFile_PAR_hour = trim(sINI%dirout)//"PAR_hour.out"
        open(unit = sINI%iFout_par_hour, file = trim(sINI%sFile_PAR_hour), status = 'unknown')
        write(sINI%iFout_PAR_hour,*)"Simulation_Period = ",sINI%sDate_beg_sim, " -- ",sINI%sDate_end_sim
        write(sINI%iFout_PAR_hour,'(a10,100a20)')"Hour",(trim(sINI%Name_PAR(i)),i=1,const_nPAR)

    END !!subMEND_Files_Open

    !!-----------------------------------------------------------------
    SUBROUTINE subMEND_Files_Close(sINI)
        TYPE(sMEND_INI), intent(in) :: sINI


        close(sINI%iFout_SIM_obs)
        close(sINI%iFout_SIM_day)
        close(sINI%iFout_SIM_mon)
        close(sINI%iFout_VAR_hour)
        close(sINI%iFout_FLX_hour)
        close(sINI%iFout_RATE_hour)
        close(sINI%iFout_PAR_hour)
        close(sINI%iFout_mcmc)

    END
    !!-----------------------------------------------------------------

    SUBROUTINE sINP_Read(nfile,sfilename,dirinp,ststep,is_total,nMon,nHour,rINP)
        !!Read inputs: STP, SWC, SIN
        !!ARGUMENTS:
        INTEGER,         intent(in)     :: nfile, nHour, nMon
        INTEGER,         intent(in)     :: is_total  !!=1: need to convert to hourly rate; =0: directly assign value
        CHARACTER(LEN=*),intent(in)     :: sfilename(nfile)
        CHARACTER(LEN=*),intent(in)     :: dirinp, ststep
        REAL(8),         intent(inout)  :: rINP(nHour)
    
        !!LOCAL VARIABLES:
        INTEGER i,j,k,lp
        INTEGER ndays, nmons, iyr,imo, eof
        REAL(8) rRead
        CHARACTER(len=50)sRead
        CHARACTER(len=200) sfilename_full
        CHARACTER(len=8) sDate_beg,sDate_end
    
        k = 0 !!hour
        if(trim(ststep).eq."hourly") then
            do i = 1,nfile
                sfilename_full = trim(dirinp)//trim(sfilename(i))
                open(101,file=sfilename_full,status='old')
                read(101,'(a)')sDate_beg
                read(101,'(a)')sDate_end
                ndays = nDaysbwDates(sDate_beg,sDate_end)
                do j=1,ndays*24
                    k = k + 1
                    read(101,*,iostat=eof)rRead
                    if(eof<0) exit
                    rINP(k) = rRead  !!input modify  original: max(0d0, rRead)
                end do
                close(101)
            end do
        elseif(trim(ststep).eq."daily") then
            do i = 1,nfile
                sfilename_full = trim(dirinp)//trim(sfilename(i))
                open(101,file=sfilename_full,status='old')
                read(101,'(a)')sDate_beg
                read(101,'(a)')sDate_end
                ndays = nDaysbwDates(sDate_beg,sDate_end)
                do j=1,ndays
                    read(101,*,iostat=eof)rRead
                    if(eof<0) exit
                    do lp = 1,24 !!24 hours in 1 day
                        k = k + 1
                        if(is_total.eq.1) then
                            rINP(k) = max(0d0,rRead)/DBLE(24) !!input modify
                        else
                            rINP(k) = rRead
                        end if
                    end do
                end do
                close(101)
            end do
        elseif(trim(ststep).eq."monthly") then !!only 1 file is allowed
            sfilename_full = trim(dirinp)//trim(sfilename(1))
            open(101,file=sfilename_full,status='old')
            read(101,'(a)')sRead !!head
            nmons = nMon !!nMonsbwDates(sINI%sDate_beg_all,sINI%sDate_end_all)
            do j=1,nmons
                read(101,*,iostat=eof)iyr,imo,rRead  !!SWC or SWP
                if(eof<0) exit
                ndays = nDaysofMon(iyr,imo)
                do lp = 1,ndays*24
                    k = k+1
                    if(is_total.eq.1) then
                        rINP(k) = max(0d0,rRead)/DBLE(ndays*24)
                    else
                        rINP(k) = rRead
                    end if
                end do
            end do
            close(101)
        end if
    
    END !!SUBROUTINE sINP_Read
!!-----------------------------------------------------------------
    SUBROUTINE subMEND_ERROR_MSG(error_msg, xx, sPAR, sINI, sOUT)
        !!ARGUMENTS
        TYPE(sMEND_PAR), intent(in)  :: sPAR
        TYPE(sMEND_INI), intent(in)  :: sINI
        TYPE(sMEND_OUT), intent(in)  :: sOUT
        REAL(8)        , intent(in)  :: xx(sINI%nPar)
        CHARACTER(len=*) , intent(in):: error_msg
    
        !!LOCAL VARIABLES
        TYPE(sMEND_INP) sINP
        sINP = sINI%sINP
    
        write(sINI%iFout_ini,'(/,a)')error_msg
        write(sINI%iFout_ini,'(46(1h-))')
        write(sINI%iFout_ini,'(/,10x,10a20)')"Balance_Check","delta_POOL","delta_FLUX","sOUT%POOL","sINP%POOL","TOTinp","TOTout"
        write(sINI%iFout_ini,'(a10,10e20.10)')"CPOOL:",sOUT%CPOOL%TM_err, &
            (sOUT%CPOOL%TM - sINP%CPOOL%TM), (sOUT%CFLUX%TOTinp - sOUT%CFLUX%TOTout), &
            sOUT%CPOOL%TM, sINP%CPOOL%TM, sOUT%CFLUX%TOTinp, sOUT%CFLUX%TOTout
                                       
        write(sINI%iFout_ini,'(a10,10e20.10)')"NPOOL:",sOUT%NPOOL%TM_err, &
            (sOUT%NPOOL%TM - sINP%NPOOL%TM), (sOUT%NFLUX%TOTinp - sOUT%NFLUX%TOTout), &
            sOUT%NPOOL%TM, sINP%NPOOL%TM, sOUT%NFLUX%TOTinp, sOUT%NFLUX%TOTout
                                       
        write(sINI%iFout_ini,'(/,a10,6x,100a20)')"NAME=",sINI%Name_PAR0
        write(sINI%iFout_ini,'(a10,100e20.10)')"PARxx=",xx
        write(sINI%iFout_ini,'(/,a10,6x,100a20)')"NAME=",sINI%Name_PAR
        write(sINI%iFout_ini,'(a10,100e20.10)')"PAR=",sPAR
        write(sINI%iFout_ini,'(/,a10,6x,100a20)')"NAME=",sINI%Name_POOL
        write(sINI%iFout_ini,'(a10,100e20.10)')"INP_CPOOL=",sINP%CPOOL
        write(sINI%iFout_ini,'(a10,100e20.10)')"OUT_CPOOL=",sOUT%CPOOL
        write(sINI%iFout_ini,'(a10,100e20.10)')"INP_NPOOL=",sINP%NPOOL
        write(sINI%iFout_ini,'(a10,100e20.10)')"OUT_NPOOL=",sOUT%NPOOL
        write(sINI%iFout_ini,'(/,a10,6x,100a20)')"NAME=",sINI%Name_MNPOOL
        write(sINI%iFout_ini,'(a10,100e20.10)')"INP_MNPOOL=",sINP%MNPOOL
        write(sINI%iFout_ini,'(a10,100e20.10)')"OUT_MNPOOL=",sOUT%MNPOOL
        write(sINI%iFout_ini,'(/,a10,6x,100a20)')"NAME=",sINI%Name_FLUX
        write(sINI%iFout_ini,'(a10,100e20.10)')"CFLUX=",sOUT%CFLUX
        write(sINI%iFout_ini,'(a10,100e20.10)')"NFLUX=",sOUT%NFLUX
        write(sINI%iFout_ini,'(/,a10,6x,100a20)')"NAME=",sINI%Name_MNFLUX
        write(sINI%iFout_ini,'(a10,100e20.10)')"MNFLUX=",sOUT%MNFLUX
    !    close(sINI%iFout_ini)
    END !! SUBROUTINE subMEND_ERROR_MSG
    !!-----------------------------------------------------------------
    !! OUTPUT PROCESSING: END
    !!=================================================================

    !!---------------------------------------------------------
    SUBROUTINE TEST()
        !! TEST: BEGIN
        !        USE MOD_MEND, ONLY: fSWC2SWP,fSWP2SWC
        !    REAL(8), dimension(8) :: v = (/ 2,4,4,4,5,5,7,9 /)
        !    REAL(8) sd
        !    sd = fSTDDEV(6,v(2:7),const_FillValue)
        !    print *, "std dev = ", sd

        !    REAL(8) fSWC2SWP
        INTEGER i,j, ni, nj !!iRead(10)
        REAL(8) rRead(10)
        CHARACTER(len=20) sRead(10),units
        character(len=200):: sFile_inp,sFile_out
        !    REAL(8) fSWPsat1,fSWP_dec1
        REAL(8) SWCres,SWCsat,alpha,rn
        REAL(8) SWC,SWP
        !    fSWPsat1 = fSWPsat(20d0,30d0)
        !    fSWP_dec1 = fSWP_dec(-1d0,fSWPsat1)
    
        !    print*, fSWP_OPT(-dexp(3.5*dlog(10d0)))
        !    print*, fSWP_OPT(-dexp(0.0*dlog(10d0)))
        !    print*, fSWP_OPT(-dexp(-0.5*dlog(10d0)))
        !    print*, fSWP_OPT(-dexp(-1*dlog(10d0)))
    
        !    SWCres = 0.162603606
        !    SWCsat = 0.579564599
        !    alpha  = 0.021
        !    rn     = 1.5630346
    
        SWCres = 0.083
        SWCsat = 0.46
        alpha  = 0.025
        rn     = 1.31
    
        units = "perc"
        sFile_inp = "/Users/wg4/Dropbox (ORNL)/Model/MEND/userio/inp/SWC_mon_Harvard.dat"
        sFile_out = "/Users/wg4/Dropbox (ORNL)/Model/MEND/userio/inp/SWP_mon_Harvard.dat"
        ni = 264
        nj = 3
        open(unit=1,file=sFile_inp,status='unknown')
        open(unit=2,file=sFile_out,status='unknown')
        read(1,*)sRead(1:6)
        write(2,*)sRead(1:6)
        do i=1,ni
            read(1,*)sRead(1:3),rRead(1:3)
            do j=1,nj
                SWC = rRead(j)
                SWP = fSWC2SWP(SWC,SWCres,SWCsat,alpha,rn)
                rRead(nj+j) = SWP
            end do
            write(2,*)sRead(1:3),rRead((nj+1):(nj*2))
        end do
    
        close(1)
        close(2)
    
    !    write(*,*)SWC,SWP
    !    units = "MPa"
    !    SWC = fSWP2SWC(SWP,units,SWCres,SWCsat,alpha,rn)
    !    write(*,*)SWC,SWP

    !    open(unit=1,file = './userio/inp/SWC2009.txt',status='old')
    !    open(unit=2,file = './userio/inp/SWP2009.dat',status='unknown')
    !    !!head
    !    read(1,*) sRead(1:5)
    !    write(*,*)sRead(1:5)
    !    do i = 1, 3672
    !        read(1,*)sRead(1:4),SWC
    !        SWP = fSWC2SWP(SWC,units,SWCres,SWCsat,alpha,rn,-1d3)
    !!        write(*,*)SWC,SWP
    !        write(2,*),sRead(1:4),SWC,SWP
    !    end do
    !
    !    close(1)
    !    close(2)
    !! TEST: END
    !!---------------------------------------------------------
    END

!------------------------------------------------------------------

!REAL(8) function fMEND_OBJ0(xx, sPAR, sINI, sOUT)
!    USE STRUCT_MEND
!    TYPE(sMEND_PAR), intent(inout) :: sPAR
!    TYPE(sMEND_INI), intent(inOut) :: sINI
!    TYPE(sMEND_OUT) sOUT
!    TYPE(sMEND_INP) sINP
!    REAL(8) sum1, fNSE !function
!    REAL(8) xx(sPAR % nPar)
!    INTEGER nObj
!
!    sPAR % VdPOM = (/xx(1), xx(2)/) ![mg POM/mg ENZP/h], maximum reaction rate for conversion of POM by ENZP
!    sPAR % KsPOM = (/xx(3), xx(4)/) ![mg POM/cm3], half-saturation constant for conversion of POM by ENZP
!    sPAR % rENZP = (/xx(5), xx(5)/) ![1/h],turnover rate of ENZP
!    sPAR % pENZP = xx(6) ![mg ENZP/mg MB/h], production rate of ENZP
!    sPAR % frPOM2DOM = xx(7) ![-], fraction of decomposed POM allocated to DOM
!    sPAR % frMB2DOM = xx(8) ![-], fraction of dead MB allocated to DOM
!    sPAR % Vg = xx(9) ![mg DOM/mg MB/h], maximum uptake rate of DOM by MB
!    sPAR % KsDOM = xx(10) ![mg DOM/cm3], half-saturation constant for uptake of DOM by MB
!    sPAR % Yg = xx(11) ![-], carbon use efficiency in uptake of DOM by MB
!    sPAR % Vm = xx(12) ![1/h], specific microbial maintenance rate
!    sPAR % rENZM = xx(13) ![1/h], turnover rate of ENZMAOC
!    sPAR % pENZM = xx(14) ![mg ENZM/mg MB/h], production rate of ENZMAOC
!    sPAR % VdMOM = xx(15) ![mg MOM/mg ENZMAOC/h], maximum reaction rate for conversion of MAOC by ENZMAOC
!    sPAR % KsMOM = xx(16) ![mg MOM/cm3], half-saturation constant for conversion of MAOC by ENZMAOC
!    sPAR % Qmax = xx(17) ![mg C/g soil], adsorption capacity
!    sPAR % Kba = xx(18) ![mg C/g soil/h], binding affinity
!    sPAR % Kdes = xx(19) ![mg DOM/h],desorption rate constant
!    sPAR % Kads = sPAR % Kdes * sPAR % Kba ![mg DOM/mg DOM/h], adsorption rate constant = Kba*Kdes
!
!
!    !     print*, sINI%nHour
!    CALL subMEND_RUN(xx, sPAR, sINI, sOUT)
!
!    nObj = 0
!    sum1 = 0d0
!    sum2 = 0d0
!    do i = 1, sINI % nObs_var
!        sINI % rNSE(i) = fNSE(sINI % nObs_time, sINI % dObs_comp(i,:), sINI % dSim_comp(i,:), const_FillValue)
!        !         print*, i, sINI%rNSE(i)
!        if (sINI % rNSE(i) .ne. const_FillValue) then
!            nObj = nObj + 1
!            sum1 = sum1 + sINI % rNSE(i) * sINI % rNSE_weight(i)
!            sum2 = sum2 + sINI % rNSE_weight(i)
!        end if
!    end do
!
!    fMEND_OBJ = 1.0 - sum1/sum2 !sINI%nObs_var  !Minimization
!
!end function fMEND_OBJ0

!end module TMEND           
END MODULE MOD_MEND
