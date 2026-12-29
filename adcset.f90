module adcset_mod
  use adcfnm_mod, only: adcfnm
  use adctip_mod, only: adctip
  use error_m, only: run_error, txt
  implicit none
  private
  public :: adcset

contains

SUBROUTINE ADCSET(KNUCZ)
!
!*************************************************************
!     SETUP BASIC ATOMIC STRUCTURE DATA FOR CHOSEN ELEMENT
!     (SHELL POPULATIONS, ENERGIES, ETC.)
!*************************************************************
!
  use adc_m
  integer :: knucz
!
!
!
!
  NUCZ = KNUCZ
!
  CALL ADCAPN
!
  IF(LADEN /= 0 .AND. LADEN /= 1) CALL run_error('adcset','laden='//txt(laden)//' must be 0 or 1')
  IF(LADEN == 0) CALL ADCMAYR
  IF(LADEN == 1) CALL ADCMORE
!
  IF(LADTIP /= 0 .AND. LADTIP /= 1) &
    CALL run_error('adcset','ladtip='//txt(ladtip)//' must be 0 or 1')
  LTIPOK = 0
  IF(LADTIP == 1) CALL ADCTIP(LTIPOK)
!
  CALL ADCFNM
!
  RETURN
end subroutine adcset

SUBROUTINE ADCAPN
!
!
!******************************************************************
!     INPUT : NUCZ
!     OUTPUT : NSPC, APN, AQN, NVALNC
!
!     ASSIGN THE NUMBER OF ELECTRONS PER SHELL FOR EACH
!     IONIC SPECIES.  APN(JQ,JN) = NUMBER OF ELECTRONS IN
!     SHELL JN FOR SPECIES WITH CHARGE JQ-1, WHILE AQN(JQ,JN) =
!     (2.*JN**2 - APN(JQ,JN))/(2.*JN**2) IS THE FRACTIONAL VACANCY.
!     THE SHELLS ARE FILLED IN SIMPLE CONSECUTIVE ASCENDING ORDER.
!     ALSO, THE PRINCIPAL QUANTUM NUMBER OF THE HIGHEST
!     OCCUPIED ('VALENCE') SHELL FOR EACH SPECIES IS STORED
!     IN NVALNC(JQ).
!
!     NOTE:  FOR THE FULLY IONIZED SPECIES NVALNC IS DEFAULTED TO 1.
!     ALSO: NSPC = NUCZ + 1 IS SET BY THIS ROUTINE
!********************************************************************
!
  use adc_m
  integer :: icount, ifull, ishell, jn, jq
!
!
!     SET MAXIMUM SPECIES INDEX NSPC = NUCZ + 1
!
  NSPC = NUCZ +1
!
  DO JQ = 1,NSPC
    ICOUNT = NUCZ-JQ+1
!
!
    DO JN = 1,10
      IFULL = 2*JN*JN
      ISHELL = MIN0 (ICOUNT,IFULL)
      ICOUNT = ICOUNT - ISHELL
      IF(ISHELL > 0) NVALNC(JQ) = JN
      APN(JQ,JN) = DBLE(ISHELL)
      AQN(JQ,JN) = DBLE(IFULL - ISHELL)/DBLE(IFULL)
!
!W    WRITE(10,900)JQ,JN,APN(JQ,JN),NVALNC(JQ)
!W  900 FORMAT(1X,'JQ =',I3,' JN =',I3,'  APN=',F4.0,'  NVALNC=',I3)
!
    end do
!
!
  end do
!
!
  NVALNC(NSPC) = 1
!
  RETURN
end subroutine adcapn

SUBROUTINE ADCMORE
!
!******************************************************************
!     INPUT : NUCZ, NSPC, APN, NVALNC
!     OUTPUT : EN, EIN, ENM, QN
!
!     EXCITATION ENERGIES AND IONIZATION POTENTIALS ARE
!     TABULATED FOR ALL OCCUPIED SHELLS FOR EACH SPECIES.  ENERGIES
!     ARE IN KEV, JQ = SPECIES INDEX = IONIC CHARGE + 1, AND
!     JN = SHELL INDEX.
!
!     USES THE R. MORE REVISED SHIELDING CONSTANTS (AND NEW
!     CALCULATION PROCEDURE) IN LIEU OF THE ORIGINAL 'XSNQ'
!     TREATMENT BASED ON THE H. MAYER SHIELDING CONSTANTS.
!     (ORIGINAL TREATMENT, REFS. 1-4; PRESENT TREATMENT, REF. 5).
!     CERTAIN ASPECTS OF THE FORMALISM (E.G. QN AND EN ARRAYS) ARE
!     'HISTORICAL' IN NATURE.
!
!
!          SIGMA(JN,JM)   R. MORE SHIELDING CONSTANTS
!
!          QN(JQ,JN)      EFFECTIVE NUCLEAR CHARGE AT SHELL JN
!                         CONSIDERING ALL ELECTRONS IN THE GROUND STATE
!                         ION, NOW COMPUTED FROM ZSEN (RATHER THAN
!                         THAN VICE-VERSA).  THIS IS *NOT* THE
!                         SAME AS QN IN MORE'S NOTATION, WHICH
!                         IS THE SHIELDED CHARGE DUE TO INNER
!                         SHIELDING ONLY.
!
!          EN(JQ,JN)      ENERGY LEVELS FOR RECOMBINATION OF THE
!                         GROUND STATE ION.
!
!          EIN(JQ,JN)     IONIZATION POTENTIAL FOR ELECTRON IN SHELL
!                         JN CALCULATED FROM THE DIFFERENCE IN TOTAL
!                         ION ENERGIES WITH AND WITHOUT AN ELECTRON
!                         REMOVED FROM SHELL JN.
!
!          ENM(JQ,JN,JM)  EXCITATION ENERGY FROM SHELL JN UP TO SHELL
!                         JM CALULATED FROM THE DIFFERENCE IN
!                         THE TOTAL ION ENERGIES OF OF THE GROUND
!                         STATE AND EXCITED STATE ELECTRON POPULATIONS.
!
!          ZBETOT(JQ)     TOTAL BINDING ENERGY FOR EACH ION.
!
!
!     REFERENCES:
!
!     1) POST ET AL., PPPL-1352 (CORRECTED)
!     2) LOKKE AND GRASBERGER, LLL REPORT UCRL-52276 (CORRECTED)
!     3) H. MAYER, 'METHODS OF OPACITY CALCULATIONS', LOS ALAMOS
!        SCIENTIFIC  LABORATORY LA-647 (1947).
!     4) XSNQ LISTING
!     5) R. MORE 'ATOMIC PHYSICS IN INERTIAL CONFINEMENT FUSION -
!        PART I' LLL REPORT UCRL-84991 (1981) (TO APPEAR
!        IN 'APPLIED ATOMIC COLLISION PHYSICS', VOLUME II,
!        ACADEMIC PRESS)
!
!     NOTE: THERE ARE DISCREPANCIES BETWEEN THESE REFERENCES FOR A FEW
!           OF THE H. MAYER SHIELDING CONSTANT VALUES.
!**************************************************************************
!
  use adc_m
  use param_m, only: dp
  integer :: iexcit, ihole, iijm, iijn, ivalnc, jjq, jm, jn, jq
  real(dp) :: zbeex, zbeiz, zberec
!
  real(dp) :: ZSEN(10), ZBETOT(100), ZDUM(10)
!
!
!
!
!     MAIN SPECIES LOOP
!
  DO JQ = 1, NSPC
    JJQ = JQ
    IVALNC = NVALNC(JQ)
!
!     COMPUTE ZBETOT AND ZSEN
!
    IHOLE = 0
    IEXCIT = 0
    CALL ADCSHEN(JJQ, IHOLE, IEXCIT, ZSEN(1), ZBETOT(JJQ))
!
!     COMPUTE EIN, ENM, AND EN FROM DIFFERENCES IN TOTAL
!     ION ENERGIES (RATHER FROM ZSEN'S) IN ORDER TO AGREE
!     WITH RESULTS IN MORE'S FIGURE III-7.  COMPUTE
!     QN FROM THE ZSEN IN ORDER TO HAVE THE APPROPRIATE LIMITING
!     INTEGRAL CHARGES AT HIGH N SHELLS.
!
!     CLEAR ARRAYS
!
    DO JN = 1, 5
!
      EIN(JQ,JN) = 0.0
!
      DO JM = 1, 10
        ENM(JQ,JN,JM) = 0.0
      end do
    end do
!
!     SKIP FULLY STRIPPED STATE
!
    IF(JQ == NSPC) GO TO 60
!
    DO JN = 1, IVALNC
!
      IHOLE = JN
      IEXCIT = 0
      CALL ADCSHEN(JJQ, IHOLE, IEXCIT, ZDUM(1), ZBEIZ)
      EIN(JQ,JN) = ZBETOT(JQ) - ZBEIZ
!
      IIJM = IVALNC
      IF(JN == IVALNC .OR. AQN(JQ,IVALNC) == 0.0) IIJM = IIJM+1
!
      DO JM = IIJM, 10
        IHOLE = JN
        IEXCIT = JM
        CALL ADCSHEN(JJQ, IHOLE, IEXCIT, ZDUM(1), ZBEEX)
        ENM(JQ,JN,JM) = ZBETOT(JQ) - ZBEEX
      end do
    end do
!
!     CLEAR ARRAYS
!
60  DO JN = 1, 10
      EN(JQ,JN) = 0.0
      QN(JQ,JN) = 0.0
    end do
!
!     SKIP NEUTRAL STATE
!
    IF(JQ == 1) cycle
!
!     COMPUTE EN AND QN
!
    IIJN = IVALNC
    IF(AQN(JQ,IVALNC) == 0.0) IIJN = IVALNC+1
!
    DO JN = IIJN, 10
      IHOLE = 0
      IEXCIT = JN
      CALL ADCSHEN(JJQ, IHOLE, IEXCIT, ZDUM(1), ZBEREC)
      EN(JQ,JN) = ZBEREC - ZBETOT(JQ)
      QN(JQ,JN) = DBLE(JN) * DSQRT(ZSEN(JN)/0.0136)
    end do

  end do
!
  RETURN
end subroutine adcmore

SUBROUTINE ADCSHEN(KQ, KHOLE, KEXCIT, PSEN, PBETOT)
!
!*****************************************************************
!     INPUT: NUCZ, KQ, KHOLE, KEXCIT, APN
!     OUTPUT: PSEN(10), PBETOT
!
!     COMPUTE SHELL ENERGIES USING NEW SHIELDING CONSTANTS
!     AND METHOD DUE TO R. MORE (UCRL-84991).
!
!     NUCZ = ION NUCLEAR CHARGE
!     KQ = SPECIES INDEX = IONIC CHARGE + 1
!     KHOLE, KEXCIT = ELECTRON REMOVED FROM SHELL KHOLE AND/OR
!                     ADDED (EXCITED) TO SHELL KEXCIT BEFORE
!                     ENERGIES ARE COMPUTED (KHOLE = 0 NO ELECTRON
!                     REMOVED, KEXCIT = 0 NO ELECTRON ADDED)
!     APN(100,10) = ARRAY OF SHELL POPULATIONS
!     PSEN = OUTPUT ARRAY OF SHELL ENERGIES (KEV) (DEFINED POSITIVE)
!     PBETOT = OUTPUT TOTAL ION ENERGY (DEFINED POSITIVE)
!********************************************************************
!
  use adc_m
  use param_m, only: dp
  integer :: kq, khole, kexcit
  real(dp) :: pbetot
  integer :: jm, jn, jnm1, jnp1
!
  real(dp) :: PSEN(10), ZAPN(10), ZQ(10), ZEN0(10)
!
!
  real(dp), save :: SIGMOR(10,10)
!
  DATA ((SIGMOR(JN,JM),JN=1,10),JM=1,10)/ &
    0.3125, 0.9380, 0.9840, 0.9954, 0.9970, &
    0.9970, 0.9990, 0.9999, 0.9999, 0.9999, &
    0.2345, 0.6038, 0.9040, 0.9722, 0.9979, &
    0.9880, 0.9900, 0.9990, 0.9990, 0.9999, &
    0.1093, 0.4018, 0.6800, 0.9155, 0.9796, &
    0.9820, 0.9860, 0.9900, 0.9920, 0.9999, &
    0.0622, 0.2430, 0.5150, 0.7100, 0.9200, &
    0.9600, 0.9750, 0.9830, 0.9860, 0.9900, &
    0.0399, 0.1597, 0.3527, 0.5888, 0.7320, &
    0.8300, 0.9000, 0.9500, 0.9700, 0.9800, &
    0.0277, 0.1098, 0.2455, 0.4267, 0.5764, &
    0.7248, 0.8300, 0.9000, 0.9500, 0.9700, &
    0.0204, 0.0808, 0.1811, 0.3184, 0.4592, &
    0.6098, 0.7374, 0.8300, 0.9000, 0.9500, &
    0.0156, 0.0624, 0.1392, 0.2457, 0.3711, &
    0.5062, 0.6355, 0.7441, 0.8300, 0.9000, &
    0.0123, 0.0493, 0.1102, 0.1948, 0.2994, &
    0.4222, 0.5444, 0.6558, 0.7553, 0.8300, 0.0100, 0.0400, &
    0.0900, 0.1584, 0.2450, 0.3492, 0.4655, 0.5760, 0.6723, 0.7612/
!
  DO JN = 1, 10
    ZAPN(JN) = APN(KQ,JN)
  end do

!
!     REMOVE ELECTRON FROM SHELL KHOLE
!
  IF(KHOLE > 0)then
  !YuP[2020-11-16] Fixed BUG: was using ZAPN(KHOLE) when KHOLE=0
    if(ZAPN(KHOLE) > 0.0)then
      ZAPN(KHOLE) = ZAPN(KHOLE) - 1.0
    endif
  endif
!
!     ADD ELECTRON TO SHELL KEXCIT
!
  IF(KEXCIT > 0) ZAPN(KEXCIT) = ZAPN(KEXCIT) + 1.0
!
!     COMPUTE NUCLEAR CHARGE AS SHIELDED BY INNER ELECTRONS ONLY
!
  DO JN = 1, 10
!
    ZQ(JN) = DBLE(NUCZ) - 0.5 * SIGMOR(JN,JN) * ZAPN(JN)
!
    IF(JN == 1) cycle
    JNM1 = JN - 1
!
    DO JM = 1, JNM1
      ZQ(JN) = ZQ(JN) - SIGMOR(JN,JM) * ZAPN(JM)
    end do
  end do
!
!     COMPUTE POTENTIAL DUE TO OUTER ELECTRONS
!
  DO JN = 1, 10
    ZEN0(JN) = 0.0136 * SIGMOR(JN,JN) * ZAPN(JN) &
               * ZQ(JN) / (DBLE(JN)**2)
!
    IF(JN == 10) cycle
    JNP1 = JN + 1
!
    DO JM = JNP1, 10
      ZEN0(JN) = ZEN0(JN) + 0.0272 * ZAPN(JM) * SIGMOR(JM,JN) &
                            * ZQ(JM) / (DBLE(JM)**2)
    end do
!
  end do
!
!     COMPUTE FINAL SHELL ENERGIES AND TOTAL ION BINDING ENERGY,
!     BOTH DEFINED POSITIVE.
!
  PBETOT = 0.0
!
  DO JN = 1, 10
    PSEN(JN) = 0.0136 * ((ZQ(JN)/DBLE(JN))**2) - ZEN0(JN)
    PBETOT = PBETOT + 0.0136 * ZAPN(JN) * ((ZQ(JN)/DBLE(JN))**2)
  end do
!
  RETURN
end subroutine adcshen

SUBROUTINE ADCMAYR
!
!*********************************************************************
!     INPUT : NUCZ, NSPC, APN
!     OUTPUT : SIGMA, QN, EN, EIN, ENM
!
!     COMPUTES ENERGY LEVELS FOR THE GROUND STATE IONIC SPECIES
!     AND FOR SPECIES WITH SINGLE INNER ELECTRON VACANCIES.
!     EXCITATION ENERGIES AND IONIZATION POTENTIALS ARE THUS
!     TABULATED FOR ALL OCCUPIED SHELLS FOR EACH SPECIES.  ENERGIES
!     ARE IN KEV, JQ = SPECIES INDEX = IONIC CHARGE + 1, AND
!     JN = SHELL INDEX.
!
!     FOR EACH CONFIGURATION AND SHELL OF INTEREST, THE EFFECTIVE
!     NUCLEAR CHARGE IS CALCULATED USING THE H. MAYER SHIELDING
!     CONSTANTS.  THE ENERGY LEVELS ARE THEN FOUND USING THIS EFFECTIVE
!     CHARGE IN THE PAULI APPROXIMATION TO THE DIRAC ENERGY LEVEL
!     FORMULA.  THE SHELL ENERGY IS TAKEN AS THE MEAN OF THE LOWEST
!     AND HIGHEST SUBSHELL ENERGIES FOR THAT N.
!
!
!          SIGMA(JN,JM)   H. MAYER SHIELDING CONSTANTS
!
!          QN(JQ,JN)      EFFECTIVE NUCLEAR CHARGE AT SHELL JN
!                         CONSIDERING ALL ELECTRONS IN THE GROUND STATE ION.
!
!          EN(JQ,JN)      ENERGY LEVELS FOR GROUND STATE ION
!                         (FORMERLY EQN(JQ,JN) IN PREVIOUS VERSIONS)
!
!          EIN(JQ,JN)     IONIZATION POTENTIAL FOR ELECTRON IN SHELL JN;
!                         USES SHIELDED CHARGE CALCULATED WITH ONE
!                         ELECTRON REMOVED FROM SHELL JN.
!
!          ENM(JQ,JN,JM)  EXCITATION ENERGY FROM SHELL JN UP TO SHELL JM;
!                         THE DIFFERENCE BETWEEN THE JN AND JM ENERGY LEVELS
!                         CALCULATED WITH THE JN SHELL ELECTRON REMOVED.
!
!
!
!     REFERENCES:
!
!     1) POST ET AL., PPPL-1352 (CORRECTED)
!     2) LOKKE AND GRASBERGER, LLL REPORT UCRL-52276 (CORRECTED)
!     3) H. MAYER, 'METHODS OF OPACITY CALCULATIONS', LOS ALAMOS
!        SCIENTIFIC  LABORATORY LA-647 (1947).
!     4) XSNQ LISTING
!
!     NOTE: THERE ARE DISCREPANCIES BETWEEN THESE REFERENCES FOR A FEW
!           SHIELDING CONSTANT VALUES.
!******************************************************************************
!
  use adc_m
  use param_m, only: dp
  integer :: iijm, im, in, ivalnc, jm, jn, jq
  real(dp) :: zjn, zqn, zqnm, zqnn
!
  real(dp) :: ZSIGMA(10,10)
!
!
!
  real(dp), save :: SIGMAY(10,10)
!
!
  DATA ((SIGMAY(JN,JM),JN=1,10),JM=1,10)/ &
    .625,.938,.981,.987,.994,.997,.999,1.00,1.00,1.00, &
    .235,.690,.893,.940,.970,.984,.990,.993,.995,1.00, &
    .109,.397,.702,.850,.920,.955,.970,.980,.990,1.00, &
    .0617,.235,.478,.705,.830,.900,.950,.970,.980,.990, &
    .0398,.155,.331,.531,.720,.830,.900,.950,.970,.980, &
    .0277,.109,.239,.400,.580,.735,.830,.900,.950,.970, &
    .0204,.0808,.178,.310,.459,.610,.745,.830,.900,.950, &
    .0156,.0625,.138,.243,.371,.506,.635,.750,.830,.900, &
    .0123,.0494,.111,.194,.299,.431,.544,.656,.760,.830, &
    .010,.040,.090,.158,.245,.353,.460,.576,.670,.765/
!
!
!
!     START MAIN SPECIES LOOP
!
!
  DO JQ = 1 , NSPC
!
    IVALNC = NVALNC(JQ)
!
!
!     COMPUTE QN AND EN
!
    DO JN = 1 , 10
      ZJN = DBLE(JN)
!
      ZQN = DBLE(NUCZ)
!
      DO JM = 1 , IVALNC
        ZQN = ZQN - SIGMAY(JN,JM) * APN(JQ,JM)
      end do
!
      ZQN = ZQN + APN(JQ,JN) * SIGMAY(JN,JN) / (2. * ZJN**2)
!
      QN(JQ,JN) = ZQN
      IN = JN
      EN(JQ,JN) = ADCPALI(ZQN,IN)
    end do
!
!
!     CLEAR ARRAYS THEN COMPUTE EIN AND ENM
!
!
    DO JN = 1 , 5
      EIN(JQ,JN) = 0.
      DO JM = 1 , 10
        ENM(JQ,JN,JM) = 0.
      end do
    end do
!
!     SKIP IONIZATION AND EXCITATION ENERGIES FOR FULLY STRIPPED ION
!
    IF(JQ == NSPC) cycle
!
!
    DO JN = 1 , IVALNC
      ZJN = DBLE(JN)
!
!     COMPUTE ZQNN = EFFECTIVE CHARGE AT SHELL JN WITH ONE ELECTRON
!     REMOVED FROM SHELL JN.
!
      ZQNN = QN(JQ,JN) + SIGMAY(JN,JN) * (1. - 1./(2.*ZJN**2))
!
!     EIN(JQ,JN) = IONIZATION POTENTIAL FOR SHELL JN
!
      IN = JN
      EIN(JQ,JN) = ADCPALI(ZQNN,IN)
!
!     COMPUTE ENM(JQ,JN,JM) FROM ZQNM, EFFECTIVE CHARGE AT SHELL
!     JM WITH ONE ELECTRON REMOVED FROM SHELL JN.
!
      IIJM = IVALNC
      IF(JN == IVALNC .OR. &
               AQN(JQ,IVALNC) == 0.) IIJM = IVALNC + 1
!
      DO JM = IIJM , 10
!
        ZQNM = QN(JQ,JM) + SIGMAY(JM,JN)
!
        IM = JM
        ENM(JQ,JN,JM) = EIN(JQ,JN) - ADCPALI(ZQNM,IM)
!
      end do
!
!
    end do
!
!
  end do
!
!
  RETURN
end subroutine adcmayr

real(dp) FUNCTION ADCPALI(PQ,KN)
!
!******************************************************************
!     EVALUATE THE PAULI APPROXIMATION TO THE
!     THE DIRAC ENERGY LEVEL EQUATION, TAKING THE MEAN OF THE
!     LOWEST AND HIGHEST SUBSHELL ENERGIES TO BE THE SHELL ENERGY.
!     ADPALI(PQ,KN) IS IN KEV,  PQ IS THE EFFECTIVE NUCLEAR
!     CHARGE (IN UNITS OF ELECTRONIC CHARGE) AND KN IS THE PRINCIPAL
!     QUANTUM NUMBER.
!*******************************************************************
!
  use param_m, only: dp
  integer :: kn
  real(dp) :: pq
  real(dp) :: zalpha, zkn
!
  ZALPHA = .007298d0
!
!
  ZKN = DBLE(KN)
!
  ADCPALI = .0136 * ( (PQ / ZKN)**2 ) * &
       (1.d0 + ((ZALPHA*PQ)**2) * (0.5d0 - 1.d0/(4.d0*ZKN)) / ZKN)
  !YuP[2019-10-11] corrected bug: ADPALI --> ADCPALI
!
!
  RETURN
end function adcpali

end module adcset_mod
