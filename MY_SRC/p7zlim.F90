MODULE p7zlim
   !!======================================================================
   !!                         ***  MODULE p7zlim  ***
   !! TOP :   PISCES-QUOTA : Computes the various nutrient limitation terms
   !!                        of phytoplankton including explicit diazotroph
   !!======================================================================
   !! History :   1.0  !  2004     (O. Aumont) Original code
   !!             2.0  !  2007-12  (C. Ethe, G. Madec)  F90
   !!             3.4  !  2011-04  (O. Aumont, C. Ethe) Limitation for iron modelled in quota 
   !!             3.6  !  2015-05  (O. Aumont) PISCES quota
   !!----------------------------------------------------------------------
   !!   p7z_lim        :   Compute the nutrients limitation terms 
   !!   p7z_lim_init   :   Read the namelist 
   !!----------------------------------------------------------------------
   USE oce_trc         ! Shared ocean-passive tracers variables
   USE trc             ! Tracers defined
   USE p4zlim          ! Nutrient limitation 
   USE sms_pisces      ! PISCES variables
   USE iom             !  I/O manager

   IMPLICIT NONE
   PRIVATE

   PUBLIC p7z_lim           ! called in p4zbio.F90  
   PUBLIC p7z_lim_init      ! called in trcsms_pisces.F90 
   PUBLIC p7z_lim_alloc     ! called in trcini_pisces.F90

   !! * Shared module variables
   REAL(wp), PUBLIC ::  concpno3    !:  NO3 half saturation for picophyto  
   REAL(wp), PUBLIC ::  concpnh4    !:  NH4 half saturation for picophyto
   REAL(wp), PUBLIC ::  concnpo4    !:  PO4 half saturation for nanophyto
   REAL(wp), PUBLIC ::  concppo4    !:  PO4 half saturation for picophyto
   REAL(wp), PUBLIC ::  concdpo4    !:  PO4 half saturation for diatoms
   REAL(wp), PUBLIC ::  concpfer    !:  Iron half saturation for picophyto
   REAL(wp), PUBLIC ::  concbpo4    !:  PO4 half saturation for bacteria
   REAL(wp), PUBLIC ::  xsizepic    !:  Minimum size criteria for picophyto
   REAL(wp), PUBLIC ::  xsizerp     !:  Size ratio for picophytoplankton
   REAL(wp), PUBLIC ::  qfnopt      !:  optimal Fe quota for nanophyto
   REAL(wp), PUBLIC ::  qfpopt      !:  optimal Fe quota for picophyto
   REAL(wp), PUBLIC ::  qfdopt      !:  optimal Fe quota for diatoms
   REAL(wp), PUBLIC ::  qnnmin      !:  minimum N  quota for nanophyto
   REAL(wp), PUBLIC ::  qnnmax      !:  maximum N quota for nanophyto
   REAL(wp), PUBLIC ::  qpnmin      !:  minimum P quota for nanophyto
   REAL(wp), PUBLIC ::  qpnmax      !:  maximum P quota for nanophyto
   REAL(wp), PUBLIC ::  qnpmin      !:  minimum N quota for nanophyto
   REAL(wp), PUBLIC ::  qnpmax      !:  maximum N quota for nanophyto
   REAL(wp), PUBLIC ::  qppmin      !:  minimum P quota for nanophyto
   REAL(wp), PUBLIC ::  qppmax      !:  maximum P quota for nanophyto
   REAL(wp), PUBLIC ::  qndmin      !:  minimum N quota for diatoms
   REAL(wp), PUBLIC ::  qndmax      !:  maximum N quota for diatoms
   REAL(wp), PUBLIC ::  qpdmin      !:  minimum P quota for diatoms
   REAL(wp), PUBLIC ::  qpdmax      !:  maximum P quota for diatoms
   REAL(wp), PUBLIC ::  qfnmax      !:  maximum Fe quota for nanophyto
   REAL(wp), PUBLIC ::  qfpmax      !:  maximum Fe quota for picophyto
   REAL(wp), PUBLIC ::  qfdmax      !:  maximum Fe quota for diatoms
   REAL(wp), PUBLIC ::  xpsinh4     !:  respiration cost of NH4 assimilation
   REAL(wp), PUBLIC ::  xpsino3     !:  respiration cost of NO3 assimilation
   REAL(wp), PUBLIC ::  xpsiuptk    !:  Mean respiration cost

   ! Explicit Diazotrophy 
   REAL(wp), PUBLIC ::  concdzno3   !:  Nitrate half saturation for diazo
   REAL(wp), PUBLIC ::  concdznh4   !:  NH4 half saturation for diazo
   REAL(wp), PUBLIC ::  concdzpo4   !:  PO4 half saturation for diazo
   REAL(wp), PUBLIC ::  concdzfer   !:  Fe half saturation for diazo
   REAL(wp), PUBLIC ::  xsizedz     !:  Minimum size criteria for phyto
   REAL(wp), PUBLIC ::  xsizerdz    !:  size ratio of diazotrophs
   REAL(wp), PUBLIC ::  qfdzopt     !:  optimal Fe quota of diazotrophs 
   REAL(wp), PUBLIC ::  qndzmin     !:  Minimal N quota of diazotrophs
   REAL(wp), PUBLIC ::  qndzmax     !:  Maximal N quota of diazotrophs
   REAL(wp), PUBLIC ::  qpdzmin     !:  Minimal P quota of diazotrophs
   REAL(wp), PUBLIC ::  qpdzmax     !:  Maximal P quota of diazotrophs
   REAL(wp), PUBLIC ::  qfdzmax     !:  Maximal Fe quota of diazotrophs
   REAL(wp), PUBLIC ::  xpsinfix    !:  Cost of biosynthesis associated with Nfix
   REAL(wp), PUBLIC ::  Facul_lim   !:  Diazos Facultative sensitivity
   REAL(wp), PUBLIC ::  kustkaFe    !: Diazo Fe limitation based on kustka 2003
   REAL(wp), PUBLIC ::  maxFescale  !: MAximum Fe cost of nfix can be scaled
   REAL(wp), PUBLIC ::  maxPminscale!: Maximum Pmin scaling 
   LOGICAL , PUBLIC ::  ln_tiue     !: Boolean to activate temperature dependence on Fe cost of nfix (IUE)
   LOGICAL , PUBLIC ::  ln_tpue     !: Boolean to activate temperature dependence on QPmin for diazo (PUE)

   ! Southern Ocean Diatoms
   REAL(wp), PUBLIC ::  concdtno3    !:  NO3 half saturation for SO diatom
   REAL(wp), PUBLIC ::  concdtnh4    !:  NH4 half saturation for SO diatom   
   REAL(wp), PUBLIC ::  concdtpo4    !:  PO4 half saturation for SO diatom
   REAL(wp), PUBLIC ::  concdtfer    !:  Fe half saturation for SO diatom
   REAL(wp), PUBLIC ::  xsizedt2     !:  Minimum size criteria for SO diatom
   REAL(wp), PUBLIC ::  xsizerdt     !:  Size ratio for SO diatom
   REAL(wp), PUBLIC ::  qfdtopt      !:  optimal Fe quota of SO diatom 
   REAL(wp), PUBLIC ::  qndtmin      !:  Minimal N quota of SO diatom
   REAL(wp), PUBLIC ::  qndtmax      !:  Maximal N quota of SO diatom
   REAL(wp), PUBLIC ::  qpdtmin      !:  Minimal P quota of SO diatom
   REAL(wp), PUBLIC ::  qpdtmax      !:  Maximal P quota of SO diatom
   REAL(wp), PUBLIC ::  qfdtmax      !:  Maximal Fe quota of SO diatom
   REAL(wp), PUBLIC ::  PPRdt        !:  Proteorhodopsin affect of SO Diatoms
   REAL(wp), PUBLIC ::  kPPR        !:
   ! Light harvesting parameters
   REAL(wp), PUBLIC ::  FePSU_nano   !:  atoms Fe per PSU of nanophytoplankton
   REAL(wp), PUBLIC ::  ChlPSU_nano  !:  Chl per PSU of nanophytoplankton
   REAL(wp), PUBLIC ::  FePSU_pico   !:  atoms Fe per PSU of picophytoplankton
   REAL(wp), PUBLIC ::  ChlPSU_pico  !:  Chl per PSU of picophytoplankto
   REAL(wp), PUBLIC ::  FePSU_diat   !:  atoms Fe per PSU of diatoms
   REAL(wp), PUBLIC ::  ChlPSU_diat  !:  Chl per PSU of diatoms
   REAL(wp), PUBLIC ::  FePSU_diaz   !:  atoms Fe per PSU of diazotrophs
   REAL(wp), PUBLIC ::  ChlPSU_diaz  !:  Chl per PSU of diazotrops
   REAL(wp), PUBLIC ::  FePSU_dt2    !:  atoms Fe per PSU of SO diatoms
   REAL(wp), PUBLIC ::  ChlPSU_dt2   !:  Chl per PSU of SO diatoms
   REAL(wp), PUBLIC ::  photoinh     !:  Photoinhibition Constant
   ! Photosystem damage repair feedback
   REAL(wp), PUBLIC ::  damageswitch   !:  Photodamage of SO diatoms switch
   REAL(wp), PUBLIC ::  repairswitch   !:  Repair of Photosystem of SO diatoms switch
   REAL(wp), PUBLIC ::  repaircost   !:  Energetic cost of repair (Raven 2011)
   ! Fe cost of Respiration from Raven (1988) 
   REAL(wp), PUBLIC :: Raven_FeResp    !: Fe investment required for respiration mol Fe mol C s-1

   !!*  Allometric variations of the quotas
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqnnmin    !: Minimum N quota of nanophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqnnmax    !: Maximum N quota of nanophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpnmin    !: Minimum P quota of nanophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpnmax    !: Maximum P quota of picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqnpmin    !: Minimum N quota of picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqnpmax    !: Maximum N quota of picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqppmin    !: Minimum P quota of picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqppmax    !: Maximum P quota of picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqndmin    !: Minimum N quota of diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqndmax    !: Maximum N quota of diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpdmin    !: Minimum P quota of diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpdmax    !: Maximum P quota of diatoms
   ! Diazotrophy
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqndzmin   !: Minimum N quota of diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqndzmax   !: Maximum N quota of diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpdzmin   !: Minimum P quota of diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpdzmax   !: Maximum P quota of diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   qfemindz   !: QFe min of diazotrophs
   ! Southern Ocean Diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqndtmin    !: Minimum N quota of SO diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqndtmax    !: Maximum N quota of SO diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpdtmin    !: Minimum P quota of SO diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   xqpdtmax    !: Maximum P quota of SO diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE,   DIMENSION(:,:,:)  ::   qfemindt    !: QFe min of SO diatoms

   !!* Phytoplankton nutrient limitation terms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xpicono3   !: Limitation of NO3 uptake by picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xpiconh4   !: Limitation of NH4 uptake by picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xpicopo4   !: Limitation of PO4 uptake by picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xnanodop   !: Limitation of DOP uptake by nanophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xpicodop   !: Limitation of DOP uptake by picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdiatdop   !: Limitation of DOP uptake by diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xpicofer   !: Limitation of Fe uptake by picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimpic    !: Limitation of picophyto PP by nutrients
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimpics   !: Limitation of picophyto PP by nutrients
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimphys   !: Limitation of nanophyto PP by nutrients
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdias   !: Limitation of diatoms PP by nutrients
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimpfe    !: Limitation of picophyto PP by Fe
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   fvnuptk    !: Maximum potential uptake rate of nanophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   fvpuptk    !: Maximum potential uptake rate of picophyto
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   fvduptk    !: Maximum potential uptake rate of diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xqfuncfecp !: 
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimnpn, xlimnpp, xlimnpd
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimsid     !: Diatoms actual limitation by Si

   !Diazotrophy
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdiazno3   !: Limitation of NO3 uptake by diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdiaznh4   !: Limitation of NH4 uptake by diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdiazpo4   !: Limitation of PO4 uptake by diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdiazdop   !: Limitation of DOP uptake by diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdiazfer   !: Limitation of Fe uptake by diazos
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdiaz   !: Limitation of diazo PP by C and N (P by proxy)
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdzfe   !: Limitation of diazo PP by Fe
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   fvdzuptk   !: 
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdzp    !: Limitation of diazo Nfix by P
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdiazo  !: Limitation of diazo PP by nutrients
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   qfenfixdz  !: Fe cost of nitrogen fixation
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimnpdz    !: Limitation of Nfix by N
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   Fe_scale_nfix !: Temp dependant Fe cost scaling
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   Pmin_scale_nfix !: Temp dependent QPmin scaling
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xqfuncfecdz !: 

   ! Southern Ocean Diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdt2no3   !: Limitation of NO3 uptake by SO diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdt2nh4   !: Limitation of NH4 uptake by SO diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdt2po4   !: Limitation of PO4 uptake by SO diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdt2dop   !: Limitation of DOP uptake by SO diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xdt2fer   !: Limitation of Fe uptake by SO diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdt2   !: Limitation of SO diatom PP by C and N (P by proxy)
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdtfe   !: Limitation of SO diatom PP by Fe
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   fvdtuptk   !: Maximum potential uptake rate of SO diatom
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdt2s   !: Limitation of SO diatom PP by nutrients
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimdtsi     !: SO diatoms limitation by Si
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xqfuncfecdt !: 
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimnpdt    !:
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   festress_dt    !:
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   PPRFe1    !:
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::   xlimsidt     !: SO diatoms actual limitation by Si
   ! Photoinhibition
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::  pinhn        !: Photoinhibition parameter of nanophytoplankton
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::  pinhp        !: Photoinhibition parameter of picophytoplankton
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::  pinhd        !: Photoinhibition parameter of diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::  pinhdz       !: Photoinhibition parameter of diazotrophs
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  ::  pinhdt       !: Photoinhibition parameter of SO diatoms

   ! Photodamage/repair terms SO Diatoms
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  :: photodamage
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  :: repair
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  :: damage
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  :: PS_allo_dt
   ! Coefficient for iron limitation following Flynn and Hipkin (1999)
   ! Coefficient for iron limitation following Flynn and Hipkin (1999)
   ! Fe cost of Photosynthesis
   REAL(wp) :: xcoef1_nano
   REAL(wp) :: xcoef1_pico
   REAL(wp) :: xcoef1_diat
   REAL(wp) :: xcoef1_diaz
   REAL(wp) :: xcoef1_dt2   
   ! Fe cost of Respiration
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: xcoef2_nano
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: xcoef2_pico
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: xcoef2_diat
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: xcoef2_diaz
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: xcoef2_dt2

   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: xcoef2_ppr

   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: FeResp_nano
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: FeResp_pico
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: FeResp_diat
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: FeResp_diaz
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: FeResp_dt2

   REAL(wp) ::  xcoef1   = 0.00167  / 55.85
   REAL(wp) ::  xcoef2   = 1.21E-5 * 14. / 55.85 / 7.625 * 0.5 * 1.5   
   REAL(wp) ::  xcoef3   = 1.15E-4 * 14. / 55.85 / 7.625 * 0.5 
   ! Diazotrophy 
   REAL(wp) ::  xcoef4   = 7.5E-4  * 14. / 55.85 / 7.625 * 0.5
   !! * Substitutions
#  include "do_loop_substitute.h90"
   !!----------------------------------------------------------------------
   !! NEMO/TOP 4.0 , NEMO Consortium (2018)
   !! $Id: p7zlim.F90 10070 2018-08-28 14:30:54Z nicolasmartin $ 
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!----------------------------------------------------------------------

CONTAINS

   SUBROUTINE p7z_lim( kt, knt, Kbb, Kmm )
      !!---------------------------------------------------------------------
      !!                     ***  ROUTINE p7z_lim  ***
      !!
      !! ** Purpose :   Compute the co-limitations by the various nutrients
      !!                for the various phytoplankton species. Quota based
      !!                approach. The quota model is derived from theoretical
      !!                models proposed by Pahlow and Oschlies (2009) and 
      !!                Flynn (2001). Various adaptations from several 
      !!                publications by these authors have been also adopted.
      !!                Explicit Diazotrophy and Southern Ocean Diatoms Added 
      !!
      !! ** Method  : Quota based approach. The quota model is derived from 
      !!              theoretical models by Pahlow and Oschlies (2009) and 
      !!              Flynn (2001). Various adaptations from several publications
      !!              by these authors have been also adopted.
      !!---------------------------------------------------------------------
      !
      INTEGER, INTENT(in)  :: kt, knt
      INTEGER, INTENT(in)  :: Kbb, Kmm  ! time level indices
      !
      INTEGER  ::   ji, jj, jk
      REAL(wp) ::   zlim1, zlim2, zlim3, zlim4, zno3, zferlim
      REAL(wp) ::   z1_trndia, z1_trnpic, z1_trnphy, ztem1, ztem2, zetot1
      REAL(wp) ::   zratio, zration, zratiof, znutlim, zfalim, zxpsiuptk
      REAL(wp) ::   zconc1d, zconc1dnh4, zconc0n, zconc0nnh4, zconc0npo4, zconc0dpo4
      REAL(wp) ::   zconc0p, zconc0pnh4, zconc0ppo4, zconcpfe, zconcnfe, zconcdfe
      REAL(wp) ::   fanano, fananop, fananof, fadiat, fadiatp, fadiatf
      REAL(wp) ::   fapico, fapicop, fapicof, zlimpo4, zlimdop
      REAL(wp) ::   zrpho, zrass, zcoef, zfuptk, zratchl, ztrn, ztrp
      REAL(wp) ::   zfvn, zfvp, zfvf, zsizen, zsizep, zsized, znanochl, zpicochl, zdiatchl
      REAL(wp) ::   zqfemn, zqfemp, zqfemd, zbactno3, zbactnh4, zbiron
      REAL(wp) ::   znutlimtot, zlimno3, zlimnh4, zlim1f, zsizetmp
      REAL(wp), DIMENSION(jpi,jpj,jpk) :: zrassn, zrassp, zrassd
      !! Explicit diazotroph PFT
      REAL(wp) ::   z1_trndiaz, zconc0dz, zconc0dznh4, zconc0dzpo4, zconcdzfe
      REAL(wp) ::   fadiaz, fadiazp, fadiazf, zsizedz, zdiazchl, zqfemdz, zratiop, qfenfix
      REAL(wp) ::   facul, IUE_scale, PUE_scale
      REAL(wp), DIMENSION(jpi,jpj,jpk) :: zrassdz
      !! southern ocean diatom
      REAL(wp) ::   z1_trndt2, zconc1dt, zconc1dtnh4, zconc0dtpo4, zconcdtfe
      REAL(wp) ::   fadt2, fadt2p, fadt2f, zsizedt2, zdt2chl, zqfemdt
      REAL(wp), DIMENSION(jpi,jpj,jpk) :: zrassdt2
      !!---------------------------------------------------------------------
      !
      IF( ln_timing )   CALL timing_start('p7z_lim')
      !
      zratchl = 6.0
      sizena(:,:,:) = 0.0  ;  sizepa(:,:,:) = 0.0  ;  sizeda(:,:,:) = 0.0
      logsizen(:,:,:) = LOG( sizen(:,:,:) )  ;  logsizep(:,:,:) = LOG(sizep(:,:,:) )
      logsized(:,:,:) = LOG( sized(:,:,:) )      
      ! ln_p6z
      sizedza(:,:,:) = 0.0 ; logsizedz(:,:,:) = LOG( sizedz(:,:,:) )
      ! ln_p7z
      sizedt2a(:,:,:) = 0.0 ; logsizedt2(:,:,:) =LOG( sizedt2(:,:,:) )
      !
      DO_3D( nn_hls, nn_hls, nn_hls, nn_hls, 1, jpkm1)
         ! Computation of the Chl/C ratio of each phytoplankton group
         ! -------------------------------------------------------
         z1_trnphy   = 1. / ( tr(ji,jj,jk,jpphy,Kbb) + rtrn )
         z1_trnpic   = 1. / ( tr(ji,jj,jk,jppic,Kbb) + rtrn )
         z1_trndia   = 1. / ( tr(ji,jj,jk,jpdia,Kbb) + rtrn )
         znanochl = tr(ji,jj,jk,jpnch,Kbb) * z1_trnphy
         zpicochl = tr(ji,jj,jk,jppch,Kbb) * z1_trnpic
         zdiatchl = tr(ji,jj,jk,jpdch,Kbb) * z1_trndia

         ! Diazotrophy
         z1_trndiaz   = 1. / ( tr(ji,jj,jk,jpcdz,Kbb) + rtrn )
         zdiazchl = tr(ji,jj,jk,jpchd,Kbb) * z1_trndiaz

         ! southern ocean diatoms
         z1_trndt2   = 1. / ( tr(ji,jj,jk,jpdt2,Kbb) + rtrn )
         zdt2chl = tr(ji,jj,jk,jpdtc,Kbb) * z1_trndt2

         ! Computation of the photoinhibition term based upon size of
         ! photosynthetic antenna

         ! Nanophytoplankton
         pinhn(ji,jj,jk) = (1 + ( 860.8316 / ChlPSU_nano)) / photoinh
         ! Picophytoplankton
         pinhp(ji,jj,jk) = (1 + ( 860.8316 / ChlPSU_pico)) / photoinh
         ! Diatoms
         pinhd(ji,jj,jk) = (1 + ( 860.8316 / ChlPSU_diat)) / photoinh
         ! Diazotrophs
         pinhdz(ji,jj,jk) = (1 + ( 860.8316 / ChlPSU_diaz)) / photoinh
         ! Southern Ocean Diatoms
         pinhdt(ji,jj,jk) = ((1 + ( 860.8316 / ChlPSU_dt2)) / photoinh)

         ! Computation of a variable Ks for the different phytoplankton
         ! group as a function of their relative size. Allometry
         ! from Edwards et al. (2012)
         !------------------------------------------------

         ! diatoms
         zsized            = EXP(logsized(ji,jj,jk)*0.81)
         zconcdfe          = concdfer * zsized
         zconc1d           = concdno3 * zsized
         zconc1dnh4        = concdnh4 * zsized
         zconc0dpo4        = concdpo4 * zsized

         ! picophytoplankton
         zsizep            = EXP(logsizep(ji,jj,jk)*0.81)
         zconcpfe          = concpfer * zsizep
         zconc0p           = concpno3 * zsizep
         zconc0pnh4        = concpnh4 * zsizep
         zconc0ppo4        = concppo4 * zsizep

         ! nanophytoplankton
         zsizen            = EXP(logsizen(ji,jj,jk)*0.81)
         zconcnfe          = concnfer * zsizen
         zconc0n           = concnno3 * zsizen
         zconc0nnh4        = concnnh4 * zsizen
         zconc0npo4        = concnpo4 * zsizen

         ! diazotrophs
         zsizedz           = EXP(logsizedz(ji,jj,jk)*0.81)
         zconcdzfe         = concdzfer * zsizedz
         zconc0dz          = concdzno3 * zsizedz
         zconc0dznh4       = concdznh4 * zsizedz
         zconc0dzpo4       = concdzpo4 * zsizedz

         ! diatoms
         zsizedt2            = EXP(logsizedt2(ji,jj,jk)*0.81)
         zconcdtfe          = concdtfer * zsizedt2
         zconc1dt           = concdtno3 * zsizedt2
         zconc1dtnh4        = concdtnh4 * zsizedt2
         zconc0dtpo4        = concdtpo4 * zsizedt2

         ! Allometric variations of the minimum and maximum quotas
         ! From Talmy et al. (2014) and Maranon et al. (2013)
         ! -------------------------------------------------------
         xqnnmin(ji,jj,jk) = qnnmin * EXP(-0.18 * logsizen(ji,jj,jk) )
         xqnnmax(ji,jj,jk) = qnnmax
         xqndmin(ji,jj,jk) = qndmin * EXP(-0.18 * logsized(ji,jj,jk) )
         xqndmax(ji,jj,jk) = qndmax
         xqnpmin(ji,jj,jk) = qnpmin * EXP(-0.18 * logsizep(ji,jj,jk) )
         xqnpmax(ji,jj,jk) = qnpmax

         ! diazotrophy
         xqndzmin(ji,jj,jk) = qndzmin * EXP(-0.18 * logsizedz(ji,jj,jk) )
         xqndzmax(ji,jj,jk) = qndzmax
      
         ! Southern Ocean Diatoms
         xqndtmin(ji,jj,jk) = qndtmin * EXP(-0.18 * logsizedt2(ji,jj,jk) )
         xqndtmax(ji,jj,jk) = qndtmax

         ! Computation of the optimal allocation parameters
         ! Based on the different papers by Pahlow et al., and Smith et al.
         ! -----------------------------------------------------------------
         zbiron = ( 75.0 * ( 1.0 - plig(ji,jj,jk) ) + plig(ji,jj,jk) ) * biron(ji,jj,jk)
               
         ! Nanophytoplankton
         znutlim = MAX( tr(ji,jj,jk,jpnh4,Kbb) / zconc0nnh4,    &
           &         tr(ji,jj,jk,jpno3,Kbb) / zconc0n)
         fanano = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = tr(ji,jj,jk,jppo4,Kbb) / zconc0npo4
         fananop = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = zbiron / zconcnfe
         fananof = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )

         ! Picophytoplankton
         znutlim = MAX( tr(ji,jj,jk,jpnh4,Kbb) / zconc0pnh4,    &
           &         tr(ji,jj,jk,jpno3,Kbb) / zconc0p)
         fapico = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = tr(ji,jj,jk,jppo4,Kbb) / zconc0ppo4
         fapicop = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = zbiron / zconcpfe
         fapicof = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )

         ! Diatoms
         znutlim = MAX( tr(ji,jj,jk,jpnh4,Kbb) / zconc1dnh4,    &
           &         tr(ji,jj,jk,jpno3,Kbb) / zconc1d )
         fadiat = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = tr(ji,jj,jk,jppo4,Kbb) / zconc0dpo4
         fadiatp = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = zbiron / zconcdfe
         fadiatf = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )

         ! Diazotrophs
         znutlim = MAX( tr(ji,jj,jk,jpnh4,Kbb) / zconc0dznh4,    &
         &         tr(ji,jj,jk,jpno3,Kbb) / zconc0dz)
         fadiaz  = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = tr(ji,jj,jk,jppo4,Kbb) / zconc0dzpo4
         fadiazp = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = zbiron / zconcdzfe
         fadiazf = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )

         ! Southern Ocean Diatoms
         znutlim = MAX( tr(ji,jj,jk,jpnh4,Kbb) / zconc1dtnh4,    &
           &         tr(ji,jj,jk,jpno3,Kbb) / zconc1dt )
         fadt2 = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = tr(ji,jj,jk,jppo4,Kbb) / zconc0dtpo4
         fadt2p = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )
         znutlim = zbiron / zconcdtfe
         fadt2f = MAX(0.01, MIN(0.99, 1. / ( SQRT(znutlim) + 1.) ) )

         !
         ! Michaelis-Menten Limitation term by nutrients of
         !  heterotrophic bacteria
         ! -------------------------------------------------------------
         zlimnh4 = tr(ji,jj,jk,jpnh4,Kbb) / ( concbnh4 + tr(ji,jj,jk,jpnh4,Kbb) )
         zlimno3 = tr(ji,jj,jk,jpno3,Kbb) / ( concbno3 + tr(ji,jj,jk,jpno3,Kbb) )
         znutlimtot = ( tr(ji,jj,jk,jpnh4,Kbb) + tr(ji,jj,jk,jpno3,Kbb) )  &
             &      / ( concbno3 + tr(ji,jj,jk,jpnh4,Kbb) + tr(ji,jj,jk,jpno3,Kbb) )
         zbactnh4 = znutlimtot * 5.0 * zlimnh4 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         zbactno3 = znutlimtot * zlimno3 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )         
         !
         zlim1    = zbactno3 + zbactnh4
         zlim2    = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + concbpo4)
         zlim3    = biron(ji,jj,jk) / ( concbfe + biron(ji,jj,jk) )
         zlim4    = tr(ji,jj,jk,jpdoc,Kbb) / ( xkdoc   + tr(ji,jj,jk,jpdoc,Kbb) )

         ! Xlimbac is used for DOC solubilization whereas xlimbacl
         ! is used for all the other bacterial-dependent term
         ! -------------------------------------------------------
         xlimbacl(ji,jj,jk) = MIN( zlim1, zlim2, zlim3 )
         xlimbac (ji,jj,jk) = xlimbacl(ji,jj,jk) * zlim4
         !
         ! Michaelis-Menten Limitation term for nutrients Small flagellates
         ! -----------------------------------------------
         ztrn    = tr(ji,jj,jk,jpnh4,Kbb) + tr(ji,jj,jk,jpno3,Kbb)
         ztrp    = tr(ji,jj,jk,jppo4,Kbb) + tr(ji,jj,jk,jpdop,Kbb) 
         !
         ! Limitation of N based nutrients uptake (NO3 and NH4)
         zfalim  = (1.-fanano) / fanano
         zlimnh4 = tr(ji,jj,jk,jpnh4,Kbb) / ( zconc0n + tr(ji,jj,jk,jpnh4,Kbb) )
         zlimno3 = tr(ji,jj,jk,jpno3,Kbb) / ( zconc0n + tr(ji,jj,jk,jpno3,Kbb) )
         znutlimtot = (1. - fanano) * ztrn  / ( zfalim * zconc0n + ztrn )
         xnanonh4(ji,jj,jk) = znutlimtot * 5.0 * zlimnh4 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         xnanono3(ji,jj,jk) = znutlimtot * zlimno3 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         !
         ! Limitation of P based nutrients (PO4 and DOP)
         zfalim  = (1.-fananop) / fananop
         zlimpo4 = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + zconc0npo4 )
         zlimdop = tr(ji,jj,jk,jpdop,Kbb) / ( tr(ji,jj,jk,jpdop,Kbb) + zconc0npo4 )
         znutlimtot = (1. - fananop) * ztrp / ( zfalim * zconc0npo4 + ztrp )
         xnanopo4(ji,jj,jk) = znutlimtot * 100.0 * zlimpo4 / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         xnanodop(ji,jj,jk) = znutlimtot * zlimdop / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         !
         ! Limitation of Fe uptake
         zfalim = (1.-fananof) / fananof
         xnanofer(ji,jj,jk) = (1. - fananof) * zbiron / ( zbiron + zfalim * zconcnfe )
         !
         ! The minimum iron quota depends on the size of PSU, respiration
         ! and the reduction of nitrate following the parameterization 
         ! proposed by Flynn and Hipkin (1999)
         zratiof   = tr(ji,jj,jk,jpnfe,Kbb) * z1_trnphy
         ! Calculating the Fe cost of Photosynthesis from the Fe PSU-1 and Chl
         ! PSU-1 following Flynn and Hipkin (1999)
         xcoef1_nano = ((FePSU_nano * 55.85) / (ChlPSU_nano * 893.51)) / 55.85
         ! Calculating the Fe cost of Respiration from PFT specific growth and
         ! respiration rates following Flynn and Hipkin (1999) and Raven (1988)
         FeResp_nano(ji,jj,jk) = (Raven_FeResp * mu_resp_nano(ji,jj,jk))*(55.85/12)
         xcoef2_nano(ji,jj,jk) = FeResp_nano(ji,jj,jk) * 14. / 55.85 / 7.625 * 0.5 * 1.5
         !
         !zqfemn = xcoef1_nano * znanochl + xcoef2 + xcoef3 * xnanono3(ji,jj,jk)
         zqfemn = xcoef1_nano * znanochl + xcoef2_nano(ji,jj,jk) + xcoef3 * xnanono3(ji,jj,jk)
         xqfuncfecn(ji,jj,jk) = zqfemn + qfnopt
         !
         zration = tr(ji,jj,jk,jpnph,Kbb) * z1_trnphy
         zration = MIN(xqnnmax(ji,jj,jk), MAX( xqnnmin(ji,jj,jk), zration ))
         fvnuptk(ji,jj,jk) = 2.5 * xpsiuptk * xqnnmin(ji,jj,jk) / (zration + rtrn)  &
         &                   * MAX(0., (1. - zratchl * znanochl / 12. ) )
         !
         zlim1  = max(0., (zration - xqnnmin(ji,jj,jk) )  &
         &          / (xqnnmax(ji,jj,jk) - xqnnmin(ji,jj,jk) ) ) * xqnnmax(ji,jj,jk)  &
         &          / (zration + rtrn)
         ! The value of the optimal quota in the formulation below
         ! has been found by solving a non linear equation
         zlim1f = max(0., ( 1.13 - xqnnmin(ji,jj,jk) )  &
         &          / (xqnnmax(ji,jj,jk) - xqnnmin(ji,jj,jk) ) ) * xqnnmax(ji,jj,jk)
         zlim3  = MAX( 0.,( zratiof - zqfemn ) / qfnopt )
         ! computation of the various limitation terms of nanophyto
         ! growth and PP
         xlimnfe (ji,jj,jk) = MIN( 1., zlim3 )
         xlimphy (ji,jj,jk) = MIN( 1., zlim1, zlim3 )
         xlimphys(ji,jj,jk) = MIN( 1., zlim1/( zlim1f + rtrn ), zlim3 )
         xlimnpn (ji,jj,jk) = MIN( 1., zlim1)
         !
         ! Michaelis-Menten Limitation term for nutrients picophytoplankton
         ! ----------------------------------------------------------------
         ! Limitation of N based nutrients uptake (NO3 and NH4) 
         zfalim = (1.-fapico) / fapico 
         zlimnh4 = tr(ji,jj,jk,jpnh4,Kbb) / ( zconc0p + tr(ji,jj,jk,jpnh4,Kbb) )
         zlimno3 = tr(ji,jj,jk,jpno3,Kbb) / ( zconc0p + tr(ji,jj,jk,jpno3,Kbb) )
         znutlimtot = (1. - fapico) * ztrn / ( zfalim * zconc0p + ztrn )
         xpiconh4(ji,jj,jk) = znutlimtot * 5.0 * zlimnh4 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         xpicono3(ji,jj,jk) = znutlimtot * zlimno3 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         !
         ! Limitation of P based nutrients uptake (PO4 and DOP)
         zfalim = (1.-fapicop) / fapicop 
         zlimpo4 = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + zconc0ppo4 )
         zlimdop = tr(ji,jj,jk,jpdop,Kbb) / ( tr(ji,jj,jk,jpdop,Kbb) + zconc0ppo4 )
         znutlimtot = (1. - fapicop) * ztrp / ( zfalim * zconc0ppo4 + ztrp)
         xpicopo4(ji,jj,jk) = znutlimtot * 100.0 * zlimpo4 / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         xpicodop(ji,jj,jk) = znutlimtot * zlimdop / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         !
         zfalim = (1.-fapicof) / fapicof
         xpicofer(ji,jj,jk) = (1. - fapicof) * zbiron / ( zbiron + zfalim * zconcpfe )
         !
         ! The minimum iron quota depends on the size of PSU, respiration
         ! and the reduction of nitrate following the parameterization 
         ! proposed by Flynn and Hipkin (1999)
         zratiof = tr(ji,jj,jk,jppfe,Kbb) * z1_trnpic
         ! Calculating the Fe cost of Photosynthesis from the Fe PSU-1 and Chl
         ! PSU-1 following Flynn and Hipkin (1999)
         xcoef1_pico = ((FePSU_pico * 55.85) / (ChlPSU_pico * 893.51)) / 55.85
         ! Calculating the Fe cost of Respiration from PFT specific growth and
         ! respiration rates following Flynn and Hipkin (1999) and Raven (1988)
         FeResp_pico(ji,jj,jk) = (Raven_FeResp * mu_resp_pico(ji,jj,jk))*(55.85/12)
         xcoef2_pico(ji,jj,jk) = FeResp_pico(ji,jj,jk) * 14. / 55.85 / 7.625 * 0.5 * 1.5
         !zqfemp = xcoef1_pico * zpicochl + xcoef2 + xcoef3 * xpicono3(ji,jj,jk)
         zqfemp = xcoef1_pico * zpicochl + xcoef2_pico(ji,jj,jk) + xcoef3 * xpicono3(ji,jj,jk)
         xqfuncfecp(ji,jj,jk) = zqfemp + qfpopt
         !
         zration   = tr(ji,jj,jk,jpnpi,Kbb) * z1_trnpic
         zration = MIN(xqnpmax(ji,jj,jk), MAX( xqnpmin(ji,jj,jk), zration ))
         fvpuptk(ji,jj,jk) = 2.5 * xpsiuptk * xqnpmin(ji,jj,jk) / (zration + rtrn)  &
         &                   * MAX(0., (1. - zratchl * zpicochl / 12. ) ) 
         !
         zlim1    = max(0., (zration - xqnpmin(ji,jj,jk) )  &
         &          / (xqnpmax(ji,jj,jk) - xqnpmin(ji,jj,jk) ) ) * xqnpmax(ji,jj,jk)  &
         &          / (zration + rtrn)
         ! The value of the optimal quota in the formulation below
         ! has been found by solving a non linear equation
         zlim1f   = max(0., (1.29 - xqnpmin(ji,jj,jk) )  &
         &          / (xqnpmax(ji,jj,jk) - xqnpmin(ji,jj,jk) ) ) * xqnpmax(ji,jj,jk)
         zlim3    = MAX( 0.,( zratiof - zqfemp ) / qfpopt )

         ! computation of the various limitation terms of picophyto
         ! growth and PP
         xlimpfe (ji,jj,jk) = MIN( 1., zlim3 )
         xlimpic (ji,jj,jk) = MIN( 1., zlim1, zlim3 )
         xlimnpp (ji,jj,jk) = MIN( 1., zlim1 )
         xlimpics(ji,jj,jk) = MIN( 1., zlim1/( zlim1f + rtrn ), zlim3 )


         !
         !   Michaelis-Menten Limitation term for nutrients Diatoms
         !   ------------------------------------------------------
         !
         ! Limitation of N based nutrients uptake (NO3 and NH4)
         zfalim = (1.-fadiat) / fadiat 
         zlimnh4 = tr(ji,jj,jk,jpnh4,Kbb) / ( zconc1d + tr(ji,jj,jk,jpnh4,Kbb) )
         zlimno3 = tr(ji,jj,jk,jpno3,Kbb) / ( zconc1d + tr(ji,jj,jk,jpno3,Kbb) )
         znutlimtot = (1.0 - fadiat) * ztrn / ( zfalim * zconc1d + ztrn )
         xdiatnh4(ji,jj,jk) = znutlimtot * 5.0 * zlimnh4 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         xdiatno3(ji,jj,jk) = znutlimtot * zlimno3 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         !
         ! Limitation of P based nutrients uptake (PO4 and DOP)
         zfalim = (1.-fadiatp) / fadiatp
         zlimpo4 = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + zconc0dpo4 )
         zlimdop = tr(ji,jj,jk,jpdop,Kbb) / ( tr(ji,jj,jk,jpdop,Kbb) + zconc0dpo4 )
         znutlimtot = (1. - fadiatp) * ztrp / ( zfalim * zconc0dpo4 + ztrp )
         xdiatpo4(ji,jj,jk) = znutlimtot * 100.0 * zlimpo4 / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         xdiatdop(ji,jj,jk) = znutlimtot * zlimdop / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         !
         ! Limitation of Fe uptake
         zfalim = (1.-fadiatf) / fadiatf
         xdiatfer(ji,jj,jk) = (1. - fadiatf) * zbiron / ( zbiron + zfalim * zconcdfe )
         !
         ! The minimum iron quota depends on the size of PSU, respiration
         ! and the reduction of nitrate following the parameterization 
         ! proposed by Flynn and Hipkin (1999)
         zratiof   = tr(ji,jj,jk,jpdfe,Kbb) * z1_trndia

         ! Calculating the Fe cost of Photosynthesis from the Fe PSU-1 and Chl
         ! PSU-1 following Flynn and Hipkin (1999)
         xcoef1_diat = ((FePSU_diat * 55.85) / (ChlPSU_diat * 893.51)) / 55.85
         ! Calculating the Fe cost of Respiration from PFT specific growth and
         ! respiration rates following Flynn and Hipkin (1999) and Raven (1988)
         FeResp_diat(ji,jj,jk) = (Raven_FeResp * mu_resp_diat(ji,jj,jk))*(55.85/12)
         xcoef2_diat(ji,jj,jk) = FeResp_diat(ji,jj,jk) * 14. / 55.85 / 7.625 * 0.5 * 1.5
         !
         !zqfemd = xcoef1_diat * zdiatchl + xcoef2 + xcoef3 * xdiatno3(ji,jj,jk)
         zqfemd = xcoef1_diat * zdiatchl + xcoef2_diat(ji,jj,jk) + xcoef3 * xdiatno3(ji,jj,jk)
         xqfuncfecd(ji,jj,jk) = zqfemd + qfdopt
         !
         zration   = tr(ji,jj,jk,jpndi,Kbb) * z1_trndia
         zration   = MIN(xqndmax(ji,jj,jk), MAX( xqndmin(ji,jj,jk), zration ))
         fvduptk(ji,jj,jk) = 2.5 * xpsiuptk * xqndmin(ji,jj,jk) / (zration + rtrn)   &
         &                   * MAX(0., MIN(1., (1. - zratchl * zdiatchl / 12. ) ) ) 
         !
         zlim1    = max(0., (zration - xqndmin(ji,jj,jk) )    &
         &          / (xqndmax(ji,jj,jk) - xqndmin(ji,jj,jk) ) )   &
         &          * xqndmax(ji,jj,jk) / (zration + rtrn)
         ! The value of the optimal quota in the formulation below
         ! has been found by solving a non linear equation
         zlim1f   = max(0., (1.13 - xqndmin(ji,jj,jk) )    &
         &          / (xqndmax(ji,jj,jk) - xqndmin(ji,jj,jk) ) )   &
         &          * xqndmax(ji,jj,jk)
         zlim3    = tr(ji,jj,jk,jpsil,Kbb) / ( tr(ji,jj,jk,jpsil,Kbb) + xksi(ji,jj) )
         zlim4    = MAX( 0., ( zratiof - zqfemd ) / qfdopt )
         ! computation of the various limitation terms of diatoms
         ! growth and PP
         xlimdfe(ji,jj,jk) = MIN( 1., zlim4 )
         xlimdia(ji,jj,jk) = MIN( 1., zlim1, zlim3, zlim4 )
         xlimdias(ji,jj,jk) = MIN (1.0, zlim1 / (zlim1f + rtrn ), zlim3, zlim4 )
         xlimsi(ji,jj,jk)  = MIN( zlim1, zlim4 )
         xlimnpd(ji,jj,jk) = MIN( 1., zlim1 )
         xlimsid(ji,jj,jk) = MIN(1., zlim3)

         !
         !   Michaelis-Menten Limitation term for nutrients Southern Ocean Diatoms
         !   ------------------------------------------------------
         !
         ! Limitation of N based nutrients uptake (NO3 and NH4)
         zfalim = (1.-fadt2) / fadt2
         zlimnh4 = tr(ji,jj,jk,jpnh4,Kbb) / ( zconc1dt + tr(ji,jj,jk,jpnh4,Kbb) )
         zlimno3 = tr(ji,jj,jk,jpno3,Kbb) / ( zconc1dt + tr(ji,jj,jk,jpno3,Kbb) )
         znutlimtot = (1.0 - fadt2) * ztrn / ( zfalim * zconc1dt + ztrn )
         xdt2nh4(ji,jj,jk) = znutlimtot * 5.0 * zlimnh4 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         xdt2no3(ji,jj,jk) = znutlimtot * zlimno3 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         !
         ! Limitation of P based nutrients uptake (PO4 and DOP)
         zfalim = (1.-fadt2p) / fadt2p
         zlimpo4 = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + zconc0dtpo4 )
         zlimdop = tr(ji,jj,jk,jpdop,Kbb) / ( tr(ji,jj,jk,jpdop,Kbb) + zconc0dtpo4 )
         znutlimtot = (1. - fadt2p) * ztrp / ( zfalim * zconc0dtpo4 + ztrp )
         xdt2po4(ji,jj,jk) = znutlimtot * 100.0 * zlimpo4 / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         xdt2dop(ji,jj,jk) = znutlimtot * zlimdop / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         !
         ! Limitation of Fe uptake
         zfalim = (1.-fadt2f) / fadt2f
         xdt2fer(ji,jj,jk) = (1. - fadt2f) * zbiron / ( zbiron + zfalim * zconcdtfe )
         !
         ! The minimum iron quota depends on the size of PSU, respiration
         ! and the reduction of nitrate following the parameterization 
         ! proposed by Flynn and Hipkin (1999)
         zratiof   = tr(ji,jj,jk,jpfdt,Kbb) * z1_trndt2
        
         ! Calculating the Fe cost of Photosynthesis from the Fe PSU-1 and Chl
         ! PSU-1 following Flynn and Hipkin (1999)
         xcoef1_dt2 = ((FePSU_dt2 * 55.85) / (ChlPSU_dt2 * 893.51)) / 55.85
         ! Calculating the Fe cost of Respiration from PFT specific growth and
         ! respiration rates following Flynn and Hipkin (1999) and Raven (1988)
         FeResp_dt2(ji,jj,jk) = (Raven_FeResp * mu_resp_dt2(ji,jj,jk))*(55.85/12)
         xcoef2_dt2(ji,jj,jk) = FeResp_dt2(ji,jj,jk) * 14. / 55.85 / 7.625 * 0.5 * 1.5
         !xcoef2_dt2(ji,jj,jk) = FeResp_diat(ji,jj,jk) * 14. / 55.85 / 7.625 * 0.5 * 1.5
         !
         !zqfemdt = xcoef1_dt2 * zdt2chl + (xcoef2 * (1- ( PPRdt * parg(ji,jj,jk)*PPRFe(ji,jj,jk)))) + xcoef3 * xdt2no3(ji,jj,jk)         
         zqfemdt = xcoef1_dt2 * zdt2chl + (xcoef2_dt2(ji,jj,jk) * (1- ( PPRdt * parg(ji,jj,jk)*PPRFe(ji,jj,jk)))) + xcoef3 * xdt2no3(ji,jj,jk)
         xcoef2_ppr(ji,jj,jk) = PPRdt * parg(ji,jj,jk)*PPRFe(ji,jj,jk) 
         xqfuncfecdt(ji,jj,jk) = zqfemdt + qfdtopt
         !
         zration   = tr(ji,jj,jk,jpndt,Kbb) * z1_trndt2
         zration   = MIN(xqndtmax(ji,jj,jk), MAX( xqndtmin(ji,jj,jk), zration ))

         ! Photosystem Repair/Damage feedback
         repair(ji,jj,jk) = (((zration-xqndtmin(ji,jj,jk))/(xqndtmax(ji,jj,jk)-xqndtmin(ji,jj,jk)))*(1-repaircost))*repairswitch
         !repair(ji,jj,jk) = (((zration-xqndtmin(ji,jj,jk))/xqndtmax(ji,jj,jk))*repairswitch)*(1-repaircost)
         !photodamage(ji,jj,jk) = ((1 - (EXP(-(edt2(ji,jj,jk)/pinhdt(ji,jj,jk))))) * (1- ((PPRdt * parg(ji,jj,jk))*PPRFe(ji,jj,jk)))) * damageswitch
         photodamage(ji,jj,jk) = (EXP(-(edt2(ji,jj,jk)/pinhdt(ji,jj,jk))) * (1+ ((PPRdt * parg(ji,jj,jk))*PPRFe(ji,jj,jk)))) * damageswitch
         
         ! PPR gives no benefit in terms of photoprotection
         !photodamage(ji,jj,jk) = (1 - (EXP(-(edt2(ji,jj,jk)/pinhdt(ji,jj,jk))))) * damageswitch

         damage(ji,jj,jk) = (photodamage(ji,jj,jk) * (1+repair(ji,jj,jk)))
         damage(ji,jj,jk) = MAX(0.,MIN(1., damage(ji,jj,jk)))
         damage(ji,jj,jk) = 1 - damage(ji,jj,jk)
         damage(ji,jj,jk) = damage(ji,jj,jk) * damageswitch 
         fvdtuptk(ji,jj,jk) = 2.5 * xpsiuptk * xqndtmin(ji,jj,jk) / (zration + rtrn)   &
         !&                   * MAX(0., (MIN(1., (1. - ( ((zratchl * zdt2chl / 12. ) + (damage(ji,jj,jk) + ((repair(ji,jj,jk) *  repaircost))) ))))))
          &                   * MAX(0., (MIN(1., (1. - ( ((zratchl * zdt2chl / 12. ) * (1+ (damage(ji,jj,jk))))))))) ! - repair(ji,jj,jk)))) ))
 !
         PS_allo_dt(ji,jj,jk) = MIN(1., ( (zratchl * zdt2chl / 12. ) *(1+ (damage(ji,jj,jk))))) !- repair(ji,jj,jk) )))
         zlim1    = max(0., (zration - xqndtmin(ji,jj,jk) )    &
         &          / (xqndtmax(ji,jj,jk) - xqndtmin(ji,jj,jk) ) )   &
         &          * xqndtmax(ji,jj,jk) / (zration + rtrn)
         ! The value of the optimal quota in the formulation below
         ! has been found by solving a non linear equation
         zlim1f   = max(0., (1.13 - xqndtmin(ji,jj,jk) )    &
         &          / (xqndtmax(ji,jj,jk) - xqndtmin(ji,jj,jk) ) )   &
         &          * xqndtmax(ji,jj,jk)
         zlim3    = tr(ji,jj,jk,jpsil,Kbb) / ( tr(ji,jj,jk,jpsil,Kbb) + xksi(ji,jj) )
         !zlim4    = MIN(1., MAX( 0., ( zratiof - zqfemdt ) / qfdtopt ))
         zlim4    = MAX( 0., ( zratiof - zqfemdt ) / qfdtopt )
         ! computation of the various limitation terms of diatoms
         ! growth and PP
         xlimdtfe(ji,jj,jk) = MIN( 1., zlim4 )
         xlimdt2(ji,jj,jk) = MIN( 1., zlim1, zlim3, zlim4 )
         xlimdt2s(ji,jj,jk) = MIN (1.0, zlim1 / (zlim1f + rtrn ), zlim3, zlim4 )
         xlimdtsi(ji,jj,jk)  = MIN( zlim1, zlim4 )
         xlimnpdt(ji,jj,jk) = MIN( 1., zlim1 )
         xlimsidt(ji,jj,jk) = MIN(1., zlim3)
         festress_dt(ji,jj,jk) = 1-(xlimdtfe(ji,jj,jk) - xlimnpdt(ji,jj,jk))
         !PPRFe(ji,jj,jk) = 1
         PPRFe1(ji,jj,jk) = (festress_dt(ji,jj,jk)**2/(festress_dt(ji,jj,jk)**2 + kPPR))
         !
         !
         ! Michaelis-Menten Limitation term for nutrients diazotrophs
         ! ----------------------------------------------------------------
         ! Limitation of N based nutrients uptake (NO3 and NH4) 
         zfalim  = (1.-fadiaz) / fadiaz
         zlimnh4 = tr(ji,jj,jk,jpnh4,Kbb) / ( zconc0dz + tr(ji,jj,jk,jpnh4,Kbb) )
         zlimno3 = tr(ji,jj,jk,jpno3,Kbb) / ( zconc0dz + tr(ji,jj,jk,jpno3,Kbb) )
         znutlimtot = (1. - fadiaz) * ztrn  / ( zfalim * zconc0dz + ztrn )
         xdiaznh4(ji,jj,jk) = znutlimtot * 5.0 * zlimnh4 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         xdiazno3(ji,jj,jk) = znutlimtot * zlimno3 / ( zlimno3 + 5.0 * zlimnh4 + rtrn )
         !
         !
         ! Limitation of P based nutrients (PO4 and DOP)
         zfalim  = (1.-fadiazp) / fadiazp
         zlimpo4 = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + zconc0dzpo4 )
         zlimdop = tr(ji,jj,jk,jpdop,Kbb) / ( tr(ji,jj,jk,jpdop,Kbb) + zconc0dzpo4 )
         znutlimtot = (1. - fadiazp) * ztrp / ( zfalim * zconc0dzpo4 + ztrp )
         xdiazpo4(ji,jj,jk) = znutlimtot * 100.0 * zlimpo4 / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         xdiazdop(ji,jj,jk) = znutlimtot * zlimdop / ( zlimdop + 100.0 * zlimpo4 + rtrn )
         !
         ! Limitation of Fe uptake
         zfalim = (1.-fadiazf) / fadiazf
         xdiazfer(ji,jj,jk) = (1. - fadiazf) * zbiron / ( zbiron + zfalim * zconcdzfe )
         !
         ! The minimum iron quota depends on the size of PSU, respiration
         ! and the reduction of nitrate following the parameterization 
         ! proposed by Flynn and Hipkin (1999)
         zratiof   = tr(ji,jj,jk,jpfed,Kbb) * z1_trndiaz

         ! Temperature dependence of diazotroph IUE of nitrogen fixation
         !
         IF ( ln_tiue ) THEN
         ! Trichodesmium values based upon Jiang et al. (2018)
           IF ( ln_tricho ) THEN
         !Tricho Temp driven Fe cost scaling set to 1 where Trico growth =0.1
         !d-1 ~20.5oC
              IUE_scale = (-(0.001392*(ts(ji,jj,jk,jp_tem,Kmm)**5)) + (0.1559*(ts(ji,jj,jk,jp_tem,Kmm)**4)) &
         &                -(6.7685*(ts(ji,jj,jk,jp_tem,Kmm)**3)) + (141.81*(ts(ji,jj,jk,jp_tem,Kmm)**2))   &
         &                -(1421.1*ts(ji,jj,jk,jp_tem,Kmm)) + 5388.1)/33.49
              Fe_scale_nfix(ji,jj,jk) = 1/(IUE_scale+rtrn)
              IF(ts(ji,jj,jk,jp_tem,Kmm) .LT. 17 .OR. ts(ji,jj,jk,jp_tem,Kmm).GT. 35 ) THEN
                Fe_scale_nfix(ji,jj,jk) = 0.
              ENDIF
              IF (Fe_scale_nfix(ji,jj,jk) .GT. maxFescale ) THEN
                Fe_scale_nfix(ji,jj,jk) = maxFescale
              ENDIF
         ! Crocosphaera values based upon Yang et al. (2021)
           ELSE
         !Croco Temp driven Fe cost scaling set to 1 where Croco growth =0.1 d-1
         !~21.3oC
              IUE_scale = ((0.02092*(ts(ji,jj,jk,jp_tem,Kmm)**4)) - (2.302*(ts(ji,jj,jk,jp_tem,Kmm)**3)) &
         &                +(92.08*(ts(ji,jj,jk,jp_tem,Kmm)**2)) -(1582*ts(ji,jj,jk,jp_tem,Kmm))   &
         &                 + 9881)/20.64
              Fe_scale_nfix(ji,jj,jk) = 1/(IUE_scale+rtrn)
              IF(ts(ji,jj,jk,jp_tem,Kmm) .LT. 20 .OR. ts(ji,jj,jk,jp_tem,Kmm).GT. 35 ) THEN
                Fe_scale_nfix(ji,jj,jk) = 0.
              ENDIF
              IF ( Fe_scale_nfix(ji,jj,jk) .GT. maxFescale ) THEN
                Fe_scale_nfix(ji,jj,jk) = maxFescale
              ENDIF
           ENDIF

         ELSE
         !No temperature dependance on Fe cost
           Fe_scale_nfix(ji,jj,jk) = 1

         ENDIF

         IF ( ln_facul ) THEN
         facul = (1-(xdiazno3(ji,jj,jk)+xdiaznh4(ji,jj,jk)))  ! Diazotroph Facultative term (1 = all nfix, 0 = no nfix)
         ELSE

         facul = 1.
         xdiaznh4(ji,jj,jk) = 0
         xdiazno3(ji,jj,jk) = 0

         ENDIF

         qfenfix = kustkaFe * facul * Fe_scale_nfix(ji,jj,jk) ! IUE scalesthe Fe cost of Nfix based upon Kustka et al. (2003)
                                                                    ! kustkaFe = 13 umol/mol
         ! Calculating the Fe cost of Photosynthesis from the Fe PSU-1 and Chl
         ! PSU-1 following Flynn and Hipkin (1999)
         xcoef1_diaz = ((FePSU_diaz * 55.85) / (ChlPSU_diaz * 893.51)) / 55.85
         ! Calculating the Fe cost of Respiration from PFT specific growth and
         ! respiration rates following Flynn and Hipkin (1999) and Raven (1988)
         FeResp_diaz(ji,jj,jk) = (Raven_FeResp * mu_resp_diaz(ji,jj,jk))*(55.85/12)
         xcoef2_diaz(ji,jj,jk) = FeResp_diaz(ji,jj,jk) * 14. / 55.85 / 7.625 * 0.5 * 1.5
         !
         !zqfemdz = xcoef1_diaz * zdiazchl + xcoef2 + xcoef3 * xdiazno3(ji,jj,jk) + qfenfix
         zqfemdz = xcoef1_diaz * zdiazchl + xcoef2_diaz(ji,jj,jk) + xcoef3 * xdiazno3(ji,jj,jk) + qfenfix
         qfemindz(ji,jj,jk) = zqfemdz
         xqfuncfecdz(ji,jj,jk) = zqfemdz + qfdzopt
         !
         zration = tr(ji,jj,jk,jpndz,Kbb) * z1_trndiaz
         zration = MIN(xqndzmax(ji,jj,jk), MAX( xqndzmin(ji,jj,jk), zration ))
         fvdzuptk(ji,jj,jk) = 2.5 * xpsiuptk * xqndzmin(ji,jj,jk) / (zration + rtrn)  &
         &                   * MAX(0., (1. - zratchl * zdiazchl / 12. ) )
         !
         zlim1  = max(0., (zration - xqndzmin(ji,jj,jk) ) &
         &          / (xqndzmax(ji,jj,jk) - xqndzmin(ji,jj,jk) ) ) * xqndzmax(ji,jj,jk) &
         &          / (zration + rtrn)

         ! The value of the optimal quota in the formulation below
         ! has been found by solving a non linear equation
         zlim1f = max(0., ( 1.13 - xqndzmin(ji,jj,jk) ) &
         &          / (xqndzmax(ji,jj,jk) - xqndzmin(ji,jj,jk) ) ) * xqndzmax(ji,jj,jk)
         !
         zlim3  = MAX( 0.,( zratiof - zqfemdz ) / qfdzopt )

         ! computation of the various limitation terms of nanophyto
         ! growth and PP
         xlimdzfe (ji,jj,jk) = MIN( 1., zlim3 )
         xlimdiaz (ji,jj,jk) = MIN( 1., zlim1, zlim3 )
         xlimdiazo(ji,jj,jk) = MIN( 1., zlim1/( zlim1f + rtrn ), zlim3 )
         xlimnpdz (ji,jj,jk) = MIN( 1., zlim1)

      END_3D

      !
      ! Compute the phosphorus quota values. It is based on Litchmann et al., 2004 and Daines et al, 2013.
      ! The relative contribution of three fonctional pools are computed: light harvesting apparatus, 
      ! nutrient uptake pool and assembly machinery. DNA is assumed to represent 1% of the dry mass of 
      ! phytoplankton (see Daines et al., 2013). 
      ! --------------------------------------------------------------------------------------------------
      DO_3D( nn_hls, nn_hls, nn_hls, nn_hls, 1, jpkm1)
         ! Size estimation of nanophytoplankton based on total biomass
         ! Assumes that larger biomass implies addition of larger cells
         ! ------------------------------------------------------------
         zcoef = tr(ji,jj,jk,jpphy,Kbb) - MIN(xsizephy, tr(ji,jj,jk,jpphy,Kbb) )
         sizena(ji,jj,jk) = 1. + ( xsizern -1.0 ) * zcoef / ( xsizephy + zcoef )
         ! N/P ratio of nanophytoplankton
         ! ------------------------------
         zfuptk = 0.2 + 0.12 / ( 3.0 * sizen(ji,jj,jk) + rtrn )
         ! Computed from Inomura et al. (2020) using Pavlova Lutheri
         zrpho  = 11.55 * tr(ji,jj,jk,jpnch,Kbb) / ( tr(ji,jj,jk,jpphy,Kbb) * 12. + rtrn )
         zrass = MAX(0.62/4., ( 1. - zrpho - zfuptk ) * xlimnpn(ji,jj,jk) )
         zrassn(ji,jj,jk) = zrass
         xqpnmin(ji,jj,jk) = ( 0.0 + 0.0078 + 0.62/4. * 0.0783 ) * 16.
         xqpnmax(ji,jj,jk) = ( zrpho * 0.0089 + zrass * 0.0783 ) * 16.
         xqpnmax(ji,jj,jk) = xqpnmax(ji,jj,jk) + (0.033 + 0.0078 ) * 16.
         xqpnmax(ji,jj,jk) = MIN( qpnmax, xqpnmax(ji,jj,jk) )

         ! Size estimation of picophytoplankton based on total biomass
         ! Assumes that larger biomass implies addition of larger cells
         ! ------------------------------------------------------------
         zcoef = tr(ji,jj,jk,jppic,Kbb) - MIN(xsizepic, tr(ji,jj,jk,jppic,Kbb) )
         sizepa(ji,jj,jk) = 1. + ( xsizerp -1.0 ) * zcoef / ( xsizepic + zcoef )

         ! N/P ratio of picophytoplankton
         ! ------------------------------
         zfuptk = 0.2 + 0.12 / ( 0.8 * sizep(ji,jj,jk) + rtrn )
         ! Computed from Inomura et al. (2020) using a synechococcus
         zrpho = 13.4 * tr(ji,jj,jk,jppch,Kbb) / ( tr(ji,jj,jk,jppic,Kbb) * 12. + rtrn )
         zrass = MAX(0.4/4., ( 1. - zrpho - zfuptk ) * xlimnpp(ji,jj,jk) )
         zrassp(ji,jj,jk) = zrass
         xqppmin(ji,jj,jk) = ( (0.0 + 0.0078 ) + 0.4/4. * 0.0517 ) * 16.
         xqppmax(ji,jj,jk) = ( zrpho * 0.0076 + zrass * 0.0517 ) * 16.
         xqppmax(ji,jj,jk) = xqppmax(ji,jj,jk) +  (0.033 + 0.0078 ) * 16
         xqppmax(ji,jj,jk) = MIN( qppmax, xqppmax(ji,jj,jk) )

         ! Size estimation of diatoms based on total biomass
         ! Assumes that larger biomass implies addition of larger cells
         ! ------------------------------------------------------------
         zcoef = tr(ji,jj,jk,jpdia,Kbb) - MIN(xsizedia, tr(ji,jj,jk,jpdia,Kbb) )
         sizeda(ji,jj,jk) = 1. + ( xsizerd - 1.0 ) * zcoef / ( xsizedia + zcoef )
         ! N/P ratio of diatoms
         ! --------------------
         zfuptk = 0.2 + 0.12 / ( 5.0 * sized(ji,jj,jk) + rtrn )
         ! Computed from Inomura et al. (2020) using a synechococcus
         zrpho = 8.08 * tr(ji,jj,jk,jpdch,Kbb) / ( tr(ji,jj,jk,jpndi,Kbb) * 12. + rtrn )
         zrass = MAX(0.66/4., ( 1. - zrpho - zfuptk ) * xlimnpd(ji,jj,jk) )
         zrassd(ji,jj,jk)=zrass
         xqpdmin(ji,jj,jk) = ( ( 0.0 + 0.0078 ) + 0.66/4. * 0.0783 ) * 16.
         xqpdmax(ji,jj,jk) = ( zrpho * 0.0135 + zrass * 0.0783 ) * 16.
         xqpdmax(ji,jj,jk) = xqpdmax(ji,jj,jk) + ( 0.0078 + 0.033 ) * 16.
         xqpdmax(ji,jj,jk) = MIN(qpdmax, xqpdmax(ji,jj,jk) )

         ! Size estimation of diatoms based on total biomass
         ! Assumes that larger biomass implies addition of larger cells
         ! ------------------------------------------------------------
         zcoef = tr(ji,jj,jk,jpdt2,Kbb) - MIN(xsizedt2, tr(ji,jj,jk,jpdt2,Kbb) )
         sizedt2a(ji,jj,jk) = 1. + ( xsizerdt - 1.0 ) * zcoef / ( xsizedt2 + zcoef )
         ! N/P ratio of diatoms
         ! --------------------
         zfuptk = 0.2 + 0.12 / ( 5.0 * sizedt2(ji,jj,jk) + rtrn )
         ! Computed from Inomura et al. (2020) using a synechococcus
         zrpho = 8.08 * tr(ji,jj,jk,jpdtc,Kbb) / ( tr(ji,jj,jk,jpndt,Kbb) * 12. + rtrn )
         zrass = MAX(0.66/4., ( 1. - zrpho - zfuptk ) * xlimnpdt(ji,jj,jk) )
         zrassdt2(ji,jj,jk)=zrass
         xqpdtmin(ji,jj,jk) = ( ( 0.0 + 0.0078 ) + 0.66/4. * 0.0783 ) * 16.
         xqpdtmax(ji,jj,jk) = ( zrpho * 0.0135 + zrass * 0.0783 ) * 16.
         xqpdtmax(ji,jj,jk) = xqpdtmax(ji,jj,jk) + ( 0.0078 + 0.033 ) * 16.
         xqpdtmax(ji,jj,jk) = MIN(qpdtmax, xqpdtmax(ji,jj,jk) )

         ! Size estimation of diazotrophys based on total biomass
         ! Assumes that larger biomass implies addition of larger cells
         ! ------------------------------------------------------------
         zcoef = tr(ji,jj,jk,jpcdz,Kbb) - MIN(xsizedz, tr(ji,jj,jk,jpcdz,Kbb) )
         sizedza(ji,jj,jk) = 1. + ( xsizerdz -1.0 ) * zcoef / ( xsizedz + zcoef )
         ! N/P ratio of diazotrophs
         ! ------------------------------
         zfuptk = 0.2 + 0.12 / ( 3.0 * sizedz(ji,jj,jk) + rtrn )
         ! Computed from Inomura et al. (2020) using Pavlova Lutheri
         zrpho  = 11.55 * tr(ji,jj,jk,jpchd,Kbb) / ( tr(ji,jj,jk,jpcdz,Kbb) * 12. + rtrn )
         zrass = MAX(0.72/4., ( 1. - zrpho - zfuptk ) * xlimnpdz(ji,jj,jk) )
         zrassdz(ji,jj,jk) = zrass
!         xqpdzmin(ji,jj,jk) = qpdzmin
         ! increased diazo qpmin relative to nano
         xqpdzmin(ji,jj,jk) = ( ( 0.0 + 0.0078 ) + 0.72/4. * 0.0783 ) * 16.
         ! Temperature dependence of diazotroph PUE of nitrogen fixation
         IF ( ln_tpue ) THEN
         ! Trichodesmium PUE values based upon Jiang et al. (2018)
           IF (ln_tricho ) THEN
           ! Tricho Temp driven QPmin scaling set to 1 where Tricho growth  =
           ! 0.1 d-1 20.5oC
              PUE_scale = ((-0.000133*(ts(ji,jj,jk,jp_tem,Kmm)**4)) + (0.012452*(ts(ji,jj,jk,jp_tem,Kmm)**3)) &
              &            -(0.4294*(ts(ji,jj,jk,jp_tem,Kmm)**2)) + (6.538*ts(ji,jj,jk,jp_tem,Kmm))       &
              &            - 37.11)/0.25
              Pmin_scale_nfix(ji,jj,jk) = 1/(PUE_scale+rtrn)
              IF (ts(ji,jj,jk,jp_tem,Kmm) .LT. 17 .OR. ts(ji,jj,jk,jp_tem,Kmm).GT. 35 ) THEN
                 Pmin_scale_nfix(ji,jj,jk) = 0.
              ENDIF
              IF ( Pmin_scale_nfix(ji,jj,jk) .GT. maxPminscale ) THEN
                 Pmin_scale_nfix(ji,jj,jk) = maxPminscale
              ENDIF
           ! Crocosphaera PUE values based upon Yang et al. (2021)
           ELSE
           !Croco Temp driven QPmin scaling set to 1 where Croco growth =0.1 d-1
           !~21.3oC       
              PUE_scale = ((-0.0004429*(ts(ji,jj,jk,jp_tem,Kmm)**4)) + (0.04684*(ts(ji,jj,jk,jp_tem,Kmm)**3)) &
              &            -(1.83905*(ts(ji,jj,jk,jp_tem,Kmm)**2)) + (31.829*ts(ji,jj,jk,jp_tem,Kmm))       &
              &            - 204.815)/0.2628
              Pmin_scale_nfix(ji,jj,jk) = 1/(PUE_scale+rtrn)
              IF (ts(ji,jj,jk,jp_tem,Kmm) .LT. 20 .OR. ts(ji,jj,jk,jp_tem,Kmm).GT. 35 ) THEN
                 Pmin_scale_nfix(ji,jj,jk) = 0.
              ENDIF
              IF ( Pmin_scale_nfix(ji,jj,jk) .GT. maxPminscale ) THEN
                 Pmin_scale_nfix(ji,jj,jk) = maxPminscale
              ENDIF
           ENDIF

         ELSE
         ! No temperature dependance on QPmin
           Pmin_scale_nfix(ji,jj,jk) = 1

         ENDIF
         xqpdzmin(ji,jj,jk) = xqpdzmin(ji,jj,jk) * Pmin_scale_nfix(ji,jj,jk)
         xqpdzmax(ji,jj,jk) = ( zrpho * 0.0089 + zrass * 0.0783 ) * 16.
         xqpdzmax(ji,jj,jk) = xqpdzmax(ji,jj,jk) + ( 0.033 + 0.0078 ) * 16.
         xqpdzmax(ji,jj,jk) = MIN( qpdzmax, xqpdzmax(ji,jj,jk) )

      END_3D

      ! Compute the fraction of nanophytoplankton that is made of calcifiers
      ! This is a purely adhoc formulation described in Aumont et al. (2015)
      ! This fraction depends on nutrient limitation, light, temperature
      ! --------------------------------------------------------------------
      DO_3D( nn_hls, nn_hls, nn_hls, nn_hls, 1, jpkm1)
         zlim1 =  tr(ji,jj,jk,jpnh4,Kbb) / ( tr(ji,jj,jk,jpnh4,Kbb) + concnnh4 ) + tr(ji,jj,jk,jpno3,Kbb)    &
         &        / ( tr(ji,jj,jk,jpno3,Kbb) + concnno3 ) * ( 1.0 - tr(ji,jj,jk,jpnh4,Kbb)   &
         &        / ( tr(ji,jj,jk,jpnh4,Kbb) + concnnh4 ) )
         zlim2  = tr(ji,jj,jk,jppo4,Kbb) / ( tr(ji,jj,jk,jppo4,Kbb) + concnpo4 )
         zlim3  = tr(ji,jj,jk,jpfer,Kbb) / ( tr(ji,jj,jk,jpfer,Kbb) +  6.E-11 ) 
         ztem1  = MAX( 0., ts(ji,jj,jk,jp_tem,Kmm) + 1.8 )
         ztem2  = ts(ji,jj,jk,jp_tem,Kmm) - 10.
         zetot1 = MAX( 0., etot_ndcy(ji,jj,jk) - 1.) / ( 4. + etot_ndcy(ji,jj,jk) ) * 30. / ( 30. + etot_ndcy(ji,jj,jk) ) 

         xfracal(ji,jj,jk) = caco3r * xlimphy(ji,jj,jk)     &
         &                   * ztem1 / ( 0.1 + ztem1 ) * MAX( 1., tr(ji,jj,jk,jpphy,Kbb)*1E6 )   &
            &                * ( 1. + EXP(-ztem2 * ztem2 / 25. ) )         &
            &                * zetot1 * MIN( 1., 50. / ( hmld(ji,jj) + rtrn ) )
         xfracal(ji,jj,jk) = MAX( 0.02, MIN( 0.8 , xfracal(ji,jj,jk) ) )
      END_3D
      !
      IF( lk_iomput .AND. knt == nrdttrc ) THEN        ! save output diagnostics
        CALL iom_put( "xfracal", xfracal(:,:,:) * tmask(:,:,:) )  ! euphotic layer deptht
        CALL iom_put( "LNnut"  , xlimphy(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LPnut"  , xlimpic(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LDnut"  , xlimdia(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LNFe"   , xlimnfe(:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "LPFe"   , xlimpfe(:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "LDFe"   , xlimdfe(:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "SIZEN"  , sizen  (:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "SIZEP"  , sizep  (:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "SIZED"  , sized  (:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "RASSN"  , zrassn (:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "RASSP"  , zrassp (:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "RASSD"  , zrassd (:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "LNNP"  , xlimnpn(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LDNP"  , xlimnpd(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LPNP"  , xlimnpp(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LDZnut"  , xlimdiaz(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LDZFe"   , xlimdzfe(:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "LDZNP"  , xlimnpdz(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "SIZEDZ"  , sizedz  (:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "RASSDZ"  , zrassdz (:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "LDT2nut"  , xlimdt2(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LDT2Fe"   , xlimdtfe(:,:,:) * tmask(:,:,:) )  ! Iron limitation term
        CALL iom_put( "LDT2NP"  , xlimnpdt(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "SIZEDT2"  , sizedt2  (:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "RASSDT"  , zrassdt2 (:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "LDSI"  , xlimsid(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "LDT2SI"  , xlimsidt(:,:,:) * tmask(:,:,:) )  ! Nutrient limitation term
        CALL iom_put( "damage"  , damage(:,:,:) * tmask(:,:,:) )  ! 
        CALL iom_put( "repair"  , repair(:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "pinhdt"  , pinhdt(:,:,:) * tmask(:,:,:) )  ! 
        CALL iom_put( "pinhd"  , pinhd(:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "xqfuncfecdt"  , xqfuncfecdt(:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "xqfuncfecd"  , xqfuncfecd(:,:,:) * tmask(:,:,:) )  !
        CALL iom_put( "xcoef2_diat" , xcoef2_diat(:,:,:) * tmask(:,:,:) )
        CALL iom_put( "xcoef2_dt2" , xcoef2_dt2(:,:,:) * tmask(:,:,:) )
        CALL iom_put( "PS_allo_dt", PS_allo_dt(:,:,:) * tmask(:,:,:) )
        CALL iom_put( "fvdtuptk", fvdtuptk(:,:,:) * tmask(:,:,:) )
        CALL iom_put( "PPRFe", PPRFe(:,:,:) * tmask(:,:,:) )
        CALL iom_put( "xcoef2_ppr" , xcoef2_ppr(:,:,:) * tmask(:,:,:) )
      ENDIF
      !
      IF( ln_timing )  CALL timing_stop('p7z_lim')
      !
   END SUBROUTINE p7z_lim


   SUBROUTINE p7z_lim_init
      !!----------------------------------------------------------------------
      !!                  ***  ROUTINE p7z_lim_init  ***
      !!
      !! ** Purpose :   Initialization of nutrient limitation parameters
      !!
      !! ** Method  :   Read the namp7zlim and nampisquota namelists and check
      !!      the parameters called at the first timestep (nittrc000)
      !!
      !! ** input   :   Namelist namp7zlim
      !!
      !!----------------------------------------------------------------------
      INTEGER :: ios                 ! Local integer output status for namelist read
      !!
      NAMELIST/namp7zlim/ concnno3, concpno3, concdno3, concnnh4, concpnh4, concdnh4,  &
         &                concnfer, concpfer, concdfer, concbfe, concnpo4, concppo4,   &
         &                concdpo4, concbno3, concbnh4, concbpo4, xsizedia, xsizepic,  &
         &                xsizephy, xsizern, xsizerp, xsizerd, xksi1, xksi2, xkdoc,    &
         &                caco3r, oxymin, concdzno3, concdznh4, concdzpo4,concdzfer,  &
         &                xsizerdz, xsizedz, Facul_lim, kustkaFe, maxFescale, maxPminscale,   &
         &                ln_tiue, ln_tpue, concdtno3, concdtnh4, concdtpo4, concdtfer, xsizedt2, xsizerdt, &
         &                FePSU_nano, ChlPSU_nano, FePSU_pico, ChlPSU_pico, FePSU_diat, ChlPSU_diat,  &
         &                FePSU_diaz, ChlPSU_diaz, FePSU_dt2, ChlPSU_dt2, PPRdt, damageswitch, repairswitch, &
         &                photoinh, Raven_FeResp, repaircost, kPPR
         !
      NAMELIST/namp7zquota/ qnnmin, qnnmax, qpnmin, qpnmax, qnpmin, qnpmax, qppmin,      &
         &                  qppmax, qndmin, qndmax, qpdmin, qpdmax, qfnmax, qfpmax, qfdmax,  &
         &                  qfnopt, qfpopt, qfdopt, qfdzopt, qndzmin, qndzmax, qpdzmin, qpdzmax, &
         &                  qfdzmax, qndtmin, qndtmax, qpdtmin, qpdtmax, qfdtopt, qfdtmax

      !!----------------------------------------------------------------------
      !
      READ  ( numnatp_ref, namp7zlim, IOSTAT = ios, ERR = 901)
901   IF( ios /= 0 ) CALL ctl_nam ( ios , 'namp7zlim in reference namelist' )
      !
      READ  ( numnatp_cfg, namp7zlim, IOSTAT = ios, ERR = 902 )
902   IF( ios >  0 ) CALL ctl_nam ( ios , 'namp7zlim in configuration namelist' )
      IF(lwm) WRITE ( numonp, namp7zlim )
      !
      IF(lwp) THEN                         ! control print
         WRITE(numout,*) ' '
         WRITE(numout,*) ' Namelist parameters for nutrient limitations, namp7zlim'
         WRITE(numout,*) ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
         WRITE(numout,*) '    mean rainratio                           caco3r    = ', caco3r
         WRITE(numout,*) '    NO3 half saturation of nanophyto         concnno3  = ', concnno3
         WRITE(numout,*) '    NO3 half saturation of picophyto         concpno3  = ', concpno3
         WRITE(numout,*) '    NO3 half saturation of diatoms           concdno3  = ', concdno3
         WRITE(numout,*) '    NH4 half saturation for phyto            concnnh4  = ', concnnh4
         WRITE(numout,*) '    NH4 half saturation for pico             concpnh4  = ', concpnh4
         WRITE(numout,*) '    NH4 half saturation for diatoms          concdnh4  = ', concdnh4
         WRITE(numout,*) '    PO4 half saturation for phyto            concnpo4  = ', concnpo4
         WRITE(numout,*) '    PO4 half saturation for pico             concppo4  = ', concppo4
         WRITE(numout,*) '    PO4 half saturation for diatoms          concdpo4  = ', concdpo4
         WRITE(numout,*) '    half saturation constant for Si uptake   xksi1     = ', xksi1
         WRITE(numout,*) '    half saturation constant for Si/C        xksi2     = ', xksi2
         WRITE(numout,*) '    half-sat. of DOC remineralization        xkdoc     = ', xkdoc
         WRITE(numout,*) '    Iron half saturation for nanophyto       concnfer  = ', concnfer
         WRITE(numout,*) '    Iron half saturation for picophyto       concpfer  = ', concpfer
         WRITE(numout,*) '    Iron half saturation for diatoms         concdfer  = ', concdfer
         WRITE(numout,*) '    size ratio for nanophytoplankton         xsizern   = ', xsizern
         WRITE(numout,*) '    size ratio for picophytoplankton         xsizerp   = ', xsizerp
         WRITE(numout,*) '    size ratio for diatoms                   xsizerd   = ', xsizerd
         WRITE(numout,*) '    NO3 half saturation of bacteria          concbno3  = ', concbno3
         WRITE(numout,*) '    NH4 half saturation for bacteria         concbnh4  = ', concbnh4
         WRITE(numout,*) '    Minimum size criteria for diatoms        xsizedia  = ', xsizedia
         WRITE(numout,*) '    Minimum size criteria for picophyto      xsizepic  = ', xsizepic
         WRITE(numout,*) '    Minimum size criteria for nanophyto      xsizephy  = ', xsizephy
         WRITE(numout,*) '    Fe half saturation for bacteria          concbfe   = ', concbfe
         WRITE(numout,*) '    halk saturation constant for anoxia       oxymin   =' , oxymin
         WRITE(numout,*) '    NO3 half saturation of diazotrophs       concdzno3 = ', concdzno3
         WRITE(numout,*) '    NH4 half saturation of diazotrophs       concdznh4 = ', concdznh4
         WRITE(numout,*) '    PO4 half saturation of diazotrophs       concdzpo4 = ', concdzpo4
         WRITE(numout,*) '    Fe half saturation of diazotrophs        concdzfer = ', concdzfer
         WRITE(numout,*) '    Size ratio for diazotrophs               xsizerdz  = ', xsizerdz
         WRITE(numout,*) '    Minimum size criteria for diazotrophs    xsizedz   = ', xsizedz
         WRITE(numout,*) '    Diazo Facultative limit                  Facul_lim = ', Facul_lim
         WRITE(numout,*) '    Kustka Fe limitation of diazos           kustkaFe  = ', kustkaFe
         WRITE(numout,*) '    Max Fe cost of nfix can be scaled      maxFescale  = ', maxFescale
         WRITE(numout,*) '    Max QPmin can be scaled              maxPminscale  = ', maxPminscale
         WRITE(numout,*) '    turn temp dependence of nfix fe cost     ln_tiue   = ', ln_tiue
         WRITE(numout,*) '    turn temp dependence of nfix QPmin       ln_tpue   = ', ln_tpue
         ! Southern Ocean Diatom
         WRITE(numout,*) '    NO3 half saturation of SO diatoms     concdtno3    = ', concdtno3
         WRITE(numout,*) '    NH4 half saturation of SO diatoms     concdtnh4    = ', concdtnh4
         WRITE(numout,*) '    PO4 half saturation of SO diatoms     concdtpo4    = ', concdtpo4
         WRITE(numout,*) '    Iron half saturation of SO diatoms     concdtfer   = ', concdtfer
         WRITE(numout,*) '    Size ratio for SO Diatoms               xsizerdt   = ', xsizerdt
         WRITE(numout,*) '    Minimum size criteria for SO diatoms    xsizedt2   = ', xsizedt2
         ! Light Harvesting parameters
         WRITE(numout,*) '    Atoms of Fe per PSU of nanophyto      FePSU_nano   = ', FePSU_nano
         WRITE(numout,*) '    Chl per PSU of nanophyto              ChlPSU_nano  = ', ChlPSU_nano
         WRITE(numout,*) '    Atoms of Fe per PSU of picophyto      FePSU_pico   = ', FePSU_pico
         WRITE(numout,*) '    Chl per PSU of picophyto              ChlPSU_pico  = ', ChlPSU_pico
         WRITE(numout,*) '    Atoms of Fe per PSU of diatoms        FePSU_diat   = ', FePSU_diat
         WRITE(numout,*) '    Chl per PSU of diatoms                ChlPSU_diat  = ', ChlPSU_diat
         WRITE(numout,*) '    Atoms of Fe per PSU of diazotrophs    FePSU_diaz   = ', FePSU_diaz
         WRITE(numout,*) '    Chl per PSU of diazotrophs            ChlPSU_diaz  = ', ChlPSU_diaz
         WRITE(numout,*) '    Atoms of Fe per SO diatoms            FePSU_dt2    = ', FePSU_dt2
         WRITE(numout,*) '    Chl per PSU of SO diatoms             ChlPSU_dt2   = ', ChlPSU_dt2
         ! Photosystem damage repair feedback
         WRITE(numout,*) '    Proteorhodopsin affect of SO Diatoms       PPRdt   = ', PPRdt
         WRITE(numout,*) '    Photodamage of SO diatoms           damageswitch   = ', damageswitch
         WRITE(numout,*) '    Repair of PS by SO diatoms          repairswitch   = ', repairswitch
         WRITE(numout,*) '    Photoinhibition constant            photoinh       = ', photoinh
         WRITE(numout,*) '    Energetic cost to repair            repaircost     = ', repaircost
         WRITE(numout,*) '    Half Saturation of Festress for PPR kPPR           = ', kPPR
         ! Fe cost of respiration from Raven (1988) 
         WRITE(numout,*) '    Respiration Fe investment           Raven_FeResp   = ', Raven_FeResp
      ENDIF

      READ  ( numnatp_ref, namp7zquota, IOSTAT = ios, ERR = 903)
903   IF( ios /= 0 ) CALL ctl_nam ( ios , 'nampisquota in reference namelist' )
      !
      READ  ( numnatp_cfg, namp7zquota, IOSTAT = ios, ERR = 904 )
904   IF( ios >  0 ) CALL ctl_nam ( ios , 'nampisquota in configuration namelist' )
      IF(lwm) WRITE ( numonp, namp7zquota )
      !
      IF(lwp) THEN                         ! control print
         WRITE(numout,*) ' '
         WRITE(numout,*) ' Namelist parameters for nutrient limitations, namp7zquota'
         WRITE(numout,*) ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
         WRITE(numout,*) '    optimal Fe quota for nano.               qfnopt    = ', qfnopt
         WRITE(numout,*) '    optimal Fe quota for pico.               qfpopt    = ', qfpopt
         WRITE(numout,*) '    Optimal Fe quota for diatoms             qfdopt    = ', qfdopt
         WRITE(numout,*) '    Minimal N quota for nano                 qnnmin    = ', qnnmin
         WRITE(numout,*) '    Maximal N quota for nano                 qnnmax    = ', qnnmax
         WRITE(numout,*) '    Minimal P quota for nano                 qpnmin    = ', qpnmin
         WRITE(numout,*) '    Maximal P quota for nano                 qpnmax    = ', qpnmax
         WRITE(numout,*) '    Minimal N quota for pico                 qnpmin    = ', qnpmin
         WRITE(numout,*) '    Maximal N quota for pico                 qnpmax    = ', qnpmax
         WRITE(numout,*) '    Minimal P quota for pico                 qppmin    = ', qppmin
         WRITE(numout,*) '    Maximal P quota for pico                 qppmax    = ', qppmax
         WRITE(numout,*) '    Minimal N quota for diatoms              qndmin    = ', qndmin
         WRITE(numout,*) '    Maximal N quota for diatoms              qndmax    = ', qndmax
         WRITE(numout,*) '    Minimal P quota for diatoms              qpdmin    = ', qpdmin
         WRITE(numout,*) '    Maximal P quota for diatoms              qpdmax    = ', qpdmax
         WRITE(numout,*) '    Maximal Fe quota for nanophyto.          qfnmax    = ', qfnmax
         WRITE(numout,*) '    Maximal Fe quota for picophyto.          qfpmax    = ', qfpmax
         WRITE(numout,*) '    Maximal Fe quota for diatoms             qfdmax    = ', qfdmax
         WRITE(numout,*) '    optimal Fe quota for diazotrophs         qfdzopt   = ', qfdzopt 
         WRITE(numout,*) '    Minimal N quota for diazotrophs          qndzmin   = ', qndzmin
         WRITE(numout,*) '    Maximal N quota for diazotrophs          qndzmax   = ', qndzmax
         WRITE(numout,*) '    Minimal P quota for diazotrophs          qpdzmin   = ', qpdzmin
         WRITE(numout,*) '    Maximal P quota for diazotrophs          qpdzmax   = ', qpdzmax
         WRITE(numout,*) '    Maximal Fe quota for diazotrophs         qfdzmax   = ', qfdzmax
      ! Southern Ocean Diatoms
         WRITE(numout,*) '    optimal Fe quota for SO Diatoms       qfdtopt      = ', qfdtopt
         WRITE(numout,*) '    Minimal N quota for SO Diatoms        qndtmin      = ', qndtmin
         WRITE(numout,*) '    Maximal N quota for SO Diatoms        qndtmax      = ', qndtmax
         WRITE(numout,*) '    Minimal P quota for SO Diatoms        qpdtmin      = ', qpdtmin
         WRITE(numout,*) '    Maximal P quota for SO Diatoms        qpdtmax      = ', qpdtmax
         WRITE(numout,*) '    Maximal Fe quota for SO Diatoms       qfdtmax      = ', qfdtmax
      ENDIF
      !
      ! Metabolic cost of nitrate and ammonium utilisation
      xpsino3  = 2.3 * rno3
      xpsinh4  = 1.8 * rno3
      xpsiuptk = 1.0 / 6.625
      ! Diazotrophy (biosynthesis on N2)
      xpsinfix = (2.0 / 0.7) * 2.3 * rno3
      !
      nitrfac (:,:,jpk) = 0._wp
      nitrfac2(:,:,jpk) = 0._wp
      xfracal (:,:,jpk) = 0._wp
      xlimphy (:,:,jpk) = 0._wp
      xlimpic (:,:,jpk) = 0._wp
      xlimdia (:,:,jpk) = 0._wp
      xlimnfe (:,:,jpk) = 0._wp
      xlimpfe (:,:,jpk) = 0._wp
      xlimdfe (:,:,jpk) = 0._wp
      sizen   (:,:,jpk) = 0._wp
      sizep   (:,:,jpk) = 0._wp
      sized   (:,:,jpk) = 0._wp
      ! Diazotrophy
      xlimdiaz(:,:,jpk) = 0._wp
      xlimdzfe(:,:,jpk) = 0._wp
      sizedz  (:,:,jpk) = 0._wp
      ! Southern Oceam Diatom
      xlimdt2(:,:,jpk) = 0._wp
      xlimdtfe(:,:,jpk) = 0._wp
      sizedt2  (:,:,jpk) = 0._wp
      !
      !
   END SUBROUTINE p7z_lim_init


   INTEGER FUNCTION p7z_lim_alloc()
      !!----------------------------------------------------------------------
      !!                     ***  ROUTINE p7z_lim_alloc  ***
      !!----------------------------------------------------------------------
      USE lib_mpp , ONLY: ctl_stop
      INTEGER ::   ierr(2)        ! Local variables
      !!----------------------------------------------------------------------
      ierr(:) = 0
      !
      !*  Biological arrays for phytoplankton growth
      ALLOCATE( xpicono3(jpi,jpj,jpk), xpiconh4(jpi,jpj,jpk),       &
         &      xpicopo4(jpi,jpj,jpk), xpicodop(jpi,jpj,jpk),       &
         &      xnanodop(jpi,jpj,jpk), xdiatdop(jpi,jpj,jpk),       &
         &      xpicofer(jpi,jpj,jpk), xlimpfe (jpi,jpj,jpk),       &
         &      fvnuptk (jpi,jpj,jpk), fvduptk (jpi,jpj,jpk),       &
         &      xlimphys(jpi,jpj,jpk), xlimdias(jpi,jpj,jpk),       &
         &      xlimnpp (jpi,jpj,jpk), xlimnpn (jpi,jpj,jpk),       &
         &      xlimnpd (jpi,jpj,jpk),                              &
         &      xlimpics(jpi,jpj,jpk), xqfuncfecp(jpi,jpj,jpk),     &
         &      fvpuptk (jpi,jpj,jpk), xlimpic (jpi,jpj,jpk),       &
         &      xdiazno3(jpi,jpj,jpk), xdiaznh4(jpi,jpj,jpk),       &
         &      xdiazpo4(jpi,jpj,jpk), xdiazdop(jpi,jpj,jpk),       &
         &      xdiazfer(jpi,jpj,jpk), xlimdiaz(jpi,jpj,jpk),       &
         &      xlimdzfe(jpi,jpj,jpk), fvdzuptk(jpi,jpj,jpk),       &
         &      xlimdzp(jpi,jpj,jpk),  xlimdiazo(jpi,jpj,jpk),      &
         &      qfemindz(jpi,jpj,jpk), qfenfixdz(jpi,jpj,jpk),      &
         &      xlimnpdz(jpi,jpj,jpk), Fe_scale_nfix(jpi,jpj,jpk),  &
         &      xqfuncfecdz(jpi,jpj,jpk),                          &
         &      Pmin_scale_nfix(jpi,jpj,jpk),                       &
         &      xdt2no3(jpi,jpj,jpk), xdt2nh4(jpi,jpj,jpk),       &
         &      xdt2po4(jpi,jpj,jpk), xdt2dop(jpi,jpj,jpk),       &
         &      xdt2fer(jpi,jpj,jpk), xlimdtfe (jpi,jpj,jpk),       &
         &      fvdtuptk (jpi,jpj,jpk), xlimdt2s(jpi,jpj,jpk),      &
         &      xlimdt2 (jpi,jpj,jpk), xqfuncfecdt(jpi,jpj,jpk),       &
         &      xlimdtsi (jpi,jpj,jpk), xlimnpdt(jpi,jpj,jpk),      &
         &      photodamage(jpi,jpj,jpk), repair(jpi,jpj,jpk),        &
         &      damage(jpi,jpj,jpk), pinhn(jpi,jpj,jpk),            &
         &      pinhp(jpi,jpj,jpk), pinhd(jpi,jpj,jpk),             &
         &      pinhdz(jpi,jpj,jpk), pinhdt(jpi,jpj,jpk),           &
         &      PS_allo_dt(jpi,jpj,jpk),                           &
         &      xcoef2_nano(jpi,jpj,jpk), FeResp_nano(jpi,jpj,jpk), &
         &      xcoef2_pico(jpi,jpj,jpk), FeResp_pico(jpi,jpj,jpk), &
         &      xcoef2_diat(jpi,jpj,jpk), FeResp_diat(jpi,jpj,jpk), &
         &      xcoef2_diaz(jpi,jpj,jpk), FeResp_diaz(jpi,jpj,jpk), &
         &      xcoef2_dt2(jpi,jpj,jpk), FeResp_dt2(jpi,jpj,jpk),   &
         &      festress_dt(jpi,jpj,jpk), PPRFe1(jpi,jpj,jpk),       &
         &      xlimsid (jpi,jpj,jpk), xlimsidt (jpi,jpj,jpk), xcoef2_ppr(jpi,jpj,jpk),  STAT=ierr(1) )
         !
      !*  Minimum/maximum quotas of phytoplankton
      ALLOCATE( xqnnmin (jpi,jpj,jpk), xqnnmax(jpi,jpj,jpk),       &
         &      xqpnmin (jpi,jpj,jpk), xqpnmax(jpi,jpj,jpk),       &
         &      xqnpmin (jpi,jpj,jpk), xqnpmax(jpi,jpj,jpk),       &
         &      xqppmin (jpi,jpj,jpk), xqppmax(jpi,jpj,jpk),       &
         &      xqndmin (jpi,jpj,jpk), xqndmax(jpi,jpj,jpk),       &
         &      xqpdmin (jpi,jpj,jpk), xqpdmax(jpi,jpj,jpk),       &
         &      xqndzmin (jpi,jpj,jpk), xqndzmax(jpi,jpj,jpk),     &
         &      xqpdzmin (jpi,jpj,jpk), xqpdzmax(jpi,jpj,jpk),     &
         &      xqndtmin (jpi,jpj,jpk), xqndtmax(jpi,jpj,jpk),       &
         &      xqpdtmin (jpi,jpj,jpk), xqpdtmax(jpi,jpj,jpk),   STAT=ierr(2) )
         !
      p7z_lim_alloc = MAXVAL( ierr )
      !
      IF( p7z_lim_alloc /= 0 ) CALL ctl_stop( 'STOP', 'p7z_lim_alloc : failed to allocate arrays.' )
      !
   END FUNCTION p7z_lim_alloc
   !!======================================================================
END MODULE p7zlim
