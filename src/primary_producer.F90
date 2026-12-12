#include "fabm_driver.h"

! -----------------------------------------------------------------------------
! This is a generic model for primary producers - P1, P2, P3, P4 in ERSEM.
! -----------------------------------------------------------------------------
! Silicate use (P1) is optional - it is activated by setting the "use_Si" flag
! in the run-time configuration.
!
! Calcification (P2) is optional - it is activated by setting the "calcify"
! flag in the run-time configuration. Preprocessor symbol CALC is no longer
! used.
!
! The model can be switched from a constant ratio between labile and semi-
! labile dissolved organic matter production to a dynamic ratio by setting the
! "docdyn" flag in the run-time configuration. Preprocessor symbol DOCDYN
! is no longer used.
!
! Iron use is controlled by use_iron defined in ersem/shared.F90.
!
! CO2-enhanced photosynthesis is controlled by runtime switch cenh.
! -----------------------------------------------------------------------------

module ersem_primary_producer

   use fabm_types
   use fabm_particle

   use ersem_shared
   use ersem_pelagic_base
   use benthos_shared_laws, only: o2_limit   ! jsasaki 2026-11-22: O2 limitation of rest respiration (isw_o2lim)

   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_primary_producer
      ! NB: own state variables (c,n,p,s,f,chl) are added implicitly by deriving from type_ersem_pelagic_base!

      ! Identifiers for state variables of other models
      type (type_state_variable_id) :: id_O3c,id_O2o,id_TA                  ! dissolved inorganic carbon, oxygen, total alkalinity
      type (type_state_variable_id) :: id_N1p,id_N3n,id_N4n,id_N5s,id_N7f   ! nutrients: phosphate, nitrate, ammonium, silicate, iron
      type (type_state_variable_id) :: id_R1c,id_R1p,id_R1n,id_R2c          ! dissolved organic carbon (R1: labile, R2: semi-labile)
      integer :: isw_dom_cnp
      type(type_state_variable_id) :: id_R2n, id_R2p
      type (type_state_variable_id) :: id_RPc,id_RPp,id_RPn,id_RPs,id_RPf   ! particulate organic carbon
      type (type_state_variable_id) :: id_L2c                               ! Free calcite (liths) - used by calcifiers only

      ! Environmental dependencies
      type (type_dependency_id)            :: id_parEIR,id_ETW   ! PAR and temperature
      type (type_dependency_id)            :: id_RainR           ! Rain ratio - used by calcifiers only
      type (type_horizontal_dependency_id) :: id_pco2a3          ! Atmospheric pCO2 - used only if cenh is active

      ! Identifiers for diagnostic variables
      type (type_diagnostic_variable_id) :: id_fO3PIc  ! Gross primary production rate
      type (type_diagnostic_variable_id) :: id_fPIO3c  ! Respiration rate
      type (type_diagnostic_variable_id) :: id_fN3PIn,id_fN4PIn,id_fN1PIp,id_fN5PIs  ! nutrient uptake
      type (type_diagnostic_variable_id) :: id_netPI   ! Net primary production rate
      type (type_diagnostic_variable_id) :: id_lD      ! Cell-bound calcite - used by calcifiers only
      type (type_diagnostic_variable_id) :: id_o2lim_rainr   ! jsasaki 2026-11-26: rev53 E1: effective rain ratio of the added lysis (isw_o2lim = 1 and calcify only)
      type (type_diagnostic_variable_id) :: id_O3L2c   ! Calcification
      type (type_diagnostic_variable_id) :: id_fPIRPc,id_fPIRPn,id_fPIRPp,id_fPIRPs  ! Total loss to Particulate detritus
      type (type_diagnostic_variable_id) :: id_fPIR1c,id_fPIR1n,id_fPIR1p ! Total loss to labile dissovled detritus
      type (type_diagnostic_variable_id) :: id_fPIR2c  ! Total loss to non-labile dissovled detritus

!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
      logical :: receipts51=.false.
      type(type_state_variable_id) :: id_gross51,id_resp51
      type(type_diagnostic_variable_id) :: id_temp51,id_quota51,id_si51,id_pi51,id_cap51
      real(rk) :: unused51
! jsasaki 2026-11-14: rev51 END ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
      logical :: closure49=.false.
      real(rk) :: eps49=0._rk
      type(type_dependency_id) :: id_budget49
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
      ! Parameters (described in subroutine initialize, below)
      real(rk) :: sum
      real(rk) :: q10,srs,pu_ea,pu_ra,chs,qnlc,qplc,xqcp
      real(rk) :: xqcn,xqn,xqp,qun3,qun4,qurp,qsc,esni,snplux
      real(rk) :: resm,sdo
      real(rk) :: alpha,beta,phim
      ! jsasaki 2026-10-11: Stage Y diagnostic: isw_o2inh = 1 divides the gross productivity by 1 + max(0, O2 - o2ref_inh)/K_o2inh; 0 (default): bit-identical
      integer  :: isw_o2inh
      real(rk) :: o2ref_inh, K_o2inh
      !---> jsasaki 2026-11-22: O2 limitation of rest respiration (TB-FVCOM box-ersem docs/plankton_o2_limitation.md 5.1)
      integer  :: isw_o2lim
      real(rk) :: o2lim_K, o2lim_n, o2lim_sdm
      type (type_diagnostic_variable_id) :: id_o2lim_F, id_o2lim_loss
      !<--- jsasaki 2026-11-22
      real(rk) :: R1R2,uB1c_O2,urB1_O2
      real(rk) :: qflc,qfRc,qurf
      integer :: Limnut
      integer :: iswTemp
      real(rk) :: Tmin, Topt, Tmax
      integer :: iswNutUptake
      real(rk) :: KsN, KsP
      real(rk) :: ctmi_a, ctmi_b   ! precomputed polynomial CTMI coefficients
      real(rk) :: pe_RP_lysis  ! minimum POM fraction of lysis products (jsasaki 2026-03-03)
      real(rk) :: exud_qn, exud_qp
      type(type_diagnostic_variable_id) :: id_fPIR2n, id_fPIR2p
      type(type_diagnostic_variable_id) :: id_exud_cut_n, id_exud_cut_p
      real(rk) :: exc_R1       ! fraction of excreted carbon sent to R1 under docdyn
      logical :: use_Si, calcify, docdyn, cenh

      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer :: isw_ledger
      type (type_diagnostic_variable_id) :: id_ledger_calcify_L2c, id_ledger_calcify_O3c, id_ledger_calcify_TA
      type (type_diagnostic_variable_id) :: id_ledger_growth_O3c, id_ledger_growth_O2o
      type (type_diagnostic_variable_id) :: id_ledger_puptake_N1p, id_ledger_puptake_TA
      type (type_diagnostic_variable_id) :: id_ledger_nuptake_N3n, id_ledger_nuptake_N4n, id_ledger_nuptake_TA
      type (type_diagnostic_variable_id) :: id_ledger_suptake_N5s
      !---> jsasaki 2026-11-25: port of muse rev52 isw_no3red (muse docs/carb_s10m/rev52/design.md 2.4, 12 M2/M3): 1 = nitrate
      ! assimilated by the producer returns 2 O2 per N (nitrate to amine is 8 e-: the O2-side equivalent of the 2 C per N reductant
      ! of the MUSE bed producers under the CH2O convention; carbon, N and TA untouched); 0 (default) = former behaviour
      integer :: isw_no3red
      type (type_diagnostic_variable_id) :: id_ledger_no3red_O2o
      !<--- jsasaki 2026-11-25
      ! jsasaki 2026-11-28: aggregation_sinking.md 4.3, 5.1: 1 = zero-stock-safe producer for the aggregate pool P1A (no background
      ! carbon, empty-stock ratios guarded so that an empty pool has exactly zero biological sources); 0 (default) = former behaviour
      integer :: isw_agg_pool
      !---> jsasaki 2026-12-07: TB-FVCOM box-ersem T53 (docs/aggregate_size_t53.md): size-dependent sinking of the aggregate
      ! pool. isw_wsize = 1 (only with isw_agg_pool = 1) adds the state N, the aggregate number in units of the carbon of one
      ! reference aggregate (mg C/m^3); r = (c + wsize_eps)/(N + wsize_eps) >= 1 is the mean aggregate carbon over the
      ! reference, and the sinking velocity is rm * r**wsize_b (Stokes with a fractal aggregate), capped at wsize_max; N sinks
      ! and deposits at the same velocity (removed at the bed, no target). 0 (default) = former behaviour, no N.
      integer  :: isw_wsize
      real(rk) :: wsize_b, wsize_max, wsize_eps
      ! jsasaki 2026-12-07: T53: senescence of the aggregate pool (sinking aggregates die and decompose in the water):
      ! extra lysis m_agg (1/d, nutrient-independent) whose products are particulate in the fraction pe_mort (the rest
      ! labile DOM, R1); m_agg = 0 (default) = former behaviour
      real(rk) :: m_agg, pe_mort
      type (type_state_variable_id)      :: id_nagg
      !<--- jsasaki 2026-12-07
      !---> jsasaki 2026-12-09: TB-FVCOM box-ersem T53 (docs/aggregate_size_t53.md, 2019 switched-loss experiments):
      ! delayed density-dependent lysis (virus or parasite response to a dense bloom). The state H (dimensionless, 0..1)
      ! relaxes with the time scale dd_tau towards S = Chl**dd_n/(Chl**dd_n + dd_K**dd_n) of the producer's own
      ! chlorophyll; the extra lysis m_dd*H (1/d) joins the stress lysis sdo (same products). The lag lets the loss
      ! stay off during the rise and persist after the peak. m_dd = 0 (default) = former behaviour, no H.
      ! dd_mode 2 (epidemic; 2026-12-09, the relaxation form only plateaus at dd_K in the 2019 tests): H is an infection
      ! level that grows on a dense host and decays slowly, dH/dt = dd_g*S*(H + dd_h0)*(1 - H) - dd_d*H, so the loss
      ! keeps rising after the peak and persists while the host falls (dd_h0: seed of the infection).
      integer  :: dd_mode
      real(rk) :: m_dd, dd_K, dd_n, dd_tau, dd_g, dd_d, dd_h0
      type (type_state_variable_id)      :: id_hdd
      type (type_diagnostic_variable_id) :: id_dd_loss
      !<--- jsasaki 2026-12-09

   contains

      ! Model procedures
      procedure :: initialize
      procedure :: do
      procedure :: get_vertical_movement
      procedure :: get_sinking_rate
      procedure :: do_bottom => pp_do_bottom   ! jsasaki 2026-12-07: T53: adds the deposition of N (isw_wsize = 1)

   end type type_ersem_primary_producer

   !---> jsasaki 2026-11-24: rev52 T10: storage of the accepted-extent counters of P1-P4 in a child model without rates. The counters were
   ! internal states of the producer, so a grazer applied its specific prey loss to them (FABM builds a prey's state list from its
   ! internal state links without "/"); as states of a child, coupled back to the parent, they are no longer in that list
   type, extends(type_base_model) :: type_ersem_receipts51_store
      type(type_state_variable_id) :: id_gross51, id_resp51
   contains
      procedure :: initialize => receipts51_store_initialize
   end type type_ersem_receipts51_store
   !<--- jsasaki 2026-11-24

   ! Constants
   real(rk),parameter :: ChlCmin = 0.002_rk

contains

   !---> jsasaki 2026-11-24: rev52 T10: the child registers the two counters (mmol C m-3, initial value 0); it has no source terms
   subroutine receipts51_store_initialize(self,configunit)
      class (type_ersem_receipts51_store),intent(inout),target :: self
      integer,                            intent(in)           :: configunit
      call self%register_state_variable(self%id_gross51,'accepted_gross51','mmol C/m^3','accepted gross production',initial_value=0._rk)
      call self%register_state_variable(self%id_resp51,'accepted_resp51','mmol C/m^3','accepted respiration',initial_value=0._rk)
   end subroutine receipts51_store_initialize
   !<--- jsasaki 2026-11-24

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_primary_producer),intent(inout),target :: self
      integer,                            intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
      real(rk) :: c0,EPS,iopABS,iopBBS,rm
      class (type_ersem_receipts51_store),pointer :: receipts51_store ! jsasaki 2026-11-24: rev52 T10: child model holding the counters
!EOP
!-----------------------------------------------------------------------
!BOC
      ! Obtain the values of all model parameters from FABM.
      ! Specify the long name and units of the parameters, which could be used by FABM (or its host)
      ! to present parameters to the user for configuration (e.g., through a GUI)
      call self%get_parameter(self%sum,   'sum',  '1/d',        'maximum specific productivity at reference temperature')
      call self%get_parameter(self%q10,   'q10',  '-',          'Q_10 temperature coefficient')
      call self%get_parameter(self%Tref,  'Tref', 'degrees_Celsius', &
         'reference temperature for Q10 function', default=20.0_rk)
      ! jsasaki 2026-11-22: box-ersem ERSEM issue 1: option 3 (Rosso et al. 1993 CTMI, valid for Topt > (Tmin+Tmax)/2); 1 and 2 unchanged
      ! jsasaki 2026-12-07: TB-FVCOM box-ersem T53: option 4 = no temperature control (factor 1 for growth and rest respiration;
      ! the winter hypothesis that the producer is not limited by temperature); 1-3 unchanged
      call self%get_parameter(self%iswTemp,'iswTemp','',          'temperature response (1: Q10 with high-T suppression, 2: cubic cardinal temperature model, &
                              &3: Rosso CTMI, 4: none (factor 1))', default=1,minimum=1,maximum=4)
      call self%get_parameter(self%Tmin,  'Tmin', 'degrees_Celsius','minimum temperature for growth (CTMI only)',default=0.0_rk)
      call self%get_parameter(self%Topt,  'Topt', 'degrees_Celsius','optimal temperature for growth (CTMI only)',default=20.0_rk)
      call self%get_parameter(self%Tmax,  'Tmax', 'degrees_Celsius','maximum temperature for growth (CTMI only)',default=35.0_rk)
      ! Validate CTMI cardinal temperature ordering and precompute polynomial coefficients
      ! jsasaki 2026-11-22: box-ersem ERSEM issue 1: the ordering checks apply to options 2 and 3
      if (self%iswTemp == 2 .or. self%iswTemp == 3) then   ! jsasaki 2026-12-07: T53: not for option 4
         if (self%Tmin >= self%Topt) &
            call self%fatal_error('initialize', 'CTMI requires Tmin < Topt')
         if (self%Topt >= self%Tmax) &
            call self%fatal_error('initialize', 'CTMI requires Topt < Tmax')
      end if
      if (self%iswTemp == 2) then
         block
            real(rk) :: a, b, ab2
            character(len=256) :: msg   ! jsasaki 2026-11-22: box-ersem ERSEM issue 1
            a = self%Topt - self%Tmin
            b = self%Topt - self%Tmax
            ab2 = (a * b)**2
            self%ctmi_a = -(a + b) / ab2
            self%ctmi_b = (a * b + (a + b) * self%Topt) / ab2
            !---> jsasaki 2026-11-22: box-ersem ERSEM issue 1: the cubic has a third root T3 = Topt + a b/(a + b) inside
            ! (Tmin, Tmax) unless (2 Tmin + Tmax)/3 <= Topt <= (Tmin + 2 Tmax)/3; between Tmin and T3 (Topt in the upper third)
            ! or between T3 and Tmax (lower third) the cubic is negative and the clamp below returns zero growth AND zero rest
            ! respiration. Report it (behaviour unchanged); iswTemp = 3 is the curve without this window.
            if (3.0_rk*self%Topt > self%Tmin + 2.0_rk*self%Tmax .or. 3.0_rk*self%Topt < 2.0_rk*self%Tmin + self%Tmax) then
               write (msg,'(a,f8.3,a,f8.3,a,f8.3,a)') 'iswTemp = 2: the cubic temperature response has a third root at ', &
                  self%Topt + a*b/(a + b), ' degC inside (Tmin, Tmax) = (', self%Tmin, ',', self%Tmax, &
                  '): growth and rest respiration are zero on one side of it; iswTemp = 3 avoids this when Topt > (Tmin + Tmax)/2'
               call self%log_message(trim(msg))
            end if
            !<--- jsasaki 2026-11-22
         end block
      end if
      ! jsasaki 2026-11-22: box-ersem ERSEM issue 1: the Rosso denominator is negative on [Tmin, Tmax] iff 2 Topt > Tmin + Tmax
      if (self%iswTemp == 3 .and. 2.0_rk*self%Topt <= self%Tmin + self%Tmax) &
         call self%fatal_error('initialize', 'iswTemp = 3 (Rosso CTMI) requires Topt > (Tmin + Tmax)/2')
      call self%get_parameter(self%iswNutUptake,'iswNutUptake','', &
                              'nutrient uptake (1: linear affinity, 2: Michaelis-Menten saturation)',default=1,minimum=1,maximum=2)
      call self%get_parameter(self%KsN,  'KsN', 'mmol N/m^3','half-saturation for DIN uptake (iswNutUptake=2 only)',default=1.0_rk,minimum=1.0e-6_rk)
      call self%get_parameter(self%KsP,  'KsP', 'mmol P/m^3','half-saturation for phosphate uptake (iswNutUptake=2 only)',default=0.5_rk,minimum=1.0e-6_rk)
      call self%get_parameter(self%srs,   'srs',  '1/d',        'specific rest respiration at reference temperature')
      call self%get_parameter(self%pu_ea, 'pu_ea','-',          'excreted fraction of primary production')
      call self%get_parameter(self%pu_ra, 'pu_ra','-',          'respired fraction of primary production')
      call self%get_parameter(self%qnlc,  'qnlc', 'mmol N/mg C','minimum nitrogen to carbon ratio')
      call self%get_parameter(self%qplc,  'qplc', 'mmol P/mg C','minimum phosphorus to carbon ratio')
      call self%get_parameter(self%xqcp,  'xqcp', '-',          'threshold for phosphorus limitation (relative to Redfield ratio)')
      call self%get_parameter(self%xqcn,  'xqcn', '-',          'threshold for nitrogen limitation (relative to Redfield ratio)')
      call self%get_parameter(self%xqp,   'xqp',  '-',          'maximum phosphorus to carbon ratio (relative to Redfield ratio)')
      call self%get_parameter(self%xqn,   'xqn',  '-',          'maximum nitrogen to carbon ratio (relative to Redfield ratio)')
      call self%get_parameter(self%qun3,  'qun3', 'm^3/mg C/d', 'nitrate affinity')
      call self%get_parameter(self%qun4,  'qun4', 'm^3/mg C/d', 'ammonium affinity')
      call self%get_parameter(self%qurp,  'qurp', 'm^3/mg C/d', 'phosphate affinity')
      call self%get_parameter(self%snplux,'snplux','1/d',       'specific tendency of luxury uptake of nutrients towards maximum quota',default=1.0_rk)
      call self%get_parameter(self%use_Si,'use_Si','',          'use silicate',default=.false.)
      if (self%use_Si) then
         call self%get_parameter(self%qsc,'qsc', 'mmol Si/mg C','maximum silicate to carbon ratio')
         call self%get_parameter(self%chs,'chs', 'mmol/m^3',    'Michaelis-Menten constant for silicate limitation')
      end if
      call self%get_parameter(self%sdo,   'sdo',  '1/d',        '1.1 of minimal specific lysis rate')
      ! Minimum particulate fraction of lysis products (jsasaki 2026-03-03)
      ! Default=0 preserves original ERSEM behavior (DOM-dominant lysis).
      ! For eutrophic estuaries with diatom-dominant sinking, set 0.5-0.8.
      call self%get_parameter(self%pe_RP_lysis, 'pe_RP_lysis', '-', &
         'minimum particulate fraction of lysis products', default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%alpha, 'alpha','mg C m^2/mg Chl/W/d', 'initial slope of PI-curve')
      call self%get_parameter(self%beta,  'beta', 'mg C m^2/mg Chl/W/d','photoinhibition parameter')
      call self%get_parameter(self%phim,  'phim', 'mg Chl/mg C','maximum effective chlorophyll to carbon photosynthesis ratio')
      call self%get_parameter(self%Limnut,'Limnut','',          'nitrogen-phosphorus colimitation formulation (0: geometric mean, 1: minimum, 2: harmonic mean)',minimum=0,maximum=2)
      call self%get_parameter(self%docdyn,'docdyn','','use dynamic ratio of labile to semi-labile DOM production', default=.false.)
      call self%get_parameter(self%exc_R1, 'exc_R1', '-', &
         'labile fraction of excreted carbon under docdyn', default=0._rk, &
         minimum=0._rk, maximum=1._rk)
      ! NaN passes the parameter reader's bounds checks.
      if (.not.(self%exc_R1 >= 0._rk .and. self%exc_R1 <= 1._rk)) &
         call self%fatal_error('initialize', 'exc_R1 must be in [0,1]')
      if (.not.self%docdyn .and. self%exc_R1 /= 0._rk) &
         call self%fatal_error('initialize', 'nonzero exc_R1 requires docdyn=true')
      if (.not.self%docdyn) call self%get_parameter(self%R1R2,'R1R2','-','labile fraction of produced dissolved organic carbon')
      call self%get_parameter(self%isw_dom_cnp, 'isw_dom_cnp', '-', &
         'route explicit dissolved organic N and P', default=0, minimum=0, maximum=1)
      if (self%isw_dom_cnp == 1) then
         if (.not. self%docdyn) then
            if (.not. (self%R1R2 >= 0._rk .and. self%R1R2 <= 1._rk)) &
               call self%fatal_error('initialize', 'CNP requires R1R2 in [0,1]')
         end if
         call self%get_parameter(self%exud_qn, 'exud_qn', 'mmol N/mg C', &
            'exudate nitrogen quota', default=1._rk/(21.6_rk*CMass))
         call self%get_parameter(self%exud_qp, 'exud_qp', 'mmol P/mg C', &
            'exudate phosphorus quota', default=1._rk/(300._rk*CMass))
         if (.not. (min(self%exud_qn,self%exud_qp) >= 0._rk .and. &
                    self%exud_qn <= huge(1._rk) .and. self%exud_qp <= huge(1._rk))) &
            call self%fatal_error('initialize', 'exud_qn and exud_qp must be finite and nonnegative')
         call self%register_diagnostic_variable(self%id_fPIR2n, 'fPIR2n', 'mmol N/m^3/d', &
            'loss to semi-labile DON')
         call self%register_diagnostic_variable(self%id_fPIR2p, 'fPIR2p', 'mmol P/m^3/d', &
            'loss to semi-labile DOP')
         call self%register_diagnostic_variable(self%id_exud_cut_n, 'exud_cut_n', 'mmol N/m^3/d', &
            'exudate N withheld at quota floor')
         call self%register_diagnostic_variable(self%id_exud_cut_p, 'exud_cut_p', 'mmol P/m^3/d', &
            'exudate P withheld at quota floor')
      end if
      call self%get_parameter(self%uB1c_O2,'uB1c_O2','mmol O_2/mg C','oxygen produced per unit of carbon fixed')
      call self%get_parameter(self%urB1_O2,'urB1_O2','mmol O_2/mg C','oxygen consumed per unit of carbon respired')
      if (use_iron) then
         call self%get_parameter(self%qflc,'qflc','umol Fe/mg C','minimum iron to carbon ratio')
         call self%get_parameter(self%qfRc,'qfRc','umol Fe/mg C','maximum/optimal iron to carbon ratio')
         call self%get_parameter(self%qurf,'qurf','m^3/mg C/d',  'specific affinity for iron')
      end if
      call self%get_parameter(EPS,     'EPS',    'm^2/mg C','specific shortwave attenuation', default=4.E-4_rk)
      call self%get_parameter(iopABS,  'iopABS', 'm^2/mg Chl','specific shortwave absorption', default=8.E-3_rk)
      call self%get_parameter(iopBBS,  'iopBBS', 'm^2/mg Chl','specific shortwave backscatter', default=3.E-3_rk)
      call self%get_parameter(c0,          'c0',     'mg C/m^3','background carbon concentration', default=0.0_rk)
      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.1: zero-stock-safe pool (P1A): no background of any constituent
      call self%get_parameter(self%isw_agg_pool, 'isw_agg_pool', '', &
           'zero-stock-safe aggregate pool: no background carbon, guarded empty-stock ratios (0: off (former), 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_agg_pool == 1) c0 = 0.0_rk
      !<--- jsasaki 2026-11-28
      !---> jsasaki 2026-12-07: T53 size-dependent aggregate sinking (see the type)
      call self%get_parameter(self%isw_wsize, 'isw_wsize', '', &
           'size-dependent sinking of the aggregate pool with the aggregate number N (0: off (former), 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_wsize == 1 .and. self%isw_agg_pool /= 1) &
         call self%fatal_error('initialize', 'isw_wsize = 1 requires isw_agg_pool = 1')
      call self%get_parameter(self%wsize_b, 'wsize_b', '-', 'exponent of the sinking velocity on the mean aggregate carbon', &
           default=0.5_rk, minimum=0.0_rk)
      call self%get_parameter(self%wsize_max, 'wsize_max', 'm/d', 'upper cap of the size-dependent sinking velocity', &
           default=100.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%m_agg, 'm_agg', '1/d', 'senescence lysis of the aggregate pool (0: none)', &
           default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%pe_mort, 'pe_mort', '-', 'particulate fraction of the senescence products', &
           default=1.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      if (self%m_agg > 0.0_rk .and. self%isw_agg_pool /= 1) &
         call self%fatal_error('initialize', 'm_agg > 0 requires isw_agg_pool = 1')
      call self%get_parameter(self%wsize_eps, 'wsize_eps', 'mg C/m^3', 'offset of the mean-size ratio (empty pool: r = 1)', &
           default=1.0e-3_rk, minimum=1.0e-12_rk)
      !<--- jsasaki 2026-12-07
      !---> jsasaki 2026-12-09: T53: delayed density-dependent lysis
      call self%get_parameter(self%m_dd, 'm_dd', '1/d', 'maximum delayed density-dependent lysis (0: none)', &
           default=0.0_rk, minimum=0.0_rk)
      if (self%m_dd > 0.0_rk) then
         call self%get_parameter(self%dd_K, 'dd_K', 'mg Chl/m^3', 'chlorophyll at half of the density signal', &
              minimum=1.0e-6_rk)
         call self%get_parameter(self%dd_n, 'dd_n', '-', 'exponent of the density signal', default=4.0_rk, &
              minimum=1.0_rk, maximum=10.0_rk)
         call self%get_parameter(self%dd_mode, 'dd_mode', '', 'H dynamics [1: relaxation over dd_tau, 2: epidemic]', &
              default=1, minimum=1, maximum=2)
         if (self%dd_mode == 1) then
            call self%get_parameter(self%dd_tau, 'dd_tau', 'd', 'response time of the lysis to the density signal', &
                 minimum=1.0e-3_rk)
         else
            call self%get_parameter(self%dd_g, 'dd_g', '1/d', 'growth rate of the infection on a dense host', &
                 minimum=0.0_rk)
            call self%get_parameter(self%dd_d, 'dd_d', '1/d', 'decay rate of the infection', minimum=0.0_rk)
            call self%get_parameter(self%dd_h0, 'dd_h0', '-', 'seed of the infection', default=1.0e-3_rk, &
                 minimum=0.0_rk, maximum=1.0_rk)
         end if
         call self%register_state_variable(self%id_hdd, 'H', '-', 'delayed density signal of the lysis', 0.0_rk, &
              minimum=0.0_rk, maximum=1.0_rk)
         call self%register_diagnostic_variable(self%id_dd_loss, 'dd_loss', 'mg C/m^3/d', &
              'carbon loss by delayed density-dependent lysis')
      end if
      !<--- jsasaki 2026-12-09
      call self%get_parameter(self%calcify,'calcify','',        'calcify',                         default=.false.)
      call self%get_parameter(self%rm,     'rm',     'm/d',     'background sinking velocity',     default=0.0_rk)
      call self%get_parameter(self%resm,   'resm',   'm/d',     'maximum nutrient-limitation-induced sinking velocity', default=0.0_rk)
      call self%get_parameter(self%esni,   'esni',   '-',       'level of nutrient limitation below which sinking commences')
      call self%get_parameter(self%cenh,   'cenh',   '',        'enable atmospheric CO2 influence on photosynthesis', default=.false.)
      ! jsasaki 2026-10-11: Stage Y diagnostic: O2 inhibition of gross productivity
      call self%get_parameter(self%isw_o2inh, 'isw_o2inh', '', 'O2 inhibition of gross productivity: 1 = sum / (1 + max(0, O2 - o2ref_inh)/K_o2inh) [0: none]', default=0, minimum=0, maximum=1)
      call self%get_parameter(self%o2ref_inh, 'o2ref_inh', 'mmol O_2/m^3', 'O2 above which the productivity is inhibited (isw_o2inh = 1)', default=200.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%K_o2inh, 'K_o2inh', 'mmol O_2/m^3', 'O2 excess giving a halved productivity (isw_o2inh = 1)', default=1.0e30_rk, minimum=1.0e-6_rk)
      ! jsasaki 2026-10-11: review r2 #109: both O2-inhibition constants must be finite (NaN passes the bounds comparisons of the parameter reader)
      if (.not. (self%o2ref_inh >= 0.0_rk .and. self%o2ref_inh <= huge(1.0_rk) .and. self%K_o2inh >= 1.0e-6_rk .and. self%K_o2inh <= huge(1.0_rk))) &
         call self%fatal_error('initialize', 'o2ref_inh and K_o2inh must be finite (o2ref_inh >= 0, K_o2inh >= 1e-6)')
      !---> jsasaki 2026-11-22: O2 limitation of rest respiration (docs/plankton_o2_limitation.md 5.1); 0: nothing read
      ! jsasaki 2026-12-03: owner: O2 limitation is the default
      call self%get_parameter(self%isw_o2lim, 'isw_o2lim', '', 'O2 limitation of rest respiration, unmet part to lysis [0: none]', &
                              default=1, minimum=0, maximum=1)
      if (self%isw_o2lim == 1) then
         call self%get_parameter(self%o2lim_K, 'o2lim_K', 'mmol O_2/m^3', 'O2 at half rest respiration', default=15.625_rk)
         call self%get_parameter(self%o2lim_n, 'o2lim_n', '-', 'Hill exponent of the O2 factor', default=1.0_rk)
         call self%get_parameter(self%o2lim_sdm, 'o2lim_sdm', '1/d', 'maximum dark-anoxia lysis', default=0.0_rk)
         if (.not. (self%o2lim_K > 0.0_rk .and. self%o2lim_K <= huge(1.0_rk) .and. self%o2lim_n >= 1.0_rk &
                    .and. self%o2lim_n <= 10.0_rk .and. self%o2lim_sdm >= 0.0_rk .and. self%o2lim_sdm <= huge(1.0_rk))) &
            call self%fatal_error('initialize', 'isw_o2lim = 1 needs o2lim_K > 0, 1 <= o2lim_n <= 10, o2lim_sdm >= 0 (finite)')
         ! the own-O2 credit is >= 0 only if activity respiration never uses more O2 than gross production makes
         if (.not. (self%urB1_O2 > 0.0_rk .and. self%uB1c_O2 >= self%pu_ra*self%urB1_O2)) &
            call self%fatal_error('initialize', 'isw_o2lim = 1 needs urB1_O2 > 0 and uB1c_O2 >= pu_ra*urB1_O2')
         call self%register_diagnostic_variable(self%id_o2lim_F, 'o2lim_F', '-', 'O2 factor of rest respiration')
         call self%register_diagnostic_variable(self%id_o2lim_loss, 'o2lim_loss', 'mg C/m^3/d', &
                                                'lysis from O2-limited rest respiration and dark anoxia')
      end if
      !<--- jsasaki 2026-11-22

      ! Register state variables (handled by type_ersem_pelagic_base)
      call self%initialize_ersem_base(sedimentation=.true.)
      ! jsasaki 2026-12-01: Register zero background for sinking producers because the
      ! runtime velocity adds the full sinking rate to the registered velocity.
      rm = self%rm
      if (rm > 0._rk) self%rm = 0._rk
      call self%add_constituent('c',1.e-4_rk,   c0)
      call self%add_constituent('n',1.26e-6_rk, c0*qnrpicX)
      call self%add_constituent('p',4.288e-8_rk,c0*qprpicX)
      call self%add_constituent('f',5.e-6_rk,   0.0_rk)  ! NB this does nothing if iron support is disabled.
      call self%add_constituent('chl',3.e-6_rk, c0*self%phim)
      if (self%use_Si) call self%add_constituent('s',1.e-6_rk,c0*self%qsc)
      self%rm = rm  ! jsasaki 2026-12-01: Restore the rate for runtime sinking and deposition.
      !---> jsasaki 2026-12-07: T53: the aggregate number (movement set at run time, as for the constituents)
      if (self%isw_wsize == 1) then
         call self%register_state_variable(self%id_nagg, 'N', 'mg C/m^3', &
              'aggregate number in units of the reference aggregate carbon', 0.0_rk, minimum=0.0_rk)
      end if
      !<--- jsasaki 2026-12-07

      ! Register links to external nutrient pools.
      call self%register_state_dependency(self%id_N1p,'N1p','mmol P/m^3','phosphate')
      call self%register_state_dependency(self%id_N3n,'N3n','mmol N/m^3','nitrate')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3','ammonium')
      if (self%use_Si) call self%register_state_dependency(self%id_N5s,'N5s','mmol Si/m^3','silicate')
      if (use_iron)    call self%register_state_dependency(self%id_N7f,'N7f','umol Fe/m^3','inorganic iron')

      ! Register links to external labile dissolved organic matter pools (sink for excretion and lysis).
      call self%register_state_dependency(self%id_R1c,'R1c','mg C/m^3',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_R1p,'R1p','mmol P/m^3','dissolved organic phosphorus')
      call self%register_state_dependency(self%id_R1n,'R1n','mmol N/m^3','dissolved organic nitrogen')

      ! Register links to external semi-labile dissolved organic matter pool (sink for excretion and lysis).
      call self%register_state_dependency(self%id_R2c,'R2c','mg C/m^3','semi-labile dissolved organic carbon')
      if (self%isw_dom_cnp == 1) then
         call self%register_state_dependency(self%id_R2n, 'R2n', 'mmol N/m^3', 'semi-labile DON')
         call self%register_state_dependency(self%id_R2p, 'R2p', 'mmol P/m^3', 'semi-labile DOP')
      end if

      ! Register links to external particulate organic matter pools (sink for dead phytoplankton).
      ! At run-time, these can be coupled to any available pools (e.g., R4, R6, R8 in ERSEM)
      call self%register_state_dependency(self%id_RPc,'RPc','mg C/m^3',   'particulate organic carbon')
      call self%register_state_dependency(self%id_RPp,'RPp','mmol P/m^3', 'particulate organic phosphorus')
      call self%register_state_dependency(self%id_RPn,'RPn','mmol N/m^3', 'particulate organic nitrogen')
      if (self%use_Si) call self%register_state_dependency(self%id_RPs,'RPs','mmol Si/m^3','particulate organic silicate')
      if (use_iron)    call self%register_state_dependency(self%id_RPf,'RPf','umol Fe/m^3','particulate organic iron')

      ! Automatically hook up all components of external particulate organic matter,
      ! by obtaining them from a single named model "RP". This takes away the need to couple each RP?
      ! constituent individually.
      call self%request_coupling_to_model(self%id_RPc,'RP','c')
      call self%request_coupling_to_model(self%id_RPn,'RP','n')
      call self%request_coupling_to_model(self%id_RPp,'RP','p')
      if (_VARIABLE_REGISTERED_(self%id_RPs)) call self%request_coupling_to_model(self%id_RPs,'RP','s')
      if (_VARIABLE_REGISTERED_(self%id_RPf)) call self%request_coupling_to_model(self%id_RPf,'RP','f')

      ! Register links to external total dissolved inorganic carbon, dissolved oxygen pools
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','oxygen')
      call self%register_state_dependency(self%id_O3c,'O3c','mmol C/m^3','carbon dioxide')
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

      ! Register diagnostic variables (i.e., model outputs)
      call self%register_diagnostic_variable(self%id_netPI, 'netPI', 'mg C/m^3/d','net primary production')
      call self%register_diagnostic_variable(self%id_fO3PIc,'fO3PIc','mg C/m^3/d','gross primary production')
      call self%register_diagnostic_variable(self%id_fPIO3c,'fPIO3c','mg C/m^3/d','respiration')
      call self%register_diagnostic_variable(self%id_fN3PIn,'fN3PIn','mmol N/m^3/d','uptake of oxidised N')
      call self%register_diagnostic_variable(self%id_fN4PIn,'fN4PIn','mmol N/m^3/d','uptake of reduced N')
      call self%register_diagnostic_variable(self%id_fN1PIp,'fN1PIp','mmol P/m^3/d','uptake of P')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_fN5PIs,'fN5PIs','mmol Si/m^3/d','uptake of Si')
      call self%register_diagnostic_variable(self%id_fPIR1c,'fPIR1c','mg C/m^3/d','loss to labile DOC')
      call self%register_diagnostic_variable(self%id_fPIR1n,'fPIR1n','mmol N/m^3/d','loss to labile DON')
      call self%register_diagnostic_variable(self%id_fPIR1p,'fPIR1p','mmol P/m^3/d','loss to labile DOP')
      call self%register_diagnostic_variable(self%id_fPIR2c,'fPIR2c','mg C/m^3/d','loss to semi-labile DOC')
      call self%register_diagnostic_variable(self%id_fPIRPc,'fPIRPc','mg C/m^3/d','loss to POC')
      call self%register_diagnostic_variable(self%id_fPIRPn,'fPIRPn','mmol N/m^3/d','loss to PON')
      call self%register_diagnostic_variable(self%id_fPIRPp,'fPIRPp','mmol P/m^3/d','loss to POP')
      if (self%use_Si) call self%register_diagnostic_variable(self%id_fPIRPs,'fPIRPs','mmol Si/m^3/d','loss to POSi')

      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_parEIR,standard_variables%downwelling_photosynthetic_radiative_flux)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      if (self%calcify) then
         ! Link to rain ratio (set by calcification module; excludes effect of nutrient limitation, which is computed below)
         call self%register_dependency(self%id_RainR,'RainR','-','rain ratio (PIC : POC)')

         ! Link to external detached liths (sink for calcite of dying phytoplankton)
         call self%register_state_dependency(self%id_L2c,'L2c','mg C/m^3','free calcite')

         ! Create diagnostic variable for cell-bound calcite, and register its contribution to the known quantity "total_calcite_in_biota".
         ! This quantity can be used by other models (e.g., predators) to determine how much calcite is released when phytoplankton is broken down.
         call self%register_diagnostic_variable(self%id_lD,'l','mg C/m^3','bound calcite',missing_value=0._rk,output=output_none)
         call self%register_diagnostic_variable(self%id_O3L2c,'calcification','mg C/m^3/d','calcification rate')
         call self%add_to_aggregate_variable(total_calcite_in_biota,self%id_lD)
         ! jsasaki 2026-11-26: rev53 E1 (design 1.4, D6): the effective rain ratio the calcification block uses, registered ONLY with isw_o2lim = 1
         ! (the hidden `l` is output_none and the RainR dependency is the unadjusted input, so neither can serve); the G1 output request is unchanged
         if (self%isw_o2lim == 1) call self%register_diagnostic_variable(self%id_o2lim_rainr,'o2lim_rainr','-','effective rain ratio of the calcification block')
      end if

      ! LEDGER COUNTERS (2026-09-16, nippon-steel docs/119 §4.1 and §4.3 FC1).
      ! isw_ledger = 1 registers one diagnostic per source term this module
      ! writes to a ledger target (DIC, TA, O2, NO3, NH4, N2, PO4, Si, H2S, S0,
      ! CaCO3; organic matter only where it crosses between the water and the
      ! bed). Each value is the expression passed to the _SET_ODE_ /
      ! _SET_BOTTOM_ODE_ / _SET_BOTTOM_EXCHANGE_ call beside it, in this
      ! module's time unit (per day), with the sign applied to the target, so
      ! post-run gates can compare what the code applies against independently
      ! specified stoichiometry and against the state changes. Diagnostics only:
      ! never read by any reaction. isw_ledger = 0 (default) registers and
      ! computes nothing, bit-identical to the legacy build.
      call self%get_parameter(self%isw_ledger, 'isw_ledger', '', &
           'ledger counters: diagnostics of the source terms applied (0: off, 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_ledger == 1) then
         if (self%calcify) then
            call self%register_diagnostic_variable(self%id_ledger_calcify_L2c, 'ledger_calcify_L2c', 'mg C/m^3/d', &
                 'ledger: calcite released by dying calcifiers -> free calcite', source=source_do)
            call self%register_diagnostic_variable(self%id_ledger_calcify_O3c, 'ledger_calcify_O3c', 'mmol C/m^3/d', &
                 'ledger: calcite formation by dying calcifiers -> dissolved inorganic carbon', source=source_do)
            call self%register_diagnostic_variable(self%id_ledger_calcify_TA, 'ledger_calcify_TA', 'mmol/m^3/d', &
                 'ledger: calcite formation by dying calcifiers -> total alkalinity', source=source_do)
         end if
         call self%register_diagnostic_variable(self%id_ledger_growth_O3c, 'ledger_growth_O3c', 'mmol C/m^3/d', &
              'ledger: respiration minus gross photosynthesis -> dissolved inorganic carbon', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_growth_O2o, 'ledger_growth_O2o', 'mmol O_2/m^3/d', &
              'ledger: gross photosynthesis minus respiration -> oxygen', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_puptake_N1p, 'ledger_puptake_N1p', 'mmol P/m^3/d', &
              'ledger: net phosphate uptake -> phosphate', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_puptake_TA, 'ledger_puptake_TA', 'mmol/m^3/d', &
              'ledger: net phosphate uptake -> total alkalinity', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nuptake_N3n, 'ledger_nuptake_N3n', 'mmol N/m^3/d', &
              'ledger: net nitrate uptake -> nitrate', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nuptake_N4n, 'ledger_nuptake_N4n', 'mmol N/m^3/d', &
              'ledger: net ammonium uptake -> ammonium', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nuptake_TA, 'ledger_nuptake_TA', 'mmol/m^3/d', &
              'ledger: net nitrate and ammonium uptake -> total alkalinity', source=source_do)
         if (self%use_Si) &
            call self%register_diagnostic_variable(self%id_ledger_suptake_N5s, 'ledger_suptake_N5s', 'mmol Si/m^3/d', &
                 'ledger: net silicate uptake -> silicate', source=source_do)
      end if

      !---> jsasaki 2026-11-25: port of muse rev52 isw_no3red: the diagnostic exists only with the switch on (off: no new output)
      call self%get_parameter(self%isw_no3red, 'isw_no3red', '', &
           'O2 released by nitrate assimilation, 2 O2 per N (0: off (former), 1: on)', default=0)
      if (self%isw_no3red /= 0 .and. self%isw_no3red /= 1) call self%fatal_error('initialize', 'isw_no3red must be 0 or 1')
      if (self%isw_no3red == 1) call self%register_diagnostic_variable(self%id_ledger_no3red_O2o, 'ledger_no3red_O2o', &
           'mmol O_2/m^3/d', 'ledger: nitrate assimilation (2 O2 per N) -> oxygen', source=source_do)
      !<--- jsasaki 2026-11-25

      ! Link to atmospheric CO2 (only if using CO2-enhanced primary production).
      if (self%cenh) call self%register_dependency(self%id_pco2a3,standard_variables%mole_fraction_of_carbon_dioxide_in_air)

!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
      call self%get_parameter(self%receipts51,'receipts51','1','rev51 accepted extents and limiters',default=.false.)
      if(self%receipts51) then
! jsasaki 2026-11-14: rev51 BEGIN preserve neutral arithmetic and isolate activity/counters
!---> jsasaki 2026-11-24: rev52 T10: the counters live in the child model counters51; the parent keeps its two rate lines on coupled state dependencies.
! The child cannot be named receipts51: FABM attaches a child's settings under the child's name in the parent's parameters node, where the logical
! parameter receipts51 already is (fixture job 7677338: "parameters/receipts51 should be a dictionary")
         allocate(receipts51_store)
         call self%add_child(receipts51_store,'counters51',configunit=-1)
         call self%register_state_dependency(self%id_gross51,'accepted_gross51','mmol C/m^3','accepted gross production')
         call self%register_state_dependency(self%id_resp51,'accepted_resp51','mmol C/m^3','accepted respiration')
         call self%request_coupling(self%id_gross51,'counters51/accepted_gross51')
         call self%request_coupling(self%id_resp51,'counters51/accepted_resp51')
!<--- jsasaki 2026-11-24
! jsasaki 2026-11-14: rev51 END preserve neutral arithmetic and isolate activity/counters
         call self%register_diagnostic_variable(self%id_temp51,'temperature51','1','temperature factor')
         call self%register_diagnostic_variable(self%id_quota51,'quota51','1','NP co-limitation')
         call self%register_diagnostic_variable(self%id_si51,'silicate51','1','silicate limitation')
         call self%register_diagnostic_variable(self%id_pi51,'PI51','1','P-I response')
         call self%register_diagnostic_variable(self%id_cap51,'photon_cap51','1','photon cap factor')
      end if
! jsasaki 2026-11-14: rev51 END ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
      call self%get_parameter(self%closure49,'closure49','-','rev49 photon allocation',default=.false.)
      self%eps49=EPS
      if(self%closure49) then
         call self%add_to_aggregate_variable(rev49_phototroph_extinction, &
            self%id_c,scale_factor=EPS,include_background=.true.)
         call self%register_dependency(self%id_budget49,type_bulk_standard_variable(name='rev49_water_photon_budget'))
      end if
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
      ! Register contribution to light extinction
      call self%add_to_aggregate_variable(standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux, &
         self%id_c,scale_factor=EPS,include_background=.true.)
      call self%add_to_aggregate_variable(particulate_organic_absorption_coefficient, &
         self%id_chl,scale_factor=iopABS,include_background=.true.)
      call self%add_to_aggregate_variable(particulate_organic_backscatter_coefficient, &
         self%id_chl,scale_factor=iopBBS,include_background=.true.)

   end subroutine

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_primary_producer),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

   ! !LOCAL VARIABLES:
      real(rk) :: ETW,parEIR
      real(rk) :: c, p, n, Chl
      real(rk) :: cP,pP,nP,sP,ChlP
      real(rk) :: N5s,N1pP,N3nP,N4nP
      real(rk) :: iNn,iNp,iNs,iNf,iNI,iNut
      real(rk) :: qpc,qnc

      real(rk) :: srs
      real(rk) :: fPIRPc,fPIRDc
! jsasaki 2026-11-14: rev51 BEGIN preserve neutral arithmetic and isolate activity/counters
      real(rk) :: fPIO3c,fO3PIc,precap51
! jsasaki 2026-11-14: rev51 END preserve neutral arithmetic and isolate activity/counters
      real(rk) :: fPIRPp,fPIRDp,fN1PIp
      real(rk) :: fPIRPn,fPIRDn
      real(rk) :: fNIPIn,fN3PIn,fN4PIn
      real(rk) :: fPIRPs,fPIN5s,fN5PIs

      real(rk) :: sdo,sum,sug,seo,sea,sra,sun,run,sPIRP
      real(rk) :: O2o_inh   ! jsasaki 2026-10-11: Stage Y diagnostic: water O2 for the inhibition factor
      real(rk) :: O2o_lim, F_o2, srsT, spare, dem, phi_o2, u_o2   ! jsasaki 2026-11-22: isw_o2lim locals
      real(rk) :: runp,misp,rump
      real(rk) :: runn,misn,rumn,rumn3,rumn4,DIN_total
      real(rk) :: et,pe_RP
      real(rk) :: rho,Chl_inc,Chl_loss
      real(rk) :: ChlCpp
      real(rk) :: N7fP,f,fP,qfc
      real(rk) :: runf,rumf,misf
      real(rk) :: fN7PIf,fPIRPf
      real(rk) :: fPIR1c,fPIR2c,exud_c,exud,cut,r2_flux
      real(rk) :: pco2a3,cenh
      real(rk) :: RainR, t
      real(rk) :: cden   ! jsasaki 2026-11-28: aggregation_sinking.md 5.1
      real(rk) :: hdd, sdd   ! jsasaki 2026-12-09: T53: delayed density-dependent lysis

      real(rk),parameter :: onedayX = 1.0_rk

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         ! Retrieve local biomass (carbon, phosphorus, nitrogen, chlorophyll concentrations).

         ! Concentrations including background (used in source terms)
         _GET_WITH_BACKGROUND_(self%id_c,c)
         _GET_WITH_BACKGROUND_(self%id_p,p)
         _GET_WITH_BACKGROUND_(self%id_n,n)
         _GET_WITH_BACKGROUND_(self%id_chl,Chl)

         ! Concentrations excluding background (used in sink terms)
         _GET_(self%id_c,cP)
         _GET_(self%id_p,pP)
         _GET_(self%id_n,nP)
         _GET_(self%id_chl,ChlP)

         ! Retrieve ambient nutrient concentrations
         _GET_(self%id_N1p,N1pP)
         _GET_(self%id_N3n,N3nP)
         _GET_(self%id_N4n,N4nP)

         ! Retrieve environmental dependencies (water temperature, photosynthetically active radation)
         _GET_(self%id_ETW,ETW)
         _GET_(self%id_parEIR,parEIR)

         ! Ratios: phosphorus to carbon, nitrogen to carbon, chlorophyll to carbon.
         ! Note: these are protected against division by zero because c includes the background concentration.
         !---> jsasaki 2026-11-28: aggregation_sinking.md 5.1: isw_agg_pool = 1: an empty pool (c <= 0, no background) has
         ! zero ratios instead of 0/0, so that all its biological sources are exactly zero
         cden = c
         if (self%isw_agg_pool == 1) then
            if (cden <= 0.0_rk) cden = 1.0_rk
         end if
         qpc = p/cden
         qnc = n/cden
         ChlCpp = Chl/cden
         if (self%isw_agg_pool == 1) ChlCpp = max(ChlCpp, 1.0e-30_rk)   ! a stock without chlorophyll: finite light response
         !<--- jsasaki 2026-11-28

         ! Regulation factors...................................................

         ! Nitrogen and phosphorus limitation factors based on internal quota
         iNp = MIN(1._rk,  &
                 MAX(0._rk, (qpc-self%qplc) / (self%xqcp*qpRPIcX-self%qplc) ))
         iNn = MIN(1._rk,  &
                 MAX(0._rk, (qnc-self%qnlc) / (self%xqcn*qnRPIcX-self%qnlc) ))

         if (use_iron) then
            ! Limitation factor based on internal iron quota
            _GET_WITH_BACKGROUND_(self%id_f,f)
            qfc = f/cden   ! jsasaki 2026-11-28: aggregation_sinking.md 5.1: guarded denominator (identical when isw_agg_pool = 0)
            iNf = MIN(1._rk,  &
                    MAX(ZeroX, (qfc-self%qflc) / (self%qfRc-self%qflc) ))
         else
            ! No iron limitation
            iNf = 1.0_rk
         end if

         if (self%use_Si) then
            ! Limitation factor based on ambient silicate
            if (legacy_ersem_compatibility) then
               ! Legacy ERSEM includes background value, but this is inappropriate as it is used in a sink term.
               _GET_WITH_BACKGROUND_(self%id_N5s,N5s)
            else
               _GET_(self%id_N5s,N5s)
            end if
            iNs = MIN(1._rk, N5s/(N5s+self%chs))
         else
            ! No silicate limitation
            iNs = 1.0_rk
         end if

         ! Co-limitation of inorganic nitrogen and phosphorus
         if (self%Limnut==0) then  ! Jorn: select case would be cleaner but makes vectorization impossible for ifort 14
            ! Geometric mean
            iNI = sqrt(iNp * iNn)
         elseif (self%Limnut==1) then
            ! Minimum
            iNI = min(iNp, iNn)
         else
            ! Harmonic mean
            iNI = 2.0_rk / (1._rk/iNp + 1._rk/iNn)
         end if

         ! Temperature response
         if (self%iswTemp == 1) then
            ! Original Q10 formulation with high-temperature suppression
            et = max(0.0_rk,self%q10**((ETW-self%Tref)/10._rk) - self%q10**((ETW-32._rk)/3._rk))
         ! jsasaki 2026-11-22: box-ersem ERSEM issue 1: 'else' -> 'else if (iswTemp == 2)' to make room for option 3
         else if (self%iswTemp == 2) then
            ! Polynomial CTMI (Cardinal Temperature Model with Inflection)
            ! Singularity-free cubic satisfying f(Tmin)=0, f(Tmax)=0,
            ! f(Topt)=1, f'(Topt)=0. Coefficients precomputed in initialize.
            if (ETW <= self%Tmin .or. ETW >= self%Tmax) then
               et = 0.0_rk
            else
               et = (ETW - self%Tmin) * (ETW - self%Tmax) &
                  * (self%ctmi_a * ETW + self%ctmi_b)
               et = max(0.0_rk, min(1.0_rk, et))
            end if
         !---> jsasaki 2026-11-22: box-ersem ERSEM issue 1: Rosso et al. (1993) CTMI, f(Tmin) = f(Tmax) = 0, f(Topt) = 1,
         ! positive on (Tmin, Tmax) for Topt > (Tmin + Tmax)/2 (checked in initialize); min() only absorbs round-off
         else if (self%iswTemp == 4) then
            et = 1.0_rk   ! jsasaki 2026-12-07: T53: no temperature control
         else
            if (ETW <= self%Tmin .or. ETW >= self%Tmax) then
               et = 0.0_rk
            else
               et = (ETW - self%Tmax) * (ETW - self%Tmin)**2 &
                  / ((self%Topt - self%Tmin) * ((self%Topt - self%Tmin) * (ETW - self%Topt) &
                  - (self%Topt - self%Tmax) * (self%Topt + self%Tmin - 2.0_rk * ETW)))
               et = max(0.0_rk, min(1.0_rk, et))
            end if
         !<--- jsasaki 2026-11-22
         end if

         ! Production...........................................................

         ! Gross photosynthetic activity (1/d).
         ! Multiplicative model: growth = mumax * f(T) * nutrient * iron
         ! where nutrient = Liebig minimum of N-P colimitation (iNI) and silicate (iNs).
         ! Temperature enters as a direct multiplier on metabolic rate.
         ! Light limitation is applied via the PI curve below.
         iNut = MIN(iNI, iNs)
         sum = self%sum * et * iNut * iNf

         ! jsasaki 2026-11-22: box-ersem ERSEM issue 1: sum /= 0 guard. With sum = +0 (et = 0, or no nutrient) the old branch gave
         ! sum = 0, rho = ChlCmin through x/0 = Inf, exactly what the else branch gives; with sum = -0 (the clamp max(0, -0) at the
         ! cubic's root) it gave (-0)*(1 - exp(+Inf)) = NaN, and FP-trapping builds stopped on the division by zero.
         ! jsasaki 2026-11-22: codex r1 #1: test /= 0 (both signed zeros), not > 0, so a finite parent result with sum < 0 is kept
         if (parEIR>zeroX .and. sum /= 0._rk) then
            sum = sum * (1._rk-exp(-self%alpha*parEIR*ChlCpp/sum)) * exp(-self%beta*parEIR*ChlCpp/sum)
            rho = (self%phim - ChlCmin) * (sum/(self%alpha*parEIR*ChlCpp)) + ChlCmin
         else
            sum = 0._rk
            rho = ChlCmin
         end if

         ! jsasaki 2026-10-11: Stage Y diagnostic: O2 inhibition of gross productivity (isw_o2inh = 0: unchanged)
         if (self%isw_o2inh == 1) then
            _GET_(self%id_O2o,O2o_inh)
            sum = sum / (1.0_rk + max(0.0_rk, O2o_inh - self%o2ref_inh) / self%K_o2inh)
         end if
         !---> jsasaki 2026-12-03: unify: rev49 photon cap placed with the other optional caps of sum, before cenh is set, with its own
         ! cenh (same value), so the default path keeps the arithmetic of main (unify gate: last-bit drift of fO3PIc otherwise)
         if(self%receipts51) precap51=sum   ! jsasaki 2026-12-03: unify: rev51 uncapped value, taken before the rev49 cap as before
         if(self%closure49) then
            block
               real(rk)::budget49,cenh49
               _GET_(self%id_budget49,budget49)
               cenh49 = 1.0_rk
               if (self%cenh) then
                  _GET_HORIZONTAL_(self%id_pco2a3,pco2a3)
                  cenh49=1.0_rk+(pco2a3-379.48_rk)*0.0005_rk
               end if
               sum=min(sum,.125_rk*394.848_rk*max(budget49,0._rk)*self%eps49*12.011_rk/max(cenh49,1e-30_rk))
            end block
         end if
         !<--- jsasaki 2026-12-03

         if (self%cenh) then
            ! Retrieve atmospheric pCO2 if using CO2-enhanced primary production.
            _GET_HORIZONTAL_(self%id_pco2a3,pco2a3)

            ! Enhancement factor (from MEECE D1.5) 379.48 = pco2a @ 2005
            cenh=1.0_rk+(pco2a3-379.48_rk)*0.0005_rk
         else
            ! No influence of atmospheric CO2 on photosynthesis
            cenh = 1.0_rk
         end if

! jsasaki 2026-11-14: rev51 BEGIN ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
         if(self%receipts51) then
            _SET_DIAGNOSTIC_(self%id_temp51,et)
            _SET_DIAGNOSTIC_(self%id_quota51,iNI)
            _SET_DIAGNOSTIC_(self%id_si51,iNs)
! jsasaki 2026-11-14: rev51 BEGIN preserve neutral arithmetic and isolate activity/counters
            _SET_DIAGNOSTIC_(self%id_pi51,precap51/max(self%sum*et*iNut*iNf,1e-30_rk))
            _SET_DIAGNOSTIC_(self%id_cap51,sum/max(precap51,1e-30_rk))
! jsasaki 2026-11-14: rev51 END preserve neutral arithmetic and isolate activity/counters
         end if
! jsasaki 2026-11-14: rev51 END ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
         ! Nutrient-stress lysis rate (1/d)
         sdo = (1._rk/(MIN(iNs, iNI)+0.1_rk))*self%sdo

         ! Excretion rate, as regulated by nutrient-stress (1/d)
         seo = sum*(1._rk-iNI)*(1._rk-self%pu_ea)

         ! Activity-dependent excretion (1/d)
         sea = sum*self%pu_ea

         ! Productivity after subtracting excretion fluxes (1/d)
         sug = sum-seo-sea

         !---> jsasaki 2026-11-22: O2 limitation of rest respiration (docs/plankton_o2_limitation.md 5.1, laws L1, L3-L5).
         ! The cell pays rest respiration first from its own gross O2 (after activity respiration), the remainder phi from
         ! ambient O2 with the factor F; the withheld part u = (1 - F) phi of srs, plus u o2lim_sdm, goes to lysis.
         if (self%isw_o2lim == 1) then
            _GET_(self%id_O2o,O2o_lim)
            F_o2 = o2_limit(O2o_lim, 0.0_rk, self%o2lim_K, self%o2lim_n)
            srsT = et*self%srs
            spare = (sum*self%uB1c_O2/self%urB1_O2 - sug*self%pu_ra)*c*cenh
            dem = srsT*cP
            if (dem > 0.0_rk) then
               phi_o2 = min(1.0_rk, max(0.0_rk, 1.0_rk - spare/dem))
            else
               phi_o2 = 0.0_rk
            end if
            u_o2 = (1.0_rk - F_o2)*phi_o2
            sdo = sdo + u_o2*(srsT + self%o2lim_sdm)
            _SET_DIAGNOSTIC_(self%id_o2lim_F,F_o2)
            _SET_DIAGNOSTIC_(self%id_o2lim_loss,u_o2*(srsT + self%o2lim_sdm)*cP)
         end if
         !<--- jsasaki 2026-11-22

         !---> jsasaki 2026-12-09: T53: delayed density-dependent lysis, added to the stress lysis (same products)
         if (self%m_dd > 0.0_rk) then
            _GET_(self%id_hdd,hdd)
            sdd = max(ChlP, 0.0_rk)**self%dd_n
            sdd = sdd/(sdd + self%dd_K**self%dd_n)
            if (self%dd_mode == 1) then
               _SET_ODE_(self%id_hdd,(sdd - hdd)/self%dd_tau)
            else
               hdd = min(max(hdd, 0.0_rk), 1.0_rk)
               _SET_ODE_(self%id_hdd,self%dd_g*sdd*(hdd + self%dd_h0)*(1.0_rk - hdd) - self%dd_d*hdd)
            end if
            sdd = self%m_dd*min(max(hdd, 0.0_rk), 1.0_rk)
            sdo = sdo + sdd
            _SET_DIAGNOSTIC_(self%id_dd_loss,sdd*cP)
         end if
         !<--- jsasaki 2026-12-09

         ! Fraction of lysis flux that is particulate (remainder is dissolved)
         pe_RP = MIN(self%qplc/(qpc+ZeroX), self%qnlc/(qnc+ZeroX), 1.0_rk)
         ! Apply minimum POM fraction for lysis (jsasaki 2026-03-03)
         pe_RP = MAX(pe_RP, self%pe_RP_lysis)
         !---> jsasaki 2026-12-07: T53: senescence of the aggregate pool, its own particulate fraction
         if (self%m_agg > 0.0_rk) then
            pe_RP = (pe_RP*sdo + self%pe_mort*self%m_agg)/(sdo + self%m_agg)
            sdo = sdo + self%m_agg
         end if
         !<--- jsasaki 2026-12-07

         ! Specific loss (1/d) and carbon loss (mg C/m3/d) to particulate matter due to lysis
         sPIRP = pe_RP*sdo
         fPIRPc = sPIRP*cP

         if (self%isw_dom_cnp == 1) exud_c = max(0._rk, (seo + sea)*cP)
         if (self%docdyn) then
            ! Keep total producer loss independent of the excretion split.
            fPIR1c = (1._rk-pe_RP)*sdo*cP
            fPIR2c = (seo + sea)*cP
            fPIRDc = fPIR1c+fPIR2c
            ! The same split applies to exudate nutrients in CNP mode.
            if (self%exc_R1 > 0._rk) then
               fPIR1c = fPIR1c + self%exc_R1*fPIR2c
               fPIR2c = (1._rk-self%exc_R1)*fPIR2c
            end if
         else
            ! Fixed ratio between production of labile and semi-labile DOM.
            fPIRDc = (1._rk-pe_RP)*sdo*cP + (seo + sea)*cP
            fPIR1c = fPIRDc*self%R1R2
            fPIR2c = fPIRDc*(1._rk-self%R1R2)
         end if

         ! Calcified matter:
         if (self%calcify) then
            _GET_(self%id_RainR,RainR)

            ! Calculate nutrient limitation impact on rain ratio:
            t=max(0._rk,ETW)  ! this is to avoid funny values of rain ratio when ETW ~ -2 degrees
            RainR = RainR * min((1._rk-iNp),iNn) * (t/(2._rk+t)) !* max(1.,P2c(I)/2.) removd as P2 is a broad class not just calicifiers
            RainR = max(RainR,0.005_rk)

            ! Compute virtual calcite attached to live cells. It is virtual in the sense that it has not been subtracted
            ! from the DIC budget yet. Thus, its carbon is not yet allocated. When consumed by predators, this is (partially)
            ! transformed into free liths. At that time, carbon used to form liths is subtracted from the DIC pool.
            _SET_DIAGNOSTIC_(self%id_lD,RainR*cP)
            if (self%isw_o2lim == 1) _SET_DIAGNOSTIC_(self%id_o2lim_rainr,RainR)   ! jsasaki 2026-11-26: rev53 E1

            ! For dying cells: convert virtual cell-attached calcite to actual calcite in free liths.
            ! Update DIC and lith balances accordingly (only now take away the DIC needed to form the calcite)
            _SET_ODE_(self%id_L2c,   fPIRPc*RainR)
            _SET_DIAGNOSTIC_(self%id_O3L2c,fPIRPc*RainR)
            _SET_ODE_(self%id_O3c,  -fPIRPc*RainR/Cmass)
            _SET_ODE_(self%id_TA, -2*fPIRPc*RainR/Cmass)   ! CaCO3 formation decreases alkalinity by 2 units
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_calcify_L2c,   fPIRPc*RainR)
               _SET_DIAGNOSTIC_(self%id_ledger_calcify_O3c,  -fPIRPc*RainR/Cmass)
               _SET_DIAGNOSTIC_(self%id_ledger_calcify_TA, -2*fPIRPc*RainR/Cmass)
            end if
         end if

         ! Respiration..........................................................

         ! Rest respiration rate (1/d)
         srs = et*self%srs
         if (self%isw_o2lim == 1) srs = srs*(1.0_rk - u_o2)   ! jsasaki 2026-11-22: L1: the rest respiration actually done

         ! Activity respiration rate (1/d)
         sra = sug*self%pu_ra

         ! Total respiration = production of CO2 (mg C/m3/d)
         fPIO3c = srs*cP + sra*c*cenh

         ! Gross production = uptake of CO2 (mg C/m3/d)
         fO3PIc = sum*c*cenh

         ! Productivity and production (as used in nutrient uptake equations)
         sun = sum-(seo+sea+sra)  ! net productivity (1/d) - excludes excretion and activity respition, but not rest respiration
         run = sun*c-srs*cP       ! net production (mg C/m3/d) - excludes excretion and respiration

         ! Save net production (equals run if cenh=1)
         _SET_DIAGNOSTIC_(self%id_netPI,(sum*cenh-seo-sea-sra*cenh)*c-srs*cP)

         ! Chl changes (note that Chl is a component of PXc and not involved
         ! in mass balance)
         if (use_iron) then
           Chl_inc = min(iNf,iNI)*rho*(sum-sra-seo-sea)*c
         else
           Chl_inc = iNI*rho*(sum-sra-seo-sea)*c
         endif
         Chl_loss = (sdo+srs)*ChlP

         _SET_ODE_(self%id_c,(fO3PIc-fPIO3c-fPIRPc-fPIRDc))

         _SET_ODE_(self%id_R1c,fPIR1c)
         _SET_ODE_(self%id_R2c,fPIR2c)
         _SET_ODE_(self%id_RPc,fPIRPc)
         _SET_ODE_(self%id_chl,(Chl_inc - Chl_loss))

         _SET_ODE_(self%id_O3c,(fPIO3c - fO3PIc)/CMass)
         if (self%isw_o2lim == 1) then
            ! jsasaki 2026-11-22: review r1 #6: the same net O2 change written so that it is exactly 0 at O2 = 0 when spare < dem
            _SET_ODE_(self%id_O2o,self%urB1_O2*(max(spare - dem, 0.0_rk) - F_o2*max(dem - spare, 0.0_rk)))
         else
         _SET_ODE_(self%id_O2o,(fO3PIc*self%uB1c_O2 - fPIO3c*self%urB1_O2))
         end if
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_growth_O3c,(fPIO3c - fO3PIc)/CMass)
            if (self%isw_o2lim == 1) then   ! jsasaki 2026-11-22: review r1 #6: the ledger uses the same expression
               _SET_DIAGNOSTIC_(self%id_ledger_growth_O2o,self%urB1_O2*(max(spare - dem, 0.0_rk) - F_o2*max(dem - spare, 0.0_rk)))
            else
            _SET_DIAGNOSTIC_(self%id_ledger_growth_O2o,(fO3PIc*self%uB1c_O2 - fPIO3c*self%urB1_O2))
            end if
         end if

         ! Save rates of photosynthesis (a.k.a., gross primary production) and respiration
         _SET_DIAGNOSTIC_(self%id_fPIO3c,fPIO3c)
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
         if(self%receipts51) then
            _SET_ODE_(self%id_gross51,fO3PIc/CMass)
            _SET_ODE_(self%id_resp51,fPIO3c/CMass)
         end if
! jsasaki 2026-11-14: rev51 END ersem/src/primary_producer.F90 conservative return/activity/accepted diagnostics
         _SET_DIAGNOSTIC_(self%id_fO3PIc,fO3PIc)

         _SET_DIAGNOSTIC_(self%id_fPIR1c,fPIR1c)
         _SET_DIAGNOSTIC_(self%id_fPIR2c,fPIR2c)
         _SET_DIAGNOSTIC_(self%id_fPIRPc,fPIRPc)
         ! Phosphorus flux...........................................

         ! Lysis loss of phosphorus (mmol P m-3 d-1)
         fPIRPp = sPIRP * min(self%qplc*cP,pP)
         fPIRDp = sdo * pP - fPIRPp

         ! Net phosphorus uptake
         ! Maximum achievable uptake (mmol P m-3 d-1)
         if (self%iswNutUptake == 1) then
            ! Linear affinity (original ERSEM)
            rump = self%qurp * N1pP * c
         else
            ! Michaelis-Menten saturation: Vmax = qurp * KsP, Ks = KsP
            rump = self%qurp * self%KsP * N1pP / (self%KsP + N1pP) * c
         end if
 
         !Regulation term relaxing internal quota towards maximum quota (using nutrient luxury uptake)  (mmol P m-3 d-1)
         misp = self%snplux*(self%xqp * qpRPIcX*cP - pP)

         !Assimilation demand at maximum quota and compensating for rest respiration (mmol P m-3 d-1)
         runp = sun*c * qpRPIcX*self%xqp - srs*pP

         ! Uptake capped at maximum achievable uptake (mmol P m-3 d-1)
         fN1PIp = MIN(rump, runp+misp)

         ! Source equations
         _SET_ODE_(self%id_p,(fN1PIp-fPIRDp-fPIRPp))
         _SET_ODE_(self%id_N1p,-fN1PIp)
         _SET_ODE_(self%id_TA,  fN1PIp) ! Alkalinity contributions: -1 for PO4
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_puptake_N1p,-fN1PIp)
            _SET_DIAGNOSTIC_(self%id_ledger_puptake_TA,  fN1PIp)
         end if
         _SET_ODE_(self%id_RPp,fPIRPp)
         if (self%isw_dom_cnp == 1) then
            call route_exudate(self, exud_c*self%exud_qp, pP-self%qplc*cP, &
               sdo*pP, fN1PIp, fPIRDp, exud, r2_flux, cut)
            _SET_ODE_(self%id_p, -exud)
            _SET_ODE_(self%id_R2p, r2_flux)
            _SET_DIAGNOSTIC_(self%id_fPIR2p, r2_flux)
            _SET_DIAGNOSTIC_(self%id_exud_cut_p, cut)
         end if
         _SET_ODE_(self%id_R1p,fPIRDp)

         ! Set Diagnostic
         _SET_DIAGNOSTIC_(self%id_fN1PIp, fN1PIp)
         _SET_DIAGNOSTIC_(self%id_fPIR1p,fPIRDp)
         _SET_DIAGNOSTIC_(self%id_fPIRPp,fPIRPp)

         ! Nitrogen flux.............................................

         ! Nitrogen loss by lysis
         fPIRPn = sPIRP * min(self%qnlc*cP,nP)
         fPIRDn = sdo * nP - fPIRPn

         ! Net nitrogen uptake
         if (self%iswNutUptake == 1) then
            ! Linear affinity (original ERSEM)
            rumn3 = self%qun3 * N3nP * c
            rumn4 = self%qun4 * N4nP * c
         else
            ! Michaelis-Menten saturation on total DIN
            ! Vmax_NO3 = qun3 * KsN, Vmax_NH4 = qun4 * KsN
            ! Partitioning by concentration × species-specific affinity
            DIN_total = N3nP + N4nP
            rumn3 = self%qun3 * self%KsN * N3nP / (self%KsN + DIN_total) * c
            rumn4 = self%qun4 * self%KsN * N4nP / (self%KsN + DIN_total) * c
         end if

         !Total maximum achievable uptake of nitrogen (mmol N m-3 d-1)
         rumn = rumn3 + rumn4

         !Regulation term relaxing internal quota towards maximum quota (using nutrient luxury uptake) (mmol N m-3 d-1)
         misn = self%snplux * (self%xqn * qnRPIcX*cP - nP)

         !Assimilation demand at maximum quota and compensating for rest respiration (mmol N m-3 d-1)
         runn = sun*c * qnRPIcX*self%xqn - srs*nP

         ! Uptake capped at maximum achievable uptake of nitrogen (mmol N m-3 d-1)
         fNIPIn = MIN(rumn, runn + misn)

         ! Partitioning over NH4 and NO3 uptake
         ! Guard: rumn > 0 check prevents 0/0 NaN when nitrogen is depleted  jsasaki 2026-02-11
         ! (also prevents speculative division-by-zero from compiler vectorization)
         IF (fNIPIn .gt. 0._rk .and. rumn .gt. 0._rk) THEN
            fN3PIn = fNIPIn * rumn3 / rumn
            fN4PIn = fNIPIn * rumn4 / rumn
         ELSE
            fN3PIn = 0._rk
            fN4PIn = fNIPIn
         ENDIF

         ! Source equations
         _SET_ODE_(self%id_n,(fN4PIn+fN3PIn-fPIRDn-fPIRPn))
         _SET_ODE_(self%id_N3n,-fN3PIn)
         _SET_ODE_(self%id_N4n,-fN4PIn)
         _SET_ODE_(self%id_TA,  fN3PIn-fN4PIn) ! Alkalinity contributions: -1 for NO3, +1 for NH4
         !---> jsasaki 2026-11-25: port of muse rev52 isw_no3red: second O2 source, after fN3PIn (>= 0) is known
         if (self%isw_no3red == 1) then
            _SET_ODE_(self%id_O2o, 2._rk*fN3PIn)
            _SET_DIAGNOSTIC_(self%id_ledger_no3red_O2o, 2._rk*fN3PIn)
         end if
         !<--- jsasaki 2026-11-25
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_nuptake_N3n,-fN3PIn)
            _SET_DIAGNOSTIC_(self%id_ledger_nuptake_N4n,-fN4PIn)
            _SET_DIAGNOSTIC_(self%id_ledger_nuptake_TA,  fN3PIn-fN4PIn)
         end if
         _SET_ODE_(self%id_RPn,fPIRPn)
         if (self%isw_dom_cnp == 1) then
            call route_exudate(self, exud_c*self%exud_qn, nP-self%qnlc*cP, &
               sdo*nP, fNIPIn, fPIRDn, exud, r2_flux, cut)
            _SET_ODE_(self%id_n, -exud)
            _SET_ODE_(self%id_R2n, r2_flux)
            _SET_DIAGNOSTIC_(self%id_fPIR2n, r2_flux)
            _SET_DIAGNOSTIC_(self%id_exud_cut_n, cut)
         end if
         _SET_ODE_(self%id_R1n,fPIRDn)

         ! Set Diagnostic
         _SET_DIAGNOSTIC_(self%id_fN3PIn, fN3PIn)
         _SET_DIAGNOSTIC_(self%id_fN4PIn, fN4PIn)
         _SET_DIAGNOSTIC_(self%id_fPIR1n,fPIRDn)
         _SET_DIAGNOSTIC_(self%id_fPIRPn,fPIRPn)

         if (self%use_Si) then
            ! Silicate flux.............................................
            _GET_(self%id_s,sP)

            ! Loss of silicate due to lysis (mmol Si m-3 d-1)
            fPIRPs = sdo * sP

            ! Loss of excess silicate (qsP1c > qsc)  (mmol Si m-3 d-1)
            fPIN5s = MAX ( 0._rk, sP-self%qsc * cP) / onedayX

            ! Net silicate uptake  (mmol Si m-3)
            fN5PIs = MAX ( 0._rk, self%qsc*run) - fPIN5s
            _SET_DIAGNOSTIC_(self%id_fN5PIs, fN5PIs)

            ! Source equations  
            _SET_ODE_(self%id_s,(fN5PIs - fPIRPs))
            _SET_ODE_(self%id_N5s,-fN5PIs)
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_suptake_N5s,-fN5PIs)
            end if
            _SET_ODE_(self%id_RPs, fPIRPs)

            _SET_DIAGNOSTIC_(self%id_fPIRPs,fPIRPs)
         end if

         if (use_iron) then
            ! Iron flux................................................

            ! Obtain internal iron concentration (umol/m^3, excludes background), and external biologically available iron.
            _GET_(self%id_f,fP)
            _GET_(self%id_N7f,N7fP)

            ! Iron loss by lysis
            !  Because its high affinity with particles all the iron lost from phytoplankton by lysis is supposed to be
            !  associated to organic particulate detritus. (luca)

            fPIRPf = sdo * fP

            ! Net iron uptake
            rumf = self%qurf * N7fP * c
            misf = self%qfRc*cP - fP
            runf = sun*c * self%qfRc - srs*fP
            fN7PIf = MIN(rumf, runf+misf)

            ! Source equations
            _SET_ODE_(self%id_f,(fN7PIf-fPIRPf))
            _SET_ODE_(self%id_N7f,-fN7PIf)
            _SET_ODE_(self%id_RPf,fPIRPf)
         end if

      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine do

   ! Limit each nutrient independently over one day. Reserve the minimum quota
   ! and existing losses, without spending anticipated uptake or background stocks.
   pure subroutine route_exudate(self, request, surplus, lysis, uptake, r1, exud, r2, cut)
      class(type_ersem_primary_producer), intent(in) :: self
      real(rk), intent(in) :: request, surplus, lysis, uptake
      real(rk), intent(inout) :: r1
      real(rk), intent(out) :: exud, r2, cut

      exud = min(request, max(0._rk, surplus - lysis + min(0._rk, uptake)))
      cut = request - exud
      if (self%docdyn) then
         r2 = (1._rk-self%exc_R1)*exud
         r1 = r1 + self%exc_R1*exud
      else
         r2 = (1._rk-self%R1R2)*(r1 + exud)
         r1 = self%R1R2*(r1 + exud)
      end if
   end subroutine route_exudate

   function get_sinking_rate(self,_ARGUMENTS_LOCAL_) result(SD)
      class (type_ersem_primary_producer),intent(in) :: self
      _DECLARE_ARGUMENTS_LOCAL_

      real(rk) :: c,p,n
      real(rk) :: qpc,qnc
      real(rk) :: SD
      real(rk) :: iNp,iNn,iNI

      _GET_WITH_BACKGROUND_(self%id_c,c)
      _GET_WITH_BACKGROUND_(self%id_p,p)
      _GET_WITH_BACKGROUND_(self%id_n,n)

      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.1: an empty pool still has the prescribed sinking velocity
      if (self%isw_agg_pool == 1 .and. c <= 0.0_rk) c = 1.0_rk
      !<--- jsasaki 2026-11-28
      qpc = p/c
      qnc = n/c

      iNp = MIN(1._rk,  &
               MAX(0._rk, (qpc-self%qplc) / (self%xqcp*qpRPIcX-self%qplc) ))
      iNn = MIN(1._rk,  &
               MAX(0._rk, (qnc-self%qnlc) / (self%xqcn*qnRPIcX-self%qnlc) ))

      if (self%Limnut==0) then  ! NB select case would be cleaner but makes vectorization impossible for ifort 14
         iNI = sqrt(iNp * iNn)
      elseif (self%Limnut==1) then
         iNI = min(iNp, iNn)
      else
         iNI = 2.0_rk / (1._rk/iNp + 1._rk/iNn)
      end if

      ! Sedimentation and resting stages.....................................
      SD = self%resm * MAX(0._rk, self%esni - iNI) + self%rm
      !---> jsasaki 2026-12-07: T53: size-dependent sinking of the aggregate pool, rm * r**b capped at wsize_max
      if (self%isw_wsize == 1) then
         block
            real(rk) :: craw, nagg, r
            _GET_(self%id_c,craw)
            _GET_(self%id_nagg,nagg)
            r = max(1.0_rk, (max(0.0_rk,craw) + self%wsize_eps)/(max(0.0_rk,nagg) + self%wsize_eps))
            SD = SD + max(0.0_rk, min(self%rm*r**self%wsize_b, self%wsize_max) - self%rm)
         end block
      end if
      !<--- jsasaki 2026-12-07
   end function

   subroutine get_vertical_movement(self,_ARGUMENTS_GET_VERTICAL_MOVEMENT_)
      class (type_ersem_primary_producer),intent(in) :: self
      _DECLARE_ARGUMENTS_GET_VERTICAL_MOVEMENT_

      real(rk) :: SD

      _LOOP_BEGIN_

         ! Retrieve local state
         SD = -get_sinking_rate(self,_ARGUMENTS_LOCAL_)
         _SET_VERTICAL_MOVEMENT_(self%id_c,SD)
         _SET_VERTICAL_MOVEMENT_(self%id_p,SD)
         _SET_VERTICAL_MOVEMENT_(self%id_n,SD)
         if (self%use_Si) _SET_VERTICAL_MOVEMENT_(self%id_s,SD)
         _SET_VERTICAL_MOVEMENT_(self%id_chl,SD)
         if (use_iron) _SET_VERTICAL_MOVEMENT_(self%id_f,SD)
         if (self%isw_wsize == 1) _SET_VERTICAL_MOVEMENT_(self%id_nagg,SD)   ! jsasaki 2026-12-07: T53

      _LOOP_END_

   end subroutine get_vertical_movement

   !---> jsasaki 2026-12-07: T53: the pelagic deposition, plus the removal of the aggregate number N at the bed at the same
   ! deposition rate as the carbon (pelagic_base do_bottom: sinking velocity mediated by the bed stress); N has no target
   subroutine pp_do_bottom(self,_ARGUMENTS_DO_BOTTOM_)
      class (type_ersem_primary_producer), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_

      real(rk) :: w, tbed, density, nagg

      ! jsasaki 2026-12-07: T53 review #1: the polymorphic self, so the deposition uses this type's get_sinking_rate
      ! (nutrient-stress sinking resm, size-dependent aggregate sinking) as before the override
      call pelagic_base_do_bottom(self,_ARGUMENTS_DO_BOTTOM_)
      if (self%isw_wsize /= 1 .or. self%ndeposition == 0) return
      _HORIZONTAL_LOOP_BEGIN_
         w = max(0._rk, get_sinking_rate(self,_ARGUMENTS_LOCAL_))
         _GET_HORIZONTAL_(self%id_bedstress,tbed)
         _GET_(self%id_dens,density)
         _GET_(self%id_nagg,nagg)
         _SET_BOTTOM_EXCHANGE_(self%id_nagg, -w*max(0._rk, 1._rk - tbed/density/self%tdep)*nagg)
      _HORIZONTAL_LOOP_END_
   end subroutine pp_do_bottom
   !<--- jsasaki 2026-12-07

end module
