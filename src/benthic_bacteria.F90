#include "fabm_driver.h"

module ersem_benthic_bacteria

   use fabm_types

   use fabm_particle
   use ersem_shared
   use ersem_benthic_base

   implicit none

   private

   type type_food
      type (type_bottom_state_variable_id)          :: id_c, id_n, id_p
      type (type_horizontal_diagnostic_variable_id) :: id_fc,id_fn,id_fp
      real(rk) :: su
      real(rk) :: suf
      real(rk) :: puinc
      real(rk) :: pue
      real(rk) :: q10d   ! jsasaki 2026-10-07: Q10 of the decay law of this substrate (isw_diag > 0); default q10_decay
   end type

   type,extends(type_ersem_benthic_base),public :: type_ersem_benthic_bacteria
      type (type_bottom_state_variable_id) :: id_K1p,id_K4n
      type (type_bottom_state_variable_id) :: id_Q1c,id_Q1n,id_Q1p
      type (type_bottom_state_variable_id) :: id_Q6c,id_Q6n,id_Q6p
      type (type_bottom_state_variable_id) :: id_G2o,id_G3c,id_benTA
      ! jsasaki 2026-12-03: read the inventory separately from the per-layer flux target
      type (type_horizontal_dependency_id) :: id_o2_bed
      integer :: isw_bed_o2lim
      ! jsasaki 2026-12-03: astra review t49 #1: allocate G2 to the aerobic fraction only.
      type(type_horizontal_dependency_id) :: id_o2_scale
      type(type_horizontal_diagnostic_variable_id) :: id_bed_o2_use, id_kinetic_o2
      real(rk) :: o2_bed_half
      ! jsasaki 2026-12-03: the sulfur model supplies the anaerobic weights when the cascade is on.
      integer :: redox_layer
      type(type_horizontal_dependency_id) :: id_redox_weight(3)
      type(type_horizontal_diagnostic_variable_id) :: id_redox_c(3), id_redox_o2_c
      type (type_state_variable_id)        :: id_O2o  ! pelagic oxygen for respiration Monod (jsasaki 2026-02-15)
      type (type_bottom_state_variable_id) :: id_H2S_col  ! column free sulfide, read only (2026-09-10)
      type (type_horizontal_dependency_id) :: id_H2S_col_diag  ! the same, coupled to a diagnostic total (SR3-B, 2026-09-23)
      logical :: h2s_col_diag = .false.
      type (type_food), allocatable :: food(:)
      type (type_horizontal_diagnostic_variable_id) :: id_fHG3c
      type (type_horizontal_diagnostic_variable_id) :: id_fHKIn,id_fHK1p
      type (type_horizontal_diagnostic_variable_id) :: id_fHQ1c,id_fHQPc,id_fHQ1n,id_fHQPn,id_fHQ1p,id_fHQPp
      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer :: isw_ledger
      type (type_horizontal_diagnostic_variable_id) :: id_ledger_resp_G2o,id_ledger_resp_G3c
      type (type_horizontal_diagnostic_variable_id) :: id_ledger_nutr_K4n,id_ledger_nutr_K1p,id_ledger_nutr_benTA
      type (type_horizontal_dependency_id) :: id_Dm
      ! jsasaki 2026-10-18: carbonate Step 4c B: share f_top of the dissolved products moved to a second (upper) layer
      real(rk) :: f_top = 0.0_rk
      type (type_bottom_state_variable_id) :: id_G3c_top, id_K4n_top, id_K1p_top, id_benTA_top

      integer  :: nfood
      real(rk) :: qnc,qpc
      real(rk) :: dd
      real(rk) :: hO2               ! Monod half-saturation for O2 limitation of respiration (jsasaki 2026-02-15)
      real(rk) :: hO2resp           ! cubic-Hill half-saturation of the respiration O2 response; 0 = legacy Monod (jsasaki 2026-08-15)
      real(rk) :: p_sulf            ! fraction of respiration on sulfate (no G2o draw); 0 = legacy (jsasaki 2026-08-15)
      real(rk) :: h_h2s_inh        ! half-saturation of free-sulfide inhibition of uptake (mmol S/m^2); 0 = off (2026-09-10)
      real(rk) :: i_par, K_par_inh ! light suppression of uptake (docs/114 EQ, 2026-09-11); i_par = 0 = off
      type (type_dependency_id) :: id_par
      type (type_horizontal_dependency_id) :: id_par_bot   ! jsasaki 2026-10-11: Stage Z bed light
      integer :: isw_par_bot = 0   ! jsasaki 2026-10-11: Stage Z bed light
      real(rk) :: pur,sr
      real(rk) :: pdQ1
      real(rk) :: sd
      ! jsasaki 2026-10-07: family B unification (docs/UNIFY_FAUNA_BACTERIA_SPEC_20261007.md in the muse repository): the
      ! diagnostic / saturating uptake law and the overflow respiration, all off by default
      integer  :: isw_diag, isw_overflow
      type (type_horizontal_diagnostic_variable_id) :: id_Bres   ! jsasaki 2026-10-07: review round 3 #3: c + Bbal, must stay 0 (isw_diag = 1)
      type (type_bottom_state_variable_id) :: id_Bbal   ! jsasaki 2026-10-07: bookkeeping counterpart of the diagnostic biomass (isw_diag = 1)
      real(rk) :: B_ref, K_B, q10_decay, bge, bact_m, c_init
   contains
      procedure :: initialize
      procedure :: do_bottom
      procedure :: do_horizontal
   end type

contains

   subroutine initialize(self,configunit)
      class (type_ersem_benthic_bacteria),intent(inout),target :: self
      integer,                            intent(in)           :: configunit

      real(rk)         :: c0
      integer          :: ifood
      character(len=6) :: strindex

      ! Initialize base model type (this will also set the internal time unit to per day)
      call self%initialize_ersem_benthic_base()

      ! Get first set of parameters
      call self%get_parameter(self%qnc,  'qnc',  'mmol N/mg C','nitrogen to carbon ratio')
      call self%get_parameter(self%qpc,  'qpc',  'mmol P/mg C','phosphorus to carbon ratio')
      call self%get_parameter(c0,        'c0',   'mg C/m^2',   'background concentration',default=0.0_rk)
      call self%get_parameter(self%q10,  'q10',  '-',          'Q_10 temperature coefficient')
      call self%get_parameter(self%dd,   'dd',   'm',          'Michaelis-Menten constant for oxygen limitation through layer thickness')

      call self%add_constituent('c',0.0_rk,c0,qn=self%qnc,qp=self%qpc)

      ! Environmental dependencies
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      call self%register_dependency(self%id_Dm,'Dm','m','depth interval available to bacteria')

      call self%get_parameter(self%nfood,'nfood','','number of food sources')
      allocate(self%food(self%nfood))
      do ifood=1,self%nfood
         write (strindex,'(i0)') ifood

         ! Get substrate-specific parameters.
         call self%get_parameter(self%food(ifood)%su,   'su'//trim(strindex),   'm^2/mg C/d', 'base affinity for food source '//trim(strindex))
         call self%get_parameter(self%food(ifood)%suf,  'suf'//trim(strindex),  'm^2/mg C/d', 'additional affinity for food source '//trim(strindex)//' subject to nutrient limitation', default=0.0_rk)
         call self%get_parameter(self%food(ifood)%puinc,'puinc'//trim(strindex),'-',          'affinity for nutrients relative to carbon in food source '//trim(strindex), default=1.0_rk)
         call self%get_parameter(self%food(ifood)%pue,  'pue'//trim(strindex),  '-',          'fraction of consumed food source '//trim(strindex)//' that is excreted', default=0.0_rk)

         ! Register state variables for substrate constituents.
         call self%register_state_dependency(self%food(ifood)%id_c, 'food'//trim(strindex)//'c', 'mmol C/m^2', 'carbon in food source '//trim(strindex))
         call self%register_state_dependency(self%food(ifood)%id_n, 'food'//trim(strindex)//'n', 'mmol N/m^2', 'nitrogen in food source '//trim(strindex))
         call self%register_state_dependency(self%food(ifood)%id_p, 'food'//trim(strindex)//'p', 'mmol P/m^2', 'phosphorus in food source '//trim(strindex))

         ! By default, couple substrate constituents to a "food?" module.
         call self%request_coupling_to_model(self%food(ifood)%id_c, 'food'//trim(strindex), standard_variables%total_carbon)
         call self%request_coupling_to_model(self%food(ifood)%id_n, 'food'//trim(strindex), standard_variables%total_nitrogen)
         call self%request_coupling_to_model(self%food(ifood)%id_p, 'food'//trim(strindex), standard_variables%total_phosphorus)

         ! Register diagnostics for uptake of the substrate constituents.
         call self%register_diagnostic_variable(self%food(ifood)%id_fc, 'fc'//trim(strindex), 'mg C/m^2/d',   'uptake of carbon in food source '//trim(strindex),    source=source_do_bottom)
         call self%register_diagnostic_variable(self%food(ifood)%id_fn, 'fn'//trim(strindex), 'mmol N/m^2/d', 'uptake of nitrogen in food source '//trim(strindex),  source=source_do_bottom)
         call self%register_diagnostic_variable(self%food(ifood)%id_fp, 'fp'//trim(strindex), 'mmol P/m^2/d', 'uptake of phosphorus in food source '//trim(strindex),source=source_do_bottom)
      end do

      ! Get remaining parameters.
      call self%get_parameter(self%pur,  'pur',  '-',   'fraction of consumed carbon that is respired')
      call self%get_parameter(self%sr,   'sr',   '1/d', 'specific rest respiration')
      call self%get_parameter(self%pdQ1, 'pdQ1', '-',   'fraction of dying matter that is dissolved')
      call self%get_parameter(self%sd,   'sd',   '1/d', 'specific maximum mortality related to oxygen limitation')
      ! Monod half-saturation for O2 limitation of respiration (jsasaki 2026-02-15)
      ! Set hO2 > 0 for aerobic bacteria (H1) to prevent O2 going negative.
      ! Default 0 = no limitation, appropriate for anaerobic bacteria (H2)
      ! whose respiration produces reduction equivalents, not O2 demand.
      ! Typical H1 value: 15.625 mmol O2/m^3 (= 0.5 mg/L).
      call self%get_parameter(self%hO2,  'hO2',  'mmol O2/m^3', &
         'Michaelis-Menten constant for oxygen limitation of respiration',default=0.0_rk)
      ! Steep hypoxia response of respiration (jsasaki 2026-08-15; design:
      ! nippon-steel/docs/13-respiration-grazing-structure.md). When > 0,
      ! replaces the Monod factor with a cubic-Hill response so aerobic
      ! respiration is depressed well before anoxia. Use for H1 only; keep
      ! 0 for anaerobic bacteria (H2). Default 0 = legacy (bit-identical).
      call self%get_parameter(self%hO2resp, 'hO2resp', 'mmol O2/m^3', &
         'half-saturation of the cubic-Hill O2 response of respiration (0: legacy Monod on hO2)', &
         default=0.0_rk, minimum=0.0_rk)
      ! jsasaki 2026-10-07: review round 2 #12: a NaN must not silently select another respiration law
      if (.not.(self%hO2 >= 0.0_rk .and. self%hO2 < huge(1.0_rk) .and. self%hO2resp >= 0.0_rk .and. self%hO2resp < huge(1.0_rk))) &
         call self%fatal_error('initialize','hO2 and hO2resp must be finite and non-negative')
      ! Anaerobic electron-acceptor routing (jsasaki 2026-08-15; design:
      ! nippon-steel/docs/14-anaerobic-pathway.md). For anaerobic bacteria
      ! (H2) the electron acceptor is sulfate, not benthic oxygen: with
      ! p_sulf = 1 respiration no longer draws G2o, and the redox
      ! consequence is carried by ersem/benthic_sulfur_cycle (H2S production
      ! coupled to this module's fHG3c, later reoxidation costing O2).
      ! Without this, the sulfur variant double-paid the electrons (G2o draw
      ! AND H2S production from the same carbon), and scaling the anaerobic
      ! pathway up would floor the nonnegative G2o pool, where repair_state
      ! silently erases the debt. Default 0 = legacy (bit-identical).
      ! LIGHT SUPPRESSION of uptake (2026-09-11, nippon-steel docs/114 EQ).
      ! Benthic photosynthesis oxygenates the upper sediment in the light and
      ! pushes the anaerobic zone down; in the dark it returns. Every fit of
      ! the tank lineage set the sulfate reducers' INITIAL STOCK 6.5x higher
      ! when the coming closure was dark -- a stock cannot know the coming
      ! light regime, so that was a stand-in for this process (docs/114 EM).
      ! uptake x (1 - i_par * PAR/(PAR + K_par_inh)). i_par = 0 (default) is
      ! off and registers nothing: bit-identical.
      call self%get_parameter(self%i_par, 'i_par', '-', &
         'maximum fractional suppression of uptake by light (0 = off)', &
         default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%K_par_inh, 'K_par_inh', 'W/m^2', &
         'half-saturation PAR of the light suppression', default=20.0_rk, minimum=1.0e-6_rk)
      if (self%i_par > 0.0_rk) &
         call self%register_dependency(self%id_par, standard_variables%downwelling_photosynthetic_radiative_flux)
      ! jsasaki 2026-10-11: Stage Z bed light: optional bottom PAR (default 0 = off, bit-identical)
      call self%get_parameter(self%isw_par_bot, 'isw_par_bot', '', 'bed light: 0 = bottom-layer mean PAR, 1 = PAR at the bottom of the column (light/parEIR_bot)', default=0, minimum=0, maximum=1)
      if (self%isw_par_bot == 1) call self%register_dependency(self%id_par_bot, type_horizontal_standard_variable(name='ersem_bottom_downwelling_photosynthetic_radiative_flux'))
      call self%get_parameter(self%h_h2s_inh, 'h_h2s_inh', 'mmol S/m^2', &
         'half-saturation of free-sulfide inhibition of uptake (0 = off)', &
         default=0.0_rk, minimum=0.0_rk)
      ! nippon-steel docs/127 s8 (2026-09-23): SR3-B replaces the G2_H2S column by sub-box states whose total is a
      ! diagnostic, so H2S_col must then couple as a generic dependency. Default .false. keeps the state-variable
      ! registration unchanged: with this change and the O2/NO3 columns' Dm_rate registered unconditionally, the
      ! default-identity gate found the last bits of FABM's conserved-quantity integrals (int_change_in_total_*)
      ! changed in 30 of 38 tanks while every state stayed bitwise identical (nippon-steel sr_gates, job 6911702).
      call self%get_parameter(self%h2s_col_diag, 'h2s_col_diagnostic', '', &
         'H2S_col couples to a diagnostic total (SR3-B) instead of a state variable', default=.false.)

      call self%get_parameter(self%p_sulf, 'p_sulf', '-', &
         'fraction of respiration whose electron acceptor is sulfate (no G2o draw)', &
         default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      ! Reference temperature for Q10 function (jsasaki 2026-03-02)
      ! Default=20°C follows DiToro/WASP/CE-QUAL convention.
      ! Original ERSEM used 10°C (North Sea calibration).
      call self%get_parameter(self%Tref, 'Tref', 'degrees_Celsius', &
         'reference temperature for Q10 function', default=20.0_rk)

      !---> jsasaki 2026-10-07: family B unification (plan X1): saturating first-order uptake, quasi-steady biomass
      ! isw_diag = 0 (default): the legacy bimolecular uptake (su + suf eN) eT eOx B S (bit-identical).
      ! isw_diag = 1: DIAGNOSTIC bacteria, one budget (plan amendment 2): the uptake is first order in the substrate on the
      !   constant stock B_ref (k_i = su_i B_ref), with the decay Q10 law; all of it is mineralised once (carbon to DIC and
      !   oxygen, the nitrogen and phosphorus of the substrate to ammonium and phosphate, the fraction pue excreted to Q1 as
      !   in the legacy law). The biomass is an observation-like diagnostic, dB/dt = bge/(1 - bge) R - bact_m B (MUSE's
      !   bdg_bge, bdg_m): it has no feedback on any flux and is NOT charged to the carbon budget. There is no maintenance
      !   respiration, no mortality return and no overflow respiration in this mode (they would charge the same carbon twice).
      !   The fauna food H1/H2 must then be absent (preferences 0), as in MUSE's adopted basis.
      ! isw_diag = 2: saturating prognostic stock: B_eff = (B_ref + K_B) B/(B + K_B); equals B at B = B_ref, bounded by
      !   B_ref + K_B (MUSE explicit mode, f_B = B/(B + K_B)); the legacy balance otherwise; decay Q10 law.
      ! isw_diag = 3: the first test of plan amendment 7: ONLY the biomass multiplier of the legacy uptake is frozen at B_ref
      !   (the temperature law and every other term stay legacy).
      ! Modes 1 and 2 use the pure power law q10_decay^((T - Tref)/10) (no heat cut), the Q10 of decay (Thamdrup 1998;
      ! Kristensen 1992; family C's authoritative temperature table governs the value), separate from the Q10 `q10` of the
      ! maintenance respiration.
      call self%get_parameter(self%isw_diag, 'isw_diag', '', &
         'bacterial uptake law (0: legacy bimolecular, 1: diagnostic one-budget, 2: saturating in B, 3: frozen biomass multiplier test)', &
         default=0, minimum=0, maximum=3)
      call self%get_parameter(self%B_ref, 'B_ref', 'mg C/m^2', 'reference bacterial stock of the diagnostic and saturating uptake', &
         default=-1.0_rk)
      call self%get_parameter(self%K_B, 'K_B', 'mg C/m^2', 'half-saturation of the biomass factor of the saturating uptake', &
         default=-1.0_rk)
      call self%get_parameter(self%q10_decay, 'q10_decay', '-', 'Q10 of the substrate uptake (isw_diag > 0)', &
         default=2.0_rk, minimum=1.0_rk)
      ! jsasaki 2026-10-07: review round 2 #2: the decay law is normalised at 20 degC (family C temperature table), never at the Tref of the
      ! maintenance respiration; each substrate may carry its own Q10 (fast class Q10_f, slow class Q10_s, DOM := Q10_f)
      do ifood=1,self%nfood
         write (strindex,'(i0)') ifood
         call self%get_parameter(self%food(ifood)%q10d, 'q10_decay'//trim(strindex), '-', &
            'Q10 of the uptake of substrate '//trim(strindex)//' (isw_diag > 0; default q10_decay)', default=self%q10_decay, minimum=1.0_rk)
         ! review round 3 #2: NaN-safe (a NaN passes FABM's range test)
         if (.not.(self%food(ifood)%q10d >= 1.0_rk .and. self%food(ifood)%q10d < huge(1.0_rk))) &
            call self%fatal_error('initialize','q10_decay'//trim(strindex)//' must be finite and >= 1')
      end do
      call self%get_parameter(self%c_init, 'c_init', 'mg C/m^2', &
         'initial diagnostic biomass, equal to the initialisation of c (isw_diag = 1 only: the bookkeeping state starts at -c_init)', &
         default=-1.0_rk)
      call self%get_parameter(self%bge, 'bge', '-', 'bacterial growth efficiency of the diagnostic biomass (isw_diag = 1)', &
         default=0.3_rk, minimum=0.0_rk, maximum=0.99_rk)
      call self%get_parameter(self%bact_m, 'bact_m', '1/d', 'loss rate of the diagnostic biomass (isw_diag = 1)', &
         default=0.05_rk, minimum=0.0_rk)
      ! jsasaki 2026-10-07: review round 1 #9: the guards are written so that a NaN fails them
      if (self%isw_diag > 0 .and. .not.(self%B_ref > 0.0_rk .and. self%B_ref < huge(1.0_rk))) &
         call self%fatal_error('initialize','isw_diag > 0 requires a finite B_ref > 0')
      if (self%isw_diag == 2 .and. .not.(self%K_B > 0.0_rk .and. self%K_B < huge(1.0_rk))) &
         call self%fatal_error('initialize','isw_diag = 2 requires a finite K_B > 0')
      if (self%isw_diag == 1 .and. .not.(self%c_init >= 0.0_rk .and. self%c_init < huge(1.0_rk))) &
         call self%fatal_error('initialize','isw_diag = 1 requires c_init >= 0 equal to the initialisation of c')
      if (.not.(self%q10_decay >= 1.0_rk .and. self%q10_decay < huge(1.0_rk)) .or. &
          .not.(self%bge >= 0.0_rk .and. self%bge <= 0.99_rk) .or. .not.(self%bact_m >= 0.0_rk .and. self%bact_m < huge(1.0_rk))) &
         call self%fatal_error('initialize','q10_decay, bge or bact_m is NaN or out of range')
      ! jsasaki 2026-10-07: review round 1 #1: the diagnostic biomass is kept OUT of the conserved totals. Its tendency
      ! (production bge/(1-bge) R, loss bact_m B) is not a physical transfer, so a bookkeeping state with the opposite
      ! tendency is added to the same aggregates and it starts at -c_init, so that c + Bbal = 0 at all times and the diagnostic
      ! stock is absent from the totals (it carries no physical meaning).
      if (self%isw_diag == 1) then
         call self%register_state_variable(self%id_Bbal, 'Bbal', 'mg C/m^2', &
            'bookkeeping counterpart of the diagnostic bacterial biomass (not physical)', -self%c_init, minimum=-1.0e20_rk)
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_Bbal, scale_factor=1._rk/CMass)
         call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_Bbal, scale_factor=self%qnc)
         call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_Bbal, scale_factor=self%qpc)
         call self%register_diagnostic_variable(self%id_Bres, 'Bbal_residual', 'mg C/m^2', &
            'diagnostic biomass plus its bookkeeping counterpart: 0 when c_init equals the initialisation of c', source=source_do_bottom)
      end if
      ! isw_overflow = 1: the carbon the biomass quotas cannot support (excess_c) is respired (to G3c, with the same
      ! electron-acceptor routing as the other respiration) instead of being returned to POM Q6c (overflow respiration;
      ! Goldman et al. 1987, Russell & Cook 1995; as MUSE's purb). Default 0: legacy.
      call self%get_parameter(self%isw_overflow, 'isw_overflow', '', &
         'surplus carbon: 0 returned to Q6c (legacy), 1 respired (overflow respiration)', default=0, minimum=0, maximum=1)
      if (self%isw_overflow == 1 .and. self%isw_diag == 1) &
         call self%fatal_error('initialize','isw_overflow = 1 is not allowed with isw_diag = 1 (one budget)')
      !<--- jsasaki 2026-10-07

      ! Dependencies on state variables of external modules.
      call self%register_state_dependency(self%id_K4n,'K4n','mmol N/m^2','ammonium')
      call self%register_state_dependency(self%id_K1p,'K1p','mmol P/m^2','phosphate')   ! jsasaki 2026-10-07: review round 1 #15: units (metadata only)
      call self%register_state_dependency(self%id_G2o,'G2o','mmol O_2/m^2','oxygen')

      ! jsasaki 2026-12-03: the aerobic instance uses layer 1, the anaerobic instance layer 2.
      self%redox_layer = merge(1,2,self%hO2 > 0.0_rk .or. self%hO2resp > 0.0_rk)
      call self%get_parameter(self%isw_bed_o2lim,'isw_bed_o2lim','-', &
         'layer-1 oxygen limitation in legacy respiration (0: off, 1: on)', &
         default=merge(1,0,self%redox_layer == 1),minimum=0,maximum=1)
      if (self%isw_bed_o2lim == 1 .or. self%redox_layer == 1) then
         call self%get_parameter(self%o2_bed_half,'o2_bed_half','mmol O_2/m^3', &
            'half-saturation for the layer-1 oxygen factor',default=1.0_rk)
         if (.not. (self%o2_bed_half > 0.0_rk .and. self%o2_bed_half < huge(1.0_rk))) &
            call self%fatal_error('initialize','o2_bed_half must be positive and finite')
         call self%register_dependency(self%id_o2_bed,'o2_bed','mmol O_2/m^2', &
            'actual layer-1 oxygen inventory',required=self%isw_bed_o2lim == 1)
         call self%request_coupling(self%id_o2_bed, sediment_layer_1_oxygen_inventory)
      end if
      ! jsasaki 2026-12-03: the K6 target of anaerobic bacteria is outside this budget.
      if (self%redox_layer == 1) then
         ! jsasaki 2026-12-03: astra review t49 #1: publish only the aerobic kinetic demand.
         call self%register_dependency(self%id_o2_scale,bed_o2_scale,required=.false.)
         call set_dependency_flag(self%id_o2_scale%link%original,source_do_horizontal,dependency_flag_stale)
         call self%register_diagnostic_variable(self%id_kinetic_o2,'kinetic_o2_demand','mmol O_2/m^2/d', &
            'aerobic respiration demand before G2 allocation',domain=domain_bottom,source=source_do_horizontal)
         call self%add_to_aggregate_variable(bed_kinetic_o2_demand,self%id_kinetic_o2)
         call self%register_diagnostic_variable(self%id_bed_o2_use,'bed_o2_use','mmol O_2/m^2/d', &
            'realized aerobic respiration oxygen demand', &
            output=output_none,domain=domain_bottom,source=source_do_bottom)
         call self%add_to_aggregate_variable(bed_respiration_o2_demand,self%id_bed_o2_use)
      end if
      do ifood = 1, 3
         call self%register_dependency(self%id_redox_weight(ifood), &
            sediment_redox_weight(ifood,self%redox_layer),required=.false.)
      end do
      call self%register_diagnostic_variable(self%id_redox_c(redox_no3),'redox_C_NO3','mmol C/m^2/d', &
         'organic carbon respired on nitrate', standard_variable=sediment_redox_no3_c(self%redox_layer), &
         domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_redox_c(redox_fe),'redox_C_Fe3','mmol C/m^2/d', &
         'organic carbon respired on Fe(III)',domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_redox_c(redox_so4),'redox_C_SO4','mmol C/m^2/d', &
         'organic carbon respired on sulfate',domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_redox_o2_c,'redox_C_O2','mmol C/m^2/d', &
         'organic carbon respired on oxygen in the redox cascade',domain=domain_bottom,source=source_do_bottom)
      ! Pelagic oxygen for Monod respiration limitation (jsasaki 2026-02-15)
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','pelagic oxygen')
      ! FREE-SULFIDE INHIBITION (2026-09-10, nippon-steel docs/114 DS). Sulfate
      ! reducers are progressively inhibited by the undissociated H2S they
      ! produce. STATUS: adopted as R-119 and REVERTED the next day -- its
      ! benefit existed only while the bed was initialised with zero sulfide
      ! (docs/114 DT), and the premise it was written for ("the modelled dark
      ! CO2 source accelerates while the tanks' saturates") was itself
      ! retracted. Kept, default OFF. The dependency is registered
      ! unconditionally and read only; with h_h2s_inh = 0 the factor is exactly
      ! 1 and the result is bit-identical.
      ! jsasaki 2026-11-05: required only when the inhibition is on: a host without a sulfur column (TB-FVCOM fabm_P53_A4,
      ! decay re-test gate job 7256150) stopped with "H2S_col must be coupled"; read only under h_h2s_inh > 0 (unchanged).
      if (self%h2s_col_diag) then
         call self%register_dependency(self%id_H2S_col_diag,'H2S_col','mmol S/m^2', &
            'benthic column free sulfide (inhibition only)', required=self%h_h2s_inh > 0.0_rk)
      else
         call self%register_state_dependency(self%id_H2S_col,'H2S_col','mmol S/m^2', &
            'benthic column free sulfide (inhibition only)', required=self%h_h2s_inh > 0.0_rk)
      end if
      call self%register_state_dependency(self%id_G3c,'G3c','mmol C/m^2','dissolved inorganic carbon')
      if (.not.legacy_ersem_compatibility) call self%register_state_dependency(self%id_benTA,'benTA','mEq/m^2','benthic alkalinity')
      !---> jsasaki 2026-10-18: carbonate Step 4c B (review round 4: astra #1, Fable #5): f_top > 0 moves that share of the
      ! respiration DIC, of the NH4 and PO4 released and of their alkalinity from the G3c, K4n, K1p, benTA targets to G3c_top,
      ! K4n_top, K1p_top, benTA_top (for the anaerobic bacteria H2: the layer-1 pools, with f_top = benthic_sulfur_cycle p_sr_1,
      ! so that the carbon side of the anaerobic mineralisation is split between layers 1 and 2 as its sulfate-reduction side).
      ! A transfer added after the legacy terms; diagnostic budget (isw_diag = 1) only. 0 (default) registers nothing.
      call self%get_parameter(self%f_top, 'f_top', '-', 'share of the dissolved products (DIC, NH4, PO4, their TA) moved to '// &
         'the *_top targets (0: none)', default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      if (self%f_top > 0.0_rk) then
         if (self%isw_diag /= 1) call self%fatal_error('initialize','f_top > 0 requires isw_diag = 1')
         if (legacy_ersem_compatibility) call self%fatal_error('initialize','f_top > 0 requires the benthic alkalinity coupling')
         call self%register_state_dependency(self%id_G3c_top,'G3c_top','mmol C/m^2','dissolved inorganic carbon, upper layer')
         call self%register_state_dependency(self%id_K4n_top,'K4n_top','mmol N/m^2','ammonium, upper layer')
         call self%register_state_dependency(self%id_K1p_top,'K1p_top','mmol P/m^2','phosphate, upper layer')
         call self%register_state_dependency(self%id_benTA_top,'benTA_top','mEq/m^2','benthic alkalinity, upper layer')
      end if
      !<--- jsasaki 2026-10-18
      call self%register_state_dependency(self%id_Q1c,'Q1c','mmol C/m^2','dissolved organic carbon')
      call self%register_state_dependency(self%id_Q1n,'Q1n','mmol N/m^2','dissolved organic nitrogen')
      call self%register_state_dependency(self%id_Q1p,'Q1p','mmol P/m^2','dissolved organic phosphorus')
      call self%register_state_dependency(self%id_Q6c,'Q6c','mmol C/m^2','particulate organic carbon')
      call self%register_state_dependency(self%id_Q6n,'Q6n','mmol N/m^2','particulate organic nitrogen')
      call self%register_state_dependency(self%id_Q6p,'Q6p','mmol P/m^2','particulate organic phosphorus')

      ! By default, couple all POM/DOM constituents wholesale to an entire module (Q1, Q6).
      ! This allows one to couple e.g. Q1 as a whole, rather than Q1c, Q1n, Q1p.
      call self%request_coupling_to_model(self%id_Q1c,'Q1',standard_variables%total_carbon)
      call self%request_coupling_to_model(self%id_Q1n,'Q1',standard_variables%total_nitrogen)
      call self%request_coupling_to_model(self%id_Q1p,'Q1',standard_variables%total_phosphorus)
      call self%request_coupling_to_model(self%id_Q6c,'Q6',standard_variables%total_carbon)
      call self%request_coupling_to_model(self%id_Q6n,'Q6',standard_variables%total_nitrogen)
      call self%request_coupling_to_model(self%id_Q6p,'Q6',standard_variables%total_phosphorus)

      call self%register_diagnostic_variable(self%id_fHG3c,'fHG3c','mg C/m^2/d',  'respiration',                                 domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHKIn,'fHKIn','mmol N/m^2/d','release of dissolved inorganic nitrogen',     domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHK1p,'fHK1p','mmol P/m^2/d','release of dissolved inorganic phosphorus',   domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHQ1c,'fHQ1c','mg C/m^2/d',  'production of dissolved organic carbon',      domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHQ1n,'fHQ1n','mmol N/m^2/d','production of dissolved organic nitrogen',    domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHQ1p,'fHQ1p','mmol P/m^2/d','production of dissolved organic phosphorus',  domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHQPc,'fHQPc','mg C/m^2/d',  'production of particulate organic carbon',    domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHQPn,'fHQPn','mmol N/m^2/d','production of particulate organic nitrogen',  domain=domain_bottom,source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_fHQPp,'fHQPp','mmol P/m^2/d','production of particulate organic phosphorus',domain=domain_bottom,source=source_do_bottom)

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
      ! Note: G2o is whatever the instance couples it to -- for the sulfate
      ! reducers (H2) that is ben_nit's K6 oxygen debt, not benthic oxygen.
      call self%get_parameter(self%isw_ledger, 'isw_ledger', '', &
           'ledger counters: diagnostics of the source terms applied (0: off, 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_ledger == 1) then
         call self%register_diagnostic_variable(self%id_ledger_resp_G2o, 'ledger_resp_G2o', 'mmol O_2/m^2/d', &
              'ledger: respiration (non-sulfate share) -> oxygen or oxygen debt (G2o coupling)', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_resp_G3c, 'ledger_resp_G3c', 'mmol C/m^2/d', &
              'ledger: respiration -> benthic dissolved inorganic carbon', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_nutr_K4n, 'ledger_nutr_K4n', 'mmol N/m^2/d', &
              'ledger: ammonium uptake and excess-nitrogen release -> benthic ammonium', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_nutr_K1p, 'ledger_nutr_K1p', 'mmol P/m^2/d', &
              'ledger: phosphate uptake and excess-phosphorus release -> benthic phosphate', source=source_do_bottom)
         if (.not.legacy_ersem_compatibility) &
            call self%register_diagnostic_variable(self%id_ledger_nutr_benTA, 'ledger_nutr_benTA', 'mmol eq/m^2/d', &
                 'ledger: ammonium and phosphate uptake/release -> benthic alkalinity', source=source_do_bottom)
      end if

   end subroutine

   subroutine do_bottom(self,_ARGUMENTS_DO_BOTTOM_)

      class (type_ersem_benthic_bacteria),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      call evaluate_bottom(self,_ARGUMENTS_DO_BOTTOM_,.false.)
   end subroutine do_bottom

   subroutine do_horizontal(self,_ARGUMENTS_HORIZONTAL_)
      class(type_ersem_benthic_bacteria), intent(in) :: self
      _DECLARE_ARGUMENTS_HORIZONTAL_
      call evaluate_bottom(self,_ARGUMENTS_HORIZONTAL_,.true.)
   end subroutine do_horizontal

   subroutine evaluate_bottom(self,_ARGUMENTS_DO_BOTTOM_,kinetics_only)
      class(type_ersem_benthic_bacteria), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      logical, intent(in) :: kinetics_only

      integer :: ifood
      real(rk) :: Hc,HcP,fHc,fHn,fHp
      real(rk) :: Dm,excess_c,excess_n,excess_p
      real(rk) :: ETW,eT,eOx,eN
      real(rk) :: K4a,K1a
      real(rk),dimension(self%nfood) :: Qc,Qn,Qp,sfQ,fQc,fQn,fQp
      real(rk) :: fQIHc
      real(rk) :: fK1Hp,fHG3c,fK4Hn,sfHQ1,sfHQI,sfHQ6
      real(rk) :: H2S_col
      real(rk) :: par_b
      real(rk) :: O2o, f_O2_resp  ! Monod O2 limitation for respiration (jsasaki 2026-02-15)
      real(rk) :: eTu, Beff       ! jsasaki 2026-10-07: uptake temperature factor and effective biomass (isw_diag > 0)
      real(rk) :: Bbal_v          ! jsasaki 2026-10-07: bookkeeping state value (isw_diag = 1)
      real(rk) :: excess_resp     ! jsasaki 2026-10-07: overflow respiration actually realised (isw_overflow = 1)
      real(rk) :: o2_bed, f_o2_bed   ! jsasaki 2026-12-03: layer-1 O2 and its Monod factor
      ! jsasaki 2026-12-03: share of potential respiration realized on each acceptor.
      real(rk) :: redox_weight(3), oxic_share, potential_c, oxygen_sink
      real(rk) :: oxygen_scale, aerobic_fraction, overflow_kinetic_c, overflow_o2
      real(rk) :: realized_aerobic_c, assimilated_c, assimilated_n, assimilated_p
      logical :: cascade
      integer :: acceptor

      cascade = _AVAILABLE_HORIZONTAL_(self%id_redox_weight(redox_no3))

      _HORIZONTAL_LOOP_BEGIN_
      cell: block

         ! Retrieve bacterial carbon
         _GET_HORIZONTAL_(self%id_c,HcP)
         _GET_HORIZONTAL_WITH_BACKGROUND_(self%id_c,Hc)

         ! Retrieve environmental conditions
         _GET_(self%id_ETW,ETW)            ! temperature (of lowermost pelagic layer)
         _GET_HORIZONTAL_(self%id_Dm,Dm)   ! depth of the sediment layer that represents bacterial habitat

         ! jsasaki 2026-12-03: in H1, Dm is the oxic layer thickness
         if (self%isw_bed_o2lim == 1 .or. (cascade .and. self%redox_layer == 1)) then
            if (.not. _AVAILABLE_HORIZONTAL_(self%id_o2_bed)) &
               call self%fatal_error('do_bottom','aerobic redox respiration requires the layer-1 oxygen inventory')
            _GET_HORIZONTAL_(self%id_o2_bed,o2_bed)
            o2_bed = max(0.0_rk,o2_bed)/max(Dm,0.0001_rk)
            f_o2_bed = o2_bed/(o2_bed + self%o2_bed_half)
         end if

         ! Retrieve carbon, nitrogen, phosphorus in substrates.
         ! Carbon (standard_variables%total_carbon) is returned in mmol/m2, so convert to mg/m2.
         do ifood=1,self%nfood
            _GET_HORIZONTAL_(self%food(ifood)%id_c,Qc(ifood))
            _GET_HORIZONTAL_(self%food(ifood)%id_n,Qn(ifood))
            _GET_HORIZONTAL_(self%food(ifood)%id_p,Qp(ifood))
         end do
         Qc = Qc*CMass

         ! Retrieve dissolved nutrients (phosphate, ammonium)
         _GET_HORIZONTAL_(self%id_K1p,K1a)
         _GET_HORIZONTAL_(self%id_K4n,K4a)

         ! Limitation by temperature and height of habitat layer.
         eT  = max(0.0_rk,self%q10**((ETW-self%Tref)/10._rk) - self%q10**((ETW-32._rk)/3._rk))
         eOx = Dm/(self%dd+Dm)
         !---> jsasaki 2026-10-07: family B unification (X1): decay temperature law and effective biomass of the diagnostic and saturating uptake
         if (self%isw_diag > 0) then
            if (self%isw_diag == 3) eTu = eT                  ! the multiplier test keeps the legacy temperature law
            if (self%isw_diag /= 2) then
               Beff = self%B_ref
            else
               Beff = (self%B_ref + self%K_B) * max(Hc, 0.0_rk) / (max(Hc, 0.0_rk) + self%K_B)
            end if
         end if
         !<--- jsasaki 2026-10-07

         ! Effective uptake rate (sfQ, 1/d) per substrate
         do ifood=1,self%nfood
            if (self%food(ifood)%suf==0.0_rk .or. Qn(ifood)==0.0_rk .or. Qp(ifood)==0.0_rk) then
               ! Avoid division by zero when both carbon and nitrogen/phosphorus in substrate are zero:
               ! no nutrients (or no separate nutrient-limited uptake) mean complete nutrient limitation.
               eN = 0.0_rk
            else
               eN = min(1._rk,max(0._rk,Qn(ifood)/(self%qnc*Qc(ifood)))) * min(1._rk,max(0._rk,Qp(ifood)/(self%qpc*Qc(ifood))))
            end if
            ! jsasaki 2026-10-07: family B unification (X1): isw_diag > 0 replaces eT and B by the decay Q10 law and the
            ! diagnostic / saturating effective biomass; isw_diag = 0 is the legacy expression, unchanged
            if (self%isw_diag == 0) then
               sfQ(ifood) = (self%food(ifood)%su + self%food(ifood)%suf * eN) * eT * eOX * Hc
            else
               if (self%isw_diag /= 3) eTu = self%food(ifood)%q10d**((ETW-20._rk)/10._rk)   ! review round 2 #2: fixed 20 degC reference
               sfQ(ifood) = (self%food(ifood)%su + self%food(ifood)%suf * eN) * eTu * eOX * Beff
            end if
         end do

         ! Free-sulfide inhibition of uptake (docs/114 DS). Growth AND the
         ! respiration that follows from it slow together as the bacteria's own
         ! product accumulates. h_h2s_inh = 0 leaves sfQ untouched.
         if (self%h_h2s_inh > 0.0_rk) then
            if (self%h2s_col_diag) then
               _GET_HORIZONTAL_(self%id_H2S_col_diag, H2S_col)
            else
               _GET_HORIZONTAL_(self%id_H2S_col, H2S_col)
            end if
            sfQ = sfQ * self%h_h2s_inh / (self%h_h2s_inh + max(H2S_col, 0.0_rk))
         end if
         ! Light suppression (docs/114 EQ); i_par = 0 leaves sfQ untouched.
         if (self%i_par > 0.0_rk) then
            ! jsasaki 2026-10-11: Stage Z bed light switch
            if (self%isw_par_bot == 1) then
               _GET_HORIZONTAL_(self%id_par_bot, par_b)
            else
               _GET_(self%id_par, par_b)
            end if
            par_b = max(par_b, 0.0_rk)
            sfQ = sfQ * (1.0_rk - self%i_par * par_b / (par_b + self%K_par_inh))
         end if

         ! Gross carbon, nitrogen, phosphorus uptake per substrate (mg/m2/d or mmol/m2/d)
         fQc = sfQ * Qc
         fQn = sfQ * Qn * self%food%puinc
         fQp = sfQ * Qp * self%food%puinc

         ! Total gross carbon uptake (mg C/m2/d)
         fQIHc = sum(fQc)

         ! (JB: code below seems to want to infer nutrient requirement/flux,
         ! but it makes no sense since K?a and fK?H? are summed while they have different units)
         ! The "if" clauses below protect against the pathologic case where the nutrient requirement
         ! and the nutrient concentration (fK4Hn and K4a, or fK1Hp and K1a) are both 0.
         fK4Hn = fQIHc * self%qnc
         if (fK4Hn>0) fK4Hn = fK4Hn * K4a/(K4a+fK4Hn)
         fK1Hp = fQIHc * self%qpc
         if (fK1Hp>0) fK1Hp = fK1Hp * K1a/(K1a+fK1Hp)

         ! jsasaki 2026-12-03: retain the T45 water and bed limits on the aerobic share.
         _GET_(self%id_O2o, O2o)
         O2o = max(0.0_rk,O2o)
         if (self%hO2resp > 0.0_rk) then
            f_O2_resp = O2o**3 / (O2o**3 + self%hO2resp**3)
         else if (self%hO2 > 0.0_rk) then
            f_O2_resp = O2o / (O2o + self%hO2)
         else
            f_O2_resp = 1.0_rk
         end if
         if (self%isw_bed_o2lim == 1 .or. (cascade .and. self%redox_layer == 1)) &
            f_O2_resp = f_O2_resp * f_o2_bed
         oxic_share = 0.0_rk
         redox_weight = 0.0_rk
         if (cascade) then
            if (self%redox_layer == 1) oxic_share = f_O2_resp
            do acceptor = 1, 3
               _GET_HORIZONTAL_(self%id_redox_weight(acceptor),redox_weight(acceptor))
            end do
            redox_weight = (1.0_rk - oxic_share) * redox_weight
            f_O2_resp = oxic_share + sum(redox_weight)
         end if

         assimilated_c = sum(fQc*(1._rk-self%food%pue))
         potential_c = assimilated_c
         if (self%isw_diag /= 1) potential_c = self%pur * fQIHc + self%sr * HcP * eT

         ! jsasaki 2026-12-03: astra review t49 #1: only the aerobic extent is scaled.
         aerobic_fraction = (1.0_rk-self%p_sulf)*f_O2_resp
         if (cascade) aerobic_fraction = oxic_share
         oxygen_scale = 1.0_rk
         if (.not. kinetics_only .and. self%redox_layer == 1) then
            if (_AVAILABLE_HORIZONTAL_(self%id_o2_scale)) _GET_HORIZONTAL_(self%id_o2_scale,oxygen_scale)
         end if
         overflow_kinetic_c = 0.0_rk
         if (self%isw_diag /= 1) then
            assimilated_n = sum(fQn*(1._rk-self%food%pue)) + fK4Hn
            assimilated_p = sum(fQp*(1._rk-self%food%pue)) + fK1Hp
            if (self%isw_overflow == 1) then
               fHc = assimilated_c - potential_c * f_O2_resp
               overflow_kinetic_c = max(0.0_rk,fHc - assimilated_n/self%qnc,fHc - assimilated_p/self%qpc)
            end if
         end if
         if (kinetics_only) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_kinetic_o2, &
               (potential_c + overflow_kinetic_c)*aerobic_fraction/CMass)
            exit cell
         end if
         if (oxygen_scale < 1.0_rk) then
            f_O2_resp = (f_O2_resp - aerobic_fraction) + aerobic_fraction*oxygen_scale
            aerobic_fraction = aerobic_fraction*oxygen_scale
            oxic_share = oxic_share*oxygen_scale
         end if
         realized_aerobic_c = oxic_share*potential_c

         ! Diagnostic bacteria use the same extent for substrate C/N/P and remineralization.
         if (self%isw_diag == 1) then
            fQc = fQc * f_O2_resp; fQn = fQn * f_O2_resp; fQp = fQp * f_O2_resp
            fQIHc = sum(fQc)
            ! all uptake is mineralised once, except the excreted fraction pue (back to Q1 as in the legacy law)
            fHG3c = sum(fQc*(1._rk-self%food%pue))
            oxygen_sink = -(1.0_rk-self%p_sulf)*fHG3c/CMass
            if (cascade .or. oxygen_scale < 1.0_rk) oxygen_sink = -aerobic_fraction*potential_c/CMass
            _SET_BOTTOM_ODE_(self%id_G2o,oxygen_sink)
            _SET_BOTTOM_ODE_(self%id_G3c, fHG3c/CMass)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHG3c,fHG3c)
            fK4Hn = -sum(fQn*(1._rk-self%food%pue))            ! negative: release
            fK1Hp = -sum(fQp*(1._rk-self%food%pue))
            _SET_BOTTOM_ODE_(self%id_K4n,-fK4Hn)
            _SET_BOTTOM_ODE_(self%id_K1p,-fK1Hp)
            if (.not.legacy_ersem_compatibility) _SET_BOTTOM_ODE_(self%id_benTA,-fK4Hn + fK1Hp)
            !---> jsasaki 2026-10-18: Step 4c B: move the share f_top of the dissolved products to the upper-layer targets
            if (self%f_top > 0.0_rk) then
               _SET_BOTTOM_ODE_(self%id_G3c, -self%f_top*fHG3c/CMass)
               _SET_BOTTOM_ODE_(self%id_G3c_top, self%f_top*fHG3c/CMass)
               _SET_BOTTOM_ODE_(self%id_K4n, self%f_top*fK4Hn)
               _SET_BOTTOM_ODE_(self%id_K4n_top, -self%f_top*fK4Hn)
               _SET_BOTTOM_ODE_(self%id_K1p, self%f_top*fK1Hp)
               _SET_BOTTOM_ODE_(self%id_K1p_top, -self%f_top*fK1Hp)
               _SET_BOTTOM_ODE_(self%id_benTA, -self%f_top*(-fK4Hn + fK1Hp))
               _SET_BOTTOM_ODE_(self%id_benTA_top, self%f_top*(-fK4Hn + fK1Hp))
            end if
            !<--- jsasaki 2026-10-18
            do ifood=1,self%nfood
               _SET_BOTTOM_ODE_(self%food(ifood)%id_c,-fQc(ifood)/CMass)
               _SET_BOTTOM_ODE_(self%food(ifood)%id_n,-fQn(ifood))
               _SET_BOTTOM_ODE_(self%food(ifood)%id_p,-fQp(ifood))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%food(ifood)%id_fc,fQc(ifood))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%food(ifood)%id_fn,fQn(ifood))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%food(ifood)%id_fp,fQp(ifood))
            end do
            _SET_BOTTOM_ODE_(self%id_Q1c,sum(fQc*self%food%pue)/CMass)
            _SET_BOTTOM_ODE_(self%id_Q1n,sum(fQn*self%food%pue))
            _SET_BOTTOM_ODE_(self%id_Q1p,sum(fQp*self%food%pue))
            ! the diagnostic biomass (not a carbon sink of the budget)
            _SET_BOTTOM_ODE_(self%id_c, self%bge/(1._rk-self%bge)*fHG3c - self%bact_m*HcP)
            _SET_BOTTOM_ODE_(self%id_Bbal, -(self%bge/(1._rk-self%bge)*fHG3c - self%bact_m*HcP))   ! review round 1 #1
            _GET_HORIZONTAL_(self%id_Bbal, Bbal_v)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_Bres, HcP + Bbal_v)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHKIn,-fK4Hn)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHK1p,-fK1Hp)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQ1c,sum(fQc*self%food%pue))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQ1n,sum(fQn*self%food%pue))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQ1p,sum(fQp*self%food%pue))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPc,0.0_rk)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPn,0.0_rk)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPp,0.0_rk)
            if (self%isw_ledger == 1) then
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_resp_G2o,oxygen_sink)
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_resp_G3c, fHG3c/CMass)
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nutr_K4n,-fK4Hn)
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nutr_K1p,-fK1Hp)
               if (.not.legacy_ersem_compatibility) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nutr_benTA,-fK4Hn + fK1Hp)
            end if
         else
         !<--- jsasaki 2026-10-07
         fHG3c = potential_c * f_O2_resp
         oxygen_sink = -(1.0_rk-self%p_sulf)*fHG3c/CMass
         if (cascade .or. oxygen_scale < 1.0_rk) oxygen_sink = -aerobic_fraction*potential_c/CMass
         _SET_BOTTOM_ODE_(self%id_G2o,oxygen_sink)
         _SET_BOTTOM_ODE_(self%id_G3c, fHG3c/CMass)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_resp_G2o,oxygen_sink)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_resp_G3c,fHG3c/CMass)
         end if
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHG3c,fHG3c)

         ! Mortality (partition over dissolved and particulate organic pools according to coefficient pdQ1)
         sfHQI = self%sd * (1._rk - eOx)
         sfHQ6 = sfHQI * (1._rk - self%pdQ1)
         sfHQ1 = sfHQI * self%pdQ1

         _SET_BOTTOM_ODE_(self%id_Q6c, sfHQ6 * HcP/CMass)
         _SET_BOTTOM_ODE_(self%id_Q6n, sfHQ6 * HcP * self%qnc)
         _SET_BOTTOM_ODE_(self%id_Q6p, sfHQ6 * HcP * self%qpc)

         _SET_BOTTOM_ODE_(self%id_Q1c, sfHQ1 * HcP/CMass)
         _SET_BOTTOM_ODE_(self%id_Q1n, sfHQ1 * HcP * self%qnc)
         _SET_BOTTOM_ODE_(self%id_Q1p, sfHQ1 * HcP * self%qpc)

         _SET_BOTTOM_ODE_(self%id_c, -sfHQI * HcP)

         ! Non-balanced fluxes of carbon, nitrogen and phosphorus in biomass.
         ! That includes all fluxes (uptake of organic matter and nutrients, respiration) except mortality,
         ! which is stoichiometrically balanced already.
         fHc = assimilated_c - fHG3c
         fHn = assimilated_n
         fHp = assimilated_p

         ! Compute excess carbon flux, given that the maximum realizable carbon flux needs to be balanced by corresponding nitrogen and phosphorus fluxes to maintain constant stoichiometry.
         excess_c = max(max(fHc - fHp/self%qpc, fHc - fHn/self%qnc), 0.0_rk)
         fHc = fHc - excess_c
         _SET_BOTTOM_ODE_(self%id_c,fHc)

         ! Compute excess nitrogen and phosphorus fluxes, based on final carbon flux. Excess nutrient will be exudated to preserve constant stoichiometry of biomass.
         excess_n = max(fHn - fHc*self%qnc,0.0_rk)
         excess_p = max(fHp - fHc*self%qpc,0.0_rk)

         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHKIn,-fK4Hn + excess_n)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHK1p,-fK1Hp + excess_p)

         do ifood=1,self%nfood
            ! Destruct known substrate constituents (carbon, nitrogen, phosphorus)
            ! Unlike zooplankton and benthic fauna, we do not automatically destroy any other (unknown)
            ! constituents in our food. This ensures that particulate silicate in food is not destroyed by bacteria.
            _SET_BOTTOM_ODE_(self%food(ifood)%id_c,-fQc(ifood)/CMass)
            _SET_BOTTOM_ODE_(self%food(ifood)%id_n,-fQn(ifood))
            _SET_BOTTOM_ODE_(self%food(ifood)%id_p,-fQp(ifood))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%food(ifood)%id_fc,fQc(ifood))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%food(ifood)%id_fn,fQn(ifood))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%food(ifood)%id_fp,fQp(ifood))
         end do

         ! jsasaki 2026-10-07: family B unification: isw_overflow = 1 respires the surplus carbon instead of returning it to Q6c
         if (self%isw_overflow == 0) then
            _SET_BOTTOM_ODE_(self%id_Q6c,excess_c/CMass)
         else
            ! review round 1 #2: the overflow respiration carries the same oxygen limit as every other respiration; the part
            ! the limit refuses returns to POM (conserving), so no unsupported carbon is oxidised
            ! Only the starting-state quota overflow can respire. Extra retained C goes to POM.
            if (oxygen_scale == 1.0_rk) overflow_kinetic_c = excess_c
            excess_resp = f_O2_resp * overflow_kinetic_c
            _SET_BOTTOM_ODE_(self%id_Q6c,(excess_c - excess_resp)/CMass)
            overflow_o2 = -(1.0_rk-self%p_sulf)*excess_resp/CMass
            if (cascade .or. oxygen_scale < 1.0_rk) overflow_o2 = -aerobic_fraction*overflow_kinetic_c/CMass
            if (cascade) then
               realized_aerobic_c = realized_aerobic_c + oxic_share*overflow_kinetic_c
               potential_c = potential_c + overflow_kinetic_c
            end if
            _SET_BOTTOM_ODE_(self%id_G2o,overflow_o2)
            oxygen_sink = oxygen_sink + overflow_o2
            _SET_BOTTOM_ODE_(self%id_G3c, excess_resp/CMass)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHG3c,fHG3c + excess_resp)
            if (self%isw_ledger == 1) then
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_resp_G2o,oxygen_sink)
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_resp_G3c,(fHG3c + excess_resp)/CMass)
            end if
         end if
         _SET_BOTTOM_ODE_(self%id_K4n,-fK4Hn + excess_n)
         _SET_BOTTOM_ODE_(self%id_K1p,-fK1Hp + excess_p)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nutr_K4n,-fK4Hn + excess_n)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nutr_K1p,-fK1Hp + excess_p)
         end if

         ! Alkalinity contributions: +1 for NH4, -1 for PO4
         if (.not.legacy_ersem_compatibility) _SET_BOTTOM_ODE_(self%id_benTA,-fK4Hn + excess_n + fK1Hp -excess_p)
         if (self%isw_ledger == 1) then
            if (.not.legacy_ersem_compatibility) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nutr_benTA,-fK4Hn + excess_n + fK1Hp -excess_p)
         end if

         _SET_BOTTOM_ODE_(self%id_Q1c,sum(fQc*self%food%pue)/CMass)
         _SET_BOTTOM_ODE_(self%id_Q1n,sum(fQn*self%food%pue))
         _SET_BOTTOM_ODE_(self%id_Q1p,sum(fQp*self%food%pue))

         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQ1c,sum(fQc*self%food%pue) + sfHQ1 * HcP)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQ1n,sum(fQn*self%food%pue) + sfHQ1 * HcP*self%qnc)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQ1p,sum(fQp*self%food%pue) + sfHQ1 * HcP*self%qpc)

         if (self%isw_overflow == 0) then   ! jsasaki 2026-10-07: with isw_overflow = 1 the surplus carbon is not POM
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPc,sfHQ6 * HcP + excess_c)
         else
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPc,sfHQ6 * HcP + excess_c - excess_resp)
         end if
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPn,sfHQ6 * HcP * self%qnc)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fHQPp,sfHQ6 * HcP * self%qpc)
         end if   ! jsasaki 2026-10-07: end of the legacy / saturating / multiplier-test branch (isw_diag /= 1)

         ! jsasaki 2026-12-03: nitrogen and sulfur use these realized extents as their sole OM redox input.
         if (self%redox_layer == 1) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bed_o2_use,-oxygen_sink)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_redox_o2_c,realized_aerobic_c/CMass)
         do acceptor = 1, 3
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_redox_c(acceptor),redox_weight(acceptor)*potential_c/CMass)
         end do

      end block cell
      _HORIZONTAL_LOOP_END_

   end subroutine evaluate_bottom


end module
