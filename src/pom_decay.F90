#include "fabm_driver.h"

! =========================================================================
! pom_decay.F90 — POM hydrolysis and direct oxidation module for ERSEM
!
! Two independent pathways with separate rate constants:
!
!   1. Autolysis (k_autolysis): POM → DOM (R1/R2/R3)
!      Extracellular enzymatic hydrolysis by particle-attached bacteria.
!      Products split by the default fractions 0.65/0.25/0.10 to R1/R2/R3. (jsasaki 2026-12-12: these are Di Toro's
!      nitrogen G-class fractions for deposited sediment POM, not a published split of hydrolysis products.)
!      No O2 consumed. O2 is consumed later when DOM is oxidized.
!
!   2. Direct oxidation (k_oxidation): POM → CO2 + O2 consumed
!      Respiration by particle-attached bacteria at particle surface.
!
! The two rates are INDEPENDENT (not a fraction of a single rate):
!   Defaults k_autolysis=0.15/d, k_oxidation=0.01/d. (jsasaki 2026-12-12: these are NOT BROM's values. BROM
!   (Yakushev et al. 2017, Table 3a p.463) has K_PON_DON 0.1, K_PON_ox 0.002, K_DON_ox 0.01 d-1, its own temperature
!   law (Table 2a p.458), no T or O2 factor on autolysis, and K_omox_o2 1 uM.)
!
! jsasaki 2026-11-30: allow particulate opal to dissolve independently of organic decay.
! By default Si follows both organic pathways. With si_separate, RPs dissolves into N5s
! at its own Q10 rate, optionally limited by dissolved Si undersaturation.
!
! B1's sRP pathway should be set to zero when using this module.
!
! References:
!   BROM (Yakushev et al. 2017): the two-pathway idea only; its values differ (see above).
!   Di Toro (2001) via Testa et al. 2013, Table 2 p.251: sediment G-class fractions C 0.65/0.20/0.15,
!   N 0.65/0.25/0.10; the defaults here are the N split, used without a published basis as a hydrolysis split.
!   TB-FVCOM box-ersem/docs/organic_classes_unified_design.md (decision 9, 2026-12-12).
!
! jsasaki 2026-03-19: Initial implementation (direct oxidation only)
! jsasaki 2026-03-20: Redesign with autolysis + G-model DOM split
! jsasaki 2026-03-21: Separate independent rate constants for autolysis
!                     and direct oxidation (no longer coupled via f_aut)
! =========================================================================

module ersem_pom_decay

   use fabm_types
   use ersem_shared
   ! jsasaki 2026-11-30: use the pure Q10 law for opal dissolution.
   use benthos_shared_laws, only: th_q10

   implicit none

   private

   type, extends(type_base_model), public :: type_ersem_pom_decay
      ! Target POM state variables
      type (type_state_variable_id) :: id_RPc, id_RPn, id_RPp, id_RPs, id_RPf

      ! DOM targets for autolysis products
      type (type_state_variable_id) :: id_R1c, id_R2c, id_R3c
      integer :: isw_dom_cnp
      type(type_state_variable_id) :: id_R2n, id_R2p, id_R3n, id_R3p
      type (type_state_variable_id) :: id_R1n, id_R1p

      ! Inorganic pools (for direct oxidation pathway)
      type (type_state_variable_id) :: id_O2o, id_O3c
      type (type_state_variable_id) :: id_N4n, id_N1p, id_N5s, id_N7f
      type (type_state_variable_id) :: id_TA

      ! Environmental dependencies
      type (type_dependency_id) :: id_ETW

      ! Diagnostics
      type (type_diagnostic_variable_id) :: id_rate
      type (type_diagnostic_variable_id) :: id_rate_aut
      type (type_diagnostic_variable_id) :: id_rate_ox

      ! Parameters — two independent rate constants
      real(rk) :: k_autolysis  ! autolysis rate at Tref (1/d): POM → DOM
      real(rk) :: k_oxidation  ! direct oxidation rate at Tref (1/d): POM → CO2 + O2
      real(rk) :: f_G1, f_G2, f_G3  ! G-model fractions for autolysis products
      real(rk) :: q10, Tref, K_O2, ur_O2
      ! jsasaki 2026-11-05: switch so that the rates declared in 1/d act per day (FABM rates are per second unless dt is set)
      logical  :: rates_per_day
      ! jsasaki 2026-11-30: separate opal kinetics and their optional flux diagnostic.
      logical  :: si_separate, opal_coupled
      real(rk) :: k_dis_si, q10_si, Tref_si, si_sat
      type (type_diagnostic_variable_id) :: id_rate_si
   contains
      procedure :: initialize
      procedure :: after_coupling
      procedure :: do
   end type

   ! jsasaki 2026-11-23: the local CMass = 12.0 shadowed ersem_shared's 12.011: oxidised POC (debited in mg C) was
   ! credited to DIC as fOx/12.0, creating 9.2e-4 mmol C per mmol oxidised (TB-FVCOM box-ersem/docs/m1_deposition.md
   ! section 6.1, gpt review r1 #1); the shared constant is used now

contains

   subroutine initialize(self, configunit)
      class(type_ersem_pom_decay), intent(inout), target :: self
      integer, intent(in) :: configunit

      ! --- Two independent rate constants (jsasaki 2026-03-21) ---
      call self%get_parameter(self%k_autolysis, 'k_autolysis', '1/d', &
         'autolysis rate: POM to DOM (default 0.15; not a BROM value)', default=0.15_rk)
      call self%get_parameter(self%k_oxidation, 'k_oxidation', '1/d', &
         'direct oxidation rate: POM to CO2+O2 (default 0.01; BROM DON rate, not its PON rate)', default=0.01_rk)

      ! --- G-model fractions (DiToro 2001) ---
      call self%get_parameter(self%f_G1, 'f_G1', '-', &
         'labile fraction of autolysis products (to R1)', default=0.65_rk)
      call self%get_parameter(self%f_G2, 'f_G2', '-', &
         'semi-labile fraction (to R2)', default=0.25_rk)
      call self%get_parameter(self%f_G3, 'f_G3', '-', &
         'semi-refractory fraction (to R3)', default=0.10_rk)

      call self%get_parameter(self%isw_dom_cnp, 'isw_dom_cnp', '-', &
         'route explicit dissolved organic N and P', default=0, minimum=0, maximum=1)
      if (self%isw_dom_cnp == 1) then
         if (.not. (min(self%f_G1,self%f_G2,self%f_G3) >= 0._rk .and. &
             abs(self%f_G1+self%f_G2+self%f_G3-1._rk) <= 8*epsilon(1._rk))) &
            call self%fatal_error('initialize', 'CNP requires nonnegative G fractions summing to 1')
      end if

      ! --- Common parameters ---
      call self%get_parameter(self%q10, 'q10', '-', &
         'Q10 temperature coefficient', default=2.0_rk)
      call self%get_parameter(self%Tref, 'Tref', 'degrees_Celsius', &
         'reference temperature', default=20.0_rk)
      call self%get_parameter(self%K_O2, 'K_O2', 'mmol O_2/m^3', &
         'half-saturation oxygen concentration', default=5.0_rk)
      call self%get_parameter(self%ur_O2, 'ur_O2', 'mmol O_2/mg C', &
         'oxygen consumed per carbon in direct oxidation', default=0.1_rk)
      !---> jsasaki 2026-11-05: k_autolysis/k_oxidation are declared in 1/d but self%dt was never set, so FABM applied them per
      ! second (86400x too fast; same defect as dom_decay, S47 pfAc2 audit).
      ! jsasaki 2026-11-05: default switched to .true. (owner decision 2026-11-05): the declared 1/d now acts per day; set
      ! rates_per_day: false only to reproduce runs made before this date.
      call self%get_parameter(self%rates_per_day, 'rates_per_day', '', &
         'apply k_autolysis and k_oxidation per day (true) instead of per second (false, former behaviour before 2026-11-05)', default=.true.)
      if (self%rates_per_day) self%dt = 86400._rk
      !<--- jsasaki 2026-11-05

      ! jsasaki 2026-11-30: read opal parameters only for the independent dissolution law.
      call self%get_parameter(self%si_separate, 'si_separate', '', &
         'use independent opal dissolution kinetics', default=.false.)
      if (self%si_separate) then
         call self%get_parameter(self%k_dis_si, 'k_dis_si', '1/d', &
            'opal dissolution rate at Tref_si', default=0.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%q10_si, 'q10_si', '-', &
            'opal dissolution Q10', default=2.0_rk)
         call self%get_parameter(self%Tref_si, 'Tref_si', 'degrees_Celsius', &
            'reference temperature for opal dissolution', default=20.0_rk)
         call self%get_parameter(self%si_sat, 'si_sat', 'mmol Si/m^3', &
            'dissolved Si saturation concentration (<= 0 disables inhibition)', default=0.0_rk)
         if (.not. (self%k_dis_si >= 0.0_rk)) &
            call self%fatal_error('initialize', 'k_dis_si must be nonnegative')
         if (.not. (self%q10_si > 0.0_rk)) &
            call self%fatal_error('initialize', 'q10_si must be positive')
      end if

      ! --- Target POM ---
      call self%register_state_dependency(self%id_RPc, 'RPc', 'mg C/m^3', &
         'particulate organic carbon')
      call self%register_state_dependency(self%id_RPn, 'RPn', 'mmol N/m^3', &
         'particulate organic nitrogen', required=self%isw_dom_cnp == 1)
      call self%register_state_dependency(self%id_RPp, 'RPp', 'mmol P/m^3', &
         'particulate organic phosphorus', required=self%isw_dom_cnp == 1)
      call self%register_state_dependency(self%id_RPs, 'RPs', 'mmol Si/m^3', &
         'particulate organic silicate', required=.false.)
      call self%register_state_dependency(self%id_RPf, 'RPf', 'umol Fe/m^3', &
         'particulate organic iron', required=.false.)

      ! --- DOM targets for autolysis ---
      call self%register_state_dependency(self%id_R1c, 'R1c', 'mg C/m^3', &
         'labile dissolved organic carbon')
      call self%register_state_dependency(self%id_R2c, 'R2c', 'mg C/m^3', &
         'semi-labile dissolved organic carbon')
      call self%register_state_dependency(self%id_R3c, 'R3c', 'mg C/m^3', &
         'semi-refractory dissolved organic carbon')
      call self%register_state_dependency(self%id_R1n, 'R1n', 'mmol N/m^3', &
         'labile dissolved organic nitrogen', required=self%isw_dom_cnp == 1)
      call self%register_state_dependency(self%id_R1p, 'R1p', 'mmol P/m^3', &
         'labile dissolved organic phosphorus', required=self%isw_dom_cnp == 1)

      if (self%isw_dom_cnp == 1) then
         call self%register_state_dependency(self%id_R2n, 'R2n', 'mmol N/m^3', 'semi-labile DON')
         call self%register_state_dependency(self%id_R2p, 'R2p', 'mmol P/m^3', 'semi-labile DOP')
         call self%register_state_dependency(self%id_R3n, 'R3n', 'mmol N/m^3', 'refractory DON')
         call self%register_state_dependency(self%id_R3p, 'R3p', 'mmol P/m^3', 'refractory DOP')
      end if
      ! --- Inorganic pools ---
      call self%register_state_dependency(self%id_O2o, 'O2o', 'mmol O_2/m^3', &
         'dissolved oxygen')
      call self%register_state_dependency(self%id_O3c, 'O3c', 'mmol C/m^3', &
         'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_N4n, 'N4n', 'mmol N/m^3', &
         'ammonium', required=.false.)
      call self%register_state_dependency(self%id_N1p, 'N1p', 'mmol P/m^3', &
         'phosphate', required=.false.)
      call self%register_state_dependency(self%id_N5s, 'N5s', 'mmol Si/m^3', &
         'silicate', required=.false.)
      call self%register_state_dependency(self%id_N7f, 'N7f', 'umol Fe/m^3', &
         'dissolved iron', required=.false.)
      call self%register_state_dependency(self%id_TA, &
         standard_variables%alkalinity_expressed_as_mole_equivalent)

      ! --- Environment ---
      call self%register_dependency(self%id_ETW, standard_variables%temperature)

      ! --- Diagnostics ---
      call self%register_diagnostic_variable(self%id_rate, 'rate', 'mg C/m^3/d', &
         'total POM decomposition rate', output=output_time_step_averaged)
      call self%register_diagnostic_variable(self%id_rate_aut, 'rate_aut', 'mg C/m^3/d', &
         'autolysis rate (POM to DOM)', output=output_time_step_averaged)
      call self%register_diagnostic_variable(self%id_rate_ox, 'rate_ox', 'mg C/m^3/d', &
         'direct oxidation rate (POM to CO2)', output=output_time_step_averaged)
      ! jsasaki 2026-11-30: expose the Si transfer only for the independent law.
      if (self%si_separate) call self%register_diagnostic_variable(self%id_rate_si, &
         'rate_si', 'mmol Si/m^3/d', 'opal dissolution rate', output=output_time_step_averaged)

   end subroutine initialize

   ! jsasaki 2026-11-30: reject a particulate donor without a dissolved Si receiver.
   subroutine after_coupling(self)
      class(type_ersem_pom_decay), intent(inout) :: self

      ! Direct oxidation needs both inorganic receivers even on Si-free particles.
      if (self%isw_dom_cnp == 1) then
         if (self%id_N4n%link%target%presence /= presence_internal) &
            call self%fatal_error('after_coupling', 'CNP requires N4n for direct oxidation')
         if (self%id_N1p%link%target%presence /= presence_internal) &
            call self%fatal_error('after_coupling', 'CNP requires N1p for direct oxidation')
      end if

      if (.not. self%si_separate) return
      self%opal_coupled = self%id_RPs%link%target%presence /= presence_external_optional
      if (self%opal_coupled .and. self%id_N5s%link%target%presence == presence_external_optional) &
         call self%fatal_error('after_coupling', 'si_separate requires N5s when RPs is coupled')
   end subroutine after_coupling

   subroutine do(self, _ARGUMENTS_DO_)
      class(type_ersem_pom_decay), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: ETW, O2o, RPc, RPn, RPp, RPs, RPf
      real(rk) :: et, fO2
      real(rk) :: k_aut_eff, k_ox_eff   ! effective rates after T and O2 correction
      real(rk) :: fAut_c, fOx_c, fTotal_c
      real(rk) :: fAut_n, fAut_p, fOx_n, fOx_p
      real(rk) :: fDecomp_n, fDecomp_p
      ! jsasaki 2026-11-30: compute one flux for both Si pools.
      real(rk) :: N5s, undersaturation, flux_si

      _LOOP_BEGIN_

         ! --- Temperature dependence (ERSEM standard Q10) ---
         _GET_(self%id_ETW, ETW)
         et = max(0.0_rk, self%q10**((ETW - self%Tref) / 10.0_rk) &
              - self%q10**((ETW - 32.0_rk) / 3.0_rk))

         ! --- Oxygen limitation (Michaelis-Menten) ---
         _GET_(self%id_O2o, O2o)
         O2o = max(0.0_rk, O2o)
         fO2 = O2o / (O2o + self%K_O2)

         ! --- Independent effective rates ---
         k_aut_eff = self%k_autolysis * et * fO2
         k_ox_eff  = self%k_oxidation * et * fO2

         ! --- POM carbon ---
         _GET_(self%id_RPc, RPc)
         RPc = max(0.0_rk, RPc)

         ! --- Decomposition rates (independent) ---
         fAut_c   = k_aut_eff * RPc       ! POM → DOM
         fOx_c    = k_ox_eff  * RPc       ! POM → CO2 + O2
         fTotal_c = fAut_c + fOx_c        ! total POM loss

         ! ================================================================
         ! POM carbon loss (both pathways)
         ! ================================================================
         _SET_ODE_(self%id_RPc, -fTotal_c)

         ! ================================================================
         ! Pathway 1: AUTOLYSIS (POM → DOM)
         ! G-model distribution to R1/R2/R3. No O2 consumed.
         ! ================================================================
         _SET_ODE_(self%id_R1c, +fAut_c * self%f_G1)
         _SET_ODE_(self%id_R2c, +fAut_c * self%f_G2)
         _SET_ODE_(self%id_R3c, +fAut_c * self%f_G3)

         ! ================================================================
         ! Pathway 2: DIRECT OXIDATION (POM → CO2 + O2)
         ! ================================================================
         _SET_ODE_(self%id_O2o, -fOx_c * self%ur_O2)
         _SET_ODE_(self%id_O3c, +fOx_c / CMass)

         ! ================================================================
         ! Nutrient release
         ! ================================================================
         ! --- Nitrogen ---
         if (_AVAILABLE_(self%id_RPn)) then
            _GET_(self%id_RPn, RPn)
            RPn = max(0.0_rk, RPn)
            fAut_n = k_aut_eff * RPn
            fOx_n  = k_ox_eff  * RPn
            fDecomp_n = fAut_n + fOx_n
            _SET_ODE_(self%id_RPn, -fDecomp_n)
            ! In CNP mode the donor composition follows the carbon split.
            if (self%isw_dom_cnp == 1) then
               _SET_ODE_(self%id_R1n, fAut_n * self%f_G1)
               _SET_ODE_(self%id_R2n, fAut_n * self%f_G2)
               _SET_ODE_(self%id_R3n, fAut_n * self%f_G3)
            else if (_AVAILABLE_(self%id_R1n)) then
               _SET_ODE_(self%id_R1n, +fAut_n)
            else
               if (_AVAILABLE_(self%id_N4n)) _SET_ODE_(self%id_N4n, +fAut_n)
            end if
            ! Direct oxidation N → NH4
            if (_AVAILABLE_(self%id_N4n)) _SET_ODE_(self%id_N4n, +fOx_n)
         else
            fDecomp_n = 0.0_rk; fAut_n = 0.0_rk; fOx_n = 0.0_rk
         end if

         ! --- Phosphorus ---
         if (_AVAILABLE_(self%id_RPp)) then
            _GET_(self%id_RPp, RPp)
            RPp = max(0.0_rk, RPp)
            fAut_p = k_aut_eff * RPp
            fOx_p  = k_ox_eff  * RPp
            _SET_ODE_(self%id_RPp, -(fAut_p + fOx_p))
            if (self%isw_dom_cnp == 1) then
               _SET_ODE_(self%id_R1p, fAut_p * self%f_G1)
               _SET_ODE_(self%id_R2p, fAut_p * self%f_G2)
               _SET_ODE_(self%id_R3p, fAut_p * self%f_G3)
            else if (_AVAILABLE_(self%id_R1p)) then
               _SET_ODE_(self%id_R1p, +fAut_p)
            else
               if (_AVAILABLE_(self%id_N1p)) _SET_ODE_(self%id_N1p, +fAut_p)
            end if
            if (_AVAILABLE_(self%id_N1p)) _SET_ODE_(self%id_N1p, +fOx_p)
         else
            fAut_p = 0.0_rk; fOx_p = 0.0_rk
         end if

         ! --- Silicate ---
         ! jsasaki 2026-11-30: independent opal dissolution or the original organic decay law.
         if (self%si_separate) then
            flux_si = 0.0_rk
            if (self%opal_coupled) then
               _GET_(self%id_RPs, RPs)
               undersaturation = 1.0_rk
               if (self%si_sat > 0.0_rk) then
                  _GET_(self%id_N5s, N5s)
                  undersaturation = max(0.0_rk, 1.0_rk - N5s / self%si_sat)
               end if
               flux_si = self%k_dis_si * th_q10(ETW, self%q10_si, self%Tref_si) &
                         * undersaturation * max(0.0_rk, RPs)
               _SET_ODE_(self%id_RPs, -flux_si)
               _SET_ODE_(self%id_N5s, +flux_si)
            end if
            _SET_DIAGNOSTIC_(self%id_rate_si, flux_si * (86400.0_rk / self%dt))
         else if (_AVAILABLE_(self%id_RPs)) then
            _GET_(self%id_RPs, RPs)
            _SET_ODE_(self%id_RPs, -(k_aut_eff + k_ox_eff) * max(0.0_rk, RPs))
            if (_AVAILABLE_(self%id_N5s)) &
               _SET_ODE_(self%id_N5s, +(k_aut_eff + k_ox_eff) * max(0.0_rk, RPs))
         end if

         ! --- Iron ---
         if (_AVAILABLE_(self%id_RPf)) then
            _GET_(self%id_RPf, RPf)
            _SET_ODE_(self%id_RPf, -(k_aut_eff + k_ox_eff) * max(0.0_rk, RPf))
            if (_AVAILABLE_(self%id_N7f)) &
               _SET_ODE_(self%id_N7f, +(k_aut_eff + k_ox_eff) * max(0.0_rk, RPf))
         end if

         ! ================================================================
         ! Total Alkalinity: +1/NH4, -1/PO4
         ! ================================================================
         if (_AVAILABLE_(self%id_R1n)) then
            _SET_ODE_(self%id_TA, +fOx_n - fOx_p)
         else
            _SET_ODE_(self%id_TA, +fDecomp_n - (fAut_p + fOx_p))
         end if

         ! --- Diagnostics ---
         _SET_DIAGNOSTIC_(self%id_rate, fTotal_c)
         _SET_DIAGNOSTIC_(self%id_rate_aut, fAut_c)
         _SET_DIAGNOSTIC_(self%id_rate_ox, fOx_c)

      _LOOP_END_

   end subroutine do

end module ersem_pom_decay
