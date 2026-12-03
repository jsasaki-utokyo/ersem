#include "fabm_driver.h"

module ersem_benthic_nitrogen_cycle

   use fabm_types
   use ersem_shared

   implicit none

   private

   ! Model for nitrogen cycle
   type,extends(type_base_model),public :: type_ersem_benthic_nitrogen_cycle
      type (type_bottom_state_variable_id) :: id_K3n,id_K4n,id_G2o,id_K3n2,id_K4n2,id_G2o2,id_G4n,id_benTA,id_benTA2
      type (type_state_variable_id)        :: id_N4n
      type (type_dependency_id)            :: id_ETW,id_ph
      type (type_horizontal_dependency_id) :: id_D1m,id_K6_sms,id_layer2_thickness
      ! jsasaki 2026-12-03: organic-carbon-driven nitrate reduction, separate from the K6 ledger.
      type(type_horizontal_dependency_id) :: id_redox_no3_c(2)
      type(type_horizontal_diagnostic_variable_id) :: id_redox_denit(2), id_redox_dnra(2)
      type (type_horizontal_diagnostic_variable_id) :: id_jM3M4n,id_jM3G4n
      type (type_horizontal_diagnostic_variable_id) :: id_nrate
      ! jsasaki 2026-12-03: astra review t49 #1: separate nitrification demand from oxygen use.
      type(type_horizontal_dependency_id) :: id_o2_scale
      type(type_horizontal_diagnostic_variable_id) :: id_nitrification_o2, id_kinetic_o2
      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer :: isw_ledger
      type (type_horizontal_diagnostic_variable_id) :: id_ledger_nitrif_K3n,id_ledger_nitrif_K4n,id_ledger_nitrif_G2o,id_ledger_nitrif_benTA
      type (type_horizontal_diagnostic_variable_id) :: id_ledger_denit_K4n2,id_ledger_denit_K3n2,id_ledger_denit_G4n,id_ledger_denit_benTA2
      type (type_horizontal_diagnostic_variable_id) :: id_ledger_denit_G2o2
      real(rk) :: q10nit,Tref,hM4M3,sM4M3,xno3
      real(rk) :: pammon,pdenit,xn2,hM3G4
      integer :: ISWph
      ! jsasaki 2026-12-03: read the inventory separately from the per-layer flux target
      type (type_horizontal_dependency_id) :: id_o2_bed
      integer :: isw_bed_o2lim
      real(rk) :: o2_bed_half
   contains
      procedure :: initialize
      procedure :: do_bottom
      procedure :: do_horizontal
   end type

   type,extends(type_base_model),public :: type_ersem_K6_calculator
      type (type_horizontal_diagnostic_variable_id) :: id_K6
   end type

contains

   subroutine initialize(self,configunit)
      class (type_ersem_benthic_nitrogen_cycle),intent(inout),target :: self
      integer,                                     intent(in)           :: configunit
      class (type_ersem_K6_calculator),pointer :: child
      real(rk) :: f_dnra_shared   ! jsasaki 2026-10-07: unification family D wave 2

      ! Set time unit to d-1. This implies that all rates (sink/source terms) are given in d-1.
      self%dt = 86400._rk

      call self%get_parameter(self%q10nit,'q10nit','-',            'Q_10 temperature coefficient')
      call self%get_parameter(self%Tref,  'Tref', 'degrees_Celsius', &
         'reference temperature for Q10 function', default=20.0_rk)
      call self%get_parameter(self%hM4M3, 'hM4M3', 'mmol/m^3',     'Michaelis-Menten constant for nitrate limitation')
      call self%get_parameter(self%ISWph, 'ISWph', '',             'pH impact on nitrification (0: off, 1: on)',default=0,minimum=0,maximum=1)
      call self%get_parameter(self%sM4M3, 'sM4M3', '1/d',          'maximum nitrification rate at 10 degrees Celsius')
      call self%get_parameter(self%xno3,  'xno3',  'mol O_2/mol N','oxygen consumed per nitrate produced')

      call self%register_diagnostic_variable(self%id_nrate,'nrate','mmol N/m^2/d','benthic nitrification rate',domain=domain_bottom,source=source_do_bottom)
      call self%register_state_dependency(self%id_K3n,'K3n','mmol N/m^2','benthic nitrate in 1st layer')
      call self%register_state_dependency(self%id_K4n,'K4n','mmol N/m^2','benthic ammonium in 1st layer')
      call self%register_state_dependency(self%id_G2o,'G2o','mmol O_2/m^2','benthic oxygen in 1st layer')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3','pelagic ammonium')
      if (.not.legacy_ersem_compatibility) then
         call self%register_state_dependency(self%id_benTA,'benTA','mEq/m^2','benthic alkalinity in aerobic layer')
         call self%register_state_dependency(self%id_benTA2,'benTA2','mEq/m^2','benthic alkalinity in anaerobic layer')
      end if
      call self%register_dependency(self%id_D1m,depth_of_bottom_interface_of_layer_1)

      ! jsasaki 2026-12-03: optional limitation by actual layer-1 oxygen inventory
      ! jsasaki 2026-12-03: owner: O2 limitation is the default
      call self%get_parameter(self%isw_bed_o2lim,'isw_bed_o2lim','-', &
         'layer-1 oxygen limitation (0: off, 1: on)',default=1,minimum=0,maximum=1)
      if (self%isw_bed_o2lim == 1) then
         call self%get_parameter(self%o2_bed_half,'o2_bed_half','mmol O_2/m^3', &
            'half-saturation for the layer-1 oxygen factor',default=1.0_rk)
         if (.not. (self%o2_bed_half > 0.0_rk .and. self%o2_bed_half < huge(1.0_rk))) &
            call self%fatal_error('initialize','o2_bed_half must be positive and finite')
         call self%register_dependency(self%id_o2_bed,'o2_bed','mmol O_2/m^2', &
            'actual layer-1 oxygen inventory')
         call self%request_coupling(self%id_o2_bed, sediment_layer_1_oxygen_inventory)
      end if

      ! jsasaki 2026-12-03: astra review t49 #1: calculate demand without allocation or denitrification.
      call self%register_dependency(self%id_o2_scale,bed_o2_scale,required=.false.)
      call set_dependency_flag(self%id_o2_scale%link%original,source_do_horizontal,dependency_flag_stale)
      call self%register_diagnostic_variable(self%id_kinetic_o2,'kinetic_o2_demand','mmol O_2/m^2/d', &
         'nitrification demand before G2 allocation',domain=domain_bottom,source=source_do_horizontal)
      call self%add_to_aggregate_variable(bed_kinetic_o2_demand,self%id_kinetic_o2)
      call self%register_diagnostic_variable(self%id_nitrification_o2,'nitrification_o2_use','mmol O_2/m^2/d', &
         'realized nitrification oxygen demand',standard_variable=bed_nitrification_o2_demand, &
         output=output_none,source=source_do_bottom)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      if (self%ISWph==1) call self%register_dependency(self%id_ph,standard_variables%ph_reported_on_total_scale)

      ! Denitrification
      call self%get_parameter(self%pammon,'pammon','-','fraction of oxygen demand fulfilled by denitrification under anaerobic conditions')
      ! jsasaki 2026-10-07: unification family D wave 2: the shared name f_DNRA (docs/UNIFY_D_SPEC_20261007.md in muse) is the
      ! fraction of the nitrate reduced to NH4, f_DNRA = 1 - pdenit; the value must equal the f_DNRA of benthic_sulfur_cycle in the
      ! same configuration. f_DNRA < 0 (default) keeps pdenit as read (bit identical).
      call self%get_parameter(f_dnra_shared,'f_DNRA','-','shared DNRA fraction of nitrate reduction (overrides pdenit = 1 - f_DNRA; negative: off)', &
           default=-1.0_rk, maximum=1.0_rk)
      ! review w2r1 #4: pdenit is required only when the shared key is off (it is still consumed when both are given)
      if (f_dnra_shared >= 0.0_rk) then
         call self%get_parameter(self%pdenit,'pdenit','-','fraction of denitrification producing dinitrogen gas (remainder produces ammonium)', &
              default=1.0_rk - f_dnra_shared)
         self%pdenit = 1.0_rk - f_dnra_shared
      else
         call self%get_parameter(self%pdenit,'pdenit','-','fraction of denitrification producing dinitrogen gas (remainder produces ammonium)')
      end if
      call self%get_parameter(self%xn2,   'xn2','mol O_2/mol N','oxygen demand fulfilled by reduction of nitrate to dinitrogen gas')
      call self%get_parameter(self%hM3G4,'hM3G4','mmol N/m^3','Michaelis-Menten constant for nitrate limitation of denitrification')

      ! Create our own state avriable for dinitrogen gas
      ! (only to track its total production, which can then be considered in nitrogen mass balance)
      call self%register_state_variable(self%id_G4n,'G4n','mmol N/m^2','dinitrogen gas')
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen,self%id_G4n)

      call self%register_state_dependency(self%id_K3n2,'K3n2','mmol N/m^2','benthic nitrate in 2nd layer')
      call self%register_state_dependency(self%id_K4n2,'K4n2','mmol N/m^2','benthic ammonium in 2nd layer')
      call self%register_state_dependency(self%id_G2o2,'G2o2','mmol O_2/m^2',  'oxygen in 2nd layer')
      call self%register_dependency(self%id_layer2_thickness,'layer2_thickness','m','thickness of 2nd layer')

! diagnostic fluxes
      call self%register_diagnostic_variable(self%id_jM3M4n,'jM3M4n','mmol N/m^2/d','layer 2 ammonification flux',  source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_jM3G4n,'jM3G4n','mmol N/m^2/d','layer 2 de-nitrification flux',source=source_do_bottom)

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
      ! The K6_calculator child writes no source terms of its own; the O2 debt
      ! it collects is counted by the modules that write it (benthic_bacteria).
      call self%get_parameter(self%isw_ledger, 'isw_ledger', '', &
           'ledger counters: diagnostics of the source terms applied (0: off, 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_ledger == 1) then
         call self%register_diagnostic_variable(self%id_ledger_nitrif_K3n, 'ledger_nitrif_K3n', 'mmol N/m^2/d', &
              'ledger: benthic nitrification -> benthic nitrate, layer 1', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_nitrif_K4n, 'ledger_nitrif_K4n', 'mmol N/m^2/d', &
              'ledger: benthic nitrification -> benthic ammonium, layer 1', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_nitrif_G2o, 'ledger_nitrif_G2o', 'mmol O_2/m^2/d', &
              'ledger: benthic nitrification -> benthic oxygen, layer 1', source=source_do_bottom)
         if (.not.legacy_ersem_compatibility) &
            call self%register_diagnostic_variable(self%id_ledger_nitrif_benTA, 'ledger_nitrif_benTA', 'mmol eq/m^2/d', &
                 'ledger: benthic nitrification -> benthic alkalinity, aerobic layer', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_denit_K4n2, 'ledger_denit_K4n2', 'mmol N/m^2/d', &
              'ledger: nitrate reduction to ammonium (debt-driven) -> benthic ammonium, layer 2', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_denit_K3n2, 'ledger_denit_K3n2', 'mmol N/m^2/d', &
              'ledger: nitrate reduction to ammonium and to N2 (debt-driven) -> benthic nitrate, layer 2', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_denit_G4n, 'ledger_denit_G4n', 'mmol N/m^2/d', &
              'ledger: nitrate reduction to N2 (debt-driven) -> dinitrogen gas', source=source_do_bottom)
         if (.not.legacy_ersem_compatibility) &
            call self%register_diagnostic_variable(self%id_ledger_denit_benTA2, 'ledger_denit_benTA2', 'mmol eq/m^2/d', &
                 'ledger: nitrate reduction to ammonium and to N2 -> benthic alkalinity, anaerobic layer', source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_denit_G2o2, 'ledger_denit_G2o2', 'mmol O_2/m^2/d', &
              'ledger: anaerobic O2 debt (K6 sources-sinks) net of nitrate reduction to ammonium and to N2 -> benthic oxygen, layer 2', &
              source=source_do_bottom)
      end if

      ! jsasaki 2026-12-03: optional inputs keep configurations without native OM respiration usable.
      call self%register_dependency(self%id_redox_no3_c(1), sediment_redox_no3_c(1),required=.false.)
      call self%register_dependency(self%id_redox_no3_c(2), sediment_redox_no3_c(2),required=.false.)
      call self%register_diagnostic_variable(self%id_redox_denit(1),'redox_denit_1','mmol N/m^2/d', &
         'organic-matter denitrification in layer 1',source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_redox_denit(2),'redox_denit_2','mmol N/m^2/d', &
         'organic-matter denitrification in layer 2',source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_redox_dnra(1),'redox_dnra_1','mmol N/m^2/d', &
         'organic-matter DNRA in layer 1',source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_redox_dnra(2),'redox_dnra_2','mmol N/m^2/d', &
         'organic-matter DNRA in layer 2',source=source_do_bottom)

      ! Create a child model that provides a K6 diagnostic. Other models (e.g., anaerobic bacteria) can attach to that to provide it with sink/source terms.
      ! In turn, these are then picked up by this model (type_ersem_benthic_nitrogen_cycle) and translated into chnages in NO3 and O2.
      allocate(child)
      call self%add_child(child,'K6_calculator',configunit=configunit)
      call child%register_diagnostic_variable(child%id_K6,'K6','mmol O_2/m^2','oxygen debt due to anaerobic respiration',act_as_state_variable=.true.,output=output_none,domain=domain_bottom,source=source_none)
      call self%register_dependency(self%id_K6_sms,'K6_sms','mmol O_2/m^2/s','sources-sinks of oxygen debt')
      call self%request_coupling('K6_sms','K6_calculator/K6_sms_tot')
      call set_dependency_flag(self%id_K6_sms%link%original,source_do_horizontal,dependency_flag_stale)
      call set_dependency_flag(self%id_redox_no3_c(1)%link%original,source_do_horizontal,dependency_flag_stale)
      call set_dependency_flag(self%id_redox_no3_c(2)%link%original,source_do_horizontal,dependency_flag_stale)
   end subroutine initialize

   subroutine do_bottom(self,_ARGUMENTS_DO_BOTTOM_)
      class (type_ersem_benthic_nitrogen_cycle),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      call evaluate_bottom(self,_ARGUMENTS_DO_BOTTOM_,.false.)
   end subroutine do_bottom

   subroutine do_horizontal(self,_ARGUMENTS_HORIZONTAL_)
      class(type_ersem_benthic_nitrogen_cycle), intent(in) :: self
      _DECLARE_ARGUMENTS_HORIZONTAL_
      call evaluate_bottom(self,_ARGUMENTS_HORIZONTAL_,.true.)
   end subroutine do_horizontal

   subroutine evaluate_bottom(self,_ARGUMENTS_DO_BOTTOM_,kinetics_only)
      class(type_ersem_benthic_nitrogen_cycle), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      logical, intent(in) :: kinetics_only

      real(rk) :: K3nP,K4nP,N4n
      real(rk) :: ETW,ph
      real(rk) :: Mu_m,eT,eN,Fph,jM4M3n,D1m
      real(rk) :: K6_sms,layer2_thickness,K3n2,oxygen_scale
      real(rk) :: MU_m2,eN2,jMIno3,jM3M4n,jM3G4n
      real(rk) :: o2_bed   ! jsasaki 2026-12-03: layer-1 O2 for nitrification
      real(rk) :: no3_c(2), denit(2), dnra(2), no3_per_c, denit_fraction
      integer :: layer

      ! jsasaki 2026-12-03: CH2O supplies four electrons per C. Existing f_DNRA overrides pdenit.
      denit_fraction = min(1.0_rk,max(0.0_rk,self%pdenit))
      no3_per_c = 4.0_rk/(5.0_rk*denit_fraction + 8.0_rk*(1.0_rk-denit_fraction))

      _HORIZONTAL_LOOP_BEGIN_
      cell: block
         _GET_HORIZONTAL_(self%id_K3n,K3nP)
         _GET_HORIZONTAL_(self%id_K4n,K4nP)
         _GET_(self%id_N4n,N4n)

         _GET_HORIZONTAL_(self%id_D1m,D1m)

         _GET_(self%id_ETW,ETW)

         ! Nitrification (oxygenated layer only):
         ! Reaction: (NH4+,OH-) + 2*O2 -> (NO3-,H+) + 2*H2O
         ! Treated as first order reaction for NH4 in the oxygenated layer, but dampened by presence of nitrate.

         ! Average nitrate concentration in first (oxygenated) sediment layer
         ! (mmol/m3 - per sediment volume, not pore water volume, as porosity is not considered!)
         ! Guard against D1m=0 (zero oxic layer thickness): 0/0 produces NaN (IEEE floating invalid)  jsasaki 2026-02-11
         if (D1m > 0.0_rk) then
            MU_m = max(0.0_rk,K3nP)/D1m
         else
            MU_m = 0.0_rk
         end if

         ! Limitation factor for temperature (Q_10)
         eT = self%q10nit**((ETW-self%Tref)/10._rk)

         ! Limitation factor for nitrate (hyperbolic, 1 at zero nitrate, dropping to 0 at high nitrate).
         eN = self%hM4M3/(self%hM4M3+MU_m)

         ! Ph influence on nitrification - empirical equation
         if(self%ISWph==1) then
            _GET_(self%id_ph,ph)
           Fph = min(2._rk,max(0._rk,0.6111_rk*ph-3.8889_rk))
           jM4M3n = Fph * self%sM4M3 * K4nP * eT * eN
         else
           jM4M3n = self%sM4M3*K4nP*eT*eN
         end if
         ! jsasaki 2026-12-03: one extent for NO3, NH4, O2 and alkalinity
         if (self%isw_bed_o2lim == 1) then
            _GET_HORIZONTAL_(self%id_o2_bed,o2_bed)
            o2_bed = max(0.0_rk,o2_bed)/max(D1m,0.0001_rk)
            jM4M3n = jM4M3n * (o2_bed/(o2_bed + self%o2_bed_half))
         end if
         if (kinetics_only) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_kinetic_o2,max(0.0_rk,self%xno3*jM4M3n))
            exit cell
         end if
         if (_AVAILABLE_HORIZONTAL_(self%id_o2_scale) .and. self%xno3 > 0.0_rk) then
            _GET_HORIZONTAL_(self%id_o2_scale,oxygen_scale)
            jM4M3n = jM4M3n * oxygen_scale
         end if
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_nrate,jM4M3n)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_nitrification_o2,self%xno3*jM4M3n)

         ! Impose nitrification source-sink terms for benthic ammonium, nitrate, oxygen.
         _SET_BOTTOM_ODE_(self%id_K3n,jM4M3n)
         _SET_BOTTOM_ODE_(self%id_K4n,-jM4M3n)
         _SET_BOTTOM_ODE_(self%id_G2o,-self%xno3*jM4M3n)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nitrif_K3n,jM4M3n)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nitrif_K4n,-jM4M3n)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nitrif_G2o,-self%xno3*jM4M3n)
         end if

         ! Alkalinity contributions: +1 for NH4, -1 for nitrate
         if (.not.legacy_ersem_compatibility) _SET_BOTTOM_ODE_(self%id_benTA,-2*jM4M3n)
         if (self%isw_ledger == 1) then
            if (.not.legacy_ersem_compatibility) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_nitrif_benTA,-2*jM4M3n)
         end if

         ! Retrieve oxygen debt to to anaerobic respiration, depth-integrated nitrate in oxidized layer, thickness of oxidized layer.
         ! jsasaki 2026-12-03: these extents produce N2-N and NH4-N with no O2 debit.
         no3_c = 0.0_rk
         do layer = 1, 2
            if (_AVAILABLE_HORIZONTAL_(self%id_redox_no3_c(layer))) then
               _GET_HORIZONTAL_(self%id_redox_no3_c(layer),no3_c(layer))
            end if
            denit(layer) = no3_c(layer)*no3_per_c*denit_fraction
            dnra(layer) = no3_c(layer)*no3_per_c*(1.0_rk-denit_fraction)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_redox_denit(layer),denit(layer))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_redox_dnra(layer),dnra(layer))
         end do
         _SET_BOTTOM_ODE_(self%id_K3n,-denit(1)-dnra(1))
         _SET_BOTTOM_ODE_(self%id_K3n2,-denit(2)-dnra(2))
         _SET_BOTTOM_ODE_(self%id_K4n,dnra(1))
         _SET_BOTTOM_ODE_(self%id_K4n2,dnra(2))
         _SET_BOTTOM_ODE_(self%id_G4n,sum(denit))
         if (.not.legacy_ersem_compatibility) then
            _SET_BOTTOM_ODE_(self%id_benTA,denit(1)+2.0_rk*dnra(1))
            _SET_BOTTOM_ODE_(self%id_benTA2,denit(2)+2.0_rk*dnra(2))
         end if

         ! Only legacy respiration writes to K6; the native cascade supplies zero debt.
         _GET_HORIZONTAL_(self%id_K6_sms,K6_sms)
         _GET_HORIZONTAL_(self%id_K3n2,K3n2)
         _GET_HORIZONTAL_(self%id_layer2_thickness,layer2_thickness)

         ! FABM provides sources-sinks of K6 in per second - convert to our internal time unit (per day).
         K6_sms = K6_sms * self%dt

         ! Average nitrate concentration in second (denitrification) layer
         ! (mmol/m3 - per sediment volume, not pore water volume, as porosity is not considered!)
         ! Guard against layer2_thickness=0: 0/0 produces NaN (IEEE floating invalid)  jsasaki 2026-02-11
         if (layer2_thickness > 0.0_rk) then
            MU_m2 = K3n2/layer2_thickness
         else
            MU_m2 = 0.0_rk
         end if

         ! Denitrification is a Michaelis-Menten function of nitrate availability
         eN2 = MU_m2/(MU_m2+self%hM3G4)

         ! Convert oxygen demand (mmol O2/m2/d) into nitrate reduction (mmol NO3/m2/d),
         ! accounting for the fractions of nitrate converted to NH4 and to N2.
         jMIno3 = -K6_sms/(self%xno3 *(1._rk - self%pdenit) + self%xn2*self%pdenit)

         ! Partition nitrate reduction flux into NH4 and N2 production fluxes.
         jM3M4n = jMIno3*eN2*self%pammon*(1._rk-self%pdenit)
         jM3G4n = jMIno3*eN2*self%pammon*       self%pdenit

         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_jM3M4n,jM3M4n)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_jM3G4n,jM3G4n)

         _SET_BOTTOM_ODE_(self%id_K4n2, jM3M4n)
         _SET_BOTTOM_ODE_(self%id_K3n2, -jM3M4n -jM3G4n)
         _SET_BOTTOM_ODE_(self%id_G4n, jM3G4n)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_denit_K4n2, jM3M4n)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_denit_K3n2, -jM3M4n -jM3G4n)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_denit_G4n, jM3G4n)
         end if

         ! Alkalinity contributions: +1 for NH4, -1 for nitrate
         if (.not.legacy_ersem_compatibility) _SET_BOTTOM_ODE_(self%id_benTA2, 2*jM3M4n + jM3G4n)
         if (self%isw_ledger == 1) then
            if (.not.legacy_ersem_compatibility) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_denit_benTA2, 2*jM3M4n + jM3G4n)
         end if

         ! Oxygen dynamics: after denitrification is taken into account, use actual oxygen to pay off remaining oxygen debt.
         _SET_BOTTOM_ODE_(self%id_G2o2, K6_sms + self%xno3*jM3M4n + self%xn2*jM3G4n)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_denit_G2o2, K6_sms + self%xno3*jM3M4n + self%xn2*jM3G4n)
         end if

      end block cell
      _HORIZONTAL_LOOP_END_

   end subroutine evaluate_bottom

end module
