#include "fabm_driver.h"

module ersem_mesozooplankton

   use fabm_types
   use fabm_particle
   use fabm_expressions
   use fabm_builtin_models

   use ersem_shared
   use ersem_pelagic_base
   use benthos_shared_laws, only: o2_limit   ! jsasaki 2026-11-22: O2 limitation law (isw_o2lim)

   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_mesozooplankton
      ! Variables
      type (type_model_id),         allocatable,dimension(:) :: id_prey
      type (type_dependency_id),    allocatable,dimension(:) :: id_preyc,id_preyn,id_preyp,id_preys,id_preyf,id_preyl
      type (type_state_variable_id),allocatable,dimension(:) :: id_preyf_target
      type (type_state_variable_id)      :: id_O3c,id_O2o,id_L2c,id_TA
      type (type_state_variable_id)      :: id_R1c,id_R1p,id_R1n
      integer :: isw_dom_cnp
      type(type_state_variable_id) :: id_R2n, id_R2p
      type (type_state_variable_id)      :: id_R2c
      type (type_state_variable_id)      :: id_RPc,id_RPp,id_RPn,id_RPs
      type (type_state_variable_id)      :: id_N1p,id_N4n
      type (type_dependency_id)          :: id_ETW,id_eO2mO2
      type (type_dependency_id)          :: id_totprey
      type (type_horizontal_dependency_id) :: id_inttotprey

      type (type_diagnostic_variable_id) :: id_fZIO3c,id_calc
      type (type_diagnostic_variable_id) :: id_fZIRDc,id_fZIRPc
      type (type_diagnostic_variable_id) :: id_fZIRDn,id_fZIRPn,id_fZINIn
      type (type_diagnostic_variable_id) :: id_fZIRDp,id_fZIRPp,id_fZINIp
      type (type_diagnostic_variable_id), allocatable,dimension(:) :: id_fpreyc,id_fpreyn,id_fpreyp,id_fpreys
      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer  :: isw_ledger
      type (type_diagnostic_variable_id) :: id_ledger_gutcal_L2c, id_ledger_gutcal_O3c, id_ledger_gutcal_TA
      type (type_diagnostic_variable_id) :: id_ledger_resp_O3c, id_ledger_resp_O2o
      type (type_diagnostic_variable_id) :: id_ledger_excess_N4n, id_ledger_excess_N1p, id_ledger_excess_TA
      type (type_diagnostic_variable_id) :: id_ledger_winter_O3c, id_ledger_winter_N4n, id_ledger_winter_N1p, id_ledger_winter_TA

      ! Parameters
      integer  :: nprey, isw_egest_quota
      real(rk) :: qpc,qnc
      real(rk) :: q10,chro,minfood,chuc
      real(rk),allocatable :: suprey(:),pu_ea(:)
      real(rk) :: sum
      real(rk) :: sdo, sd, srs
      real(rk) :: pu
      real(rk) :: pe_R1
      real(rk) :: gutdiss
      real(rk) :: xR1n,xR1p

      real(rk) :: Minprey,repw,mort
      !---> jsasaki 2026-11-22: O2 limitation of feeding, rest respiration and mortality (box-ersem docs/plankton_o2_limitation.md 5.2)
      integer  :: isw_o2lim
      ! jsasaki 2026-12-03: charge oxygen for overwintering respiration.
      integer :: isw_winter_o2
      type(type_diagnostic_variable_id) :: id_ledger_winter_O2o, id_ledger_winter_biomass
      real(rk) :: o2lim_rl, o2lim_Kresp, o2lim_Kfeed, o2lim_Kmort, o2lim_n, o2lim_sdm
      type (type_diagnostic_variable_id) :: id_o2lim_Fr, id_o2lim_g, id_o2lim_mort
      !<--- jsasaki 2026-11-22

      ! ERSEM global parameters
      real(rk) :: R1R2,urB1_O2
   contains
!     Model procedures
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_mesozooplankton),intent(inout),target :: self
      integer,                           intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
      integer           :: iprey
      character(len=16) :: index
      class (type_weighted_sum),pointer :: total_prey_calculator
      real(rk)          :: pu_ea,pu_eaR
      logical           :: preyispom
      real(rk)          :: c0
!EOP
!-----------------------------------------------------------------------
!BOC
      call self%get_parameter(self%q10,    'q10',    '-',          'Q_10 temperature coefficient')
      call self%get_parameter(self%Tref,   'Tref', 'degrees_Celsius', &
         'reference temperature for Q10 function', default=20.0_rk)
      call self%get_parameter(self%minfood,'minfood','mg C/m^3',   'Michaelis-Menten constant to perceive food')
      call self%get_parameter(self%chuc,   'chuc',   'mg C/m^3',   'Michaelis-Menten constant for food uptake')
      call self%get_parameter(self%sum,    'sum',    '1/d',        'maximum specific uptake at reference temperature')
      call self%get_parameter(self%pu,     'pu',     '-',          'assimilation efficiency')
      call self%get_parameter(pu_ea,       'pu_ea',  '-',          'fraction of unassimilated prey that is excreted (not respired)')
      call self%get_parameter(pu_eaR,      'pu_eaR', '-',          'fraction of unassimilated detritus that is excreted (not respired)')
      call self%get_parameter(self%isw_egest_quota, 'isw_egest_quota', '-', &
         'limit feeding losses of N and P to intake', default=1, minimum=0, maximum=1)
      call self%get_parameter(self%pe_R1,  'pe_R1',  '-',          'dissolved fraction of excreted/dying matter')
      call self%get_parameter(self%srs,    'srs',    '1/d',        'specific rest respiration at reference temperature')
      call self%get_parameter(self%sd,     'sd',     '1/d',        'basal mortality')
      call self%get_parameter(self%sdo,    'sdo',    '1/d',        'maximum mortality due to oxygen limitation')
      call self%get_parameter(self%chro,   'chro',   '-',          'Michaelis-Menten constant for oxygen limitation')
      !---> jsasaki 2026-11-22: O2 limitation (docs/plankton_o2_limitation.md 5.2); 0: nothing read or registered
      ! jsasaki 2026-12-03: owner: O2 limitation is the default
      call self%get_parameter(self%isw_o2lim, 'isw_o2lim', '', &
         'O2 limitation of feeding, rest respiration and mortality, replacing the sdo term [0: none]', default=1, minimum=0, maximum=1)
      if (self%isw_o2lim == 1) then
         call self%get_parameter(self%o2lim_rl,    'o2lim_rl',    'mmol O_2/m^3', 'O2 at and below which feeding and respiration stop', default=0.0_rk)
         call self%get_parameter(self%o2lim_Kresp, 'o2lim_Kresp', 'mmol O_2/m^3', 'O2 at half rest respiration', &
            default=52.0_rk)
         call self%get_parameter(self%o2lim_Kfeed, 'o2lim_Kfeed', 'mmol O_2/m^3', 'O2 at half feeding', &
            default=88.0_rk)
         call self%get_parameter(self%o2lim_Kmort, 'o2lim_Kmort', 'mmol O_2/m^3', 'O2 at half the O2-related mortality', &
            default=20.0_rk)
         call self%get_parameter(self%o2lim_n,     'o2lim_n',     '-',            'Hill exponent of the O2 factors', default=3.0_rk)
         call self%get_parameter(self%o2lim_sdm,   'o2lim_sdm',   '1/d',          'O2-related mortality at anoxia (at the reference temperature)', &
            default=2.0_rk)
         if (.not. (self%o2lim_rl >= 0.0_rk .and. self%o2lim_Kresp > self%o2lim_rl .and. self%o2lim_Kfeed > self%o2lim_rl &
                    .and. self%o2lim_Kmort > self%o2lim_rl .and. max(self%o2lim_Kresp, self%o2lim_Kfeed, self%o2lim_Kmort) <= huge(1.0_rk) &
                    .and. self%o2lim_n >= 1.0_rk .and. self%o2lim_n <= 10.0_rk .and. self%o2lim_sdm >= 0.0_rk .and. self%o2lim_sdm <= huge(1.0_rk))) &
            call self%fatal_error('initialize', 'isw_o2lim = 1 needs 0 <= o2lim_rl < o2lim_K* (finite), 1 <= o2lim_n <= 10, o2lim_sdm >= 0')
         call self%register_diagnostic_variable(self%id_o2lim_Fr,   'o2lim_Fr',   '-', 'O2 factor of rest respiration')
         call self%register_diagnostic_variable(self%id_o2lim_g,    'o2lim_g',    '-', 'O2 factor of feeding')
         call self%register_diagnostic_variable(self%id_o2lim_mort, 'o2lim_mort', 'mg C/m^3/d', 'mortality from O2 limitation')
      end if
      !<--- jsasaki 2026-11-22
      call self%get_parameter(self%qpc,    'qpc',    'mmol P/mg C','phosphorus to carbon ratio')
      call self%get_parameter(self%qnc,    'qnc',    'mmol N/mg C','nitrogen to carbon ratio')
      call self%get_parameter(self%Minprey,'Minprey','mg C/m^2',   'food threshold for overwintering state')
      call self%get_parameter(self%repw,   'repw',   '1/d',        'specific overwintering respiration')
      ! jsasaki 2026-12-03: retain the 2013 overwintering respiration only when requested.
      call self%get_parameter(self%isw_winter_o2,'isw_winter_o2','-', &
         'oxygen debit for overwintering respiration (0: legacy, 1: charge oxygen)', &
         default=1,minimum=0,maximum=1)
      call self%get_parameter(self%mort,   'mort',   '1/d',        'specific overwintering mortality')

      call self%get_parameter(self%R1R2,   'R1R2','-','labile fraction of produced dissolved organic carbon')
      call self%get_parameter(self%isw_dom_cnp, 'isw_dom_cnp', '-', &
         'route explicit dissolved organic N and P', default=0, minimum=0, maximum=1)
      if (self%isw_dom_cnp == 1 .and. .not. (self%R1R2 >= 0._rk .and. self%R1R2 <= 1._rk)) &
         call self%fatal_error('initialize', 'CNP requires R1R2 in [0,1]')
      call self%get_parameter(self%xR1p,   'xR1p','-','transfer of phosphorus to DOM, relative to POM',default=0._rk)
      call self%get_parameter(self%xR1n,   'xR1n','-','transfer of nitrogen to DOM, relative to POM',default=0._rk)
      call self%get_parameter(self%urB1_O2,'urB1_O2','mmol O_2/mg C','oxygen consumed per carbon respired')

      call self%get_parameter(self%gutdiss,'gutdiss','-','fraction of prey calcite that dissolves after ingestion')

      call self%get_parameter(c0,'c0','mg C/m^3','background concentration')

      ! Register state variables
      call self%initialize_ersem_base(sedimentation=.false.)
      call self%add_constituent('c',1.e-4_rk,c0,qn=self%qnc,qp=self%qpc)

      ! Determine number of prey types.
      call self%get_parameter(self%nprey,'nprey','','number of prey types',default=0)

      ! Get prey-specific parameters.
      allocate(self%suprey(self%nprey))
      allocate(self%pu_ea(self%nprey))
      do iprey=1,self%nprey
         write (index,'(i0)') iprey
         call self%get_parameter(self%suprey(iprey),'suprey'//trim(index),'-','relative affinity for prey type '//trim(index))
      end do
      do iprey=1,self%nprey
         write (index,'(i0)') iprey
         call self%get_parameter(preyispom,'prey'//trim(index)//'ispom','','prey type '//trim(index)//' is detritus',default=.false.)
         if (preyispom) then
            self%pu_ea(iprey) = pu_eaR
         else
            self%pu_ea(iprey) = pu_ea
         end if
      end do

      ! Get prey-specific coupling links.
      allocate(self%id_prey(self%nprey))
      allocate(self%id_preyc(self%nprey))
      allocate(self%id_preyn(self%nprey))
      allocate(self%id_preyp(self%nprey))
      allocate(self%id_preyf(self%nprey))
      allocate(self%id_preys(self%nprey))
      allocate(self%id_preyl(self%nprey))
      allocate(self%id_preyf_target(self%nprey))
      allocate(self%id_fpreyc(self%nprey))
      allocate(self%id_fpreyn(self%nprey))
      allocate(self%id_fpreyp(self%nprey))
      allocate(self%id_fpreys(self%nprey))

      do iprey=1,self%nprey
         write (index,'(i0)') iprey
         call self%register_dependency(self%id_preyc(iprey),'prey'//trim(index)//'c','mmol C/m^3', 'prey '//trim(index)//' carbon')
         call self%register_dependency(self%id_preyn(iprey),'prey'//trim(index)//'n','mmol N/m^3', 'prey '//trim(index)//' nitrogen')
         call self%register_dependency(self%id_preyp(iprey),'prey'//trim(index)//'p','mmol P/m^3', 'prey '//trim(index)//' phosphorus')
         call self%register_dependency(self%id_preys(iprey),'prey'//trim(index)//'s','mmol Si/m^3','prey '//trim(index)//' silicate')
         call self%register_dependency(self%id_preyl(iprey),'prey'//trim(index)//'l','mg C/m^3',   'prey '//trim(index)//' calcite')

         call self%register_model_dependency(self%id_prey(iprey),'prey'//trim(index))
         call self%request_coupling_to_model(self%id_preyc(iprey),self%id_prey(iprey),standard_variables%total_carbon)
         call self%request_coupling_to_model(self%id_preyn(iprey),self%id_prey(iprey),standard_variables%total_nitrogen)
         call self%request_coupling_to_model(self%id_preyp(iprey),self%id_prey(iprey),standard_variables%total_phosphorus)
         call self%request_coupling_to_model(self%id_preys(iprey),self%id_prey(iprey),standard_variables%total_silicate)
         call self%request_coupling_to_model(self%id_preyl(iprey),self%id_prey(iprey),total_calcite_in_biota)

         if (use_iron) then
            call self%register_dependency(self%id_preyf(iprey),'prey'//trim(index)//'f','umol Fe/m^3','prey '//trim(index)//' iron')
            call self%register_state_dependency(self%id_preyf_target(iprey),'prey'//trim(index)//'f_sink','umol Fe/m^3','sink for Fe of prey '//trim(index),required=.false.)
            call self%request_coupling_to_model(self%id_preyf(iprey),self%id_prey(iprey),standard_variables%total_iron)
         end if
         call self%register_diagnostic_variable(self%id_fpreyc(iprey),'fprey'//trim(index)//'c','mg C/m^3/d',   'ingestion of prey '//trim(index)//' carbon')
         call self%register_diagnostic_variable(self%id_fpreyn(iprey),'fprey'//trim(index)//'n','mmol N/m^3/d', 'ingestion of prey '//trim(index)//' nitrogen')
         call self%register_diagnostic_variable(self%id_fpreyp(iprey),'fprey'//trim(index)//'p','mmol P/m^3/d', 'ingestion of prey '//trim(index)//' phosphorus')
         call self%register_diagnostic_variable(self%id_fpreys(iprey),'fprey'//trim(index)//'s','mmol Si/m^3/d','ingestion of prey '//trim(index)//' silicate')
      end do

      if (self%Minprey > 0) then
         ! Create a submodel that will compute total prey for us, and create a variable that will contain its depth integral.
         ! This quantity will be depth integrated to determine whether we should be overwintering.
         allocate(total_prey_calculator)
         total_prey_calculator%units = 'mg C/m^3'
         total_prey_calculator%result_output = output_none
         do iprey=1,self%nprey
            write (index,'(i0)') iprey
            call total_prey_calculator%add_component('prey'//trim(index)//'c',self%suprey(iprey)*CMass)
         end do
         call self%add_child(total_prey_calculator,'totprey_calculator',configunit=-1)

         ! Create a link to the total prey, and request its depth-integrated value.
         call self%register_dependency(self%id_totprey,'totprey','mg C/m^3','total carbon in prey')
         call self%request_coupling(self%id_totprey,'totprey_calculator/result')
         call self%register_expression_dependency(self%id_inttotprey,vertical_integral(self%id_totprey))
      end if

      ! Register links to external nutrient pools.
      call self%register_state_dependency(self%id_N1p,'N1p','mmol P/m^3','phosphate')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3','ammonium')

      ! Register links to external labile dissolved organic matter pools.
      call self%register_state_dependency(self%id_R1c,'R1c','mg C/m^3',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_R1p,'R1p','mmol P/m^3','dissolved organic phosphorus')
      call self%register_state_dependency(self%id_R1n,'R1n','mmol N/m^3','dissolved organic nitrogen')

      ! Register links to external semi-labile dissolved organic matter pools.
      call self%register_state_dependency(self%id_R2c,'R2c','mg C/m^3','semi-labile dissolved organic carbon')
      if (self%isw_dom_cnp == 1) then
         call self%register_state_dependency(self%id_R2n, 'R2n', 'mmol N/m^3', 'semi-labile DON')
         call self%register_state_dependency(self%id_R2p, 'R2p', 'mmol P/m^3', 'semi-labile DOP')
      end if

      ! Register links to external particulate organic matter pools.
      call self%register_state_dependency(self%id_RPc,'RPc','mg C/m^3',   'particulate organic carbon')
      call self%register_state_dependency(self%id_RPp,'RPp','mmol P/m^3', 'particulate organic phosphorus')
      call self%register_state_dependency(self%id_RPn,'RPn','mmol N/m^3', 'particulate organic nitrogen')
      call self%register_state_dependency(self%id_RPs,'RPs','mmol Si/m^3','particulate organic silicate')

      ! Allow coupling of all required particulate organic matter variables to a single source model.
      call self%request_coupling_to_model(self%id_RPc,'RP','c')
      call self%request_coupling_to_model(self%id_RPn,'RP','n')
      call self%request_coupling_to_model(self%id_RPp,'RP','p')
      call self%request_coupling_to_model(self%id_RPs,'RP','s')

      ! Register links to external total dissolved inorganic carbon, dissolved oxygen pools
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','oxygen source')
      call self%register_state_dependency(self%id_O3c,'O3c','mmol C/m^3','carbon dioxide sink')
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

      call self%register_state_dependency(self%id_L2c,'L2c','mg C/m^3','calcite',required=.false.)

      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      call self%register_dependency(self%id_eO2mO2,standard_variables%fractional_saturation_of_oxygen)

      ! Register diagnostics
      call self%register_diagnostic_variable(self%id_fZIO3c,'fZIO3c','mg C/m^3/d','respiration')
      call self%register_diagnostic_variable(self%id_fZINIn,'fZINIn','mmol N/m^3/d','release of DIN')
      call self%register_diagnostic_variable(self%id_fZINIp,'fZINIp','mmol P/m^3/d','release of DIP')
      call self%register_diagnostic_variable(self%id_calc,'calcification','mg C/m^3/d','contribution to total calcification')
      call self%register_diagnostic_variable(self%id_fZIRPc,'fZIRPc','mg C/m^3/d','loss to POC')
      call self%register_diagnostic_variable(self%id_fZIRPn,'fZIRPn','mmol N/m^3/d','loss to PON')
      call self%register_diagnostic_variable(self%id_fZIRPp,'fZIRPp','mmol P/m^3/d','loss to POP')
      call self%register_diagnostic_variable(self%id_fZIRDc,'fZIRDc','mg C/m^3/d','loss to DOC')
      call self%register_diagnostic_variable(self%id_fZIRDn,'fZIRDn','mmol N/m^3/d','loss to DON')
      call self%register_diagnostic_variable(self%id_fZIRDp,'fZIRDp','mmol P/m^3/d','loss to DOP')
      ! Contribute to aggregate fluxes.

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
      ! The feeding-state counters (gutcal, resp, excess) are written 0 while
      ! overwintering and the overwintering counters (winter) are written 0
      ! while feeding; gutcal is also 0 when no calcite pool is coupled.
      ! jsasaki 2026-12-03: overwintering tracks its own oxygen debit and biomass loss.
      call self%get_parameter(self%isw_ledger, 'isw_ledger', '', &
           'ledger counters: diagnostics of the source terms applied (0: off, 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_ledger == 1) then
         call self%register_diagnostic_variable(self%id_ledger_gutcal_L2c, 'ledger_gutcal_L2c', 'mg C/m^3/d', &
              'ledger: undissolved prey calcite released after ingestion -> calcite', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_gutcal_O3c, 'ledger_gutcal_O3c', 'mmol C/m^3/d', &
              'ledger: undissolved prey calcite released after ingestion -> dissolved inorganic carbon', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_gutcal_TA, 'ledger_gutcal_TA', 'mmol/m^3/d', &
              'ledger: undissolved prey calcite released after ingestion -> alkalinity', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_resp_O3c, 'ledger_resp_O3c', 'mmol C/m^3/d', &
              'ledger: rest and activity respiration (feeding) -> dissolved inorganic carbon', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_resp_O2o, 'ledger_resp_O2o', 'mmol O_2/m^3/d', &
              'ledger: rest and activity respiration (feeding) -> oxygen', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_excess_N4n, 'ledger_excess_N4n', 'mmol N/m^3/d', &
              'ledger: excretion of excess nitrogen (feeding) -> ammonium', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_excess_N1p, 'ledger_excess_N1p', 'mmol P/m^3/d', &
              'ledger: excretion of excess phosphorus (feeding) -> phosphate', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_excess_TA, 'ledger_excess_TA', 'mmol/m^3/d', &
              'ledger: excretion of excess nitrogen and phosphorus (feeding) -> alkalinity', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_winter_O2o,'ledger_winter_O2o','mmol O_2/m^3/d', &
              'ledger: overwintering respiration -> oxygen',source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_winter_biomass,'ledger_winter_biomass','mg C/m^3/d', &
              'ledger: carbon lost from biomass to overwintering respiration',source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_winter_O3c, 'ledger_winter_O3c', 'mmol C/m^3/d', &
              'ledger: overwintering respiration -> dissolved inorganic carbon', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_winter_N4n, 'ledger_winter_N4n', 'mmol N/m^3/d', &
              'ledger: overwintering respiration nitrogen release -> ammonium', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_winter_N1p, 'ledger_winter_N1p', 'mmol P/m^3/d', &
              'ledger: overwintering respiration phosphorus release -> phosphate', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_winter_TA, 'ledger_winter_TA', 'mmol/m^3/d', &
              'ledger: overwintering respiration nitrogen and phosphorus release -> alkalinity', source=source_do)
      end if

   end subroutine

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_mesozooplankton),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      ! Dispatch before the spatial loop. Even a branch inside the loop can change
      ! ifx -O3 rounding, so keep do_legacy and its locals identical to 8600b1a.
      if (self%isw_egest_quota == 0) then
         call do_legacy(self,_ARGUMENTS_DO_)
      else
         call do_quota(self,_ARGUMENTS_DO_)
      end if

   end subroutine do

   subroutine do_legacy(self,_ARGUMENTS_DO_)

      class (type_ersem_mesozooplankton),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer  :: iprey,istate
      real(rk) :: ETW,eO2mO2
      real(rk) :: c,cP
      real(rk),dimension(self%nprey) :: preycP,preypP,preynP,preysP,preylP
      real(rk),dimension(self%nprey) :: sprey,rupreyc,fpreyc
      real(rk) :: preyP
      real(rk) :: et,CORROX,eO2
      real(rk) :: O2o_lim, Fr_o2, Ff_o2, Fm_o2, g_o2, sd_o2   ! jsasaki 2026-11-22: isw_o2lim locals
      real(rk) :: rum,put_u,rug
      real(rk) :: sd,rd
      real(rk) :: ineff
      real(rk) :: rrs,rra
      real(rk) :: fZIO3c, winter_o2
      real(rk) :: ret,fZIRDc,fZIRPc
      real(rk) :: fZIRIp,fZIRDp,fZIRPp
      real(rk) :: fZIRIn,fZIRDn,fZIRPn
      real(rk) :: SZIc,SZIn,SZIp
      real(rk) :: excess_c, excess_n, excess_p
      real(rk) :: intprey

      ! Initialize intprey to 0 to handle self%minprey == 0 correctly
      intprey = 0.0_rk

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         ! Get depth-integrated prey in mg C/m^2 (pre-multiplied with CMass, so it comes in mg C rather than mmol C)
         if (self%Minprey > 0) then
            _GET_HORIZONTAL_(self%id_inttotprey,intprey)
         end if

         if (intprey >= self%Minprey) then
            ! Enough prey available - not overwintering

            ! Get environment (temperature, oxygen saturation)
            _GET_(self%id_ETW,ETW)
            _GET_(self%id_eO2mO2,eO2mO2)
            eO2mO2 = min(1.0_rk,eO2mO2)

            ! Get own concentrations: c includes background concentration and is used in source terms,
            ! cP excludes background concentration and is used in sink terms.
            _GET_WITH_BACKGROUND_(self%id_c,c)
            _GET_(self%id_c,cP)

            ! Get prey concentrations
            do iprey=1,self%nprey
               _GET_(self%id_preyc(iprey), preycP(iprey))
               _GET_(self%id_preyp(iprey), preypP(iprey))
               _GET_(self%id_preyn(iprey), preynP(iprey))
               _GET_(self%id_preys(iprey), preysP(iprey))
               _GET_(self%id_preyl(iprey), preylP(iprey))
            end do

            ! Prey carbon was returned in mmol (due to units of standard_variables%total_carbon); convert to mg
            preycP = preycP*CMass

            ! Temperature effect:
            et = max(0.0_rk,self%q10**((ETW-self%Tref)/10._rk) - self%q10**((ETW-32._rk)/3._rk))

            ! Oxygen limitation (based on oxygen saturation eO2mO2):
            CORROX = 1._rk + self%chro
            eO2 = MIN(1._rk,CORROX*(eO2mO2/(self%chro + eO2mO2)))

            !---> jsasaki 2026-11-22: O2 limitation (docs/plankton_o2_limitation.md 5.2, laws L1-L4): factors on water O2
            if (self%isw_o2lim == 1) then
               _GET_(self%id_O2o,O2o_lim)
               Fr_o2 = o2_limit(O2o_lim, self%o2lim_rl, self%o2lim_Kresp, self%o2lim_n)
               Ff_o2 = o2_limit(O2o_lim, self%o2lim_rl, self%o2lim_Kfeed, self%o2lim_n)
               Fm_o2 = o2_limit(O2o_lim, self%o2lim_rl, self%o2lim_Kmort, self%o2lim_n)
               g_o2 = min(Ff_o2, Fr_o2)
            end if
            !<--- jsasaki 2026-11-22

            ! Compute effective prey preference "sprey" (dimensionless).
            ! This equals the reference preference value, self%suprey, multiplied by a hyperbolic function
            ! of prey abundance ranging from 0 in the absence of prey, to 1 at abundant prey. As a result,
            ! prey preferences are dynamically adapted so that more abundant prey types are preferred.
            ! Note: the sprey calculation has been designed specifically to protect against 0/0 when prey and minfood are 0.
            sprey = self%suprey
            if (self%minfood>0.0_rk) sprey = sprey*preycP/(preycP+self%minfood)

            ! Compute total available prey (mg C/m3), weighted according to effective prey preferences.
            rupreyc = sprey*preycP
            rum = sum(rupreyc)

            ! Prey uptake based on a Michaelis-Menten/Type II functional response with dynamic preferences "sprey".
            ! put_u is the relative rate of uptake (1/d), rug the absolute rate of uptake (mg C/m3/d)
            put_u = self%sum/(rum + self%chuc)*et*c
            if (self%isw_o2lim == 1) put_u = put_u*g_o2   ! jsasaki 2026-11-22: L2: O2-limited feeding (prey losses follow)
            rug = put_u*rum

            ! Loss rates of individual prey types: sprey is the specific loss rate (1/d), fpreyc the absolute loss rate (mg C/m3/d)
            sprey = put_u*sprey
            fpreyc = put_u*rupreyc

            ! Apply specific predation rates to all state variables of every prey.
            do iprey=1,self%nprey
               do istate=1,size(self%id_prey(iprey)%state)
                  _GET_(self%id_prey(iprey)%state(istate),preyP)
                  _SET_ODE_(self%id_prey(iprey)%state(istate),-sprey(iprey)*preyP)
               end do
            end do

            ! Specific mortality (1/d): background mortality + mortality due to oxygen limitation.
            sd = self%sd + (1._rk - eO2)*self%sdo
            !---> jsasaki 2026-11-22: L3 + L4 replace the saturation term: O2-related mortality and the withheld rest respiration
            if (self%isw_o2lim == 1) then
               sd_o2 = self%o2lim_sdm*(1._rk - Fm_o2)*et + (1._rk - Fr_o2)*self%srs*et
               sd = self%sd + sd_o2
               _SET_DIAGNOSTIC_(self%id_o2lim_Fr,Fr_o2)
               _SET_DIAGNOSTIC_(self%id_o2lim_g,g_o2)
               _SET_DIAGNOSTIC_(self%id_o2lim_mort,sd_o2*cP)
            end if
            !<--- jsasaki 2026-11-22

            ! Compute abolute mortality (mg C/m3/d) from specific mortality and biomass.
            rd = sd*cP

            ! Assimilation inefficiency (dimensionless):
            ineff = 1._rk - self%pu

            ! Excretion and egestion of organic matter (part dissolved, part particulate)
            ret = ineff * sum(fpreyc*self%pu_ea)
            fZIRDc = (ret + rd)*self%pe_R1
            fZIRPc = (ret + rd)*(1._rk - self%pe_R1)

            ! Rest respiration (mg C/m3/d), corrected for prevailing temperature
            rrs = self%srs*et*cP
            if (self%isw_o2lim == 1) rrs = rrs*Fr_o2   ! jsasaki 2026-11-22: L1: O2-limited rest respiration

            ! Activity respiration (mg C/m3/d)
            rra = ineff * rug - ret

            ! Total respiration (mg C/m3/d)
            fZIO3c = rrs + rra

            if (_AVAILABLE_(self%id_L2c)) then
               ! Send non-dissolved fraction of consumed calcite to external calcite pool.
               ! As the consumed calcite has not yet been taken away from the dissolved
               ! inorganic carbon pool (prey calcite is "virtual calcite", materializing only
               ! the moment the prey dies), do so now.
               _SET_ODE_(self%id_L2c,  (1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
               _SET_ODE_(self%id_O3c, -(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
               _SET_ODE_(self%id_TA,-2*(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)   ! CaCO3 formation decreases alkalinity by 2 units
               _SET_DIAGNOSTIC_ (self%id_calc,(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
               if (self%isw_ledger == 1) then
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_L2c,  (1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_O3c, -(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_TA,-2*(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
               end if
            else
               _SET_DIAGNOSTIC_ (self%id_calc,0.0_rk)
               if (self%isw_ledger == 1) then
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_L2c, 0.0_rk)
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_O3c, 0.0_rk)
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_TA, 0.0_rk)
               end if
            end if

            ! Source equation for carbon in biomass (NB cannibalism is handled as part of predation formulation)
            SZIc = rug - fZIRDc - fZIRPc - fZIO3c

            ! Carbon flux to labile dissolved, refractory dissolved, and particulate organic matter.
            _SET_ODE_(self%id_R1c, + fZIRDc * self%R1R2)
            _SET_ODE_(self%id_R2c, + fZIRDc * (1._rk-self%R1R2))
            _SET_ODE_(self%id_RPc, + fZIRPc)

            ! Account for CO2 production and oxygen consumption in respiration.
            _SET_ODE_(self%id_O3c, + fZIO3c/CMass)
            _SET_ODE_(self%id_O2o, - fZIO3c*self%urB1_O2)
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c, + fZIO3c/CMass)
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, - fZIO3c*self%urB1_O2)
            end if

            do iprey=1,self%nprey
                _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),sprey(iprey)*PreycP(iprey))
                _SET_DIAGNOSTIC_(self%id_fpreyn(iprey),sprey(iprey)*PreynP(iprey))
                _SET_DIAGNOSTIC_(self%id_fpreyp(iprey),sprey(iprey)*PreypP(iprey))
                _SET_DIAGNOSTIC_(self%id_fpreys(iprey),sprey(iprey)*PreysP(iprey))
            end do
            ! -------------------------------
            ! Phosphorus
            ! -------------------------------

            ! Phosphorus loss to dissolved and particulate organic matter.
            fZIRIp = (fZIRDc + fZIRPc) * self%qpc
            fZIRDp = min(fZIRIp, fZIRDc * self%qpc * self%xR1p)
            fZIRPp = fZIRIp - fZIRDp

            ! Source equation for phosphorus in biomass
            SZIp = sum(sprey*preypP) - fZIRPp - fZIRDp

            ! Phosphorus flux to dissolved and particulate organic matter.
            if (self%isw_dom_cnp == 1) then
               _SET_ODE_(self%id_R1p, fZIRDp * self%R1R2)
               _SET_ODE_(self%id_R2p, fZIRDp * (1._rk-self%R1R2))
            else
               _SET_ODE_(self%id_R1p, + fZIRDp)
            end if
            _SET_ODE_(self%id_RPp, + fZIRPp)

            ! -------------------------------
            ! Nitrogen
            ! -------------------------------

            ! Nitrogen loss to dissolved and particulate organic matter.
            fZIRIn = (fZIRDc + fZIRPc) * self%qnc
            fZIRDn = min(fZIRIn, fZIRDc * self%qnc * self%xR1n)
            fZIRPn = fZIRIn - fZIRDn

            ! Source equation for nitrogen in biomass
            SZIn = sum(sprey*preynP) - fZIRPn - fZIRDn

            ! Nitrogen flux to dissolved and particulate organic matter.
            if (self%isw_dom_cnp == 1) then
               _SET_ODE_(self%id_R1n, fZIRDn * self%R1R2)
               _SET_ODE_(self%id_R2n, fZIRDn * (1._rk-self%R1R2))
            else
               _SET_ODE_(self%id_R1n, + fZIRDn)
            end if
            _SET_ODE_(self%id_RPn, + fZIRPn)

            ! -------------------------------
            ! Silicate
            ! -------------------------------

            ! Send all consumed silicate to particulate organic matter pool.
            _SET_ODE_(self%id_RPs,sum(sprey*preysP))

            ! -------------------------------
            ! Iron
            ! -------------------------------

            if (use_iron) then
               ! Iron dynamics:
               ! Following Vichi et al., 2007 it is assumed that the iron fraction of the ingested phytoplankton
               ! is egested as particulate detritus (Luca)
               do iprey=1,self%nprey
                  _GET_(self%id_preyf(iprey),preyP)
                  if (preyP/=0.0_rk) _SET_ODE_(self%id_preyf_target(iprey),sprey(iprey)*preyP)
               end do
            end if

            ! -------------------------------
            ! Maintain constant stoichiometry
            ! -------------------------------

            ! Compute excess carbon flux, given that the maximum realizable carbon flux needs to be balanced
            ! by corresponding nitrogen and phosphorus fluxes to maintain constant stoichiometry.
            excess_c = max(max(SZIc - SZIp/self%qpc,SZIc - SZIn/self%qnc),0._rk)
            SZIc = SZIc - excess_c
            _SET_ODE_(self%id_c,SZIc)
            _SET_ODE_(self%id_RPc,excess_c)

            ! Compute excess nitrogen and phosphorus fluxes, based on final carbon flux.
            excess_n = max(SZIn - SZIc*self%qnc,0.0_rk)
            excess_p = max(SZIp - SZIc*self%qpc,0.0_rk)

            ! Send excess nitrogen and phosphorus to ammonium and phosphate, respectively.
            _SET_ODE_(self%id_N4n,excess_n)
            _SET_ODE_(self%id_N1p,excess_p)
            _SET_ODE_(self%id_TA,excess_n-excess_p)  ! Alkalinity contributions: +1 for NH4, -1 for PO4
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N4n, excess_n)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N1p, excess_p)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_TA, excess_n-excess_p)
               ! not overwintering: the overwintering terms are not applied
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O2o, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_biomass, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O3c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N4n, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N1p, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_TA, 0.0_rk)
            end if
            _SET_DIAGNOSTIC_(self%id_fZINIn,excess_n)
            _SET_DIAGNOSTIC_(self%id_fZINIp,excess_p)

         else

            ! Insufficient prey - overwintering
            _GET_(self%id_c,cP)

            ! Respiration
            fZIO3c = cP * self%repw
            ! jsasaki 2026-12-03: use one realized rate for biomass, DIC, nutrients and oxygen.
            if (self%isw_o2lim == 1) then
               Fr_o2 = 1.0_rk
               if (self%isw_winter_o2 == 1) then
                  _GET_(self%id_O2o,O2o_lim)
                  Fr_o2 = o2_limit(O2o_lim,self%o2lim_rl,self%o2lim_Kresp,self%o2lim_n)
                  fZIO3c = fZIO3c * Fr_o2
               end if
               _SET_DIAGNOSTIC_(self%id_o2lim_Fr,Fr_o2)
               _SET_DIAGNOSTIC_(self%id_o2lim_g,1.0_rk)
               _SET_DIAGNOSTIC_(self%id_o2lim_mort,0.0_rk)
            end if
            winter_o2 = 0.0_rk
            if (self%isw_winter_o2 == 1) then
               winter_o2 = -fZIO3c*self%urB1_O2
               _SET_ODE_(self%id_O2o,winter_o2)
            end if

            ! Mortality
            fZIRPc = cP * self%mort
            fZIRPn = fZIRPc*self%qnc
            fZIRPp = fZIRPc*self%qpc

            _SET_ODE_(self%id_RPc,fZIRPc)
            _SET_ODE_(self%id_RPn,fZIRPn)
            _SET_ODE_(self%id_RPp,fZIRPp)

            _SET_ODE_(self%id_O3c,fZIO3c/CMass)
            _SET_ODE_(self%id_N4n,fZIO3c*self%qnc)
            _SET_ODE_(self%id_N1p,fZIO3c*self%qpc)
            _SET_ODE_(self%id_TA, fZIO3c*(self%qnc-self%qpc))  ! Alkalinity contributions: +1 for NH4, -1 for PO4
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O2o,winter_o2)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_biomass,-fZIO3c)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O3c, fZIO3c/CMass)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N4n, fZIO3c*self%qnc)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N1p, fZIO3c*self%qpc)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_TA, fZIO3c*(self%qnc-self%qpc))
               ! overwintering: the feeding terms are not applied
               _SET_DIAGNOSTIC_(self%id_ledger_gutcal_L2c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_gutcal_O3c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_gutcal_TA, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N4n, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N1p, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_TA, 0.0_rk)
            end if
            _SET_DIAGNOSTIC_(self%id_fZINIn,fZIO3c*self%qnc)
            _SET_DIAGNOSTIC_(self%id_fZINIp,fZIO3c*self%qpc)

            _SET_ODE_(self%id_c,- fZIRPc - fZIO3c)

            fZIRDc = 0.0_rk
            fZIRDn = 0.0_rk
            fZIRDp = 0.0_rk

            do iprey=1,self%nprey
                _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreyn(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreyp(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreys(iprey),0.0_rk)
            end do
            _SET_DIAGNOSTIC_(self%id_calc,0.0_rk)

         end if

         _SET_DIAGNOSTIC_(self%id_fZIRPc,fZIRPc)
         _SET_DIAGNOSTIC_(self%id_fZIRPn,fZIRPn)
         _SET_DIAGNOSTIC_(self%id_fZIRPp,fZIRPp)

         _SET_DIAGNOSTIC_(self%id_fZIO3c,fZIO3c)

         _SET_DIAGNOSTIC_(self%id_fZIRDc,fZIRDc)
         _SET_DIAGNOSTIC_(self%id_fZIRDn,fZIRDn)
         _SET_DIAGNOSTIC_(self%id_fZIRDp,fZIRDp)

      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine do_legacy

   subroutine do_quota(self,_ARGUMENTS_DO_)

      class (type_ersem_mesozooplankton),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer  :: iprey,istate
      real(rk) :: ETW,eO2mO2
      real(rk) :: c,cP
      real(rk),dimension(self%nprey) :: preycP,preypP,preynP,preysP,preylP
      real(rk),dimension(self%nprey) :: sprey,rupreyc,fpreyc
      real(rk) :: preyP
      real(rk) :: et,CORROX,eO2
      real(rk) :: O2o_lim, Fr_o2, Ff_o2, Fm_o2, g_o2, sd_o2   ! jsasaki 2026-11-22: isw_o2lim locals
      real(rk) :: rum,put_u,rug
      real(rk) :: sd,rd
      real(rk) :: ineff
      real(rk) :: rrs,rra
      real(rk) :: fZIO3c, winter_o2
      real(rk) :: ret,fZIRDc,fZIRPc
      real(rk) :: ingested_p,ingested_n
      real(rk) :: fZIRIp,fZIRDp,fZIRPp
      real(rk) :: fZIRIn,fZIRDn,fZIRPn
      real(rk) :: SZIc,SZIn,SZIp,limited_c
      real(rk) :: excess_c, excess_n, excess_p
      real(rk) :: intprey

      ! Initialize intprey to 0 to handle self%minprey == 0 correctly
      intprey = 0.0_rk

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         ! Get depth-integrated prey in mg C/m^2 (pre-multiplied with CMass, so it comes in mg C rather than mmol C)
         if (self%Minprey > 0) then
            _GET_HORIZONTAL_(self%id_inttotprey,intprey)
         end if

         if (intprey >= self%Minprey) then
            ! Enough prey available - not overwintering

            ! Get environment (temperature, oxygen saturation)
            _GET_(self%id_ETW,ETW)
            _GET_(self%id_eO2mO2,eO2mO2)
            eO2mO2 = min(1.0_rk,eO2mO2)

            ! Get own concentrations: c includes background concentration and is used in source terms,
            ! cP excludes background concentration and is used in sink terms.
            _GET_WITH_BACKGROUND_(self%id_c,c)
            _GET_(self%id_c,cP)

            ! Get prey concentrations
            do iprey=1,self%nprey
               _GET_(self%id_preyc(iprey), preycP(iprey))
               _GET_(self%id_preyp(iprey), preypP(iprey))
               _GET_(self%id_preyn(iprey), preynP(iprey))
               _GET_(self%id_preys(iprey), preysP(iprey))
               _GET_(self%id_preyl(iprey), preylP(iprey))
            end do

            ! Prey carbon was returned in mmol (due to units of standard_variables%total_carbon); convert to mg
            preycP = preycP*CMass

            ! Temperature effect:
            et = max(0.0_rk,self%q10**((ETW-self%Tref)/10._rk) - self%q10**((ETW-32._rk)/3._rk))

            ! Oxygen limitation (based on oxygen saturation eO2mO2):
            CORROX = 1._rk + self%chro
            eO2 = MIN(1._rk,CORROX*(eO2mO2/(self%chro + eO2mO2)))

            !---> jsasaki 2026-11-22: O2 limitation (docs/plankton_o2_limitation.md 5.2, laws L1-L4): factors on water O2
            if (self%isw_o2lim == 1) then
               _GET_(self%id_O2o,O2o_lim)
               Fr_o2 = o2_limit(O2o_lim, self%o2lim_rl, self%o2lim_Kresp, self%o2lim_n)
               Ff_o2 = o2_limit(O2o_lim, self%o2lim_rl, self%o2lim_Kfeed, self%o2lim_n)
               Fm_o2 = o2_limit(O2o_lim, self%o2lim_rl, self%o2lim_Kmort, self%o2lim_n)
               g_o2 = min(Ff_o2, Fr_o2)
            end if
            !<--- jsasaki 2026-11-22

            ! Compute effective prey preference "sprey" (dimensionless).
            ! This equals the reference preference value, self%suprey, multiplied by a hyperbolic function
            ! of prey abundance ranging from 0 in the absence of prey, to 1 at abundant prey. As a result,
            ! prey preferences are dynamically adapted so that more abundant prey types are preferred.
            ! Note: the sprey calculation has been designed specifically to protect against 0/0 when prey and minfood are 0.
            sprey = self%suprey
            if (self%minfood>0.0_rk) sprey = sprey*preycP/(preycP+self%minfood)

            ! Compute total available prey (mg C/m3), weighted according to effective prey preferences.
            rupreyc = sprey*preycP
            rum = sum(rupreyc)

            ! Prey uptake based on a Michaelis-Menten/Type II functional response with dynamic preferences "sprey".
            ! put_u is the relative rate of uptake (1/d), rug the absolute rate of uptake (mg C/m3/d)
            put_u = self%sum/(rum + self%chuc)*et*c
            if (self%isw_o2lim == 1) put_u = put_u*g_o2   ! jsasaki 2026-11-22: L2: O2-limited feeding (prey losses follow)
            rug = put_u*rum

            ! Loss rates of individual prey types: sprey is the specific loss rate (1/d), fpreyc the absolute loss rate (mg C/m3/d)
            sprey = put_u*sprey
            fpreyc = put_u*rupreyc

            ! Apply specific predation rates to all state variables of every prey.
            do iprey=1,self%nprey
               do istate=1,size(self%id_prey(iprey)%state)
                  _GET_(self%id_prey(iprey)%state(istate),preyP)
                  _SET_ODE_(self%id_prey(iprey)%state(istate),-sprey(iprey)*preyP)
               end do
            end do

            ! Specific mortality (1/d): background mortality + mortality due to oxygen limitation.
            sd = self%sd + (1._rk - eO2)*self%sdo
            !---> jsasaki 2026-11-22: L3 + L4 replace the saturation term: O2-related mortality and the withheld rest respiration
            if (self%isw_o2lim == 1) then
               sd_o2 = self%o2lim_sdm*(1._rk - Fm_o2)*et + (1._rk - Fr_o2)*self%srs*et
               sd = self%sd + sd_o2
               _SET_DIAGNOSTIC_(self%id_o2lim_Fr,Fr_o2)
               _SET_DIAGNOSTIC_(self%id_o2lim_g,g_o2)
               _SET_DIAGNOSTIC_(self%id_o2lim_mort,sd_o2*cP)
            end if
            !<--- jsasaki 2026-11-22

            ! Compute abolute mortality (mg C/m3/d) from specific mortality and biomass.
            rd = sd*cP

            ! Assimilation inefficiency (dimensionless):
            ineff = 1._rk - self%pu

            ! Excretion and egestion of organic matter (part dissolved, part particulate)
            ret = ineff * sum(fpreyc*self%pu_ea)
            fZIRDc = (ret + rd)*self%pe_R1
            fZIRPc = (ret + rd)*(1._rk - self%pe_R1)

            ! Rest respiration (mg C/m3/d), corrected for prevailing temperature
            rrs = self%srs*et*cP
            if (self%isw_o2lim == 1) rrs = rrs*Fr_o2   ! jsasaki 2026-11-22: L1: O2-limited rest respiration

            ! Activity respiration (mg C/m3/d)
            rra = ineff * rug - ret

            ! Total respiration (mg C/m3/d)
            fZIO3c = rrs + rra

            if (_AVAILABLE_(self%id_L2c)) then
               ! Send non-dissolved fraction of consumed calcite to external calcite pool.
               ! As the consumed calcite has not yet been taken away from the dissolved
               ! inorganic carbon pool (prey calcite is "virtual calcite", materializing only
               ! the moment the prey dies), do so now.
               _SET_ODE_(self%id_L2c,  (1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
               _SET_ODE_(self%id_O3c, -(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
               _SET_ODE_(self%id_TA,-2*(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)   ! CaCO3 formation decreases alkalinity by 2 units
               _SET_DIAGNOSTIC_ (self%id_calc,(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
               if (self%isw_ledger == 1) then
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_L2c,  (1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP))
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_O3c, -(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_TA,-2*(1.0_rk-self%gutdiss)*ineff*sum(self%pu_ea*sprey*preylP)/CMass)
               end if
            else
               _SET_DIAGNOSTIC_ (self%id_calc,0.0_rk)
               if (self%isw_ledger == 1) then
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_L2c, 0.0_rk)
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_O3c, 0.0_rk)
                  _SET_DIAGNOSTIC_(self%id_ledger_gutcal_TA, 0.0_rk)
               end if
            end if

            ! Source equation for carbon in biomass (NB cannibalism is handled as part of predation formulation)
            ! Avoid cancellation of the split returns at zero assimilation.
            SZIc = self%pu*rug - rd - rrs

            ! Carbon flux to labile dissolved, refractory dissolved, and particulate organic matter.
            _SET_ODE_(self%id_R1c, + fZIRDc * self%R1R2)
            _SET_ODE_(self%id_R2c, + fZIRDc * (1._rk-self%R1R2))
            _SET_ODE_(self%id_RPc, + fZIRPc)

            ! Account for CO2 production and oxygen consumption in respiration.
            _SET_ODE_(self%id_O3c, + fZIO3c/CMass)
            _SET_ODE_(self%id_O2o, - fZIO3c*self%urB1_O2)
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c, + fZIO3c/CMass)
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, - fZIO3c*self%urB1_O2)
            end if

            do iprey=1,self%nprey
                _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),sprey(iprey)*PreycP(iprey))
                _SET_DIAGNOSTIC_(self%id_fpreyn(iprey),sprey(iprey)*PreynP(iprey))
                _SET_DIAGNOSTIC_(self%id_fpreyp(iprey),sprey(iprey)*PreypP(iprey))
                _SET_DIAGNOSTIC_(self%id_fpreys(iprey),sprey(iprey)*PreysP(iprey))
            end do
            ! -------------------------------
            ! Phosphorus
            ! -------------------------------

            ! Cap only gut returns. Mortality draws on tracked biomass.
            ! Debit the unsplit total to avoid roundoff when egestion equals intake.
            ! Phosphorus loss to dissolved and particulate organic matter.
            ingested_p = sum(sprey*preypP)
            fZIRIp = min(ret*self%qpc, ingested_p) + rd*self%qpc
            fZIRDp = fZIRIp*min(1._rk,self%pe_R1*self%xR1p)
            fZIRPp = fZIRIp - fZIRDp

            ! Source equation for phosphorus in biomass
            SZIp = ingested_p - fZIRIp

            ! Phosphorus flux to dissolved and particulate organic matter.
            if (self%isw_dom_cnp == 1) then
               _SET_ODE_(self%id_R1p, fZIRDp * self%R1R2)
               _SET_ODE_(self%id_R2p, fZIRDp * (1._rk-self%R1R2))
            else
               _SET_ODE_(self%id_R1p, + fZIRDp)
            end if
            _SET_ODE_(self%id_RPp, + fZIRPp)

            ! -------------------------------
            ! Nitrogen
            ! -------------------------------

            ! Nitrogen loss to dissolved and particulate organic matter.
            ingested_n = sum(sprey*preynP)
            fZIRIn = min(ret*self%qnc, ingested_n) + rd*self%qnc
            fZIRDn = fZIRIn*min(1._rk,self%pe_R1*self%xR1n)
            fZIRPn = fZIRIn - fZIRDn

            ! Source equation for nitrogen in biomass
            SZIn = ingested_n - fZIRIn

            ! Nitrogen flux to dissolved and particulate organic matter.
            if (self%isw_dom_cnp == 1) then
               _SET_ODE_(self%id_R1n, fZIRDn * self%R1R2)
               _SET_ODE_(self%id_R2n, fZIRDn * (1._rk-self%R1R2))
            else
               _SET_ODE_(self%id_R1n, + fZIRDn)
            end if
            _SET_ODE_(self%id_RPn, + fZIRPn)

            ! -------------------------------
            ! Silicate
            ! -------------------------------

            ! Send all consumed silicate to particulate organic matter pool.
            _SET_ODE_(self%id_RPs,sum(sprey*preysP))

            ! -------------------------------
            ! Iron
            ! -------------------------------

            if (use_iron) then
               ! Iron dynamics:
               ! Following Vichi et al., 2007 it is assumed that the iron fraction of the ingested phytoplankton
               ! is egested as particulate detritus (Luca)
               do iprey=1,self%nprey
                  _GET_(self%id_preyf(iprey),preyP)
                  if (preyP/=0.0_rk) _SET_ODE_(self%id_preyf_target(iprey),sprey(iprey)*preyP)
               end do
            end if

            ! -------------------------------
            ! Maintain constant stoichiometry
            ! -------------------------------

            ! Compute excess carbon flux, given that the maximum realizable carbon flux needs to be balanced
            ! by corresponding nitrogen and phosphorus fluxes to maintain constant stoichiometry.
            ! Retain the small net rate directly when almost all C is returned.
            limited_c = min(SZIc, SZIp/self%qpc, SZIn/self%qnc)
            excess_c = SZIc - limited_c
            SZIc = limited_c
            ! Include both particulate carbon credits in the feeding diagnostic.
            fZIRPc = fZIRPc + excess_c
            _SET_ODE_(self%id_c,SZIc)
            _SET_ODE_(self%id_RPc,excess_c)

            ! Compute excess nitrogen and phosphorus fluxes, based on final carbon flux.
            excess_n = max(SZIn - SZIc*self%qnc,0.0_rk)
            excess_p = max(SZIp - SZIc*self%qpc,0.0_rk)

            ! Send excess nitrogen and phosphorus to ammonium and phosphate, respectively.
            _SET_ODE_(self%id_N4n,excess_n)
            _SET_ODE_(self%id_N1p,excess_p)
            _SET_ODE_(self%id_TA,excess_n-excess_p)  ! Alkalinity contributions: +1 for NH4, -1 for PO4
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N4n, excess_n)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N1p, excess_p)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_TA, excess_n-excess_p)
               ! not overwintering: the overwintering terms are not applied
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O2o, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_biomass, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O3c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N4n, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N1p, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_TA, 0.0_rk)
            end if
            _SET_DIAGNOSTIC_(self%id_fZINIn,excess_n)
            _SET_DIAGNOSTIC_(self%id_fZINIp,excess_p)

         else

            ! Insufficient prey - overwintering
            _GET_(self%id_c,cP)

            ! Respiration
            fZIO3c = cP * self%repw
            ! jsasaki 2026-12-03: use one realized rate for biomass, DIC, nutrients and oxygen.
            if (self%isw_o2lim == 1) then
               Fr_o2 = 1.0_rk
               if (self%isw_winter_o2 == 1) then
                  _GET_(self%id_O2o,O2o_lim)
                  Fr_o2 = o2_limit(O2o_lim,self%o2lim_rl,self%o2lim_Kresp,self%o2lim_n)
                  fZIO3c = fZIO3c * Fr_o2
               end if
               _SET_DIAGNOSTIC_(self%id_o2lim_Fr,Fr_o2)
               _SET_DIAGNOSTIC_(self%id_o2lim_g,1.0_rk)
               _SET_DIAGNOSTIC_(self%id_o2lim_mort,0.0_rk)
            end if
            winter_o2 = 0.0_rk
            if (self%isw_winter_o2 == 1) then
               winter_o2 = -fZIO3c*self%urB1_O2
               _SET_ODE_(self%id_O2o,winter_o2)
            end if

            ! Mortality
            fZIRPc = cP * self%mort
            fZIRPn = fZIRPc*self%qnc
            fZIRPp = fZIRPc*self%qpc

            _SET_ODE_(self%id_RPc,fZIRPc)
            _SET_ODE_(self%id_RPn,fZIRPn)
            _SET_ODE_(self%id_RPp,fZIRPp)

            _SET_ODE_(self%id_O3c,fZIO3c/CMass)
            _SET_ODE_(self%id_N4n,fZIO3c*self%qnc)
            _SET_ODE_(self%id_N1p,fZIO3c*self%qpc)
            _SET_ODE_(self%id_TA, fZIO3c*(self%qnc-self%qpc))  ! Alkalinity contributions: +1 for NH4, -1 for PO4
            if (self%isw_ledger == 1) then
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O2o,winter_o2)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_biomass,-fZIO3c)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_O3c, fZIO3c/CMass)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N4n, fZIO3c*self%qnc)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_N1p, fZIO3c*self%qpc)
               _SET_DIAGNOSTIC_(self%id_ledger_winter_TA, fZIO3c*(self%qnc-self%qpc))
               ! overwintering: the feeding terms are not applied
               _SET_DIAGNOSTIC_(self%id_ledger_gutcal_L2c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_gutcal_O3c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_gutcal_TA, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N4n, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_N1p, 0.0_rk)
               _SET_DIAGNOSTIC_(self%id_ledger_excess_TA, 0.0_rk)
            end if
            _SET_DIAGNOSTIC_(self%id_fZINIn,fZIO3c*self%qnc)
            _SET_DIAGNOSTIC_(self%id_fZINIp,fZIO3c*self%qpc)

            _SET_ODE_(self%id_c,- fZIRPc - fZIO3c)

            fZIRDc = 0.0_rk
            fZIRDn = 0.0_rk
            fZIRDp = 0.0_rk

            do iprey=1,self%nprey
                _SET_DIAGNOSTIC_(self%id_fpreyc(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreyn(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreyp(iprey),0.0_rk)
                _SET_DIAGNOSTIC_(self%id_fpreys(iprey),0.0_rk)
            end do
            _SET_DIAGNOSTIC_(self%id_calc,0.0_rk)

         end if

         _SET_DIAGNOSTIC_(self%id_fZIRPc,fZIRPc)
         _SET_DIAGNOSTIC_(self%id_fZIRPn,fZIRPn)
         _SET_DIAGNOSTIC_(self%id_fZIRPp,fZIRPp)

         _SET_DIAGNOSTIC_(self%id_fZIO3c,fZIO3c)

         _SET_DIAGNOSTIC_(self%id_fZIRDc,fZIRDc)
         _SET_DIAGNOSTIC_(self%id_fZIRDn,fZIRDn)
         _SET_DIAGNOSTIC_(self%id_fZIRDp,fZIRDp)

      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine do_quota

end module
