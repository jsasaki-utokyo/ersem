#include "fabm_driver.h"

module ersem_bacteria_docdyn

   use fabm_types
   use fabm_particle

   use ersem_shared
   use ersem_pelagic_base
   use organic_kernel, only: ok_params, ok_theta, ok_pathway_factors, ok_product_split
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use benthos_shared_laws, only: th_q10, o2_limit   ! jsasaki 2026-11-26: rev53 B1: the O2 law of part B (o2law_mask) and the pure Q10 law

   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_bacteria_docdyn
      ! Variables
      type (type_state_variable_id) :: id_O3c, id_O2o, id_TA, id_N3n
      type (type_state_variable_id) :: id_R1c, id_R2c, id_R3c
      integer :: isw_dom_cnp
      type(type_state_variable_id) :: id_R2n, id_R2p, id_R3n, id_R3p
      type (type_state_variable_id) :: id_R1p
      type (type_state_variable_id) :: id_R1n
      type (type_state_variable_id) :: id_N1p,id_N4n,id_N7f,id_N6
      type (type_dependency_id)     :: id_ETW,id_eO2mO2
      type (type_state_variable_id),allocatable,dimension(:) :: id_RPc,id_RPp,id_RPn,id_RPf
      type (type_model_id),         allocatable,dimension(:) :: id_RP

      type (type_diagnostic_variable_id) :: id_fB1O3c, id_fB1NIn, id_fB1N1p,id_bgeff,id_fdenit,id_fanox,id_freox

      type (type_diagnostic_variable_id) :: id_fR1B1c, id_fR2B1c, id_fR3B1c,id_fRPB1c,id_fB1R1c, id_fB1R2c, id_fB1R3c
      type (type_diagnostic_variable_id) :: id_fR1B1n,id_fB1R1n,id_fR1B1p,id_fB1R1p,id_fRPB1n,id_fRPB1p
      type (type_diagnostic_variable_id) :: id_minn,id_minp
      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer  :: isw_ledger
      type (type_diagnostic_variable_id) :: id_ledger_denit_N3n, id_ledger_denit_N6
      type (type_diagnostic_variable_id) :: id_ledger_resp_O3c, id_ledger_resp_O2o
      type (type_diagnostic_variable_id) :: id_ledger_pexch_N1p, id_ledger_pexch_TA
      type (type_diagnostic_variable_id) :: id_ledger_nexch_N4n, id_ledger_nexch_TA
      type (type_diagnostic_variable_id) :: id_ledger_r1min_N1p, id_ledger_r1min_N4n, id_ledger_r1min_TA
      ! Parameters
      integer  :: nRP
      integer  :: iswBlimX
      real(rk) :: q10B1X,chdB1oX
      real(rk) :: chB1nX,chB1pX
      real(rk) :: sdB1X
      real(rk) :: sumB1X
      real(rk) :: puB1X,puB1oX,srsB1X,sR1B1X
      real(rk) :: qpB1cX,qnB1cX
      real(rk) :: urB1_O2X
      real(rk) :: rR2B1X,rR3B1X
      real(rk),allocatable :: sRPR1(:)
      real(rk) :: frB1R3
      real(rk) :: DeniX,reoX,omroX,omonX,chN3oX
      integer  :: denit
      ! CNP products. Component order is N, P in mmol per mg C.
      real(rk) :: overflow_q(2)
      type(type_diagnostic_variable_id) :: id_fR2B1n, id_fR2B1p, id_fR3B1n, id_fR3B1p
      type(type_diagnostic_variable_id) :: id_fB1R2n, id_fB1R2p, id_fB1R3n, id_fB1R3p
      type(type_diagnostic_variable_id) :: id_overflow_c, id_overflow_n, id_overflow_p
      real(rk) :: alpha_SL
      ! 5c first-order DOC processing (R1, R2, R3).
      integer :: isw_dom_proc
      real(rk) :: k_dom(3), q10_dom
      type(ok_params) :: dom_pathways
      type(type_diagnostic_variable_id) :: id_dom_proc_U, id_dom_proc_Facc, id_dom_proc_theta
      !---> jsasaki 2026-11-26: rev53 B1 (part B, design_b 2.2): O2-law mask (bit 1 T temperature law, 2 U uptake limiter after the substrate cap, 4 Y yield, 8 R rest respiration and withheld maintenance), default 0
      integer  :: o2law_mask
      real(rk) :: o2law_K, o2law_n
      integer  :: isw_sR1_temp   ! jsasaki 2026-12-11: 1 = the DOM turn-over cap sR1 follows the B1 temperature factor (default 0 = off)
      type (type_diagnostic_variable_id) :: id_o2law_bits, id_o2law_F, id_o2law_rest_unl, id_o2law_T, id_o2law_withheld
      !<--- jsasaki 2026-11-26

      ! Remineralization
      real(rk) :: sR1N1X,sR1N4X
      real(rk) :: fsinkX
   contains
!     Model procedures
      procedure :: initialize
      procedure :: do
      procedure :: do_o2law53   ! jsasaki 2026-11-26: rev53 B1: the enabled path is a separate routine; do stays textually untouched
   end type

   real(rk),parameter :: onedayX = 1.0_rk

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_bacteria_docdyn),intent(inout),target :: self
      integer,                        intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
      integer           :: iRP
      character(len=16) :: index
      real(rk)          :: c0
!EOP
!-----------------------------------------------------------------------
!BOC
      call self%get_parameter(self%iswBlimX,'iswBlim', '',           'nutrient limitation (1: minimum of inorganic and organic availability, 2: additive availability)', minimum=1, maximum=2)
      call self%get_parameter(self%q10B1X,  'q10',     '-',          'Q_10 temperature coefficient')
      call self%get_parameter(self%Tref,    'Tref', 'degrees_Celsius', &
         'reference temperature for Q10 function', default=20.0_rk)
      call self%get_parameter(self%chdB1oX, 'chdo',    '-',          'Michaelis-Menten constant for oxygen limitation')
      call self%get_parameter(self%chB1nX,  'chn',     'mmol N/m^3', 'Michaelis-Menten constant for nitrate limitation')
      call self%get_parameter(self%chB1pX,  'chp',     'mmol P/m^3', 'Michaelis-Menten constant for phosphate limitation')
      call self%get_parameter(self%sdB1X,   'sd',      '1/d',        'specific mortality at reference temperature')
      call self%get_parameter(self%sumB1X,  'sum',     '1/d',        'maximum specific uptake at reference temperature')
      call self%get_parameter(self%puB1X,   'pu',      '-',          'efficiency at high oxygen levels')
      call self%get_parameter(self%puB1oX,  'puo',     '-',          'efficiency at low oxygen levels')
      call self%get_parameter(self%srsB1X,  'srs',     '1/d',        'specific rest respiration at reference temperature')
      call self%get_parameter(self%sR1B1X,  'sR1',     '1/d',        'maximum turn-over rate of DOM', default=1.0_rk)
      ! jsasaki 2026-12-11: box-ersem T57 (docs/spring_t57.md §11-12): with 1, sutB1 = sR1 x etB1, so the DOM turn-over in the
      ! substrate-limited branch follows temperature (measured Q10 about 2.2, Kubo et al. 2015); 0 keeps the original constant cap
      call self%get_parameter(self%isw_sR1_temp, 'isw_sR1_temp', '-', &
         'DOM turn-over cap sR1 scaled by the bacterial temperature factor (0: off, 1: on)', default=0, minimum=0, maximum=1)
      call self%get_parameter(self%qpB1cX,  'qpc',     'mmol P/mg C','maximum phosphorus to carbon ratio')
      call self%get_parameter(self%qnB1cX,  'qnc',     'mmol N/mg C','maximum nitrogen to carbon ratio')
      call self%get_parameter(self%urB1_O2X,'ur_O2',   'mmol O_2/mg C','oxygen consumed per carbon respired')
      call self%get_parameter(self%denit,   'denit',   '-',           'denitrification switch (0: off, 1: on)',default=0,minimum=0,maximum=1)
      call self%get_parameter(self%isw_dom_cnp, 'isw_dom_cnp', '-', &
         'route explicit dissolved organic N and P', default=0, minimum=0, maximum=1)
      call self%get_parameter(self%isw_dom_proc, 'isw_dom_proc', '-', &
         'DOC processing (0 legacy, 1 first-order aerobic)', default=0, minimum=0, maximum=1)
      if (self%isw_dom_proc == 1 .and. self%denit == 1) &
         call self%fatal_error('initialize', 'isw_dom_proc=1 is aerobic only and requires denit=0')
      !---> jsasaki 2026-11-26: rev53 B1 (design_b 2.2): the O2-law mask; nothing is registered or computed at 0
      call self%get_parameter(self%o2law_mask, 'o2law_mask', '-', 'part B O2-law mask (bit 1: Q10 law, 2: uptake limiter, 4: yield, 8: rest respiration and withheld maintenance)', default=0, minimum=0, maximum=15)
      if (self%o2law_mask /= 0) then
         call self%get_parameter(self%o2law_K, 'o2law_K', 'mmol O_2/m^3', 'O2 at half the aerobic activity of B1', default=3.0_rk)
         call self%get_parameter(self%o2law_n, 'o2law_n', '-', 'Hill exponent of the B1 O2 factor', default=1.0_rk)
         if (.not. (self%o2law_K > 0.0_rk .and. self%o2law_K <= huge(1.0_rk) .and. self%o2law_n >= 1.0_rk .and. self%o2law_n <= 10.0_rk)) &
            call self%fatal_error('initialize', 'o2law_mask /= 0 needs o2law_K > 0 (finite) and 1 <= o2law_n <= 10')
         if (self%denit == 1) call self%fatal_error('initialize', 'o2law_mask /= 0 is refused with denit = 1 (acceptor routing is out of scope)')
         call self%register_diagnostic_variable(self%id_o2law_bits, 'o2law_bits', '-', 'consumed O2-law mask')
         call self%register_diagnostic_variable(self%id_o2law_F, 'o2law_F', '-', 'O2 factor F_B of B1')
         call self%register_diagnostic_variable(self%id_o2law_rest_unl, 'o2law_rest_unl', 'mg C/m^3/d', 'unlimited rest respiration of B1')
         call self%register_diagnostic_variable(self%id_o2law_T, 'o2law_T', 'degrees_Celsius', 'temperature consumed by B1 at this evaluation')
         call self%register_diagnostic_variable(self%id_o2law_withheld, 'o2law_withheld', 'mg C/m^3/d', 'withheld rest respiration routed to mortality')
      end if
      !<--- jsasaki 2026-11-26

      if (self%denit == 1) then
      call self%get_parameter(self%DeniX,   'DeniX',   '1/d',         'specific denitrification rate')
      call self%get_parameter(self%reoX,    'reoX',    '1/d',         'specific reoxidation rate of reduction equivalents')
      call self%get_parameter(self%omroX,   'omroX',   'mmol HS mmol O2-1', 'stoichiometric coefficient')
      call self%get_parameter(self%omonX,   'omonX',   'mmol O2 mmol N-1',  'stoichiometric coefficient for denitrification reaction')
      call self%get_parameter(self%chN3oX,  'chN3o',   '(mmol O_2/m^3)^3', 'Michaelis-Menten constant for cubic oxygen dependence of nitrification')

      call self%register_state_dependency(self%id_N3n,'N3n','mmol N/m^3','nitrate')
      call self%register_state_dependency(self%id_N6,'N6','mmol HS-/m^3','reduction equivalent')

      call self%register_diagnostic_variable(self%id_fdenit,'fdenit','mmol N/m^3/d','denitrification', missing_value=0._rk)
      call self%register_diagnostic_variable(self%id_fanox,'fanox',  '-',           'fanox',           missing_value=0._rk)
      call self%register_diagnostic_variable(self%id_freox,'freox',  '-',           'freox',           missing_value=0._rk)
      end if

      ! Remineralization parameters
      call self%get_parameter(self%sR1N1X,   'sR1N1',   '1/d',    'mineralisation rate of labile dissolved organic phosphorus')
      call self%get_parameter(self%sR1N4X,   'sR1N4',   '1/d',    'mineralisation rate of labile dissolved organic nitrogen')
      call self%get_parameter(self%fsinkX,   'fsink',   '1/d',    'scavenging rate for iron')

      call self%get_parameter(c0,'c0','mg C/m^3','background carbon concentration')

      ! Allow ERSEM base model to declare our own state variables.
      call self%initialize_ersem_base(sedimentation=.false.)
      call self%add_constituent('c',1.e-4_rk,   c0)
      call self%add_constituent('n',1.26e-6_rk, self%qnB1cX*c0)
      call self%add_constituent('p',4.288e-8_rk,self%qpB1cX*c0)

      ! Register links to nutrient pools.
      call self%register_state_dependency(self%id_N1p,'N1p','mmol P/m^3','phosphate')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3','ammonium')
      if (use_iron) call self%register_state_dependency(self%id_N7f,'N7f','umol Fe/m^3','inorganic iron')

      ! Register links to labile dissolved organic matter pools.
      call self%register_state_dependency(self%id_R1c,'R1c','mg C/m^3',  'labile dissolved organic carbon')
      call self%register_state_dependency(self%id_R1p,'R1p','mmol P/m^3','labile dissolved organic phosphorus')
      call self%register_state_dependency(self%id_R1n,'R1n','mmol N/m^3','labile dissolved organic nitrogen')

      ! Register links to semi-labile dissolved organic matter pools.
      call self%register_state_dependency(self%id_R2c,'R2c','mg C/m^3','semi-labile dissolved organic carbon')
      if (self%isw_dom_cnp == 1) then
         call self%register_state_dependency(self%id_R2n, 'R2n', 'mmol N/m^3', 'semi-labile DON')
         call self%register_state_dependency(self%id_R2p, 'R2p', 'mmol P/m^3', 'semi-labile DOP')
         call self%register_state_dependency(self%id_R3n, 'R3n', 'mmol N/m^3', 'refractory DON')
         call self%register_state_dependency(self%id_R3p, 'R3p', 'mmol P/m^3', 'refractory DOP')
      end if

      ! Register links to particulate organic matter pools.
      call self%get_parameter(self%nRP,'nRP','','number of substrates',default=0)
      allocate(self%id_RP(self%nRP))
      allocate(self%id_RPc(self%nRP))
      allocate(self%id_RPn(self%nRP))
      allocate(self%id_RPp(self%nRP))
      allocate(self%id_RPf(self%nRP))
      do iRP=1,self%nRP
         write (index,'(i0)') iRP
         call self%register_state_dependency(self%id_RPc(iRP),'RP'//trim(index)//'c','mg C/m^3',   'carbon in substrate '//trim(index))
         call self%register_state_dependency(self%id_RPn(iRP),'RP'//trim(index)//'n','mmol N/m^3', 'nitrogen in substrate '//trim(index))
         call self%register_state_dependency(self%id_RPp(iRP),'RP'//trim(index)//'p','mmol P/m^3', 'phosphorus in substrate '//trim(index))
         call self%register_model_dependency(self%id_RP(iRP),'RP'//trim(index))
         call self%request_coupling_to_model(self%id_RPc(iRP),self%id_RP(iRP),'c')  ! For now link to hardcoded "c" to get a direct link to state mg C/m3 (and not a diagnostic for mmol C/m3)
         call self%request_coupling_to_model(self%id_RPn(iRP),self%id_RP(iRP),standard_variables%total_nitrogen)
         call self%request_coupling_to_model(self%id_RPp(iRP),self%id_RP(iRP),standard_variables%total_phosphorus)
         if (use_iron) then
            call self%register_state_dependency(self%id_RPf(iRP),'RP'//trim(index)//'f','umol Fe/m^3','iron in substrate '//trim(index))
            call self%request_coupling_to_model(self%id_RPf(iRP),self%id_RP(iRP),standard_variables%total_iron)
         end if
      end do

      ! Register links to semi-refractory dissolved organic matter pool.
      call self%register_state_dependency(self%id_R3c,'R3c','mg C/m^3','semi-refractory DOC')

      allocate(self%sRPR1(self%nRP))
      do iRP=1,self%nRP
         write (index,'(i0)') iRP
         call self%get_parameter(self%sRPR1(iRP),'sRP'//trim(index)//'R1','1/d','remineralisation of substrate '//trim(index)//' to DOM')
      end do

      call self%get_parameter(self%rR2B1X,'rR2','-','fraction of semi-labile DOC available to bacteria')
      call self%get_parameter(self%rR3B1X,'rR3','-','fraction of semi-refractory DOC available to bacteria')
      call self%get_parameter(self%frB1R3,'frR3','-','fraction of activity respiration converted to semi-refractory DOC')
      if (self%isw_dom_proc == 1) call initialize_dom_proc(self)
      if (self%isw_dom_cnp == 1) call initialize_dom_cnp(self)
      if (self%isw_dom_cnp == 1 .or. self%isw_dom_proc == 1) then
         call self%get_parameter(self%alpha_SL, 'alpha_SL', '-', &
            'fraction of persistent DOC product entering R2', &
            default=merge(0.5_rk, 0._rk, self%isw_dom_cnp == 1))
         if (.not. (self%alpha_SL >= 0._rk .and. self%alpha_SL <= 1._rk)) &
            call self%fatal_error('initialize', 'alpha_SL must be in [0, 1]')
      end if

      ! Register links to external total dissolved inorganic carbon, dissolved oxygen pools
      call self%register_state_dependency(self%id_O3c,'O3c','mmol C/m^3','carbon dioxide')
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','oxygen')
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

      ! Register environmental dependencies (temperature, suspendend sediment, pH, oxygen saturation)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      call self%register_dependency(self%id_eO2mO2,standard_variables%fractional_saturation_of_oxygen)

      ! Register diagnostics.
      call self%register_diagnostic_variable(self%id_fB1O3c,'fB1O3c','mg C/m^3/d','respiration')
      call self%register_diagnostic_variable(self%id_fB1NIn,'fB1NIn','mmol N/m^3/d','release of DIN')
      call self%register_diagnostic_variable(self%id_fB1N1p,'fB1N1p','mmol P/m^3/d','release of DIP')
      call self%register_diagnostic_variable(self%id_bgeff,'bgeff','','bacterial growth efficiency')

      call self%register_diagnostic_variable(self%id_fB1R1c,'fB1R1c','mg C/m^3/d','release of labile DOC ')
      call self%register_diagnostic_variable(self%id_fB1R2c,'fB1R2c','mg C/m^3/d','release of semi-labile DOC ')
      call self%register_diagnostic_variable(self%id_fB1R3c,'fB1R3c','mg C/m^3/d','release of semi-refractory DOC ')
      call self%register_diagnostic_variable(self%id_fB1R1n,'fB1R1n','mmol N/m^3/d','release of DON')
      call self%register_diagnostic_variable(self%id_fB1R1p,'fB1R1p','mmol P/m^3/d','release of DOP')

      call self%register_diagnostic_variable(self%id_fR1B1c,'fR1B1c','mg C/m^3/d','uptake of labile DOC ')
      call self%register_diagnostic_variable(self%id_fR2B1c,'fR2B1c','mg C/m^3/d','uptake of semi-labile DOC ')
      call self%register_diagnostic_variable(self%id_fR3B1c,'fR3B1c','mg C/m^3/d','uptake of semi-refractory DOC ')
      call self%register_diagnostic_variable(self%id_fRPB1c,'fRPB1c','mg C/m^3/d','total uptake of POC')
      call self%register_diagnostic_variable(self%id_fRPB1n,'fRPB1n','mmol N/m^3/d','total uptake of PON')
      call self%register_diagnostic_variable(self%id_fRPB1p,'fRPB1p','mmol P/m^3/d','total uptake of POP')
      call self%register_diagnostic_variable(self%id_fR1B1n,'fR1B1n','mmol N/m^3/d','uptake of DON')
      call self%register_diagnostic_variable(self%id_fR1B1p,'fR1B1p','mmol P/m^3/d','uptake of DOP')

      call self%register_diagnostic_variable(self%id_minn,'minn','mmol N/m^3/d','mineralisation of DON to DIN')
      call self%register_diagnostic_variable(self%id_minp,'minp','mmol P/m^3/d','mineralisation of DOP to DIP')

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
         if (self%denit == 1) then
            call self%register_diagnostic_variable(self%id_ledger_denit_N3n, 'ledger_denit_N3n', 'mmol N/m^3/d', &
                 'ledger: denitrification -> nitrate', source=source_do)
            call self%register_diagnostic_variable(self%id_ledger_denit_N6, 'ledger_denit_N6', 'mmol HS-/m^3/d', &
                 'ledger: anoxic formation minus reoxidation -> reduction equivalent', source=source_do)
         end if
         call self%register_diagnostic_variable(self%id_ledger_resp_O3c, 'ledger_resp_O3c', 'mmol C/m^3/d', &
              'ledger: respiration -> dissolved inorganic carbon', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_resp_O2o, 'ledger_resp_O2o', 'mmol O_2/m^3/d', &
              'ledger: respiration (and reoxidation of reduction equivalents if denit = 1) -> oxygen', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_pexch_N1p, 'ledger_pexch_N1p', 'mmol P/m^3/d', &
              'ledger: phosphate release (+) or uptake (-) by bacteria -> phosphate', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_pexch_TA, 'ledger_pexch_TA', 'mmol/m^3/d', &
              'ledger: phosphate release or uptake by bacteria -> alkalinity', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nexch_N4n, 'ledger_nexch_N4n', 'mmol N/m^3/d', &
              'ledger: ammonium release (+) or uptake (-) by bacteria -> ammonium', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nexch_TA, 'ledger_nexch_TA', 'mmol/m^3/d', &
              'ledger: ammonium release or uptake by bacteria -> alkalinity', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_r1min_N1p, 'ledger_r1min_N1p', 'mmol P/m^3/d', &
              'ledger: mineralisation of labile DOP -> phosphate', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_r1min_N4n, 'ledger_r1min_N4n', 'mmol N/m^3/d', &
              'ledger: mineralisation of labile DON -> ammonium', source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_r1min_TA, 'ledger_r1min_TA', 'mmol/m^3/d', &
              'ledger: mineralisation of labile DOP and DON -> alkalinity', source=source_do)
      end if
   end subroutine

   subroutine initialize_dom_cnp(self)
      class(type_ersem_bacteria_docdyn), intent(inout), target :: self

      call self%get_parameter(self%overflow_q(1), 'overflow_qn', 'mmol N/mg C', &
         'quota-stress overflow N quota', default=1._rk/(21.6_rk*CMass))
      call self%get_parameter(self%overflow_q(2), 'overflow_qp', 'mmol P/mg C', &
         'quota-stress overflow P quota', default=1._rk/(300._rk*CMass))
      if (.not. all(ieee_is_finite(self%overflow_q)) .or. any(self%overflow_q < 0._rk)) &
         call self%fatal_error('initialize', 'overflow_qn and overflow_qp must be finite and nonnegative')
      if (.not. ieee_is_finite(self%frB1R3) .or. self%frB1R3 < 0._rk) &
         call self%fatal_error('initialize', 'CNP requires finite nonnegative frR3')

      call self%register_diagnostic_variable(self%id_fR2B1n, 'fR2B1n', 'mmol N/m^3/d', &
         'DON uptake from R2')
      call self%register_diagnostic_variable(self%id_fR2B1p, 'fR2B1p', 'mmol P/m^3/d', &
         'DOP uptake from R2')
      call self%register_diagnostic_variable(self%id_fB1R2n, 'fB1R2n', 'mmol N/m^3/d', &
         'DON release to R2')
      call self%register_diagnostic_variable(self%id_fB1R2p, 'fB1R2p', 'mmol P/m^3/d', &
         'DOP release to R2')
      call self%register_diagnostic_variable(self%id_fR3B1n, 'fR3B1n', 'mmol N/m^3/d', &
         'DON uptake from R3')
      call self%register_diagnostic_variable(self%id_fR3B1p, 'fR3B1p', 'mmol P/m^3/d', &
         'DOP uptake from R3')
      call self%register_diagnostic_variable(self%id_fB1R3n, 'fB1R3n', 'mmol N/m^3/d', &
         'DON release to R3')
      call self%register_diagnostic_variable(self%id_fB1R3p, 'fB1R3p', 'mmol P/m^3/d', &
         'DOP release to R3')
      call self%register_diagnostic_variable(self%id_overflow_c, 'overflow_c', 'mg C/m^3/d', &
         'quota-stress DOC release to R2')
      call self%register_diagnostic_variable(self%id_overflow_n, 'overflow_n', 'mmol N/m^3/d', &
         'quota-stress DON release to R2')
      call self%register_diagnostic_variable(self%id_overflow_p, 'overflow_p', 'mmol P/m^3/d', &
         'quota-stress DOP release to R2')
   end subroutine initialize_dom_cnp

   ! Apply R2/R3 transfers at the current FABM point for either processing law.
   subroutine transfer_dom_np(self, _ARGUMENTS_LOCAL_, rate_sl, rate_r, product_sl, product_r, &
                              overflow_c, stock, mortality, exchange)
      class(type_ersem_bacteria_docdyn), intent(in) :: self
      ! _DECLARE_ARGUMENTS_LOCAL_ provides a read-only cache. Here we also write sources.
      type(type_interior_cache), intent(inout) :: cache
#ifdef _INTERIOR_IS_VECTORIZED_
      integer, intent(in) :: _I_
#ifdef _HORIZONTAL_IS_VECTORIZED_
      integer, intent(in) :: _J_
#endif
#endif
      real(rk), intent(in) :: rate_sl, rate_r, product_sl, product_r, overflow_c
      real(rk), intent(in) :: stock(2), mortality, exchange(2)
      real(rk), parameter :: q_sl(2) = [19._rk, 1._rk]/(209._rk*CMass)
      real(rk), parameter :: q_r(2) = [45._rk, 1._rk]/(759._rk*CMass)
      real(rk) :: u_sl(2), u_r(2), e_sl(2), e_r(2), available(2), demand(2), scale(2), overflow(2)

      _GET_(self%id_R2n,u_sl(1))
      _GET_(self%id_R2p,u_sl(2))
      _GET_(self%id_R3n,u_r(1))
      _GET_(self%id_R3p,u_r(2))
      u_sl = rate_sl*u_sl
      u_r = rate_r*u_r

      ! Budget prognostic stocks over one day, after mortality and inorganic losses.
      ! Persistent products share each scarce nutrient proportionally. Overflow is last.
      available = max(0._rk, stock/onedayX - mortality*stock - max(0._rk, exchange))
      demand = product_sl*q_sl + product_r*q_r
      scale = 1._rk
      where (demand > available) scale = available/demand
      e_sl = product_sl*q_sl*scale
      e_r = product_r*q_r*scale
      overflow = min(overflow_c*self%overflow_q, max(0._rk, available-demand))
      e_sl = e_sl + overflow

      _SET_ODE_(self%id_R2n, e_sl(1) - u_sl(1))
      _SET_ODE_(self%id_R2p, e_sl(2) - u_sl(2))
      _SET_ODE_(self%id_R3n, e_r(1) - u_r(1))
      _SET_ODE_(self%id_R3p, e_r(2) - u_r(2))
      _SET_ODE_(self%id_n, u_sl(1) + u_r(1) - e_sl(1) - e_r(1))
      _SET_ODE_(self%id_p, u_sl(2) + u_r(2) - e_sl(2) - e_r(2))

      _SET_DIAGNOSTIC_(self%id_fR2B1n, u_sl(1))
      _SET_DIAGNOSTIC_(self%id_fR2B1p, u_sl(2))
      _SET_DIAGNOSTIC_(self%id_fR3B1n, u_r(1))
      _SET_DIAGNOSTIC_(self%id_fR3B1p, u_r(2))
      _SET_DIAGNOSTIC_(self%id_fB1R2n, e_sl(1))
      _SET_DIAGNOSTIC_(self%id_fB1R2p, e_sl(2))
      _SET_DIAGNOSTIC_(self%id_fB1R3n, e_r(1))
      _SET_DIAGNOSTIC_(self%id_fB1R3p, e_r(2))
      _SET_DIAGNOSTIC_(self%id_overflow_c, overflow_c)
      _SET_DIAGNOSTIC_(self%id_overflow_n, overflow(1))
      _SET_DIAGNOSTIC_(self%id_overflow_p, overflow(2))
   end subroutine transfer_dom_np

   subroutine initialize_dom_proc(self)
      class(type_ersem_bacteria_docdyn), intent(inout), target :: self

      if (any(self%sRPR1 /= 0._rk)) call self%fatal_error('initialize', &
         'isw_dom_proc=1 requires zero POM uptake (all sRP*R1 = 0)')
      self%dom_pathways%enabled = [.true., .false., .false., .false.]
      call self%get_parameter(self%k_dom(1), 'k_L', '1/d', 'R1 processing at 20 C')
      call self%get_parameter(self%k_dom(2), 'k_SL', '1/d', 'R2 processing at 20 C', default=0._rk)
      call self%get_parameter(self%k_dom(3), 'k_R', '1/d', 'R3 processing at 20 C', default=0._rk)
      call self%get_parameter(self%q10_dom, 'q10_dom', '-', 'DOC processing Q10', &
         default=2.03933_rk)
      call self%get_parameter(self%dom_pathways%k_o2, 'K_O2_dom', 'mmol O_2/m^3', &
         'oxygen half-saturation for DOC processing', default=3._rk)

      if (.not. all(ieee_is_finite(self%k_dom)) .or. any(self%k_dom < 0._rk)) &
         call self%fatal_error('initialize', 'k_L, k_SL and k_R must be finite and nonnegative')
      if (.not. ieee_is_finite(self%q10_dom) .or. self%q10_dom <= 0._rk) &
         call self%fatal_error('initialize', 'q10_dom must be finite and positive')
      if (.not. ieee_is_finite(self%dom_pathways%k_o2) .or. self%dom_pathways%k_o2 <= 0._rk) &
         call self%fatal_error('initialize', 'K_O2_dom must be finite and positive')
      if (.not. ieee_is_finite(self%frB1R3) .or. self%frB1R3 < 0._rk) &
         call self%fatal_error('initialize', '5c requires finite nonnegative frR3')

      call self%register_diagnostic_variable(self%id_dom_proc_U, 'dom_proc_U', 'mg C/m^3/d', &
         'total gross DOC processing by B1')
      call self%register_diagnostic_variable(self%id_dom_proc_Facc, 'dom_proc_Facc', '-', &
         'aerobic factor for DOC processing')
      call self%register_diagnostic_variable(self%id_dom_proc_theta, 'dom_proc_theta', '-', &
         'temperature factor for DOC processing')
   end subroutine initialize_dom_proc

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_bacteria_docdyn),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

   ! !LOCAL VARIABLES:
      real(rk) :: ETW,eO2mO2
      real(rk) :: B1c,B1n,B1p
      real(rk) :: B1cP,B1nP,B1pP
      real(rk) :: N1pP,N4nP,R1c,R1cP,R1pP,R1nP,R2c,N3n,N6,O2o
      real(rk) :: qpB1c,qnB1c
      real(rk) :: etB1,eO2B1
      real(rk) :: sB1RD,sutB1,rumB1,sugB1,rugB1,rraB1,fB1O3c
      real(rk) :: sB1R2,fB1R2c,fB1R3c,fB1RDc,product_sl
      real(rk) :: netb1,bgeff
      real(rk) :: fB1N1p,fR1B1p,fB1RDp
      real(rk) :: fB1NIn,fR1B1n,fB1RDn
      real(rk) :: R3c,R2cP,R3cP
      real(rk) :: fB1R1c
      real(rk) :: totsubst
      real(rk) :: CORROX
      real(rk) :: fdenit,denitpot,deniteff,o2state,freox,fanox
      integer  :: iRP
      real(rk),dimension(self%nRP) :: RPc,RPcP,RPnP,RPpP
      real(rk),dimension(self%nRP) :: fRPB1c,fRPB1p,fRPB1n

      ! jsasaki 2026-11-26: rev53 B1: the enabled path is a separate routine (the loop below is untouched)
      if (self%o2law_mask /= 0) then
         call self%do_o2law53(_ARGUMENTS_DO_)
         return
      end if
      if (self%isw_dom_proc == 1) then
         call do_dom_proc(self,_ARGUMENTS_DO_)
         return
      end if

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         _GET_(self%id_ETW,ETW)
         _GET_(self%id_eO2mO2,eO2mO2)
         eO2mO2 = min(1.0_rk,eO2mO2)

         _GET_WITH_BACKGROUND_(self%id_c,B1c)
         _GET_WITH_BACKGROUND_(self%id_p,B1p)
         _GET_WITH_BACKGROUND_(self%id_n,B1n)
         _GET_(self%id_c,B1cP)
         _GET_(self%id_p,B1pP)
         _GET_(self%id_n,B1nP)

         _GET_(self%id_N1p,N1pP)
         _GET_(self%id_N4n,N4nP)
         _GET_WITH_BACKGROUND_(self%id_R1c,R1c)
         _GET_WITH_BACKGROUND_(self%id_R2c,R2c)
         _GET_(self%id_R1c,R1cP)
         _GET_(self%id_R1p,R1pP)
         _GET_(self%id_R1n,R1nP)

         _GET_WITH_BACKGROUND_(self%id_R3c,R3c)
         _GET_(self%id_R2c,R2cP)
         _GET_(self%id_R3c,R3cP)
         do iRP=1,self%nRP
            _GET_WITH_BACKGROUND_(self%id_RPc(iRP),RPc(iRP))
            _GET_(self%id_RPc(iRP),RPcP(iRP))
            _GET_(self%id_RPn(iRP),RPnP(iRP))
            _GET_(self%id_RPp(iRP),RPpP(iRP))
         end do

         if (self%isw_dom_cnp == 1 .and. B1c <= 0._rk) then
            qpB1c = self%qpB1cX
            qnB1c = self%qnB1cX
         else
            qpB1c = B1p/B1c
            qnB1c = B1n/B1c
         end if

        if (self%denit == 1) then   
            _GET_(self%id_N3n,N3n)
            _GET_(self%id_O2o,O2o)
            O2o = max(0.0_rk,O2o)
            o2state = O2o**3/(O2o**3 + self%chN3oX)
            _GET_(self%id_N6,N6)
        end if

!..Temperature effect on pelagic bacteria:

         etB1 = max(0.0_rk,self%q10B1X**((ETW-self%Tref)/10._rk) - self%q10B1X**((ETW-32._rk)/3._rk))

!..Prevailing Oxygen limitation for bacteria:

         CORROX = 1._rk + self%chdB1oX
         eO2B1 = min(1._rk,CORROX*(eO2mO2/( eO2mO2 + self%chdB1oX )))

!..bacterial mortality

         sB1RD=self%sdB1X*etB1
         fB1R1c = sB1RD*B1cP

!..Total amount of substrate available

         sutB1 = self%sR1B1X  ! DOM-specific uptake rate
         if (self%isw_sR1_temp == 1) sutB1 = self%sR1B1X*max(etB1, 1.0e-6_rk)   ! jsasaki 2026-12-11: T57 temperature-dependent cap
         ! rutB1 = sutB1*R1cP(I)

!..Potential uptake :
         rumB1 = self%sumB1X*etB1*eO2B1*B1c

!..Actual uptake

         ! Keep the legacy arithmetic when CNP is off. In CNP a closed cap
         ! disables both DOM and the cap-normalized POM pathway.
         sugB1 = 0._rk
         if (self%isw_dom_cnp == 1 .and. sutB1 <= 0._rk) then
            fRPB1c = 0._rk
            fRPB1n = 0._rk
            fRPB1p = 0._rk
         else
            totsubst = R1cP+R2cP*self%rR2B1X+R3cP*self%rR3B1X+sum(RPcP*self%sRPR1/sutB1)
            if (totsubst > 0._rk) then
               sugB1 = rumB1/max(rumB1/sutB1,totsubst)
            end if
            fRPB1c = sugB1*RPcP*self%sRPR1/sutB1
            fRPB1n = sugB1*RPnP*self%sRPR1/sutB1
            fRPB1p = sugB1*RPpP*self%sRPR1/sutB1
         end if
         rugB1 = sugB1*(R1cP+R2cP*self%rR2B1X+R3cP*self%rR3B1X)+sum(fRPB1c)

!..Respiration :

! activity respiration
          rraB1 = rugB1 * ( 1._rk - self%puB1X*eO2mO2  - self%puB1oX*( 1._rk - eO2mO2 ) )
! total respiration:
          fB1O3c = rraB1 + self%srsB1X * B1cP * etB1
!      fB1O3c(I) = ( 1._fp8 - puB1X*eO2mO2  - puB1oX*( 1._fp8 - eO2mO2 ) )&
!                * rugB1  + srsB1X * B1cP(I) * etB1
          _SET_DIAGNOSTIC_(self%id_fB1O3c,fB1O3c)

! specific release of semilabile DOC
! fudge factor 1. as used in Polimene et al. AME 2006
         sB1R2=max(0._rk,max(1._rk-(qpB1c/self%qpB1cX),1._rk-(qnB1c/self%qnB1cX)))*1._rk
         fB1R2c=sB1R2*B1cP
         fB1R3c=self%frB1R3*rraB1
         fB1RDc = fB1R1c + fB1R2c + fB1R3c
         if (self%isw_dom_cnp == 1) then
            product_sl = self%alpha_SL*fB1R3c
            fB1R2c = fB1R2c + product_sl
            fB1R3c = (1._rk-self%alpha_SL)*fB1R3c
         end if

! Denitrification implemented as in Sankar et al. (2008), doi.org/10.1016/j.ecolmodel.2018.01.016
     if (self%denit == 1) then      
        denitpot = self%DeniX * N3n !eq.6
        deniteff = max(0._rk, self%urB1_O2X * (1._rk-o2state) * fB1O3c / self%omonX) !eq.7
        fdenit = min(denitpot, deniteff) !eq.5

        _SET_DIAGNOSTIC_(self%id_fdenit,fdenit)
        _SET_ODE_(self%id_N3n, -fdenit)
        if (self%isw_ledger == 1) then
           _SET_DIAGNOSTIC_(self%id_ledger_denit_N3n, -fdenit)
        end if

! Reduced sulfur formation corresponds to eq.9 in Sankar et al. (2008)
        fanox = self%omroX * (self%urB1_O2X * (1._rk-o2state) * fB1O3c - self%omonX * fdenit)
        freox = self%reoX * etB1 * o2state * N6

        _SET_DIAGNOSTIC_(self%id_fanox,freox)
        _SET_DIAGNOSTIC_(self%id_freox,fanox)

        _SET_ODE_(self%id_N6, fanox - freox)
        if (self%isw_ledger == 1) then
           _SET_DIAGNOSTIC_(self%id_ledger_denit_N6, fanox - freox)
        end if
     end if 

!..net bacterial production

         netb1 = rugB1 - fB1o3c - fB1RDc
         IF (netB1.gt.0._rk) THEN
            bgeff=netB1/rugB1
         ELSE
            bgeff=0._rk
         ENDIF

         _SET_DIAGNOSTIC_(self%id_bgeff, bgeff)

!..Source equations


         _SET_ODE_(self%id_c,netb1)
         _SET_ODE_(self%id_R1c,+ fB1R1c - sugB1*R1cP)
         _SET_ODE_(self%id_R2c,+ fB1R2c - sugB1*R2cP*self%rR2B1X)
         _SET_ODE_(self%id_R3c,+ fB1R3c - sugB1*R3cP*self%rR3B1X)

         _SET_DIAGNOSTIC_(self%id_fB1R1c, fB1R1c)
         _SET_DIAGNOSTIC_(self%id_fB1R2c, fB1R2c)
         _SET_DIAGNOSTIC_(self%id_fB1R3c, fB1R3c)
         _SET_DIAGNOSTIC_(self%id_fR1B1c, sugB1*R1cP)
         _SET_DIAGNOSTIC_(self%id_fRPB1c, sum(fRPB1c))
         _SET_DIAGNOSTIC_(self%id_fR2B1c, sugB1*R2cP*self%rR2B1X)
         _SET_DIAGNOSTIC_(self%id_fR3B1c, sugB1*R3cP*self%rR3B1X)

         do iRP=1,self%nRP
            _SET_ODE_(self%id_RPc(iRP), -fRPB1c(iRP))
         end do

         _SET_ODE_(self%id_O3c,+ fB1O3c/CMass)
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c, + fB1O3c/CMass)
         end if

!..oxygen consumption.....................................................
 
         if (self%denit == 1) then
         _SET_ODE_(self%id_O2o, -o2state*fB1O3c*self%urB1_O2X - freox/self%omroX) 
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, -o2state*fB1O3c*self%urB1_O2X - freox/self%omroX)
         end if
         else 
         _SET_ODE_(self%id_O2o, -fB1O3c*self%urB1_O2X)
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, -fB1O3c*self%urB1_O2X)
         end if
         end if

!..Phosphorus dynamics in bacteria........................................

         IF ((qpB1c - self%qpB1cX).gt.0._rk) THEN
           fB1N1p = (qpB1c - self%qpB1cX ) * B1cP /onedayX ! sink
         ELSE
           fB1N1p = (qpB1c - self%qpB1cX ) * B1c *&
                           N1pP/(N1pP+self%chB1pX) /onedayX ! source
         ENDIF

!..uptake of DOP

         fR1B1p = sugB1*R1pP

!..flux of DOP from B1

         fB1RDp = sB1RD*B1pP


!..Source equations

         _SET_ODE_(self%id_p, sum(fRPB1p))
         do iRP=1,self%nRP
            _SET_ODE_(self%id_RPp(iRP), - fRPB1p(iRP))
         end do

         _SET_ODE_(self%id_p, + fR1B1p - fB1N1p - fB1RDp)
         _SET_ODE_(self%id_N1p, + fB1N1p)
         _SET_ODE_(self%id_R1p, + fB1RDp - fR1B1p)
         _SET_ODE_(self%id_TA,  - fB1N1p)   ! Contribution to alkalinity: -1 for phosphate
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_pexch_N1p, + fB1N1p)
            _SET_DIAGNOSTIC_(self%id_ledger_pexch_TA,  - fB1N1p)
         end if

!..Set diagnostics
         _SET_DIAGNOSTIC_(self%id_fB1N1p,fB1N1p)
         _SET_DIAGNOSTIC_(self%id_fB1R1p, fB1RDp)
         _SET_DIAGNOSTIC_(self%id_fR1B1p, fR1B1p)
         _SET_DIAGNOSTIC_(self%id_fRPB1p, sum(fRPB1p))

!..Nitrogen dynamics in bacteria........................................

         IF ((qnB1c - self%qnB1cX).gt.0._rk) THEN
           fB1NIn = (qnB1c - self%qnB1cX ) * B1cP /onedayX ! sink
         ELSE
           fB1NIn = (qnB1c - self%qnB1cX ) * B1c *    &
                           N4nP/(N4nP+self%chB1nX) /onedayX ! source
         ENDIF

!..uptake of DON

         fR1B1n = sugB1*R1nP

!..flux of DON from B1

         fB1RDn = sB1RD*B1nP

!..Source equations

         _SET_ODE_(self%id_n, sum(fRPB1n))
         do iRP=1,self%nRP
            _SET_ODE_(self%id_RPn(iRP), - fRPB1n(iRP))
         end do

         _SET_ODE_(self%id_N4n, + fB1NIn)
         _SET_ODE_(self%id_n,   + fR1B1n - fB1NIn - fB1RDn)
         _SET_ODE_(self%id_R1n, + fB1RDn   - fR1B1n)
         _SET_ODE_(self%id_TA,  + fB1NIn)   ! Contribution to alkalinity: +1 for ammonium
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_nexch_N4n, + fB1NIn)
            _SET_DIAGNOSTIC_(self%id_ledger_nexch_TA,  + fB1NIn)
         end if

!..Set diagnostics
         _SET_DIAGNOSTIC_(self%id_fB1NIn,fB1NIn)
         _SET_DIAGNOSTIC_(self%id_fB1R1n, fB1RDn)
         _SET_DIAGNOSTIC_(self%id_fR1B1n, fR1B1n)
         _SET_DIAGNOSTIC_(self%id_fRPB1n, sum(fRPB1n))

         if (self%isw_dom_cnp == 1) call transfer_dom_np(self, _ARGUMENTS_LOCAL_, &
            sugB1*self%rR2B1X, sugB1*self%rR3B1X, product_sl, fB1R3c, sB1R2*B1cP, &
            [B1nP,B1pP], sB1RD, [fB1NIn,fB1N1p])

      ! Leave spatial loops (if any)
      _LOOP_END_

      call remineralization(self,_ARGUMENTS_DO_)

   end subroutine do

   !---> jsasaki 2026-11-26: rev53 B1 (part B): the enabled path, a copy of do with the O2-law edits
   subroutine do_o2law53(self,_ARGUMENTS_DO_)

      class (type_ersem_bacteria_docdyn),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

   ! !LOCAL VARIABLES:
      real(rk) :: ETW,eO2mO2
      real(rk) :: B1c,B1n,B1p
      real(rk) :: B1cP,B1nP,B1pP
      real(rk) :: N1pP,N4nP,R1c,R1cP,R1pP,R1nP,R2c,N3n,N6,O2o
      real(rk) :: qpB1c,qnB1c
      real(rk) :: etB1,eO2B1
      real(rk) :: sB1RD,sutB1,rumB1,sugB1,rugB1,rraB1,fB1O3c
      real(rk) :: sB1R2,fB1R2c,fB1R3c,fB1RDc,product_sl
      real(rk) :: netb1,bgeff
      real(rk) :: fB1N1p,fR1B1p,fB1RDp
      real(rk) :: fB1NIn,fR1B1n,fB1RDn
      real(rk) :: R3c,R2cP,R3cP
      real(rk) :: fB1R1c
      real(rk) :: totsubst
      real(rk) :: CORROX
      real(rk) :: F_B, rest_unl, withheld   ! jsasaki 2026-11-26: rev53 B1
      real(rk) :: fdenit,denitpot,deniteff,o2state,freox,fanox
      integer  :: iRP
      real(rk),dimension(self%nRP) :: RPc,RPcP,RPnP,RPpP
      real(rk),dimension(self%nRP) :: fRPB1c,fRPB1p,fRPB1n

      if (self%isw_dom_proc == 1) then
         call do_dom_proc(self,_ARGUMENTS_DO_)
         return
      end if

      ! Enter spatial loops (if any)
      _LOOP_BEGIN_

         _GET_(self%id_ETW,ETW)
         _GET_(self%id_eO2mO2,eO2mO2)
         eO2mO2 = min(1.0_rk,eO2mO2)

         _GET_WITH_BACKGROUND_(self%id_c,B1c)
         _GET_WITH_BACKGROUND_(self%id_p,B1p)
         _GET_WITH_BACKGROUND_(self%id_n,B1n)
         _GET_(self%id_c,B1cP)
         _GET_(self%id_p,B1pP)
         _GET_(self%id_n,B1nP)

         _GET_(self%id_N1p,N1pP)
         _GET_(self%id_N4n,N4nP)
         _GET_WITH_BACKGROUND_(self%id_R1c,R1c)
         _GET_WITH_BACKGROUND_(self%id_R2c,R2c)
         _GET_(self%id_R1c,R1cP)
         _GET_(self%id_R1p,R1pP)
         _GET_(self%id_R1n,R1nP)

         _GET_WITH_BACKGROUND_(self%id_R3c,R3c)
         _GET_(self%id_R2c,R2cP)
         _GET_(self%id_R3c,R3cP)
         do iRP=1,self%nRP
            _GET_WITH_BACKGROUND_(self%id_RPc(iRP),RPc(iRP))
            _GET_(self%id_RPc(iRP),RPcP(iRP))
            _GET_(self%id_RPn(iRP),RPnP(iRP))
            _GET_(self%id_RPp(iRP),RPpP(iRP))
         end do

         if (self%isw_dom_cnp == 1 .and. B1c <= 0._rk) then
            qpB1c = self%qpB1cX
            qnB1c = self%qnB1cX
         else
            qpB1c = B1p/B1c
            qnB1c = B1n/B1c
         end if

        if (self%denit == 1) then   
            _GET_(self%id_N3n,N3n)
            _GET_(self%id_O2o,O2o)
            O2o = max(0.0_rk,O2o)
            o2state = O2o**3/(O2o**3 + self%chN3oX)
            _GET_(self%id_N6,N6)
        end if

!..Temperature effect on pelagic bacteria:

         !---> jsasaki 2026-11-26: rev53 B1: F_B once per cell evaluation for every non-zero mask (bits 2, 4 and 8 each read it); bit 1: the pure Q10 law of the bed and the water DOC decay
         _GET_(self%id_O2o,O2o)
         F_B = o2_limit(max(O2o, 0.0_rk), 0.0_rk, self%o2law_K, self%o2law_n)
         if (iand(self%o2law_mask, 1) /= 0) then
            etB1 = th_q10(ETW, self%q10B1X, self%Tref)
         else
            etB1 = max(0.0_rk,self%q10B1X**((ETW-self%Tref)/10._rk) - self%q10B1X**((ETW-32._rk)/3._rk))
         end if
         !<--- jsasaki 2026-11-26

!..Prevailing Oxygen limitation for bacteria:

         ! jsasaki 2026-11-26: rev53b (implementation review b r1 #3): the legacy limiter is evaluated only where bit 2 is clear
         if (iand(self%o2law_mask, 2) == 0) then
            CORROX = 1._rk + self%chdB1oX
            eO2B1 = min(1._rk,CORROX*(eO2mO2/( eO2mO2 + self%chdB1oX )))
         end if

!..bacterial mortality

         ! jsasaki 2026-11-26: rev53 B1 bit 8: the withheld rest respiration leaves B1 as mortality through the existing route (C, N, P at the prognostic stocks)
         sB1RD=self%sdB1X*etB1
         if (iand(self%o2law_mask, 8) /= 0) sB1RD = self%sdB1X*etB1 + (1.0_rk - F_B)*self%srsB1X*etB1
         fB1R1c = sB1RD*B1cP

!..Total amount of substrate available

         sutB1 = self%sR1B1X  ! DOM-specific uptake rate
         if (self%isw_sR1_temp == 1) sutB1 = self%sR1B1X*max(etB1, 1.0e-6_rk)   ! jsasaki 2026-12-11: T57 temperature-dependent cap
         ! rutB1 = sutB1*R1cP(I)

!..Potential uptake :
         ! jsasaki 2026-11-26: rev53 B1 bit 2: no limiter on the potential uptake; F_B multiplies the REALISED uptake after the substrate cap (below)
         if (iand(self%o2law_mask, 2) /= 0) then
            rumB1 = self%sumB1X*etB1*B1c
         else
            rumB1 = self%sumB1X*etB1*eO2B1*B1c
         end if

!..Actual uptake

         ! Keep the legacy arithmetic when CNP is off. In CNP a closed cap
         ! disables both DOM and the cap-normalized POM pathway.
         sugB1 = 0._rk
         if (self%isw_dom_cnp == 1 .and. sutB1 <= 0._rk) then
            fRPB1c = 0._rk
            fRPB1n = 0._rk
            fRPB1p = 0._rk
         else
            totsubst = R1cP+R2cP*self%rR2B1X+R3cP*self%rR3B1X+sum(RPcP*self%sRPR1/sutB1)
            if (totsubst > 0._rk) then
               sugB1 = rumB1/max(rumB1/sutB1,totsubst)
               if (iand(self%o2law_mask, 2) /= 0) sugB1 = F_B*sugB1
            end if
            fRPB1c = sugB1*RPcP*self%sRPR1/sutB1
            fRPB1n = sugB1*RPnP*self%sRPR1/sutB1
            fRPB1p = sugB1*RPpP*self%sRPR1/sutB1
         end if
         rugB1 = sugB1*(R1cP+R2cP*self%rR2B1X+R3cP*self%rR3B1X)+sum(fRPB1c)

!..Respiration :

! activity respiration
          rraB1 = rugB1 * ( 1._rk - self%puB1X*eO2mO2  - self%puB1oX*( 1._rk - eO2mO2 ) )
          if (iand(self%o2law_mask, 4) /= 0) rraB1 = rugB1 * ( 1._rk - self%puB1X*F_B - self%puB1oX*( 1._rk - F_B ) )   ! jsasaki 2026-11-26: rev53 B1 bit 4: the yield as a function of the same F_B
! total respiration:
          fB1O3c = rraB1 + self%srsB1X * B1cP * etB1
          rest_unl = self%srsB1X * B1cP * etB1; withheld = 0.0_rk   ! jsasaki 2026-11-26: rev53 B1 bit 8: rest respiration x F_B, the unpaid part to mortality (sB1RD above)
          if (iand(self%o2law_mask, 8) /= 0) then
             fB1O3c = rraB1 + self%srsB1X * B1cP * etB1 * F_B
             withheld = (1.0_rk - F_B) * self%srsB1X * etB1 * B1cP
          end if
          _SET_DIAGNOSTIC_(self%id_o2law_bits, real(self%o2law_mask, rk)); _SET_DIAGNOSTIC_(self%id_o2law_F, F_B)
          _SET_DIAGNOSTIC_(self%id_o2law_rest_unl, rest_unl); _SET_DIAGNOSTIC_(self%id_o2law_T, ETW); _SET_DIAGNOSTIC_(self%id_o2law_withheld, withheld)
!      fB1O3c(I) = ( 1._fp8 - puB1X*eO2mO2  - puB1oX*( 1._fp8 - eO2mO2 ) )&
!                * rugB1  + srsB1X * B1cP(I) * etB1
          _SET_DIAGNOSTIC_(self%id_fB1O3c,fB1O3c)

! specific release of semilabile DOC
! fudge factor 1. as used in Polimene et al. AME 2006
         sB1R2=max(0._rk,max(1._rk-(qpB1c/self%qpB1cX),1._rk-(qnB1c/self%qnB1cX)))*1._rk
         fB1R2c=sB1R2*B1cP
         fB1R3c=self%frB1R3*rraB1
         fB1RDc = fB1R1c + fB1R2c + fB1R3c
         if (self%isw_dom_cnp == 1) then
            product_sl = self%alpha_SL*fB1R3c
            fB1R2c = fB1R2c + product_sl
            fB1R3c = (1._rk-self%alpha_SL)*fB1R3c
         end if

! Denitrification implemented as in Sankar et al. (2008), doi.org/10.1016/j.ecolmodel.2018.01.016
     if (self%denit == 1) then      
        denitpot = self%DeniX * N3n !eq.6
        deniteff = max(0._rk, self%urB1_O2X * (1._rk-o2state) * fB1O3c / self%omonX) !eq.7
        fdenit = min(denitpot, deniteff) !eq.5

        _SET_DIAGNOSTIC_(self%id_fdenit,fdenit)
        _SET_ODE_(self%id_N3n, -fdenit)
        if (self%isw_ledger == 1) then
           _SET_DIAGNOSTIC_(self%id_ledger_denit_N3n, -fdenit)
        end if

! Reduced sulfur formation corresponds to eq.9 in Sankar et al. (2008)
        fanox = self%omroX * (self%urB1_O2X * (1._rk-o2state) * fB1O3c - self%omonX * fdenit)
        freox = self%reoX * etB1 * o2state * N6

        _SET_DIAGNOSTIC_(self%id_fanox,freox)
        _SET_DIAGNOSTIC_(self%id_freox,fanox)

        _SET_ODE_(self%id_N6, fanox - freox)
        if (self%isw_ledger == 1) then
           _SET_DIAGNOSTIC_(self%id_ledger_denit_N6, fanox - freox)
        end if
     end if 

!..net bacterial production

         netb1 = rugB1 - fB1o3c - fB1RDc
         IF (netB1.gt.0._rk) THEN
            bgeff=netB1/rugB1
         ELSE
            bgeff=0._rk
         ENDIF

         _SET_DIAGNOSTIC_(self%id_bgeff, bgeff)

!..Source equations


         _SET_ODE_(self%id_c,netb1)
         _SET_ODE_(self%id_R1c,+ fB1R1c - sugB1*R1cP)
         _SET_ODE_(self%id_R2c,+ fB1R2c - sugB1*R2cP*self%rR2B1X)
         _SET_ODE_(self%id_R3c,+ fB1R3c - sugB1*R3cP*self%rR3B1X)

         _SET_DIAGNOSTIC_(self%id_fB1R1c, fB1R1c)
         _SET_DIAGNOSTIC_(self%id_fB1R2c, fB1R2c)
         _SET_DIAGNOSTIC_(self%id_fB1R3c, fB1R3c)
         _SET_DIAGNOSTIC_(self%id_fR1B1c, sugB1*R1cP)
         _SET_DIAGNOSTIC_(self%id_fRPB1c, sum(fRPB1c))
         _SET_DIAGNOSTIC_(self%id_fR2B1c, sugB1*R2cP*self%rR2B1X)
         _SET_DIAGNOSTIC_(self%id_fR3B1c, sugB1*R3cP*self%rR3B1X)

         do iRP=1,self%nRP
            _SET_ODE_(self%id_RPc(iRP), -fRPB1c(iRP))
         end do

         _SET_ODE_(self%id_O3c,+ fB1O3c/CMass)
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c, + fB1O3c/CMass)
         end if

!..oxygen consumption.....................................................
 
         if (self%denit == 1) then
         _SET_ODE_(self%id_O2o, -o2state*fB1O3c*self%urB1_O2X - freox/self%omroX) 
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, -o2state*fB1O3c*self%urB1_O2X - freox/self%omroX)
         end if
         else 
         _SET_ODE_(self%id_O2o, -fB1O3c*self%urB1_O2X)
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o, -fB1O3c*self%urB1_O2X)
         end if
         end if

!..Phosphorus dynamics in bacteria........................................

         IF ((qpB1c - self%qpB1cX).gt.0._rk) THEN
           fB1N1p = (qpB1c - self%qpB1cX ) * B1cP /onedayX ! sink
         ELSE
           fB1N1p = (qpB1c - self%qpB1cX ) * B1c *&
                           N1pP/(N1pP+self%chB1pX) /onedayX ! source
         ENDIF

!..uptake of DOP

         fR1B1p = sugB1*R1pP

!..flux of DOP from B1

         fB1RDp = sB1RD*B1pP


!..Source equations

         _SET_ODE_(self%id_p, sum(fRPB1p))
         do iRP=1,self%nRP
            _SET_ODE_(self%id_RPp(iRP), - fRPB1p(iRP))
         end do

         _SET_ODE_(self%id_p, + fR1B1p - fB1N1p - fB1RDp)
         _SET_ODE_(self%id_N1p, + fB1N1p)
         _SET_ODE_(self%id_R1p, + fB1RDp - fR1B1p)
         _SET_ODE_(self%id_TA,  - fB1N1p)   ! Contribution to alkalinity: -1 for phosphate
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_pexch_N1p, + fB1N1p)
            _SET_DIAGNOSTIC_(self%id_ledger_pexch_TA,  - fB1N1p)
         end if

!..Set diagnostics
         _SET_DIAGNOSTIC_(self%id_fB1N1p,fB1N1p)
         _SET_DIAGNOSTIC_(self%id_fB1R1p, fB1RDp)
         _SET_DIAGNOSTIC_(self%id_fR1B1p, fR1B1p)
         _SET_DIAGNOSTIC_(self%id_fRPB1p, sum(fRPB1p))

!..Nitrogen dynamics in bacteria........................................

         IF ((qnB1c - self%qnB1cX).gt.0._rk) THEN
           fB1NIn = (qnB1c - self%qnB1cX ) * B1cP /onedayX ! sink
         ELSE
           fB1NIn = (qnB1c - self%qnB1cX ) * B1c *    &
                           N4nP/(N4nP+self%chB1nX) /onedayX ! source
         ENDIF

!..uptake of DON

         fR1B1n = sugB1*R1nP

!..flux of DON from B1

         fB1RDn = sB1RD*B1nP

!..Source equations

         _SET_ODE_(self%id_n, sum(fRPB1n))
         do iRP=1,self%nRP
            _SET_ODE_(self%id_RPn(iRP), - fRPB1n(iRP))
         end do

         _SET_ODE_(self%id_N4n, + fB1NIn)
         _SET_ODE_(self%id_n,   + fR1B1n - fB1NIn - fB1RDn)
         _SET_ODE_(self%id_R1n, + fB1RDn   - fR1B1n)
         _SET_ODE_(self%id_TA,  + fB1NIn)   ! Contribution to alkalinity: +1 for ammonium
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_nexch_N4n, + fB1NIn)
            _SET_DIAGNOSTIC_(self%id_ledger_nexch_TA,  + fB1NIn)
         end if

!..Set diagnostics
         _SET_DIAGNOSTIC_(self%id_fB1NIn,fB1NIn)
         _SET_DIAGNOSTIC_(self%id_fB1R1n, fB1RDn)
         _SET_DIAGNOSTIC_(self%id_fR1B1n, fR1B1n)
         _SET_DIAGNOSTIC_(self%id_fRPB1n, sum(fRPB1n))

         if (self%isw_dom_cnp == 1) call transfer_dom_np(self, _ARGUMENTS_LOCAL_, &
            sugB1*self%rR2B1X, sugB1*self%rR3B1X, product_sl, fB1R3c, sB1R2*B1cP, &
            [B1nP,B1pP], sB1RD, [fB1NIn,fB1N1p])

      ! Leave spatial loops (if any)
      _LOOP_END_

      call remineralization(self,_ARGUMENTS_DO_)

   end subroutine do_o2law53
   !<--- jsasaki 2026-11-26


   ! Legacy quota relaxation. Release uses prognostic carbon, uptake includes background.
   pure real(rk) function quota_exchange(q, target, c, c_bg, nutrient, half_sat) result(flux)
      real(rk), intent(in) :: q, target, c, c_bg, nutrient, half_sat

      if (q > target) then
         flux = (q - target) * c / onedayX
      else if (nutrient == 0._rk) then
         flux = 0._rk
      else
         flux = (q - target) * c_bg * nutrient / (nutrient + half_sat) / onedayX
      end if
   end function quota_exchange

   ! 5c for both B1 paths. Only B1 physiology sees the rev53 mask.
   subroutine do_dom_proc(self,_ARGUMENTS_DO_)
      class(type_ersem_bacteria_docdyn), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_
      real(rk) :: temp, o2, theta, factors(4), doc(3), rate(3), uptake(3), u
      real(rk) :: don, dop, un, up, nh4, po4, exchange_n, exchange_p
      real(rk) :: c, n, p, c_bg, n_bg, p_bg, qn, qp
      real(rk) :: et, f_b, yield, growth, activity, product_sl, product_r
      real(rk) :: mortality, rest_unl, rest, withheld, resp, excretion, net, bgeff

      _LOOP_BEGIN_
         _GET_(self%id_ETW,temp)
         _GET_(self%id_O2o,o2)
         _GET_(self%id_R1c,doc(1))
         _GET_(self%id_R2c,doc(2))
         _GET_(self%id_R3c,doc(3))
         _GET_(self%id_R1n,don)
         _GET_(self%id_R1p,dop)
         _GET_(self%id_N4n,nh4)
         _GET_(self%id_N1p,po4)
         _GET_(self%id_c,c)
         _GET_(self%id_n,n)
         _GET_(self%id_p,p)
         _GET_WITH_BACKGROUND_(self%id_c,c_bg)
         _GET_WITH_BACKGROUND_(self%id_n,n_bg)
         _GET_WITH_BACKGROUND_(self%id_p,p_bg)

         theta = ok_theta(temp, self%q10_dom)
         call ok_pathway_factors(o2, 0._rk, 0._rk, 0._rk, self%dom_pathways, factors)
         rate = 0._rk
         where (doc > 0._rk) rate = self%k_dom * (theta * factors(1))
         uptake = rate * doc
         u = sum(uptake)
         if (.not. ieee_is_finite(u)) &
            call self%fatal_error('do_dom_proc', 'non-finite DOC processing rate')
         ! Cancel R1c analytically in U_L * R1n/R1c and U_L * R1p/R1c.
         un = rate(1) * don
         up = rate(1) * dop
         _SET_DIAGNOSTIC_(self%id_dom_proc_U,u)
         _SET_DIAGNOSTIC_(self%id_dom_proc_Facc,factors(1))
         _SET_DIAGNOSTIC_(self%id_dom_proc_theta,theta)

         if (iand(self%o2law_mask, 1) /= 0) then
            et = th_q10(temp, self%q10B1X, self%Tref)
         else
            et = max(0._rk, self%q10B1X**((temp-self%Tref)/10._rk) &
                          - self%q10B1X**((temp-32._rk)/3._rk))
         end if
         yield = self%puB1X
         mortality = self%sdB1X * et
         rest_unl = self%srsB1X * c * et
         rest = rest_unl
         withheld = 0._rk
         if (self%o2law_mask /= 0) then
            f_b = o2_limit(max(o2, 0._rk), 0._rk, self%o2law_K, self%o2law_n)
            if (iand(self%o2law_mask, 4) /= 0) &
               yield = self%puB1X * f_b + self%puB1oX * (1._rk - f_b)
            if (iand(self%o2law_mask, 8) /= 0) then
               rest = rest_unl * f_b
               withheld = (1._rk - f_b) * self%srsB1X * et * c
               mortality = mortality + (1._rk - f_b) * self%srsB1X * et
            end if
            _SET_DIAGNOSTIC_(self%id_o2law_bits,real(self%o2law_mask,rk))
            _SET_DIAGNOSTIC_(self%id_o2law_F,f_b)
            _SET_DIAGNOSTIC_(self%id_o2law_rest_unl,rest_unl)
            _SET_DIAGNOSTIC_(self%id_o2law_T,temp)
            _SET_DIAGNOSTIC_(self%id_o2law_withheld,withheld)
         end if
         call ok_product_split(u, yield, self%frB1R3, self%alpha_SL, &
                               growth, activity, product_sl, product_r)

         ! A completely empty B1 (including c0) has no quota imbalance.
         qn = self%qnB1cX
         qp = self%qpB1cX
         if (c_bg > 0._rk) then
            qn = n_bg / c_bg
            qp = p_bg / c_bg
         end if
         exchange_n = quota_exchange(qn, self%qnB1cX, c, c_bg, nh4, self%chB1nX)
         exchange_p = quota_exchange(qp, self%qpB1cX, c, c_bg, po4, self%chB1pX)
         excretion = max(0._rk, 1._rk - qp/self%qpB1cX, 1._rk - qn/self%qnB1cX) * c
         resp = activity + rest
         net = growth - rest - mortality*c - excretion
         bgeff = 0._rk
         if (u > 0._rk) bgeff = max(net, 0._rk) / u

         _SET_ODE_(self%id_c,net)
         _SET_ODE_(self%id_R1c,mortality*c - uptake(1))
         _SET_ODE_(self%id_R2c,excretion + product_sl - uptake(2))
         _SET_ODE_(self%id_R3c,product_r - uptake(3))
         _SET_ODE_(self%id_O3c,resp/CMass)
         _SET_ODE_(self%id_O2o,-resp*self%urB1_O2X)
         _SET_ODE_(self%id_n,un - exchange_n - mortality*n)
         _SET_ODE_(self%id_p,up - exchange_p - mortality*p)
         _SET_ODE_(self%id_R1n,mortality*n - un)
         _SET_ODE_(self%id_R1p,mortality*p - up)
         _SET_ODE_(self%id_N4n,exchange_n)
         _SET_ODE_(self%id_N1p,exchange_p)
         _SET_ODE_(self%id_TA,exchange_n - exchange_p)
         if (self%isw_dom_cnp == 1) call transfer_dom_np(self, _ARGUMENTS_LOCAL_, &
            rate(2), rate(3), product_sl, product_r, excretion, [n,p], mortality, &
            [exchange_n,exchange_p])

         _SET_DIAGNOSTIC_(self%id_bgeff,bgeff)
         _SET_DIAGNOSTIC_(self%id_fB1O3c,resp)
         _SET_DIAGNOSTIC_(self%id_fB1R1c,mortality*c)
         _SET_DIAGNOSTIC_(self%id_fB1R2c,excretion + product_sl)
         _SET_DIAGNOSTIC_(self%id_fB1R3c,product_r)
         _SET_DIAGNOSTIC_(self%id_fR1B1c,uptake(1))
         _SET_DIAGNOSTIC_(self%id_fR2B1c,uptake(2))
         _SET_DIAGNOSTIC_(self%id_fR3B1c,uptake(3))
         _SET_DIAGNOSTIC_(self%id_fB1NIn,exchange_n)
         _SET_DIAGNOSTIC_(self%id_fB1N1p,exchange_p)
         _SET_DIAGNOSTIC_(self%id_fB1R1n,mortality*n)
         _SET_DIAGNOSTIC_(self%id_fB1R1p,mortality*p)
         _SET_DIAGNOSTIC_(self%id_fR1B1n,un)
         _SET_DIAGNOSTIC_(self%id_fR1B1p,up)
         _SET_DIAGNOSTIC_(self%id_fRPB1c,0._rk)
         _SET_DIAGNOSTIC_(self%id_fRPB1n,0._rk)
         _SET_DIAGNOSTIC_(self%id_fRPB1p,0._rk)
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O3c,resp/CMass)
            _SET_DIAGNOSTIC_(self%id_ledger_resp_O2o,-resp*self%urB1_O2X)
            _SET_DIAGNOSTIC_(self%id_ledger_pexch_N1p,exchange_p)
            _SET_DIAGNOSTIC_(self%id_ledger_pexch_TA,-exchange_p)
            _SET_DIAGNOSTIC_(self%id_ledger_nexch_N4n,exchange_n)
            _SET_DIAGNOSTIC_(self%id_ledger_nexch_TA,exchange_n)
         end if
      _LOOP_END_

      call remineralization(self,_ARGUMENTS_DO_)
   end subroutine do_dom_proc

   subroutine remineralization(self,_ARGUMENTS_DO_)

      class (type_ersem_bacteria_docdyn),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer :: iRP
      real(rk) :: R1pP,R1nP
      real(rk) :: N7fP
      real(rk) :: fR1N1p,fR1NIn
      real(rk) :: RPfP(self%nRP),fRPN7f(self%nRP),n7fsink

      _LOOP_BEGIN_

         ! Mineralisation of DOP to PO4
         _GET_(self%id_R1p,R1pP)
         fR1N1p = self%sR1N1X * R1pP

         ! Mineralisation of DON to NH4
         _GET_(self%id_R1n,R1nP)
         fR1NIn = self%sR1N4X * R1nP

         !..Source equations
         _SET_ODE_(self%id_R1p, - fR1N1p)
         _SET_ODE_(self%id_R1n, - fR1NIn)

         _SET_ODE_(self%id_N1p, + fR1N1p)
         _SET_ODE_(self%id_N4n, + fR1NIn)
         _SET_ODE_(self%id_TA,  - fR1N1p + fR1NIn)   ! Contributions to alkalinity: -1 for phosphate, +1 for ammonium
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_r1min_N1p, + fR1N1p)
            _SET_DIAGNOSTIC_(self%id_ledger_r1min_N4n, + fR1NIn)
            _SET_DIAGNOSTIC_(self%id_ledger_r1min_TA,  - fR1N1p + fR1NIn)
         end if

         !.. set Diagnostics
         _SET_DIAGNOSTIC_(self%id_minn,fR1NIn)
         _SET_DIAGNOSTIC_(self%id_minp,fR1N1p)

         if (use_iron) then
            ! remineralization of particulate iron to Fe
            do iRP=1,self%nRP
               _GET_(self%id_RPf(iRP),RPfP(iRP))
            end do
            fRPN7f=self%sRPr1*RPfP

            ! sink of Fe

            ! This term takes into account the scavenging due to hydroxide precipitation and it is supposed to be
            ! regulated by a threshold concentration (0.6 nM). See Aumont et al., 2003 (GBC) and Vichi et al., 2007 (JMS) for references.
            ! (Luca, 12/08)
            _GET_(self%id_N7f,N7fP)
            n7fsink=self%fsinkX*max(0._rk,N7fP-0.6_rk)

            do iRP=1,self%nRP
               if (fRPn7f(iRP)/=0.0_rk) _SET_ODE_(self%id_RPf(iRP),-fRPn7f(iRP))
            end do
            _SET_ODE_(self%id_N7f,+sum(fRPn7f)-n7fsink)
         end if

      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine remineralization

end module
