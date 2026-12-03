#include "fabm_driver.h"

module ersem_nitrification

   use fabm_types
   use fabm_particle
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
   use benthos_shared_laws, only: nitrification51
! jsasaki 2026-11-14: rev51 END ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics

   use ersem_shared
   use ersem_pelagic_base

   implicit none

   private

   type,extends(type_ersem_pelagic_base),public :: type_ersem_nitrification
      ! Variables
      type (type_state_variable_id) :: id_O2o,id_TA
      type (type_state_variable_id) :: id_N3n,id_N4n,id_O5n
      type (type_dependency_id)     :: id_ETW,id_phx
      type (type_diagnostic_variable_id)     :: id_fN4N3n, id_fN4O5n

      ! Parameters
      real(rk) :: q10
!---> jsasaki 2026-11-12: rev47 fixed common water bimolecular nitrification; legacy default off
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
      logical :: nit51=.false.
      real(rk) :: activity51=1._rk
      type(type_state_variable_id) :: id_extent51
! jsasaki 2026-11-14: rev51 END ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
      logical :: common47=.false.
      real(rk) :: k20_water47=.002_rk
!<--- jsasaki 2026-11-12: rev47 fixed common water bimolecular nitrification; legacy default off
      real(rk) :: sN4N3X,chN3oX,chN4nX, N4O5minX
      integer  :: ISWphx
      logical  :: ISWn2o

      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer :: isw_ledger
      type (type_diagnostic_variable_id) :: id_ledger_n2o_O5n, id_ledger_n2o_N3n
      type (type_diagnostic_variable_id) :: id_ledger_nitrif_N3n, id_ledger_nitrif_N4n, id_ledger_nitrif_TA
      type (type_diagnostic_variable_id) :: id_ledger_nitrif_O2o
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
      class (type_ersem_nitrification),intent(inout),target :: self
      integer,                         intent(in)           :: configunit
!
!EOP
!-----------------------------------------------------------------------
!BOC
!---> jsasaki 2026-11-12: rev47 fixed common water bimolecular nitrification; legacy default off
      call self%get_parameter(self%common47,'common47','1','rev47 common law',default=.false.)
      call self%get_parameter(self%k20_water47,'k20_water47','m3/mmol/d','rev47 water nitrification',default=.002_rk)
!<--- jsasaki 2026-11-12: rev47 fixed common water bimolecular nitrification; legacy default off
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
      call self%get_parameter(self%nit51,'nit51','1','rev51 common activity law',default=.false.)
      call self%get_parameter(self%activity51,'activity51','1','reference catalytic activity',default=1._rk,minimum=0._rk,maximum=20._rk)
      if(self%nit51) call self%register_state_variable(self%id_extent51,'extent51','mmol N/m^3','accepted nitrification extent',initial_value=0._rk)
! jsasaki 2026-11-14: rev51 END ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
      ! Initialize pelagic base model (this also sets the time unit to per day, instead of the default per second)
      call self%initialize_ersem_base(sedimentation=.false.)

      ! Retrieve parameter values
      call self%get_parameter(self%q10,   'q10',  '-',               'Q_10 temperature coefficient')
      call self%get_parameter(self%Tref,  'Tref', 'degrees_Celsius', &
         'reference temperature for Q10 function', default=20.0_rk)
      call self%get_parameter(self%ISWphx,'ISWph','',                'pH impact on nitrification (0: off, 1: on)',minimum=0,maximum=1)
      call self%get_parameter(self%sN4N3X,'sN4N3','1/d',             'specific nitrification rate')
      call self%get_parameter(self%chN3oX,'chN3o','(mmol O_2/m^3)^3','Michaelis-Menten constant for cubic oxygen dependence of nitrification')
      call self%get_parameter(self%ISWn2o,'ISWn2o','',               'activate n2o production', default = .false.)
      if (self%ISWn2o) call self%get_parameter(self%N4O5minX,'N4O5minX','-','minimal fraction of N2O production')
      call self%get_parameter(self%chN4nX,'chN4n','(mmol N/m^3)^3','Michaelis-Menten constant for cubic ammonium dependence of nitrification', default=0.0_rk)

      ! Register diagnostic variables
      call self%register_diagnostic_variable(self%id_fN4N3n,"fN4N3n","mmol N/m^3/d","nitrification rate")
      if (self%ISWn2o) call self%register_diagnostic_variable(self%id_fN4O5n,'fN4O5n','mmol N/m^3/d','N2O production',output=output_time_step_averaged)

      ! Register links to nutrient and oxygen pools.
      call self%register_state_dependency(self%id_N3n,'N3n','mmol N/m^3',  'nitrate')
      call self%register_state_dependency(self%id_N4n,'N4n','mmol N/m^3',  'ammonium')
      call self%register_state_dependency(self%id_O2o,'O2o','mmol O_2/m^3','oxygen')
      if (self%ISWn2o) call self%register_state_dependency(self%id_O5n,'O5n','mmol N/m^3','nitrous oxide')
      call self%register_state_dependency(self%id_TA,standard_variables%alkalinity_expressed_as_mole_equivalent)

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
      call self%get_parameter(self%isw_ledger,'isw_ledger','', &
           'ledger counters: diagnostics of the source terms applied (0: off, 1: on)', &
           default=0,minimum=0,maximum=1)
      if (self%isw_ledger == 1) then
         if (self%ISWn2o) then
            call self%register_diagnostic_variable(self%id_ledger_n2o_O5n,'ledger_n2o_O5n','mmol N/m^3/d', &
                 'ledger: N2O production during nitrification -> nitrous oxide',source=source_do)
            call self%register_diagnostic_variable(self%id_ledger_n2o_N3n,'ledger_n2o_N3n','mmol N/m^3/d', &
                 'ledger: N2O production during nitrification -> nitrate',source=source_do)
         end if
         call self%register_diagnostic_variable(self%id_ledger_nitrif_N3n,'ledger_nitrif_N3n','mmol N/m^3/d', &
              'ledger: nitrification -> nitrate',source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nitrif_N4n,'ledger_nitrif_N4n','mmol N/m^3/d', &
              'ledger: nitrification -> ammonium',source=source_do)
         call self%register_diagnostic_variable(self%id_ledger_nitrif_TA,'ledger_nitrif_TA','mmol/m^3/d', &
              'ledger: nitrification -> total alkalinity',source=source_do)
         if (.not.legacy_ersem_compatibility) &
            call self%register_diagnostic_variable(self%id_ledger_nitrif_O2o,'ledger_nitrif_O2o','mmol O_2/m^3/d', &
                 'ledger: nitrification -> oxygen',source=source_do)
      end if

      ! Register environmental dependencies (temperature, pH)
      call self%register_dependency(self%id_ETW,standard_variables%temperature)
      if (self%ISWphx==1) call self%register_dependency(self%id_phx,standard_variables%ph_reported_on_total_scale)

   end subroutine initialize

   subroutine do(self,_ARGUMENTS_DO_)

      class (type_ersem_nitrification),intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: ETW,phx,O2o,N4n,N4nP
      real(rk) :: etB1,o2state,n4state,Fph,fN4N3n,fN4O5n

      ! Leave spatial loops (if any)
      _LOOP_BEGIN_

         ! Temperature dependence
         _GET_(self%id_ETW,ETW)
         etB1 = max(0.0_rk,self%q10**((ETW-self%Tref)/10._rk) - self%q10**((ETW-32._rk)/3._rk))

         ! Oxygen state for nitrogen species transformation
         _GET_(self%id_O2o,O2o)
         O2o = max(0.0_rk,O2o)
         o2state = O2o**3/(O2o**3 + self%chN3oX) ! half saturation

         ! Ammonium state for nitrogen species transformation
         _GET_WITH_BACKGROUND_(self%id_N4n,N4n)
         ! jsasaki 2026-10-07: unification family D review round 1 #6: with the default chN4n = 0 and N4n = 0 this was 0/0 = NaN;
         ! the factor is exactly 1 for N4n > 0 (x/x), so only the singular state changes
         if (self%chN4nX > 0.0_rk) then
            n4state = N4n**3/(N4n**3 + self%chN4nX) ! half saturation
         else
            n4state = 1.0_rk
         end if

         !..Nitrification..
         _GET_(self%id_N4n,N4nP)
         fN4N3n = self%sN4N3X * N4nP * etB1 * o2state * n4state

         ! Ph influence on nitrification - empirical equation. Use (1) or not (2)
         if (self%ISWphx==1) then
            _GET_(self%id_phx,phx)
            Fph = min(2._rk,max(0._rk,0.6111_rk*phx-3.8889_rk))
            fN4N3n = fN4N3n * Fph
         end if
!---> jsasaki 2026-11-12: rev47 fixed common water bimolecular nitrification; legacy default off
         if(self%common47) fN4N3n=self%k20_water47*2._rk**((ETW-20._rk)/10._rk)*max(N4nP,0._rk)*O2o
!<--- jsasaki 2026-11-12: rev47 fixed common water bimolecular nitrification; legacy default off
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
         if(self%nit51) then
            fN4N3n=nitrification51(ETW,N4nP,O2o,self%activity51)
            _SET_ODE_(self%id_extent51,fN4N3n)
         end if
! jsasaki 2026-11-14: rev51 END ersem/src/nitrification.F90 conservative return/activity/accepted diagnostics
         ! N2O production
         ! A fixed quota of N is assumed to go to N2O during nitrification
         ! Depending on O2 limitation this quota may increase up to 20 time
         ! (Cadispoti, 2010). Note that N2O is given as mmol of N m-3 (i.e. 1/2
         ! mmole N2O m-2)!  (Luca, July 2016)

         if (self%ISWn2o) then
          fN4O5n=self%N4O5minX*fN4N3n*min(20._rk,(1._rk/o2state))
         _SET_ODE_(self%id_O5n,fN4O5n)
         _SET_ODE_(self%id_N3n, -fN4O5n)
         _SET_DIAGNOSTIC_(self%id_fN4O5n,fN4O5n)
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_n2o_O5n,fN4O5n)
            _SET_DIAGNOSTIC_(self%id_ledger_n2o_N3n, -fN4O5n)
         end if
         end if

         _SET_ODE_(self%id_N3n, + fN4N3n)
         _SET_ODE_(self%id_N4n, - fN4N3n)
         _SET_ODE_(self%id_TA, -2*fN4N3n)  ! Alkalinity contributions: +1 for NH4, -1 for nitrate
         if (self%isw_ledger == 1) then
            _SET_DIAGNOSTIC_(self%id_ledger_nitrif_N3n, + fN4N3n)
            _SET_DIAGNOSTIC_(self%id_ledger_nitrif_N4n, - fN4N3n)
            _SET_DIAGNOSTIC_(self%id_ledger_nitrif_TA, -2*fN4N3n)
         end if

         ! Legacy ERSEM did not account for oxygen removal by nitrification
         if (.not.legacy_ersem_compatibility) _SET_ODE_(self%id_O2o,-2*fN4N3n)
         if (self%isw_ledger == 1) then
            if (.not.legacy_ersem_compatibility) _SET_DIAGNOSTIC_(self%id_ledger_nitrif_O2o,-2*fN4N3n)
         end if

         _SET_DIAGNOSTIC_(self%id_fN4N3n,fN4N3n)

      ! Leave spatial loops (if any)
      _LOOP_END_

   end subroutine do

end module
