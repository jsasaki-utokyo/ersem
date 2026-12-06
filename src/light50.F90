! jsasaki 2026-11-13: rev50 BEGIN isolated corrected module; exact legacy body remains separately compiled
#include "fabm_driver.h"

module ersem_light50

! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
   use light_endpoint50
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
   use fabm_types
!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
   use ersem_shared, only: rev49_phototroph_extinction
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch

   implicit none

   private

   type,extends(type_base_model),public :: type_ersem_light50
      ! Identifiers for diagnostic variables
      type (type_diagnostic_variable_id)   :: id_EIR, id_parEIR, id_xEPS
      type (type_horizontal_diagnostic_variable_id) :: id_parEIR_bot   ! jsasaki 2026-10-11: Stage Z bed light: PAR at the bottom of the column
      type (type_dependency_id)            :: id_dz, id_xEPSp, id_ESS
      type (type_horizontal_dependency_id) :: id_I_0

!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
      logical :: closure49=.false.
      real(rk) :: closure49_absorption=0._rk,closure49_incident=0._rk,closure49_total=0._rk
      type(type_dependency_id) :: id_phy49
      type(type_diagnostic_variable_id) :: id_budget49,id_abs49,id_input49,id_bg49,id_pel49,id_bed49,id_res49,id_unused49
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light50.F90 conservative return/activity/accepted diagnostics
      logical :: receipts51=.false.
      type(type_state_variable_id) :: id_q051,id_pel51,id_bg51,id_abs51,id_return51 ! jsasaki 2026-11-14: rev51 fix1 accepted return integral
! jsasaki 2026-11-14: rev51 END ersem/src/light50.F90 conservative return/activity/accepted diagnostics
      ! Parameters
      real(rk) :: EPSESSX,EPS0X,pEIR_eowX,EPS_totalX   ! jsasaki 2026-10-11: EPS_totalX added (Stage Z)
   contains
!     Model procedures
      procedure :: initialize
      procedure :: get_light
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light50.F90 conservative return/activity/accepted diagnostics
      procedure :: do
! jsasaki 2026-11-14: rev51 END ersem/src/light50.F90 conservative return/activity/accepted diagnostics
   end type type_ersem_light50

contains

   subroutine initialize(self,configunit)
!
! !DESCRIPTION:
!
! !INPUT PARAMETERS:
      class (type_ersem_light50),intent(inout),target :: self
      integer,                     intent(in)           :: configunit
!
! !REVISION HISTORY:
!
! !LOCAL VARIABLES:
!EOP
!-----------------------------------------------------------------------
!BOC
! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light50.F90 conservative return/activity/accepted diagnostics
      call self%get_parameter(self%receipts51,'receipts51','1','rev51 accepted water photon integrals',default=.false.)
      if(self%receipts51) then
         call self%register_state_variable(self%id_q051,'accepted_input51','J/m^3','accepted source photons energy',initial_value=0._rk)
         call self%register_state_variable(self%id_pel51,'accepted_pel51','J/m^3','accepted algal photons energy',initial_value=0._rk)
         call self%register_state_variable(self%id_bg51,'accepted_bg51','J/m^3','accepted background photons energy',initial_value=0._rk)
         call self%register_state_variable(self%id_return51,'accepted_return51','J/m^3','accepted returned segment energy',initial_value=0._rk) ! jsasaki 2026-11-14: rev51 fix1 float64 return receipt
         call self%register_state_variable(self%id_abs51,'accepted_abs51','J/m^3','accepted water photons energy',initial_value=0._rk)
      end if
! jsasaki 2026-11-14: rev51 END ersem/src/light50.F90 conservative return/activity/accepted diagnostics
      call endpoint50_init()
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
      call self%get_parameter(self%EPS0X,    'EPS0r',   '1/m',   'background shortwave attenuation', default=4.E-2_rk)
      call self%get_parameter(self%EPSESSX,  'EPSESS',  'm^2/mg','specific shortwave attenuation of silt', default=4.E-5_rk)
      call self%get_parameter(self%pEIR_eowX,'pEIR_eow','-',     'photosynthetically active fraction of shortwave radiation', default=.5_rk)

      ! jsasaki 2026-10-11: Stage Z: prescribed TOTAL PAR attenuation (measured Kd); < 0 = off (the particulate + silt + background sum, bit-identical)
      call self%get_parameter(self%EPS_totalX,'EPS_total','1/m','prescribed total attenuation replacing background + particulate + silt terms (< 0: off)', default=-1._rk)
      ! jsasaki 2026-10-11: Stage Z review r2 #107: zero optical thickness makes the layer-mean light 0/0; accept the off value (< 0) or a positive attenuation only
      if (self%EPS_totalX /= self%EPS_totalX) call self%fatal_error('initialize','EPS_total must be finite')      ! jsasaki 2026-10-11: Stage Z review r5 #401 (NaN compares false)
      if (self%EPS_totalX >= 0._rk .and. self%EPS_totalX < 1.e-6_rk) call self%fatal_error('initialize','EPS_total must be negative (off) or >= 1e-6 1/m')

!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
      call self%get_parameter(self%closure49,'closure49','-','rev49 photon allocation',default=.false.)
      if(self%closure49) then
         call self%get_parameter(self%closure49_absorption,'closure49_absorption','1/m','derived geometry absorption per water volume')
         call self%get_parameter(self%closure49_incident,'closure49_incident','1/m','derived illuminated patch area per volume')
         call self%get_parameter(self%closure49_total,'closure49_total','1/m','derived water-surface area per volume')
         call self%register_diagnostic_variable(self%id_abs49,'water_abs49','W/m^3','assigned water absorption',source=source_do_column)
         call self%register_diagnostic_variable(self%id_input49,'water_input49','W/m^3','surface photon input upper bound',source=source_do_column)
         call self%register_diagnostic_variable(self%id_bg49,'water_background49','W/m^3','nonbiological water absorption',source=source_do_column)
         call self%register_diagnostic_variable(self%id_pel49,'water_pelagic49','W/m^3','shared pelagic photon assignment',source=source_do_column)
         call self%register_diagnostic_variable(self%id_bed49,'water_to_bed49','W/m^3','light remaining for registered patches',source=source_do_column)
         call self%register_diagnostic_variable(self%id_unused49,'water_unused49','W/m^3','unassigned surface input',source=source_do_column)
         call self%register_diagnostic_variable(self%id_res49,'water_residual49','W/m^3','native photon balance residual',source=source_do_column)
         call self%register_dependency(self%id_phy49,rev49_phototroph_extinction)
         call self%register_diagnostic_variable(self%id_budget49,'budget49','W/m^2', &
            'absorbed water PAR divided by layer depth and extinction', &
            standard_variable=type_bulk_standard_variable(name='rev49_water_photon_budget'),source=source_do_column)
      end if
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
      ! Register diagnostic variables
      call self%register_diagnostic_variable(self%id_EIR,'EIR','W/m^2','shortwave radiation', &
              standard_variable=standard_variables%downwelling_shortwave_flux,source=source_do_column)
      call self%register_diagnostic_variable(self%id_parEIR,'parEIR','W/m^2','photosynthetically active radiation', &
              standard_variable=standard_variables%downwelling_photosynthetic_radiative_flux,source=source_do_column)
      call self%register_diagnostic_variable(self%id_xEPS,'xEPS','1/m','attenuation coefficient of shortwave flux', &
              source=source_do_column)

      ! jsasaki 2026-10-11: Stage Z: PAR at the bottom of the column, for the bed light consumers (isw_par_bot = 1); an own standard variable, no yaml coupling needed
      call self%register_diagnostic_variable(self%id_parEIR_bot,'parEIR_bot','W/m^2','photosynthetically active radiation at the bottom of the column', &
              standard_variable=type_horizontal_standard_variable(name='ersem_bottom_downwelling_photosynthetic_radiative_flux'), &
              domain=domain_horizontal,source=source_do_column)

      ! Register environmental dependencies (temperature, shortwave radiation)
      call self%register_dependency(self%id_I_0,standard_variables%surface_downwelling_shortwave_flux)
      call self%register_dependency(self%id_dz, standard_variables%cell_thickness)
      call self%register_dependency(self%id_xEPSp,standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux)
      call self%register_dependency(self%id_ESS, type_bulk_standard_variable(name='mass_concentration_of_silt'))
   end subroutine

! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light50.F90 conservative return/activity/accepted diagnostics
   subroutine do(self,_ARGUMENTS_DO_)
      class(type_ersem_light50),intent(in)::self
      _DECLARE_ARGUMENTS_DO_
      real(rk)::q,a,p,phy,dz,source
      if (allocate_photons54 .and. .not.self%receipts51) & ! jsasaki 2026-12-06: require the water energy operands for the common closure.
         call self%fatal_error('do','refit C photons require receipts51')
      if(.not.self%receipts51) return
      _LOOP_BEGIN_
         _GET_HORIZONTAL_(self%id_I_0,source)
         _GET_(self%id_dz,dz)
         _GET_(self%id_phy49,phy)
         q=max(source,0._rk)*self%pEIR_eowX*S50/A050/dz
         a=q*removed50;p=a*phy/max(.65_rk,phy)
         if (allocate_photons54) then
            q = photon54_now(q54)/dz
            a = photon54_now(water54)/dz
            p = a*phy/max(.65_rk,phy)
            _SET_ODE_(self%id_return51,photon54_now(returned54)/dz)
         else
            _SET_ODE_(self%id_return51,q*recycled51) ! jsasaki 2026-12-06: keep the original return integral in the off path.
         end if
         _SET_ODE_(self%id_q051,q)
         _SET_ODE_(self%id_abs51,a)
         _SET_ODE_(self%id_pel51,p)
         _SET_ODE_(self%id_bg51,a-p)
      _LOOP_END_
   end subroutine
! jsasaki 2026-11-14: rev51 END ersem/src/light50.F90 conservative return/activity/accepted diagnostics
   subroutine get_light(self,_ARGUMENTS_VERTICAL_)
      class (type_ersem_light50),intent(in) :: self
      _DECLARE_ARGUMENTS_VERTICAL_

!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
      real(rk) :: buffer,dz,xEPS,xtnc,EIR,ESS,phy49,budget49,abs49,input49,bg49,pel49,bed49,res49,unused49
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch

      _GET_HORIZONTAL_(self%id_I_0,buffer)

      if (allocate_photons54 .and. (.not.self%closure49 .or. self%pEIR_eowX /= 1._rk)) &
         call self%fatal_error('get_light','refit C photons require closure49 and pEIR_eow=1')
      if (buffer.lt.0._rk) buffer=0._rk

      _VERTICAL_LOOP_BEGIN_
         _GET_(self%id_dz,dz)     ! Layer height (m)
         _GET_(self%id_xEPSp,xEPS) ! Extinction coefficient of shortwave radiation, due to particulate organic material (m-1)
         _GET_(self%id_ESS,ESS)   ! Suspended silt
         xEPS = xEPS + self%EPS0X + self%EPSESSX*ESS
         ! jsasaki 2026-10-11: Stage Z: the prescribed total attenuation replaces the sum
         if (self%EPS_totalX >= 0._rk) xEPS = self%EPS_totalX
!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
         if(self%closure49) then
            _GET_(self%id_phy49,phy49)
! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
            if(lightbudget50) then
               xEPS=.65_rk
               ! jsasaki 2026-12-06: refit C off gate 144280: keep the original two statements adjacent in the off
               ! path; a statement between them changed the last bit of budget49 under ifx -O3 in lit closures.
               if (allocate_photons54) then
                  abs49=photon54_now(water54)/dz
                  budget49=abs49/max(xEPS,phy49)
               else
                  abs49=buffer*self%pEIR_eowX*S50/A050/dz*removed50
                  budget49=abs49/max(xEPS,phy49)
               end if
            else
               budget49=buffer*self%pEIR_eowX*self%closure49_absorption/max(xEPS,phy49)
            end if
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
            _SET_DIAGNOSTIC_(self%id_budget49,budget49)
            input49=buffer*self%pEIR_eowX*self%closure49_total
            abs49=buffer*self%pEIR_eowX*self%closure49_absorption
            pel49=abs49*phy49/max(xEPS,phy49);bg49=abs49-pel49
            bed49=buffer*self%pEIR_eowX*(self%closure49_incident-self%closure49_absorption)
            unused49=buffer*self%pEIR_eowX*(self%closure49_total-self%closure49_incident)
! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
            if(lightbudget50) then
               input49=buffer*self%pEIR_eowX*S50/A050/dz
               abs49=input49*removed50
               pel49=abs49*phy49/max(xEPS,phy49);bg49=abs49-pel49
               bed49=input49*(transmitted50(2)*footprint50(1)+transmitted50(3)*footprint50(2))
               unused49=input49*transmitted50(5)-bed49
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light50.F90 conservative return/activity/accepted diagnostics
               if(return51>0._rk) unused49=input49-abs49-bed49
! jsasaki 2026-11-14: rev51 END ersem/src/light50.F90 conservative return/activity/accepted diagnostics
            end if
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
            if (allocate_photons54) then
               input49=photon54_now(q54)/dz
               abs49=photon54_now(water54)/dz
               pel49=abs49*phy49/max(.65_rk,phy49); bg49=abs49-pel49
               bed49=dot_product(photon54_weight,photon54_now(bed54_first:bed54_last))/dz
               unused49=(photon54_now(wall_abs54)+photon54_now(escape54))/dz
            end if
            res49=input49-pel49-bg49-bed49-unused49
            if(min(abs49,pel49,bg49,bed49,unused49)<-1e-12_rk.or. &
               abs(res49)>1e-10_rk*max(1._rk,input49)) call self%fatal_error('get_light','rev49 native photon ledger')
            _SET_DIAGNOSTIC_(self%id_abs49,abs49)
            _SET_DIAGNOSTIC_(self%id_input49,input49)
            _SET_DIAGNOSTIC_(self%id_bg49,bg49)
            _SET_DIAGNOSTIC_(self%id_pel49,pel49)
            _SET_DIAGNOSTIC_(self%id_bed49,bed49)
            _SET_DIAGNOSTIC_(self%id_unused49,unused49)
            _SET_DIAGNOSTIC_(self%id_res49,res49)

         end if
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
         xtnc = xEPS*dz
         EIR = buffer/xtnc*(1.0_rk-exp(-xtnc))  ! Note: this computes the vertical average, not the value at the layer centre.
! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
! jsasaki 2026-11-13: rev50 BEGIN water mean irradiance uses the single physical K; pelagic sharing remains capped separately
         if(lightbudget50) EIR=abs49/(.65_rk*max(self%pEIR_eowX,1e-30_rk))
! jsasaki 2026-11-13: rev50 END water mean irradiance uses the single physical K; pelagic sharing remains capped separately
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
         buffer = buffer*exp(-xtnc)
         _SET_DIAGNOSTIC_(self%id_EIR,EIR)                     ! Local shortwave radiation
         _SET_DIAGNOSTIC_(self%id_parEIR,EIR*self%pEIR_eowX)   ! Local photosynthetically active radiation
         _SET_DIAGNOSTIC_(self%id_xEPS,xEPS)                   ! Vertical attenuation of shortwave radiation
      _VERTICAL_LOOP_END_

      ! jsasaki 2026-10-11: Stage Z: the flux left after the last layer is the bottom flux
      _SET_HORIZONTAL_DIAGNOSTIC_(self%id_parEIR_bot,buffer*self%pEIR_eowX)

   end subroutine get_light

end module

! jsasaki 2026-11-13: rev50 END isolated corrected module
