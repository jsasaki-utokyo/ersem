#include "fabm_driver.h"

! Particulate G-classes (organic_classes_unified_design.md sections 2, 3 and 5).
! Only pelagic_base owns inventory and sinks. The router partitions new sources,
! and one hydrolysis instance per class transfers existing inventory to DOM.
module ersem_pom_gclass
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use fabm_types
   use fabm_particle
   use organic_kernel, only: ok_theta
   implicit none
   private

   character, parameter :: element(4) = ['c','n','p','s']
   character(11), parameter :: units(4) = [character(11) :: &
      'mg C/m^3', 'mmol N/m^3', 'mmol P/m^3', 'mmol Si/m^3']
   character(2), parameter :: label(4) = ['G1','G2','G3','G4']

   type, extends(type_particle_model), public :: type_ersem_pom_hydrolysis
      type(type_state_variable_id) :: id_rp(3), id_l(3), id_r(3)
      type(type_state_variable_id) :: id_rps, id_n5s
      type(type_dependency_id) :: id_temp
      type(type_diagnostic_variable_id) :: id_rate
      real(rk) :: k20, q10, b, k_dis_si, q10_si, tref_si, si_sat
      integer :: n_refractory
      logical :: si_separate
   contains
      procedure :: initialize => hydrolysis_initialize
      procedure :: after_coupling => hydrolysis_check
      procedure :: do => hydrolysis_do
   end type

   type, extends(type_particle_model), public :: type_ersem_pom_router
      type(type_diagnostic_variable_id) :: id_collector(4)
      type(type_dependency_id) :: id_sms(4)
      type(type_state_variable_id) :: id_target(4,4)
      real(rk) :: fraction(4)
      integer :: nelem
   contains
      procedure :: initialize => router_initialize
      procedure :: after_coupling => router_check
      procedure :: do => router_do
   end type

contains

   subroutine hydrolysis_initialize(self, configunit)
      class(type_ersem_pom_hydrolysis), intent(inout), target :: self
      integer, intent(in) :: configunit
      ! MUSE_GCLASS defaults (muse/docs/gclass_bed.md). G4 is inert.
      real(rk), parameter :: k(4) = [0.066_rk, 0.0018_rk, 6.3e-5_rk, 0._rk]
      real(rk), parameter :: q(4) = [2.6_rk, 4._rk, 3._rk, 1._rk]
      integer :: i, g, isw_dom_cnp
      real(rk) :: k_oxidation

      self%dt = 86400._rk
      call self%get_parameter(g, 'gclass', '', 'particle class', minimum=1, maximum=4)
      if (g < 1 .or. g > 4) then
         ! PyFABM records errors and can still call after_coupling. Finish registration.
         call self%fatal_error('initialize', 'gclass must be 1..4')
         g = 1
      end if
      call self%get_parameter(self%k20, 'k20', '1/d', 'hydrolysis at 20 C', default=k(g))
      call self%get_parameter(self%q10, 'q10', '', 'hydrolysis Q10', default=q(g))
      call self%get_parameter(self%b, 'b', '', 'fraction hydrolysed to R3', default=0._rk)
      call self%get_parameter(k_oxidation, 'k_oxidation', '1/d', &
         'direct oxidation (must be zero)', default=0._rk)
      if (k_oxidation /= 0._rk) &
         call self%fatal_error('initialize', 'direct oxidation is forbidden')
      if (.not. ieee_is_finite(self%k20) .or. self%k20 < 0._rk) &
         call self%fatal_error('initialize', 'k20 must be finite and nonnegative')
      if (g == 4 .and. self%k20 /= 0._rk) &
         call self%fatal_error('initialize', 'G4 must be inert')
      if (.not. ieee_is_finite(self%q10) .or. self%q10 <= 0._rk) &
         call self%fatal_error('initialize', 'q10 must be finite and positive')
      if (.not. (self%b >= 0._rk .and. self%b <= 1._rk)) &
         call self%fatal_error('initialize', 'b must be in [0,1]')

      call self%get_parameter(isw_dom_cnp, 'isw_dom_cnp', '', 'explicit R3 N and P', &
         default=0, minimum=0, maximum=1)
      self%n_refractory = merge(3, 1, isw_dom_cnp == 1)
      do i = 1, 3
         call self%register_state_dependency(self%id_rp(i), 'RP'//element(i), &
            trim(units(i)), 'particulate donor')
         call self%request_coupling_to_model(self%id_rp(i), 'RP', element(i))
         call self%register_state_dependency(self%id_l(i), 'R1'//element(i), &
            trim(units(i)), 'labile DOM')
         call self%request_coupling_to_model(self%id_l(i), 'R1', element(i))
         if (i > self%n_refractory) cycle
         call self%register_state_dependency(self%id_r(i), 'R3'//element(i), &
            trim(units(i)), 'refractory DOM')
         call self%request_coupling_to_model(self%id_r(i), 'R3', element(i))
      end do
      call self%register_dependency(self%id_temp, standard_variables%temperature)
      call self%register_diagnostic_variable(self%id_rate, 'rate', 'mg C/m^3/d', &
         'particulate carbon hydrolysed', output=output_time_step_averaged)

      ! As in pom_decay, Si follows organic loss unless separate kinetics are selected.
      call self%get_parameter(self%si_separate, 'si_separate', '', &
         'independent opal dissolution', default=.false.)
      call self%register_state_dependency(self%id_rps, 'RPs', trim(units(4)), &
         'particulate opal', required=self%si_separate)
      call self%register_state_dependency(self%id_n5s, 'N5s', trim(units(4)), &
         'dissolved silicate', required=self%si_separate)
      if (self%si_separate) then
         call self%get_parameter(self%k_dis_si, 'k_dis_si', '1/d', &
            'opal dissolution at Tref_si', default=0._rk)
         call self%get_parameter(self%q10_si, 'q10_si', '', 'opal Q10', default=2._rk)
         call self%get_parameter(self%tref_si, 'Tref_si', 'degrees_Celsius', &
            'opal reference temperature', default=20._rk)
         call self%get_parameter(self%si_sat, 'si_sat', trim(units(4)), &
            'saturation concentration (<=0 disables inhibition)', default=0._rk)
         if (.not. all(ieee_is_finite([self%k_dis_si,self%q10_si,self%tref_si,self%si_sat])) &
             .or. self%k_dis_si < 0._rk .or. self%q10_si <= 0._rk) &
            call self%fatal_error('initialize', 'invalid opal kinetics')
      end if
   end subroutine

   subroutine hydrolysis_check(self)
      class(type_ersem_pom_hydrolysis), intent(inout) :: self
      integer :: i

      do i = 1, 3
         if (i <= self%n_refractory) then
            call check_pools(self, [self%id_rp(i), self%id_l(i), self%id_r(i)])
         else
            call check_pools(self, [self%id_rp(i), self%id_l(i)])
         end if
      end do
      if (self%id_rps%link%target%presence == presence_internal) &
         call check_pools(self, [self%id_rps, self%id_n5s])
   end subroutine

   subroutine hydrolysis_do(self, _ARGUMENTS_DO_)
      class(type_ersem_pom_hydrolysis), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_
      real(rk) :: t, k, stock, loss, refractory, si
      integer :: i

      _LOOP_BEGIN_
         _GET_(self%id_temp, t)
         k = self%k20 * ok_theta(t, self%q10)
         ! Each element has its own stock, including nutrient-only residues.
         do i = 1, 3
            _GET_(self%id_rp(i), stock)
            loss = k * max(0._rk, stock)
            _SET_ODE_(self%id_rp(i), -loss)
            refractory = 0._rk
            if (i <= self%n_refractory) then
               refractory = self%b * loss
               _SET_ODE_(self%id_r(i), refractory)
            end if
            _SET_ODE_(self%id_l(i), loss - refractory)
            if (i == 1) _SET_DIAGNOSTIC_(self%id_rate, loss)
         end do
         if (_AVAILABLE_(self%id_rps)) then
            _GET_(self%id_rps, stock)
            if (self%si_separate) then
               k = self%k_dis_si * ok_theta(t, self%q10_si, self%tref_si)
               if (self%si_sat > 0._rk) then
                  _GET_(self%id_n5s, si)
                  k = k * max(0._rk, 1._rk - si/self%si_sat)
               end if
            end if
            loss = k * max(0._rk, stock)
            _SET_ODE_(self%id_rps, -loss)
            _SET_ODE_(self%id_n5s, loss)
         end if
      _LOOP_END_
   end subroutine

   subroutine router_initialize(self, configunit)
      class(type_ersem_pom_router), intent(inout), target :: self
      integer, intent(in) :: configunit
      real(rk), parameter :: phyto(4) = [0.65_rk, 0.20_rk, 0.10_rk, 0.05_rk]
      character(10) :: composition
      integer :: i, g

      call self%get_parameter(composition, 'composition', '', 'cnp or cnps', default='cnp')
      if (composition /= 'cnp' .and. composition /= 'cnps') &
         call self%fatal_error('initialize', 'router composition must be cnp or cnps')
      self%nelem = merge(4, 3, composition == 'cnps')
      do g = 1, 4
         call self%get_parameter(self%fraction(g), 'f_'//label(g), '', &
            'input share to '//label(g), default=phyto(g))
      end do
      if (.not. all(self%fraction >= 0._rk .and. self%fraction <= 1._rk) .or. &
          abs(sum(self%fraction)-1._rk) > 8*epsilon(1._rk)) &
         call self%fatal_error('initialize', 'input fractions must be in [0,1] and sum to 1')

      ! FABM collects the writers' interior tendencies in X_sms_tot (per second).
      ! Use constant zero for X itself so there is no reservoir or scheduling cycle.
      self%dt = 1._rk
      do i = 1, self%nelem
         call self%register_diagnostic_variable(self%id_collector(i), element(i), &
            trim(units(i)), 'particulate source collector', act_as_state_variable=.true., &
            source=source_constant, missing_value=0._rk, output=output_none)
         call self%register_dependency(self%id_sms(i), 'input_'//element(i), &
            trim(units(i))//'/s', 'total particulate source')
         call self%request_coupling(self%id_sms(i), element(i)//'_sms_tot')
         do g = 1, 4
            call self%register_state_dependency(self%id_target(g,i), label(g)//element(i), &
               trim(units(i)), 'particulate receiver')
            call self%request_coupling_to_model(self%id_target(g,i), label(g), element(i))
         end do
      end do
   end subroutine

   subroutine router_check(self)
      class(type_ersem_pom_router), intent(inout) :: self
      integer :: i

      do i = 1, self%nelem
         call check_pools(self, self%id_target(:,i))
      end do
   end subroutine

   ! A collector is a valid destination for a producer, but cannot hold a
   ! hydrolysis donor or product. Also reject aliases within each transfer.
   subroutine check_pools(self, pools)
      class(type_base_model), intent(inout) :: self
      type(type_state_variable_id), intent(in) :: pools(:)
      integer :: i, j

      do i = 1, size(pools)
         if (pools(i)%link%target%source /= source_state .or. &
             pools(i)%link%target%presence /= presence_internal) &
            call self%fatal_error('after_coupling', &
               trim(pools(i)%link%name)//' requires a prognostic state')
         do j = 1, i-1
            if (associated(pools(i)%link%target, pools(j)%link%target)) &
               call self%fatal_error('after_coupling', 'duplicate pool in particulate transfer')
         end do
      end do
   end subroutine

   subroutine router_do(self, _ARGUMENTS_DO_)
      class(type_ersem_pom_router), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_
      real(rk) :: sms
      integer :: i, g

      _LOOP_BEGIN_
         do i = 1, self%nelem
            _GET_(self%id_sms(i), sms)
            do g = 1, 4
               _SET_ODE_(self%id_target(g,i), self%fraction(g)*sms)
            end do
         end do
      _LOOP_END_
   end subroutine
end module ersem_pom_gclass
