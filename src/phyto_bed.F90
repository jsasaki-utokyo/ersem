#include "fabm_driver.h"

!---> jsasaki 2026-12-12: live phytoplankton on the bed (TB-FVCOM box-ersem docs/spring_t57.md 18.11; owner approval
! 2026-12-12). One instance per sinking phytoplankton type P: P deposits into this pool (P's deposition_target1, with
! ndeposition 1), which keeps P's identity on the bed. Two fates:
!   1. death (dark loss of settled vegetative cells) at m_b(T) = m_b q10^((T - Tref)/10) (d-1). The dead matter goes to
!      the death targets with fractions qx<e><k> (k >= 2; target 1 takes the rest), the same split P's deposition used
!      before (Q6, Q1, Q7), so a pool that dies at once reproduces the old deposition.
!      Basis of m_b: dark survival of Skeletonema in head-of-bay Tokyo Bay surface sediment, 58.8 % left after 30 d at
!      in-situ temperature (Liu et al. 2025, Plankton Benthos Res 20:17-28, Fig. 6): 0.018 d-1; range 0.007-0.05 d-1.
!   2. resuspension back into P (coupling key 'phyto'; c, n, p, s, f; chlorophyll at P's current Chl:C in the bottom cell, or chl_c when P is
!      absent there) at the specific rate fac = min(max_rel, er E) (d-1), with E the relative excess bed stress:
!        isw_res = 0: no resuspension;
!        isw_res = 1: E = max(0, tau/tau_ce - 1), tau the bottom stress (standard variable bottom_stress; 3-D hosts);
!        isw_res = 2: E = X/tau_ce, X a precomputed excess stress max(tau - tau_ce, 0) averaged by the host (Pa; the
!                     horizontal standard variable box_bed_stress_excess, e.g. the box driver's bed_excess_file).
!      The law is ERSEM's benthic_base resuspension (er, the 4 d-1 cap) with a fluff threshold tau_ce.
! No growth on the bed (dark at the head of Tokyo Bay: bottom PAR < 1 umol m-2 s-1, Liu et al. 2025).
module ersem_phyto_bed

   use fabm_types
   use fabm_particle
   use ersem_shared
   use ersem_benthic_base

   implicit none

   private

   type, extends(type_ersem_benthic_base), public :: type_ersem_phyto_bed
      ! death targets
      type (type_model_id), allocatable :: id_target(:)
      type (type_bottom_state_variable_id), allocatable :: id_tc(:), id_tn(:), id_tp(:), id_ts(:), id_tf(:)
      type (type_horizontal_diagnostic_variable_id), allocatable :: id_dc(:), id_dn(:), id_dp(:), id_ds(:), id_df(:)
      real(rk), allocatable :: qxc(:), qxn(:), qxp(:), qxs(:), qxf(:)
      integer :: ntarget
      real(rk) :: m_b, q10_b, Tref_b
      ! resuspension into the phytoplankton type
      type (type_model_id) :: id_ptype
      type (type_state_variable_id) :: id_Pc, id_Pn, id_Pp, id_Ps, id_Pf, id_Pchl
      type (type_horizontal_dependency_id) :: id_tau, id_exc
      type (type_dependency_id) :: id_T
      type (type_horizontal_diagnostic_variable_id) :: id_resc, id_deathc
      integer :: isw_res
      real(rk) :: er_b, tau_ce_b, max_rel_b, chl_c
      logical :: has_n, has_p, has_s, has_f
   contains
      procedure :: initialize
      procedure :: do_bottom
   end type

contains

   subroutine initialize(self, configunit)
      class (type_ersem_phyto_bed), intent(inout), target :: self
      integer,                      intent(in)            :: configunit

      character(len=10) :: composition
      character(len=16) :: num
      integer :: k

      call self%initialize_ersem_benthic_base()
      call self%get_parameter(composition, 'composition', '', 'elemental composition (as the phytoplankton type, without chl)')
      call self%add_constituent('c', 0.0_rk)
      self%has_n = index(composition, 'n') /= 0
      self%has_p = index(composition, 'p') /= 0
      self%has_s = index(composition, 's') /= 0
      self%has_f = index(composition, 'f') /= 0 .and. use_iron
      if (self%has_n) call self%add_constituent('n', 0.0_rk)
      if (self%has_p) call self%add_constituent('p', 0.0_rk)
      if (self%has_s) call self%add_constituent('s', 0.0_rk)
      if (self%has_f) call self%add_constituent('f', 0.0_rk)

      call self%get_parameter(self%m_b, 'm_b', '1/d', 'death rate of the settled cells at Tref', default=0.018_rk, minimum=0.0_rk)
      call self%get_parameter(self%q10_b, 'q10', '-', 'Q10 of the death rate', default=2.0_rk, minimum=1.0_rk)
      call self%get_parameter(self%Tref_b, 'Tref', 'degrees_Celsius', 'reference temperature of the death rate', default=15.0_rk)
      call self%register_dependency(self%id_T, standard_variables%temperature)

      call self%get_parameter(self%ntarget, 'ntarget', '', 'number of death targets', default=1, minimum=1)
      allocate(self%qxc(self%ntarget), self%qxn(self%ntarget), self%qxp(self%ntarget), self%qxs(self%ntarget), &
               self%qxf(self%ntarget))
      self%qxc = 0.0_rk; self%qxn = 0.0_rk; self%qxp = 0.0_rk; self%qxs = 0.0_rk; self%qxf = 0.0_rk
      do k = 2, self%ntarget
         write (num, '(i0)') k
         call self%get_parameter(self%qxc(k), 'qxc'//trim(num), '-', 'fraction of dead carbon into target '//trim(num), default=0.0_rk)
         if (self%has_n) call self%get_parameter(self%qxn(k), 'qxn'//trim(num), '-', 'fraction of dead nitrogen into target '//trim(num), default=0.0_rk)
         if (self%has_p) call self%get_parameter(self%qxp(k), 'qxp'//trim(num), '-', 'fraction of dead phosphorus into target '//trim(num), default=0.0_rk)
         if (self%has_s) call self%get_parameter(self%qxs(k), 'qxs'//trim(num), '-', 'fraction of dead silicate into target '//trim(num), default=0.0_rk)
         if (self%has_f) call self%get_parameter(self%qxf(k), 'qxf'//trim(num), '-', 'fraction of dead iron into target '//trim(num), default=0.0_rk)
      end do
      self%qxc(1) = 1.0_rk - sum(self%qxc(2:)); self%qxn(1) = 1.0_rk - sum(self%qxn(2:))
      self%qxp(1) = 1.0_rk - sum(self%qxp(2:)); self%qxs(1) = 1.0_rk - sum(self%qxs(2:))
      self%qxf(1) = 1.0_rk - sum(self%qxf(2:))
      if (any(self%qxc < 0.0_rk) .or. any(self%qxn < 0.0_rk) .or. any(self%qxp < 0.0_rk) .or. any(self%qxs < 0.0_rk) &
          .or. any(self%qxf < 0.0_rk)) call self%fatal_error('initialize', 'death fractions must lie in [0, 1] and sum to <= 1')

      allocate(self%id_target(self%ntarget), self%id_tc(self%ntarget), self%id_tn(self%ntarget), self%id_tp(self%ntarget), &
               self%id_ts(self%ntarget), self%id_tf(self%ntarget))
      allocate(self%id_dc(self%ntarget), self%id_dn(self%ntarget), self%id_dp(self%ntarget), self%id_ds(self%ntarget), &
               self%id_df(self%ntarget))
      do k = 1, self%ntarget
         write (num, '(i0)') k
         call self%register_model_dependency(self%id_target(k), 'death_target'//trim(num))
         call add_target(self%id_tc(k), self%id_dc(k), self%qxc(k), 'c', 'mg C', .true.)
         call add_target(self%id_tn(k), self%id_dn(k), self%qxn(k), 'n', 'mmol N', self%has_n)
         call add_target(self%id_tp(k), self%id_dp(k), self%qxp(k), 'p', 'mmol P', self%has_p)
         call add_target(self%id_ts(k), self%id_ds(k), self%qxs(k), 's', 'mmol Si', self%has_s)
         call add_target(self%id_tf(k), self%id_df(k), self%qxf(k), 'f', 'umol Fe', self%has_f)
      end do
      call self%register_diagnostic_variable(self%id_deathc, 'death_c', 'mg C/m^2/d', 'death of the settled cells, carbon', &
         source=source_do_bottom)

      call self%get_parameter(self%isw_res, 'isw_res', '', &
         'resuspension (0: off, 1: from bottom_stress, 2: from the precomputed excess box_bed_stress_excess)', &
         default=0, minimum=0, maximum=2)
      if (self%isw_res > 0) then
         call self%get_parameter(self%er_b, 'er', '1/d', 'resuspension rate per unit relative excess stress', default=1.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%tau_ce_b, 'tau_ce', 'Pa', 'critical bed stress of the settled cells (fluff)', default=0.05_rk, minimum=1.0e-6_rk)
         call self%get_parameter(self%max_rel_b, 'max_rel', '1/d', 'maximum specific resuspension rate', default=4.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%chl_c, 'chl_c', 'mg Chl/mg C', 'Chl:C of returned cells when the type is absent in the bottom cell', default=0.02_rk, minimum=0.0_rk)
         if (self%isw_res == 1) then
            call self%register_dependency(self%id_tau, standard_variables%bottom_stress)
         else
            call self%register_dependency(self%id_exc, type_horizontal_standard_variable(name='box_bed_stress_excess', units='Pa'))
         end if
         call self%register_model_dependency(self%id_ptype, 'phyto')
         call add_return(self%id_Pc, 'c', 'mg C', .true.)
         call add_return(self%id_Pn, 'n', 'mmol N', self%has_n)
         call add_return(self%id_Pp, 'p', 'mmol P', self%has_p)
         call add_return(self%id_Ps, 's', 'mmol Si', self%has_s)
         call add_return(self%id_Pf, 'f', 'umol Fe', self%has_f)
         call add_return(self%id_Pchl, 'Chl', 'mg', .true.)
         call self%register_diagnostic_variable(self%id_resc, 'resuspension_c', 'mg C/m^2/d', &
            'resuspension of the settled cells into the phytoplankton type, carbon', source=source_do_bottom)
      end if

   contains

      subroutine add_target(id, idd, q, e, units, present_)
         type (type_bottom_state_variable_id),          intent(inout), target :: id
         type (type_horizontal_diagnostic_variable_id), intent(inout), target :: idd
         real(rk),                                      intent(in)            :: q
         character(len=*),                              intent(in)            :: e, units
         logical,                                       intent(in)            :: present_
         if (.not. present_ .or. q == 0.0_rk) return
         call self%register_state_dependency(id, 'death_target'//trim(num)//e, units//'/m^2', 'death target '//trim(num)//' '//e)
         call self%request_coupling_to_model(id, self%id_target(k), e)
         call self%register_diagnostic_variable(idd, 'death'//trim(num)//e, units//'/m^2/d', &
            'death of the settled cells into target '//trim(num)//' '//e, source=source_do_bottom)
      end subroutine

      subroutine add_return(id, e, units, present_)
         type (type_state_variable_id), intent(inout), target :: id
         character(len=*),              intent(in)            :: e, units
         logical,                       intent(in)            :: present_
         if (.not. present_) return
         call self%register_state_dependency(id, 'P'//e, units//'/m^3', 'phytoplankton type receiving the resuspended '//e)
         call self%request_coupling_to_model(id, self%id_ptype, e)
      end subroutine

   end subroutine initialize

   subroutine do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class (type_ersem_phyto_bed), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_

      real(rk) :: T, mort, fac, tau, x, c, v, pc, pchl
      integer :: k

      _HORIZONTAL_LOOP_BEGIN_
         _GET_(self%id_T, T)
         mort = self%m_b*self%q10_b**((T - self%Tref_b)/10.0_rk)
         fac = 0.0_rk
         if (self%isw_res == 1) then
            _GET_HORIZONTAL_(self%id_tau, tau)
            fac = min(self%max_rel_b, self%er_b*max(0.0_rk, tau/self%tau_ce_b - 1.0_rk))
         else if (self%isw_res == 2) then
            _GET_HORIZONTAL_(self%id_exc, x)
            fac = min(self%max_rel_b, self%er_b*max(0.0_rk, x)/self%tau_ce_b)
         end if

         _GET_HORIZONTAL_(self%id_c, c)
         _SET_BOTTOM_ODE_(self%id_c, -(mort + fac)*c)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_deathc, mort*c)
         do k = 1, self%ntarget
            if (self%qxc(k) /= 0.0_rk) then
               _SET_BOTTOM_ODE_(self%id_tc(k), self%qxc(k)*mort*c)
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_dc(k), self%qxc(k)*mort*c)
            end if
         end do
         if (self%isw_res > 0) then
            _SET_BOTTOM_EXCHANGE_(self%id_Pc, fac*c)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_resc, fac*c)
            ! chlorophyll at the type's present Chl:C in the bottom cell (it was lost at deposition, as in ERSEM)
            _GET_(self%id_Pc, pc)
            _GET_(self%id_Pchl, pchl)
            if (pc > 0.0_rk) then
               _SET_BOTTOM_EXCHANGE_(self%id_Pchl, fac*c*pchl/pc)
            else
               _SET_BOTTOM_EXCHANGE_(self%id_Pchl, fac*c*self%chl_c)
            end if
         end if
         if (self%has_n) then
            _GET_HORIZONTAL_(self%id_n, v)
            _SET_BOTTOM_ODE_(self%id_n, -(mort + fac)*v)
            do k = 1, self%ntarget
               if (self%qxn(k) /= 0.0_rk) then
                  _SET_BOTTOM_ODE_(self%id_tn(k), self%qxn(k)*mort*v)
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_dn(k), self%qxn(k)*mort*v)
               end if
            end do
            if (self%isw_res > 0) then
               _SET_BOTTOM_EXCHANGE_(self%id_Pn, fac*v)
            end if
         end if
         if (self%has_p) then
            _GET_HORIZONTAL_(self%id_p, v)
            _SET_BOTTOM_ODE_(self%id_p, -(mort + fac)*v)
            do k = 1, self%ntarget
               if (self%qxp(k) /= 0.0_rk) then
                  _SET_BOTTOM_ODE_(self%id_tp(k), self%qxp(k)*mort*v)
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_dp(k), self%qxp(k)*mort*v)
               end if
            end do
            if (self%isw_res > 0) then
               _SET_BOTTOM_EXCHANGE_(self%id_Pp, fac*v)
            end if
         end if
         if (self%has_s) then
            _GET_HORIZONTAL_(self%id_s, v)
            _SET_BOTTOM_ODE_(self%id_s, -(mort + fac)*v)
            do k = 1, self%ntarget
               if (self%qxs(k) /= 0.0_rk) then
                  _SET_BOTTOM_ODE_(self%id_ts(k), self%qxs(k)*mort*v)
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ds(k), self%qxs(k)*mort*v)
               end if
            end do
            if (self%isw_res > 0) then
               _SET_BOTTOM_EXCHANGE_(self%id_Ps, fac*v)
            end if
         end if
         if (self%has_f) then
            _GET_HORIZONTAL_(self%id_f, v)
            _SET_BOTTOM_ODE_(self%id_f, -(mort + fac)*v)
            do k = 1, self%ntarget
               if (self%qxf(k) /= 0.0_rk) then
                  _SET_BOTTOM_ODE_(self%id_tf(k), self%qxf(k)*mort*v)
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_df(k), self%qxf(k)*mort*v)
               end if
            end do
            if (self%isw_res > 0) then
               _SET_BOTTOM_EXCHANGE_(self%id_Pf, fac*v)
            end if
         end if
      _HORIZONTAL_LOOP_END_

   end subroutine do_bottom

end module ersem_phyto_bed
!<--- jsasaki 2026-12-12
