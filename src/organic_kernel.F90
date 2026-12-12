! jsasaki 2026-12-12: G-class step 1
! Stateless organic matter laws for water and bed. Pathway order throughout is
! O2, NO3, Fe(III), SO4. See organic_classes_unified_design.md sections 10 and 11.
module organic_kernel
   implicit none
   private
   integer, parameter :: rk = selected_real_kind(13)  ! FABM precision, no FABM dependency

   ! MUSE sed_network_c.F90, network_params. Positive K and Kin in mmol m-3 of phase.
   type, public :: ok_params
      real(rk) :: k_o2 = 3._rk, k_no3 = 30._rk, k_fe3 = 5.e4_rk, k_so4 = 1600._rk
      real(rk) :: kin_o2 = 5._rk, kin_no3 = 5._rk, kin_fe3 = 5.e4_rk
      real(rk) :: fe3_red = 1._rk
      logical :: enabled(4) = .true.  ! water sets enabled(3) = .false.
   end type

   ! Rows of the signed species-by-pathway matrix returned by ok_stoich.
   integer, parameter, public :: ok_o2 = 1, ok_no3 = 2, ok_n2 = 3, ok_nh4 = 4, ok_po4 = 5
   integer, parameter, public :: ok_fe3 = 6, ok_fe2 = 7, ok_so4 = 8, ok_h2s = 9
   integer, parameter, public :: ok_dic = 10, ok_ta = 11, ok_nspecies = 11
   integer, parameter, public :: ok_acceptors(4) = [ok_o2, ok_no3, ok_fe3, ok_so4]

   public :: ok_theta, ok_mg_to_mmol_c, ok_pathway_factors, ok_extents
   public :: ok_stoich, ok_product_split, ok_acceptor_scale

contains

   ! MUSE theta, temperatures in degrees C. Default Q10 from t58m1i/2019/muse.nml.
   pure elemental real(rk) function ok_theta(t, q10, tref) result(th)
      real(rk), intent(in) :: t
      real(rk), intent(in), optional :: q10, tref
      real(rk) :: q, ref

      q = 2.03933_rk
      ref = 20._rk
      if (present(q10)) q = q10
      if (present(tref)) ref = tref
      th = q**((t - ref) / 10._rk)
   end function

   ! Convert ERSEM organic stocks or fluxes on entry. DIC is already in mmol C.
   pure elemental real(rk) function ok_mg_to_mmol_c(mg_c) result(mmol_c)
      real(rk), intent(in) :: mg_c
      real(rk), parameter :: cmass = 12.011_rk  ! mg C per mmol, ersem_shared (shared.F90)

      mmol_c = mg_c / cmass
   end function

   ! MUSE rates(), sed_network_c.F90:221-236. Caller supplies phase concentrations
   ! (mmol m-3 dissolved for solutes, solid phase for Fe3). A disabled acceptor
   ! neither supports respiration nor inhibits any other pathway.
   pure subroutine ok_pathway_factors(o2, no3, fe3, so4, par, f)
      real(rk), intent(in) :: o2, no3, fe3, so4
      type(ok_params), intent(in) :: par
      real(rk), intent(out) :: f(4)
      real(rk) :: q(4), in_o2, in_no3, in_fe3

      q = max([o2, no3, fe3, so4], 0._rk)
      where (.not. par%enabled) q = 0._rk
      q(3) = par%fe3_red * q(3)
      in_o2 = par%kin_o2 / (par%kin_o2 + q(1))
      in_no3 = par%kin_no3 / (par%kin_no3 + q(2))
      in_fe3 = par%kin_fe3 / (par%kin_fe3 + q(3))
      f(1) = q(1) / (par%k_o2 + q(1))
      f(2) = q(2) / (par%k_no3 + q(2)) * in_o2
      f(3) = q(3) / (par%k_fe3 + q(3)) * in_o2 * in_no3
      f(4) = q(4) / (par%k_so4 + q(4)) * in_o2 * in_no3 * in_fe3
      f = f / max(1._rk, sum(f))
   end subroutine

   ! MUSE rates():237-240. k in d-1 at Tref, C in mmol C m-3, r in mmol C m-3 d-1.
   ! Use the donor's volume basis (bulk in the bed). acc_fac is dimensionless.
   pure subroutine ok_extents(k, c, theta, f, acc_fac, r)
      real(rk), intent(in) :: k, c, theta, f(4), acc_fac(4)
      real(rk), intent(out) :: r(4)

      r = k * max(c, 0._rk) * f * theta * acc_fac
   end subroutine

   ! MUSE om_block, sed_network_c.F90:140-158. Per mmol C mineralised (caller
   ! debits one donor C and its N and P). N2 counts mmol N, TA counts meq.
   pure subroutine ok_stoich(n_per_c, p_per_c, f_dnra, s)
      real(rk), intent(in) :: n_per_c, p_per_c, f_dnra
      real(rk), intent(out) :: s(ok_nspecies, 4)
      real(rk) :: nn

      s = 0._rk
      s(ok_dic,:) = 1._rk
      s(ok_nh4,:) = n_per_c
      s(ok_po4,:) = p_per_c
      s(ok_o2,1) = -1._rk
      s(ok_ta,1) = n_per_c - p_per_c

      ! Nitrate-N required for one O2 equivalent, including pure denitrification
      ! (f_dnra = 0 gives 0.8) and pure DNRA (f_dnra = 1 gives 0.5).
      nn = 1._rk / (2._rk * f_dnra + 1.25_rk * (1._rk - f_dnra))
      s(ok_no3,2) = -nn
      s(ok_n2,2) = (1._rk - f_dnra) * nn
      s(ok_nh4,2) = n_per_c + f_dnra * nn
      s(ok_ta,2) = nn * (1._rk + f_dnra) + n_per_c - p_per_c

      s(ok_fe3,3) = -4._rk
      s(ok_fe2,3) = 4._rk
      s(ok_ta,3) = 8._rk + n_per_c - p_per_c
      s(ok_so4,4) = -0.5_rk
      s(ok_h2s,4) = 0.5_rk
      s(ok_ta,4) = 1._rk + n_per_c - p_per_c
   end subroutine

   ! Decisions 4 and 5. All outputs have U's carbon units. Y and alpha are
   ! fractions, b >= 0 is persistent product C per respired C. Mode 5b uses Y = 0.
   pure elemental subroutine ok_product_split(u, y, b, alpha, g, r, p_sl, p_r)
      real(rk), intent(in) :: u, y, b, alpha
      real(rk), intent(out) :: g, r, p_sl, p_r
      real(rk) :: p

      g = y * u
      r = (1._rk - y) * u / (1._rk + b)
      p = b * r
      p_sl = alpha * p
      p_r = (1._rk - alpha) * p
   end subroutine

   ! Sum positive acceptor consumption rates across donors BEFORE limiting
   ! (mmol acceptor m-3 d-1, same volume basis as stock in mmol m-3, dt in days).
   ! Multiply each donor's pathway flux by the same scale for that pathway.
   ! Debit only realised fluxes, leaving unsupported C in place without rerouting.
   pure subroutine ok_acceptor_scale(demand, stock, dt, scale)
      real(rk), intent(in) :: demand(4), stock(4), dt
      real(rk), intent(out) :: scale(4)
      real(rk) :: need, available
      integer :: j

      scale = 1._rk
      do j = 1, 4
         need = demand(j) * dt
         ! Leave round-off room when the scaled class fluxes are summed again.
         available = max(stock(j), 0._rk) * (1._rk - 8._rk * epsilon(1._rk))
         if (need > available) scale(j) = available / need
      end do
   end subroutine

end module organic_kernel
