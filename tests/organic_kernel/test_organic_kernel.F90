! jsasaki 2026-12-12: G-class step 1. Sealed serial 0-D gates (design section 11.8).
program test_organic_kernel
   use organic_kernel
   use sed_network_c, only: rk, network_params, rates, stoichiometry, nspec, nreac, &
      iOMf, iO2, iNO3, iN2, iNH4, iPO4, iFe3, iFe2, iSO4, iH2S, iDIC, iTA
   implicit none
   real(rk), parameter :: tol = 32._rk * epsilon(1._rk), unit_fac(4) = 1._rk
   integer :: failures

   failures = 0
   call daily_units()
   call carbon_mass()
   call balances()
   call joint_demand()
   call anoxia()
   call exhaustion()
   call water_bed()
   call products()
   if (failures > 0) error stop 1

contains

   subroutine report(name, passed)
      character(*), intent(in) :: name
      logical, intent(in) :: passed

      if (.not. passed) failures = failures + 1
      print '(a,1x,a)', merge('PASS', 'FAIL', passed), name
   end subroutine

   subroutine daily_units()
      real(rk), parameter :: k = 0.1_rk, c0 = 100._rk, dt = 0.001_rk
      real(rk), parameter :: aerobic(4) = [1._rk, 0._rk, 0._rk, 0._rk]
      real(rk) :: c, mid, th, r(4), rel
      integer :: i

      ! Explicit midpoint with unlimited oxygen. Use the specified Q10 independently
      ! in the exact solution, so a wrong thermal law cannot cancel out.
      c = c0
      th = ok_theta(30._rk)
      do i = 1, nint(30._rk / dt)
         call ok_extents(k, c, th, aerobic, unit_fac, r)
         mid = c - 0.5_rk * dt * sum(r)
         call ok_extents(k, mid, th, aerobic, unit_fac, r)
         c = c - dt * sum(r)
      end do
      rel = abs(c / (c0 * exp(-k * 2.03933_rk * 30._rk)) - 1._rk)
      print '(a,es12.4)', '  30 d relative error ', rel
      call report('a  daily decay and Q10', rel < 5.e-8_rk .and. &
         abs(ok_theta(10._rk, 4._rk, 0._rk) - 4._rk) < tol)
   end subroutine

   subroutine carbon_mass()
      include 'cmass.inc'
      real(rk) :: s(ok_nspecies,4)

      call ok_stoich(0._rk, 0._rk, 0._rk, s)
      call report('b  ERSEM mg C to mmol DIC', abs(CMass - 12.011_rk) < tol .and. &
         all(abs(ok_mg_to_mmol_c(CMass) * s(ok_dic,:) - 1._rk) < tol) .and. &
         abs(ok_mg_to_mmol_c(2._rk * CMass) - 2._rk) < tol)   ! jsasaki 2026-12-12: astra r1 T1 (direction)
   end subroutine

   subroutine balances()
      integer, parameter :: rows(*) = [iO2, iNO3, iN2, iNH4, iPO4, iFe3, iFe2, &
                                       iSO4, iH2S, iDIC, iTA]
      real(rk), parameter :: dnra(*) = [0._rk, 0.15_rk, 1._rk]
      type(network_params) :: bed
      real(rk) :: s(ok_nspecies,4), ref(nspec,nreac), charge(4), electrons(4), err
      integer :: i

      err = 0._rk
      do i = 1, size(dnra)
         bed%f_dnra = dnra(i)
         call stoichiometry(bed, ref)
         call ok_stoich(bed%n_f, bed%p_f, bed%f_dnra, s)
         charge = s(ok_nh4,:) - s(ok_po4,:) - s(ok_no3,:) - 2._rk*s(ok_so4,:) + 2._rk*s(ok_fe2,:)
         ! One C donates four electrons. Count only NH4 newly formed from nitrate.
         electrons = -4._rk*s(ok_o2,:) + 5._rk*s(ok_n2,:) + 8._rk*(s(ok_nh4,:) - bed%n_f) &
                     + s(ok_fe2,:) + 8._rk*s(ok_h2s,:)
         err = max(err, maxval(abs(s - ref(rows,1:4))), maxval(abs(s(ok_dic,:) - 1._rk)), &
            maxval(abs(s(ok_no3,:) + s(ok_n2,:) + s(ok_nh4,:) - bed%n_f)), &
            maxval(abs(s(ok_po4,:) - bed%p_f)), maxval(abs(s(ok_fe3,:) + s(ok_fe2,:))), &
            maxval(abs(s(ok_so4,:) + s(ok_h2s,:))), maxval(abs(s(ok_ta,:) - charge)), &
            maxval(abs(electrons - 4._rk)))
      end do
      print '(a,es12.4)', '  maximum stoichiometry or balance error ', err
      call report('c  C/N/P, Fe/S, TA and electron closure with DNRA', err < tol)
   end subroutine

   subroutine joint_demand()
      real(rk), parameter :: k(3) = [0.1_rk, 0.0018_rk, 0._rk], dt = 0.5_rk
      real(rk), parameter :: c(3) = [2.e5_rk, 5.e6_rk, 1.e6_rk]
      real(rk), parameter :: stock(4) = [1.e-6_rk, 2.e-6_rk, 0._rk, 3.e-6_rk]
      type(ok_params) :: par
      real(rk) :: s(ok_nspecies,4), f(4), r(4,3), demand(4), scale(4), left(4)
      integer :: i

      par%enabled(3) = .false.
      call ok_pathway_factors(stock(1), stock(2), stock(3), stock(4), par, f)
      call ok_stoich(0.1_rk, 0.01_rk, 0.15_rk, s)
      do i = 1, 3
         call ok_extents(k(i), c(i), ok_theta(20._rk), f, unit_fac, r(:,i))
      end do
      demand = -matmul(s(ok_acceptors,:), sum(r, dim=2))
      call ok_acceptor_scale(demand, stock, dt, scale)
      do i = 1, 3
         r(:,i) = r(:,i) * scale
      end do
      left = stock + dt * matmul(s(ok_acceptors,:), sum(r, dim=2))
      print '(a,3es12.4)', '  remaining O2, NO3, SO4 ', left([1,2,4])
      call report('d  joint L/SL/R demand with tiny stocks', all(left >= 0._rk) .and. &
         all(left <= tol * stock) .and. all(scale >= 0._rk .and. scale <= 1._rk) .and. &
         all(scale([1,2,4]) < 1._rk) .and. abs(scale(3) - 1._rk) < tol .and. &
         all(sum(r(:,1:2), dim=1) > 0._rk) .and. sum(abs(r(:,3))) < tol)
   end subroutine

   subroutine anoxia()
      type(ok_params) :: par
      real(rk) :: f(4), r(4), s(ok_nspecies,4), d(ok_nspecies)
      logical :: denit

      par%enabled(3) = .false.
      call ok_stoich(0._rk, 0._rk, 0._rk, s)
      call ok_pathway_factors(0._rk, 300._rk, 0._rk, 28000._rk, par, f)
      call ok_extents(0.1_rk, 10._rk, 1._rk, f, unit_fac, r)
      d = matmul(s, r)
      denit = d(ok_no3) < 0._rk .and. d(ok_n2) > 0._rk .and. abs(d(ok_o2)) < tol

      call ok_pathway_factors(0._rk, 0._rk, 0._rk, 28000._rk, par, f)
      call ok_extents(0.1_rk, 10._rk, 1._rk, f, unit_fac, r)
      d = matmul(s, r)
      call report('e  anoxic nitrate and sulfate reduction', denit .and. &
         abs(d(ok_no3)) < tol .and. d(ok_so4) < 0._rk .and. d(ok_h2s) > 0._rk .and. &
         abs(d(ok_ta) - 2._rk*d(ok_h2s)) < tol)
   end subroutine

   subroutine exhaustion()
      real(rk), parameter :: stock(4) = [3._rk, 0._rk, 0._rk, 0._rk], c = 100._rk
      real(rk) :: f(4), r(4), scale(4), remaining
      logical :: limited

      ! 10 potential C per day, only 5 supported kinetically and only 3 by stock.
      call ok_pathway_factors(stock(1), 0._rk, 0._rk, 0._rk, ok_params(), f)
      call ok_extents(0.1_rk, c, 1._rk, f, unit_fac, r)
      call ok_acceptor_scale(r, stock, 1._rk, scale)
      remaining = c - sum(r * scale)
      limited = abs(sum(r) - 5._rk) < tol .and. abs(remaining - 97._rk) <= tol*c
      ! Exhausted, abundant, partially available and exactly sufficient stocks.
      call ok_acceptor_scale(unit_fac, [0._rk, 4._rk, 1._rk, 2._rk], 2._rk, scale)
      limited = limited .and. all(abs(scale - [0._rk, 1._rk, 0.5_rk, 1._rk]) < tol)
      ! A zero-duration step is unconstrained.
      call ok_acceptor_scale(r, stock, 0._rk, scale)
      call report('f  unsupported demand stays in donor', limited .and. &
         all(abs(scale - 1._rk) < tol))
   end subroutine

   subroutine water_bed()
      ! Porosity 0.75 gives exact bulk-to-phase conversions for these inputs.
      real(rk), parameter :: phi = 0.75_rk
      real(rk), parameter :: cases(4,6) = reshape([ &
         6._rk,   0._rk, 1.e5_rk, 28000._rk, & ! raw sum > 1
         2._rk,  12._rk, 2.e5_rk,  1600._rk, & ! raw sum < 1
         0._rk, 300._rk, 1.e5_rk, 28000._rk, &
         0._rk,   0._rk, 1.e5_rk, 28000._rk, &
         0._rk,   0._rk,    0._rk,    0._rk, &
        -1._rk,   3._rk,    0._rk,   -2._rk], [4,6])
      type(network_params) :: bed
      type(ok_params) :: par
      real(rk) :: c(nspec), ref(nreac), f(4), r(4), err_f, err_r
      integer :: i, mode

      err_f = 0._rk
      err_r = 0._rk
      do mode = 1, 2
         ! Fe off in both even at high Fe3. Also test the bed's reducible share.
         par%enabled(3) = mode == 2
         if (par%enabled(3)) par%fe3_red = 0.35_rk
         bed%fe3_red = merge(par%fe3_red, 0._rk, par%enabled(3))
         do i = 1, size(cases,2)
            c = 0._rk
            c([iO2,iNO3,iFe3,iSO4]) = cases(:,i) * [phi, phi, 1._rk-phi, phi]
            ! With unit donor, k, theta and multipliers, rates returns f directly.
            c(iOMf) = 1._rk
            bed%k_f = 1._rk
            bed%temp = 20._rk
            bed%acc_fac = 1._rk
            call rates(bed, c, phi, ref)
            call ok_pathway_factors(cases(1,i), cases(2,i), cases(3,i), cases(4,i), par, f)
            err_f = max(err_f, maxval(abs(f - ref(1:4))))

            c(iOMf) = 123.5_rk
            bed%k_f = 0.066_rk
            bed%temp = 13.5_rk
            bed%q10(1:4) = 2.03933_rk
            bed%acc_fac = [1.2_rk, 0.9_rk, 1.5_rk, 0.7_rk]
            call rates(bed, c, phi, ref)
            call ok_extents(bed%k_f, c(iOMf), ok_theta(bed%temp), f, bed%acc_fac, r)
            err_r = max(err_r, maxval(abs(r - ref(1:4))))
         end do
      end do
      print '(a,2es12.4)', '  maximum MUSE differences in f and r ', err_f, err_r
      call report('g  MUSE fast class, Fe disabled and partially reducible', &
         err_f < tol .and. err_r < tol)
   end subroutine

   subroutine products()
      real(rk) :: g, r, sl, refractory
      logical :: conserved

      ! Exactly representable splits at b = 1/16 per respired C.
      call ok_product_split(17._rk, 0.25_rk, 0.0625_rk, 0.25_rk, g, r, sl, refractory)
      conserved = abs(g + r + sl + refractory - 17._rk) <= 0._rk .and. &
         all(abs([g,r,sl,refractory] - [4.25_rk,12._rk,0.1875_rk,0.5625_rk]) < tol)
      call ok_product_split(17._rk, 0._rk, 0.0625_rk, 0.25_rk, g, r, sl, refractory)
      conserved = conserved .and. abs(g + r + sl + refractory - 17._rk) <= 0._rk .and. &
         abs(g) < tol .and. abs(r - 16._rk) < tol .and. abs(sl - 0.25_rk) < tol .and. abs(refractory - 0.75_rk) < tol
      ! jsasaki 2026-12-12: astra r1 T2: a 5c case with distinct nonzero Y and alpha
      call ok_product_split(17._rk, 0.5_rk, 0.0625_rk, 0.25_rk, g, r, sl, refractory)
      conserved = conserved .and. abs(g + r + sl + refractory - 17._rk) <= 0._rk .and. &
         all(abs([g,r,sl,refractory] - [8.5_rk,8._rk,0.125_rk,0.375_rk]) < tol)
      call ok_product_split(17._rk, 0._rk, 0._rk, 0.25_rk, g, r, sl, refractory)
      call report('h  product conservation and direct decay', conserved .and. &
         abs(r - 17._rk) <= 0._rk .and. abs(g) + abs(sl) + abs(refractory) <= 0._rk)
   end subroutine

end program test_organic_kernel
