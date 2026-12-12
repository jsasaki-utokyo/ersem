! Serial check of the real box namelist and MUSE targets. Provide the bed's
! first-order coefficients on unit stocks for comparison with PyFABM.
program bed_reference
   use box_muse_cfg, only: read_muse_cfg, ndep, dep_pool, dep_species, dep_scale, dep_fraction
   use sed_network_c, only: rk, network_params, gclass_rates, gclass_deposition, jG
   use sed_network_x, only: name_x, solid_x
   implicit none
   type(network_params) :: par
   character(1024) :: path, msg
   character(6) :: pool
   character(4), parameter :: elem = 'cnps'
   logical :: ok
   integer :: i, g, m, t
   real(rk) :: stock(1,9), rates(1,jG+8), scale

   call get_command_argument(1, path)
   call read_muse_cfg(path, ok, msg)
   if (.not. ok) error stop trim(msg)
   if (ndep /= 16) error stop 'expected four cnps pools'
   do g = 1, 4
      do i = 1, 4
         m = 4*(g-1) + i
         write(pool,'("Q_G",i1,"_",a1)') g, elem(i:i)
         if (dep_pool(m) /= pool) error stop 'wrong pool'
         if (.not. any(name_x == dep_species(1,m) .and. solid_x)) error stop 'unknown solid'
         if (dep_fraction(1,m) /= 1._rk .or. any(dep_species(2:,m) /= '')) &
            error stop 'expected one receiver'
         scale = merge(1._rk/12.011_rk, 1._rk, i == 1)
         if (.not. (abs(dep_scale(m)-scale) < 1.e-15_rk)) error stop 'wrong scale'
         if (i == 4) then
            if (dep_species(1,m) /= 'bSi') error stop 'wrong opal target'
         else
            call gclass_deposition(pool, dep_species(:,m), dep_fraction(:,m))
         end if
      end do
   end do

   stock = 1._rk
   rates = 0._rk
   do t = 0, 40
      par%temp = real(t, rk)
      call gclass_rates(par, [1,2,3,4,5,6,7,8,9], stock, rates)
      write(*,'(9es26.17)') rates(1,jG:jG+8)
   end do
end program
