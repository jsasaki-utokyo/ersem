! jsasaki 2026-11-13: rev50 immutable endpoint50-v1 reader; entirely new module.
module light_endpoint50
   use iso_fortran_env, only: real64
   use ieee_arithmetic, only: ieee_is_finite
   use netcdf
   implicit none
   logical :: lightbudget50=.false.,read50=.false.,rollback50=.false.
   real(real64) :: eta1300=.5_real64,eta1000=.5_real64,H50=0._real64,S50=0._real64
   real(real64) :: Aw50=0._real64,A050=0._real64,Ap50(2)=0._real64,K50=.65_real64
   real(real64) :: footprint50(2)=1._real64,before50(5)=0._real64,transmitted50(5)=0._real64,removed50=0._real64
   real(real64) :: endpoints_before50(5,2)=0._real64,endpoints_transmitted50(5,2)=0._real64
   character(len=64) :: geometry50='',manifest_sha50='',table_sha50='',geometry_sha50='',verification_sha50=''
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light_endpoint50.F90 conservative return/activity/accepted diagnostics
   real(real64) :: return51=0._real64,base_trans51(5)=0._real64,base_removed51=0._real64
   real(real64) :: return_tau51=0._real64 ! jsasaki 2026-11-14: rev51 fix1 common host-interval wall optical depth
   real(real64) :: recycled51=0._real64,tail51=0._real64,spectral51=0._real64
   real(real64) :: source_integral51=0._real64,source_seconds51=0._real64,source_mean51=0._real64 ! jsasaki 2026-11-14: rev51 fix1 common accepted source interval
   logical :: diagnostics51=.false.
! jsasaki 2026-11-14: rev51 END ersem/src/light_endpoint50.F90 conservative return/activity/accepted diagnostics
!---> jsasaki 2026-11-28: rev54 L0 findings I1, I2, I5: default-off switches (the input file light54.nml; absent file = both off, bit identical to fix53-v5a)
! meas54: the bed PAR of each patch is the MEASURED profile, lamp x exp(-kd54 x depth54(patch)), instead of the endpoint ray table (whose patch fractions are not a
!   function of the surface value or of the measured Kd; K50 is hard-wired to 0.65); depth54 = water depth over (shallow, flat) patch (m); kd54 = column Kd of the tank (m-1)
! bedpar54: the irrigation light gate and the MPB migration light gate read the bed PAR of the patch instead of the lamp value par_now (I5; inert while irr_dark_rate = 0 and mp%mig_v = 0)
   logical :: meas54=.false.,bedpar54=.false.
   real(real64) :: kd54=0._real64,depth54(2)=0._real64
!<--- jsasaki 2026-11-28

   ! Shared only with the opt-in MUSE closure host. Powers are W/m2, on the
   ! tank reference area except for the two bed entries (per patch area).
   integer, parameter :: q54=1, water54=2, wall_input54=3, wall_abs54=4, escape54=5, returned54=6
   integer, parameter :: bed54_first=7, bed54_last=8
   logical :: allocate_photons54 = .false.
   real(real64) :: photon54_weight(2) = [1._real64,0._real64]
   real(real64) :: photon54_now(8)=0._real64, photon54_bed(8)=0._real64
   real(real64) :: photon54_window(8)=0._real64, photon54_total(8)=0._real64, photon54_seconds=0._real64
contains

   pure logical function photon54_closes(q, water, wall, bed, escape) result(ok)
      real(real64), intent(in) :: q, water, wall, bed, escape
      real(real64) :: tol, before_escape
      tol = 1.e-12_real64
      if (q > 0._real64) tol = 1.e-9_real64*q
      before_escape = q-water-wall-bed
      ok = all(ieee_is_finite([q,water,wall,bed,escape,before_escape])) .and. &
         min(q,water,wall,bed,escape,before_escape) >= -tol .and. abs(before_escape-escape) <= tol
   end function

   subroutine refresh_photon54(source)
      real(real64), intent(in) :: source
      real(real64) :: q, water, wall, absorbed, escape, old_bed, bed(2), bed_total, tau_trans, total, scale
      if (.not. allocate_photons54) return
      if (.not.ieee_is_finite(source) .or. source < 0._real64) error stop 'refit C: invalid incident PAR'
      photon54_now = 0._real64
      if (source == 0._real64) return

      q = source*S50/A050
      tau_trans = exp(-return_tau51)
      water = q*removed50
      wall = q*transmitted50(1)
      absorbed = wall*(1._real64-tau_trans)
      escape = (1._real64-return51)*(wall*tau_trans + q*(transmitted50(4) + &
         sum(transmitted50(2:3)*(1._real64-footprint50))))
      old_bed = q*sum(transmitted50(2:3)*footprint50)
      if (.not.photon54_closes(q,water,absorbed,old_bed,escape) .or. &
          .not.all(ieee_is_finite([wall,recycled51,return_tau51])) .or. &
          min(wall,recycled51,return_tau51) < 0._real64) error stop 'refit C: invalid original photon partition'

      bed = source*exp(-kd54*depth54)
      bed_total = dot_product(photon54_weight,bed)
      total = water+absorbed+escape
      if (q < bed_total .or. total <= 0._real64) error stop 'refit C: infeasible measured bed photon allocation'
      scale = (q-bed_total)/total
      photon54_now = [q,scale*water,scale*wall,scale*absorbed,scale*escape,scale*q*recycled51,bed]
      if (.not.photon54_closes(q,photon54_now(water54),photon54_now(wall_abs54),bed_total,photon54_now(escape54))) &
         error stop 'refit C: corrected photon allocation does not close before bed escape'
   end subroutine

! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light_endpoint50.F90 conservative return/activity/accepted diagnostics
   subroutine accept_source51(source,seconds)
      real(real64),intent(in)::source,seconds
      if (allocate_photons54) then
         photon54_window = photon54_window + seconds*photon54_now
         photon54_total = photon54_total + seconds*photon54_now
         photon54_seconds = photon54_seconds + seconds
      end if
      if(return51==0._real64) return
      source_integral51=source_integral51+max(source,0._real64)*seconds ! jsasaki 2026-11-14: rev51 fix1 exact host forcing quadrature
      source_seconds51=source_seconds51+seconds
      source_mean51=source_integral51/source_seconds51
   end subroutine
   subroutine init51()
      integer::u,ios
      logical::exists
      namelist /light51/ return51,diagnostics51
      base_trans51=transmitted50;base_removed51=removed50
      inquire(file='light51.nml',exist=exists)
      if(.not.exists) return
      open(newunit=u,file='light51.nml',status='old');read(u,nml=light51,iostat=ios);close(u)
      if(ios/=0.or..not.ieee_is_finite(return51)) error stop 'rev51 light51 input'
      if(return51<0._real64.or.return51>.4_real64) error stop 'rev51 return probability'
   end subroutine
   subroutine transport51(tau)
      real(real64),intent(in)::tau
      real(real64)::u0,ud,d(5),gain
      if(return51==0._real64) return
      return_tau51=tau ! jsasaki 2026-11-14: rev51 fix1 freeze common water/solid return allocation
      d=endpoints_transmitted50(:,2)
      u0=base_trans51(1)*exp(-tau)+base_trans51(4)+ &
         sum(base_trans51(2:3)*(1._real64-footprint50))
      ud=d(1)*exp(-tau)+d(4)+sum(d(2:3)*(1._real64-footprint50))
      spectral51=return51*ud
      if(spectral51>=1._real64) error stop 'rev51 non-substochastic return'
      gain=return51*u0/(1._real64-spectral51)
      recycled51=gain;tail51=0._real64
      transmitted50=base_trans51+gain*d
      removed50=base_removed51+gain*(1._real64-d(5))
   end subroutine
! jsasaki 2026-11-14: rev51 END ersem/src/light_endpoint50.F90 conservative return/activity/accepted diagnostics
!---> jsasaki 2026-11-28: rev54 reader of light54.nml (called after init51; nothing is read when the file is absent)
   subroutine init54()
      integer::u,ios
      logical::exists
      namelist /light54/ meas54,bedpar54,kd54,depth54
      inquire(file='light54.nml',exist=exists)
      if(.not.exists) return
      open(newunit=u,file='light54.nml',status='old',action='read');read(u,nml=light54,iostat=ios);close(u)
      if(ios/=0) error stop 'rev54 light54 namelist'
      if(.not.ieee_is_finite(kd54).or..not.all(ieee_is_finite(depth54))) error stop 'rev54 light54 nonfinite'
      if(meas54) then
         if(kd54<=0._real64.or.kd54>2._real64.or.minval(depth54)<0._real64.or.maxval(depth54)>2._real64) error stop 'rev54 light54 range'
      end if
      if((meas54.or.bedpar54).and..not.lightbudget50) error stop 'rev54 light54 needs the endpoint light law'
      write(*,'(a,2l2,3es14.6)') 'rev54 light54 meas54 bedpar54 kd54 depth54: ',meas54,bedpar54,kd54,depth54
   end subroutine
!<--- jsasaki 2026-11-28
   subroutine check50(status)
      integer,intent(in)::status
      if(status/=nf90_noerr) then
         write(*,*) nf90_strerror(status)
         error stop 'rev50 endpoint NetCDF error'
      end if
   end subroutine
   subroutine hash50(file,expected)
      character(len=*),intent(in)::file,expected
      integer::u,rc
      character(len=64)::actual
      call execute_command_line('sha256sum '//file//' > .endpoint50_hash',exitstat=rc)
      if(rc/=0) error stop 'rev50 endpoint hash execution'
      open(newunit=u,file='.endpoint50_hash',status='old',action='read');read(u,*) actual;close(u,status='delete')
      if(len_trim(expected)/=64.or.actual/=expected) error stop 'rev50 endpoint stale file hash'
   end subroutine
   subroutine endpoint50_init()
      logical::exists
      integer::u,ios,nc,var,dim,ng,g,j,xtype,format
      character(len=64),allocatable::ids(:)
      character(len=32)::version
      real(real64),allocatable::v(:,:,:),a(:),areas(:,:)
      real(real64)::eta,wr(2),scale
      namelist /light50/ lightbudget50,rollback50,eta1300,eta1000,H50,S50,Aw50,A050,Ap50,K50, &
         footprint50,geometry50,manifest_sha50,table_sha50,geometry_sha50,verification_sha50
      if(read50) return
      read50=.true.
      inquire(file='light50.nml',exist=exists)
      if(.not.exists) return
      open(newunit=u,file='light50.nml',status='old',action='read');read(u,nml=light50,iostat=ios);close(u)
      if(ios/=0) error stop 'rev50 light50 namelist'
      if(.not.lightbudget50) return
      if(.not.all(ieee_is_finite([eta1300,eta1000,H50,S50,Aw50,A050,Ap50,K50,footprint50]))) &
         error stop 'rev50 nonfinite light condition'
      if(min(eta1300,eta1000)<0.or.max(eta1300,eta1000)>1.or.K50/=.65_real64) error stop 'rev50 registered eta/K'
      if(min(S50,Aw50,A050,minval(Ap50))<=0.or.minval(footprint50)<.5.or.maxval(footprint50)>1) &
         error stop 'rev50 invalid areas/footprint'
      if(H50/=1.3_real64.and.H50/=1._real64) error stop 'rev50 unregistered level'
      call hash50('endpoint_manifest50.json',manifest_sha50)
      call hash50('endpoint_tables50.nc',table_sha50)
      call hash50('endpoint_geometry50.json',geometry_sha50)
      call hash50('endpoint_verification50.json',verification_sha50)
      call manifest_check50()
      call check50(nf90_open('endpoint_tables50.nc',nf90_nowrite,nc))
      call check50(nf90_inquire(nc,formatNum=format))
      if(format/=nf90_format_64bit) error stop 'rev50 endpoint storage format'
      call check50(nf90_get_att(nc,nf90_global,'schema_version',version))
      if(trim(version)/='endpoint50-v1') error stop 'rev50 endpoint version'
      call check50(nf90_inq_dimid(nc,'geometry',dim));call check50(nf90_inquire_dimension(nc,dim,len=ng))
      allocate(ids(ng));call check50(nf90_inq_varid(nc,'geometry_id',var));call check50(nf90_get_var(nc,var,ids))
      g=0
      do j=1,ng
         if(trim(ids(j))==trim(geometry50)) then
            if(g/=0) error stop 'rev50 duplicate geometry ID'
            g=j
         end if
      end do
      if(g==0) error stop 'rev50 missing geometry ID'
      allocate(v(5,2,ng),a(ng),areas(2,ng))
      call check50(nf90_inq_varid(nc,'before_water',var));call double50(nc,var)
      call check50(nf90_get_var(nc,var,v));endpoints_before50=v(:,:,g)
      call check50(nf90_inq_varid(nc,'transmitted',var));call double50(nc,var)
      call check50(nf90_get_var(nc,var,v));endpoints_transmitted50=v(:,:,g)
      call area_check50(nc,'H',g,H50,ng);call area_check50(nc,'S',g,S50,ng)
      call area_check50(nc,'Aw',g,Aw50,ng);call area_check50(nc,'A0',g,A050,ng)
      call area_check50(nc,'K',g,K50,ng)
      call check50(nf90_inq_varid(nc,'Ap',var));call double50(nc,var);call check50(nf90_get_var(nc,var,areas))
      if(maxval(abs(areas(:,g)-Ap50))>1e-10_real64) error stop 'rev50 patch area drift'
      call check50(nf90_inq_varid(nc,'water_removed',var));call double50(nc,var)
      call check50(nf90_get_var(nc,var,wr,start=[1,g],count=[2,1]))
      if(any(abs(wr-(1._real64-endpoints_transmitted50(5,:)))>1e-9_real64)) error stop 'rev50 water row'
      call check50(nf90_close(nc))
      if(.not.all(ieee_is_finite(endpoints_before50)).or..not.all(ieee_is_finite(endpoints_transmitted50))) &
         error stop 'rev50 nonfinite endpoint'
      if(minval(endpoints_transmitted50)<0.or.any(endpoints_transmitted50>endpoints_before50+1e-12_real64)) &
         error stop 'rev50 endpoint negative or overdraw'
! jsasaki 2026-11-13: rev50 BEGIN validate redundant water-row semantics
      if(any(abs(endpoints_before50(5,:)-1._real64)>1e-12_real64)) error stop 'rev50 water before row must equal one'
      do j=1,2
         if(abs(sum(endpoints_before50(1:4,j))-1._real64)>1e-9_real64.or. &
            abs(sum(endpoints_transmitted50(1:4,j))-endpoints_transmitted50(5,j))>1e-9_real64) &
            error stop 'rev50 endpoint algebraic closure'
      end do
! jsasaki 2026-11-13: rev50 END validate redundant water-row semantics
      if(endpoints_before50(1,1)/=0._real64.or.endpoints_transmitted50(1,1)/=0._real64) &
         error stop 'rev50 vertical wall nonzero'
      eta=merge(eta1300,eta1000,H50>1.1_real64)
      before50=(1._real64-eta)*endpoints_before50(:,1)+eta*endpoints_before50(:,2)
      transmitted50=(1._real64-eta)*endpoints_transmitted50(:,1)+eta*endpoints_transmitted50(:,2)
      removed50=1._real64-transmitted50(5)
      open(newunit=u,file='endpoint_consumed50.txt',status='replace')
      write(u,'(a)') 'endpoint50-v1',geometry50,manifest_sha50,table_sha50,geometry_sha50,verification_sha50
      write(u,'(*(es26.17e3,1x))') H50,S50,Aw50,A050,Ap50,K50,eta,before50,transmitted50,removed50
      close(u)
! jsasaki 2026-11-14: rev51 BEGIN ersem/src/light_endpoint50.F90 conservative return/activity/accepted diagnostics
      call init51()
! jsasaki 2026-11-14: rev51 END ersem/src/light_endpoint50.F90 conservative return/activity/accepted diagnostics
      call init54() ! jsasaki 2026-11-28: rev54 default-off switches meas54, bedpar54
   end subroutine
   subroutine double50(nc,var)
      integer,intent(in)::nc,var
      integer::xtype
      call check50(nf90_inquire_variable(nc,var,xtype=xtype))
      if(xtype/=nf90_double) error stop 'rev50 endpoint requires float64'
   end subroutine
   subroutine area_check50(nc,name,g,expected,n)
      integer,intent(in)::nc,g,n
      character(len=*),intent(in)::name
      real(real64),intent(in)::expected
      real(real64)::a(n)
      integer::var
      call check50(nf90_inq_varid(nc,name,var));call double50(nc,var);call check50(nf90_get_var(nc,var,a))
      if(abs(a(g)-expected)>1e-10_real64*max(1._real64,abs(expected))) error stop 'rev50 actual geometry drift'
   end subroutine
   subroutine manifest_check50()
      integer::u,ios,flags
      character(len=1024)::line
      flags=0
      open(newunit=u,file='endpoint_manifest50.json',status='old',action='read')
      do
         read(u,'(a)',iostat=ios) line
         if(ios/=0) exit
         if(index(line,'"endpoint_tables50.nc"')>0.and.index(line,table_sha50)>0) flags=ibset(flags,0)
         if(index(line,'"endpoint_geometry50.json"')>0.and.index(line,geometry_sha50)>0) flags=ibset(flags,1)
         if(index(line,'"endpoint_verification50.json"')>0.and.index(line,verification_sha50)>0) flags=ibset(flags,2)
         if(index(line,'"qualified": true')>0) flags=ibset(flags,3)
         if(index(line,'"schema": "endpoint50-v1"')>0) flags=ibset(flags,4)
      end do
      close(u)
      if(flags/=31) error stop 'rev50 invalid or unqualified manifest'
   end subroutine
end module
