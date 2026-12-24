! Small, single-n replacement for the legacy COMMONs and field updates.
! The generated include supplies the actual surface, wavefunction and t_step.
module trb
  use linear_algebra, only: dp
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(dp), parameter :: puny=1.e-100_dp
  complex(dp), parameter :: ii=(0._dp,1._dp)
  integer :: ntor=4, nwaverad=5, jmaxp1=256, mmax=150, steps=8
  real(dp) :: rmin=.2_dp, rmax=.9_dp, kyrhoscut=1.3_dp, delwavescale=5._dp
  real(dp) :: rhos0=7.086026e-3_dp, aspect=2.7083333333333335_dp
  real(dp) :: q0=.854_dp, q1=2.184_dp, rcentre=.5_dp, profile_width=.3_dp
  real(dp) :: rln=2.22222222222_dp, rlti=6.92_dp, tau=1._dp, dtt=.01_dp
  logical :: product_rule=.false., trb_basis=.false., beer_1996=.false., split=.true.
  namelist /case31/ ntor,nwaverad,jmaxp1,mmax,steps,rmin,rmax,kyrhoscut,delwavescale, &
      rhos0,aspect,q0,q1,rcentre,profile_width,rln,rlti,tau,dtt,product_rule,trb_basis,beer_1996,split
  integer :: kmax, kmaxM, kmaxbm
  integer, allocatable :: nfb(:),mf(:),iwave(:),jss(:),kw(:,:),kpw(:,:),kmw(:,:)
  real(dp), allocatable :: r(:),ar(:),fac(:),drm(:),q(:),rss(:),delwave(:)
  real(dp), allocatable :: wave(:,:),dwavedr(:,:),rdr(:),den(:),ti(:),dlnn(:),dlnt(:),wave_norm(:)
  real(dp), allocatable :: phi_n(:,:),phi_perp(:,:)
  complex(dp), allocatable :: fields(:),saved(:),ph(:),linear(:,:),potential(:,:)
  real(dp) :: eps, time=0, delt, gram_error, symmetry_error, square_error
contains
  include 'legacy.inc'

  subroutine initialize()
    integer :: j,k,n,p
    if (ntor<1 .or. nwaverad<1 .or. jmaxp1<4 .or. mmax<1 .or. steps<0) error stop "invalid integers"
    if (q0<=0 .or. q1<=0 .or. profile_width<=0 .or. aspect<=0 .or. tau<=0) error stop "invalid equilibrium"
    if (rmin<1._dp/jmaxp1 .or. rmin>=rmax .or. rmax>=1) error stop "invalid radial interval"
    if (rhos0<=0 .or. delwavescale<=0 .or. dtt<=0) error stop "invalid rho*, basis width or dt"
    eps = 1/aspect
    n = jmaxp1
    p = nwaverad
    allocate(r(n),ar(n),fac(n),drm(n),rdr(n),q(n),den(n),ti(n),dlnn(n),dlnt(n))
    r = [(real(j,dp)/n,j=1,n)]
    ar = r
    fac = 1
    fac(1)=.5_dp
    fac(n)=.5_dp
    drm = 1._dp/n
    rdr = ar*fac*drm
    q = q0+q1*r**2
    den = exp(-profile_width*eps*rln*tanh((r-rcentre)/profile_width))
    ti = exp(-profile_width*eps*rlti*tanh((r-rcentre)/profile_width))
    dlnn = -eps*rln/cosh((r-rcentre)/profile_width)**2
    dlnt = -eps*rlti/cosh((r-rcentre)/profile_width)**2

    ! Only the accepted labels take part in the large allocations below.
    kmax = mmax*p
    allocate(mf(-kmax:kmax),nfb(-kmax:kmax),iwave(kmax),jss(kmax),rss(kmax))
    allocate(kw(kmax,p),kmw(kmax,p),kpw(kmax,p))
    mf = 0
    nfb = 0
    call surface
    if (kmax==0) error stop "no rational surfaces survived the mode cuts"
    do k=1,kmax
      if (kw(k,iwave(k))/=k .or. nfb(k)/=ntor .or. mf(k)/=-mf(-k)) error stop "invalid TRB labels"
      if (trb_basis) then
        if (rss(k)/=r(jss(k))) error stop "invalid TRB centre"
      else
        if (abs(q0+q1*rss(k)**2-real(mf(k),dp)/ntor)>1.e-12_dp) error stop "invalid resonance"
      endif
    enddo
    allocate(delwave(kmax),wave(0:n,0:kmax),dwavedr(0:n,0:kmax),wave_norm(kmax))
    wave=0
    dwavedr=0
    call wavefunction
    n = kmax
    allocate(fields(4*n),saved(4*n),ph(n),linear(4*n,4*n),potential(4*n,n))
    allocate(phi_n(n,n),phi_perp(n,n))
    linear=0
    potential=0
    phi_n=0
    phi_perp=0
    ! Deterministic broadband perturbation for checking a finite RK2 trajectory.
    do j=1,4*n
      fields(j)=cmplx(sin(.31_dp*j),cos(.83_dp*j),kind=dp)/sqrt(real(4*n,dp))
    enddo
  end subroutine

  subroutine str_flds()
    saved=fields
  end subroutine

  subroutine evolve_flds()
    fields = saved + delt*(matmul(linear,fields)+matmul(potential,ph))
  end subroutine

  subroutine evolve_ph()
    ph = matmul(phi_n,fields(:kmax))+matmul(phi_perp,fields(3*kmax+1:))
  end subroutine

  ! Fold out phi only for export. The time integrator uses the separate
  ! quasi-neutrality solve above at the beginning and after each RK2 stage.
  subroutine export_solution(initial)
    complex(dp), intent(in) :: initial(:)
    integer :: j,k,n,unit
    n=kmax
    do j=1,n,nwaverad
      k=j+nwaverad-1
      linear(:,j:k) = linear(:,j:k)+matmul(potential(:,j:k),phi_n(j:k,j:k))
      linear(:,3*n+j:3*n+k) = linear(:,3*n+j:3*n+k)+matmul(potential(:,j:k),phi_perp(j:k,j:k))
    enddo
    if (.not.all(ieee_is_finite(abs(fields)))) error stop "non-finite RK2 state"
    if (.not.all(ieee_is_finite(abs(linear)))) error stop "non-finite evolution matrix"
    open(newunit=unit,file='modes.dat',status='new',action='write')
    do k=1,n
      write(unit,'(7(i0,1x),2(es25.16e3,1x))') k,nfb(k),mf(k),iwave(k)-1,jss(k), &
          kmw(k,1),kpw(k,1),rss(k),delwave(k)
    enddo
    close(unit)
    open(newunit=unit,file='solution.bin',status='new',action='write',form='unformatted',access='stream')
    write(unit) time,gram_error,symmetry_error,square_error
    write(unit) initial,fields,ph,phi_n,phi_perp,linear
    close(unit)
  end subroutine
end module
