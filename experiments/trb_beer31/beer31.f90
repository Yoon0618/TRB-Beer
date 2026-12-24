! Linear electrostatic Beer 3+1, field order (n, V, P_parallel, P_perp).
! The first index of a projected quantity is always the output TRB label.
module beer31
  use trb
  use linear_algebra, only: eye, solve_block, spectral_abs
  implicit none
  real(dp), parameter :: heat=sqrt(2._dp/acos(-1._dp))
  real(dp), parameter :: ac(5)=[1.232_dp,-.912_dp,-1.164_dp,.478_dp,.515_dp]
  real(dp), parameter :: bc(5)=[.437_dp,.362_dp,.294_dp,-1.926_dp,-.958_dp]
  real(dp), allocatable :: rq(:),wq(:),safety(:),tq(:),denq(:),psi(:,:)
contains
  ! Only |k_parallel| and sgn(k_parallel) use this grid. All other terms
  ! use the original mesh. Split at the actual roots even for snapped centres.
  subroutine resonant_grid()
    real(dp), parameter :: x4(4)=[-.8611363115940526_dp,-.3399810435848563_dp, &
                                  .3399810435848563_dp, .8611363115940526_dp]
    real(dp), parameter :: w4(4)=[.3478548451374539_dp,.6521451548625461_dp, &
                                  .6521451548625461_dp,.3478548451374539_dp]
    real(dp), allocatable :: edge(:), x(:)
    real(dp) :: centre,half
    integer :: panels,i,k,j,npt,p
    if (.not.split) then
      rq=r
      wq=rdr
      safety=q
      tq=ti
      denq=den
      psi=wave(1:,1:)
      return
    endif
    panels=jmaxp1/4
    allocate(edge(0:panels+kmax/nwaverad))
    edge(:panels)=[(r(1)+(r(jmaxp1)-r(1))*i/panels,i=0,panels)]
    do k=1,kmax,nwaverad
      centre=sqrt((real(mf(k),dp)/ntor-q0)/q1)
      if(centre<=r(1) .or. centre>=r(jmaxp1)) cycle
      j=count(edge(:panels)<centre)
      if(edge(j)==centre) cycle
      edge(j+1:panels+1)=edge(j:panels)
      edge(j)=centre
      panels=panels+1
    enddo
    npt=4*panels
    allocate(rq(npt),wq(npt),psi(npt,kmax),x(npt))
    do j=1,panels
      i=4*(j-1)
      half=.5_dp*(edge(j)-edge(j-1))
      rq(i+1:i+4)=edge(j-1)+half*(1+x4)
      wq(i+1:i+4)=rq(i+1:i+4)*half*w4
    enddo
    safety=q0+q1*rq**2
    tq=exp(-profile_width*eps*rlti*tanh((rq-rcentre)/profile_width))
    denq=exp(-profile_width*eps*rln*tanh((rq-rcentre)/profile_width))
    do k=1,kmax,nwaverad
      x=(rq-rss(k))/delwave(k)
      psi(:,k)=exp(-.5_dp*x**2)/sqrt(rq+puny)
      if(nwaverad>1) psi(:,k+1)=2*x*psi(:,k)
      do p=2,nwaverad-1
        psi(:,k+p)=2*x*psi(:,k+p-1)-2*(p-1)*psi(:,k+p-2)
      enddo
    enddo
    do k=1,kmax
      psi(:,k)=psi(:,k)/wave_norm(k)
    enddo
  end subroutine

  ! u(:,l) multiplies Gamma_l * phi. Project all profile weights on the
  ! original radial mesh, including |k_parallel| before projection.
  subroutine same_m(i,j,c,u,b,mt,minv,mtn)
    integer, intent(in) :: i,j
    complex(dp), intent(out) :: c(4,4),u(4,3)
    real(dp), intent(out) :: b,mt,minv,mtn
    real(dp) :: z(jmaxp1),k(jmaxp1),h(size(rq)),x(jmaxp1),star(jmaxp1)
    real(dp) :: width,m,hs,hts,hns
    complex(dp) :: sn,st,sn_t,st_t
    c=0
    u=0
    z=rdr*wave(1:,i)*wave(1:,j)
    gram_error=max(gram_error,abs(sum(z)-merge(1._dp,0._dp,i==j)))
    mt=sum(z*ti)
    minv=sum(z/den)
    mtn=sum(z*ti/den)
    width=delwave(j)
    m=mf(j)
    x=(r-rss(j))/width
    b=rhos0**2*sum(z*ti*((m*m-.25_dp)/r**2-(x**2-2*iwave(j)+1)/width**2))
    k=z*eps*(m/q-nfb(j))
    h=wq*psi(:,i)*psi(:,j)*eps*abs(m/safety-nfb(j))*sqrt(tq)
    hs=sum(h)
    hts=sum(h*tq)
    hns=sum(h*denq)
    star=m*rhos0*z*den/r
    sn_t=ii*sum(star*dlnn)
    st_t=ii*sum(star*dlnt)
    sn=ii*sum(star*ti*dlnn)
    st=ii*sum(star*ti*dlnt)

    c(1,2)=-ii*sum(k*den)
    c(2,3)=-ii*sum(k/den)
    c(3,1)=2*heat*hts
    c(3,2)=-3*ii*sum(k*den*ti)
    c(3,3)=-2*heat*hs
    c(4,1)=heat*hts
    c(4,2)=-ii*sum(k*den*ti)
    c(4,4)=-heat*hs
    u(:,1)=[sn_t,-ii*sum(k),sn+st,sn+st]
    u(1,2)=st_t
    u(3,2)=st
    u(4,2)=sn+2*st-heat*hns
    u(4,3)=st
  end subroutine

  ! Project the two adjacent m harmonics. The derivative and sgn(k_parallel)
  ! belong to the input j. d0 is the real i*Omega_(d,1/T) used in |D|.
  subroutine adjacent_m(i,j,c,u,d0)
    integer, intent(in) :: i,j
    complex(dp), intent(out) :: c(4,4),u(4,3)
    real(dp), intent(out) :: d0
    real(dp) :: dm,z(jmaxp1),drift(jmaxp1),mirror(jmaxp1),signed_g(size(rq))
    real(dp) :: freq(size(rq)),wn(jmaxp1),wt(jmaxp1)
    complex(dp) :: d,dt,dn,dnt,g,gn,gn_t,gi,gs,gts,gns,dc,dtc,dtp
    c=0
    u=0
    dm=mf(i)-mf(j)
    if (abs(dm)/=1) error stop "non-adjacent TRB label"
    z=rdr*wave(1:,i)
    drift=-.5_dp*rhos0*eps*z*(mf(j)/r*wave(1:,j)-dm*dwavedr(1:,j))
    mirror=-.5_dp*eps**2*dm*z*wave(1:,j)*r/q
    d0=-sum(drift)
    d=ii*sum(drift*ti)
    dt=ii*sum(drift*ti**2)
    dn=ii*sum(drift*den*ti)
    dnt=ii*sum(drift*den)
    g=ii*sum(mirror)
    gn=ii*sum(mirror*den)
    gn_t=ii*sum(mirror*den*ti)
    gi=ii*sum(mirror/den)
    ! Beer & Hammett (1996), eqs. 99-101. Switch only the three mirror
    ! contributions in the global model. Neither |K| nor -G*Gamma_2 changes.
    if (beer_1996) then
      c(2,1)=0
      c(3,2)=gn_t
      gs=0
      gts=0
      gns=0
    else
      c(2,1)=ii*sum(mirror*ti/den)
      c(3,2)=3*gn_t
      freq=mf(j)/safety-nfb(j)
      signed_g=-.5_dp*eps**2*dm*wq*psi(:,i)*psi(:,j)*rq/safety*sqrt(tq) &
               *merge(sign(1._dp,freq),0._dp,freq/=0)
      gs=ii*sum(signed_g)
      gts=ii*sum(signed_g*tq)
      gns=ii*sum(signed_g*denq)
    endif
    dc=d
    dtc=dt
    dtp=dt
    if (product_rule) then
      ! docs/3+1.typ section 7. Only the differentiated equilibrium factors
      ! are changed. The diamagnetic drive is present for both settings.
      wn=rhos0*q*ti*dlnn/(eps*r)
      wt=rhos0*q*ti*dlnt/(eps*r)
      dc=d+ii*sum(mirror*wn)
      dtc=dt+ii*sum(mirror*ti*(wn-wt))
      dtp=dt-ii*sum(mirror*ti*wt)
    endif

    c(1,2)=gn
    c(1,3:4)=-ii*sum(drift)
    c(2,2)=-(4+2*bc(5))*d
    c(2,3)=gi
    c(2,4)=-gi
    c(3,1)=4*dtp+2*(bc(1)+bc(2))*dtc
    c(3,3)=-7*d-2*ii*heat*gs-2*bc(1)*dc
    c(3,4)=-d+2*ii*heat*gs-2*bc(2)*dc
    c(4,1)=3*dtp+2*(bc(3)+bc(4))*dtc+2*ii*heat*gts
    c(4,2)=2*gn_t
    c(4,3)=-d-2*bc(3)*dc
    c(4,4)=-5*d-2*ii*heat*gs-2*bc(4)*dc
    u(1,1)=-2*dnt
    u(3,1)=-4*dn
    u(4,1)=-3*dn
    u(:,2)=[-dnt,-g,-dn+2*ii*heat*gns,-4*dn-2*ii*heat*gns]
    u(4,3)=-dn
  end subroutine

  subroutine input_block(first,p,drift,mt)
    integer, intent(in) :: first,p
    real(dp), intent(inout) :: drift(:,:),mt(:,:)
    real(dp) :: b(p,p),minv(p,p),mtn(p,p),id(p,p),response(p,p),gyro(p,p,3)
    complex(dp) :: c(4,4),u(4,3),up(4*p,p,3)
    integer :: n,i,j,ip,jp,dm,lower,upper,last,l,f,row
    n=kmax
    last=first+p-1
    id=eye(p)
    do dm=0,2
      ! Input m itself first, then m-1 and m+1 from TRB's neighbour table.
      select case(dm)
      case(0)
        lower=kw(first,1)
      case(1)
        lower=kmw(first,1)
      case(2)
        lower=kpw(first,1)
      end select
      if (lower==0) cycle
      upper=lower+p-1
      do jp=1,p
        j=kw(first,jp)
        do ip=1,p
          i=kw(lower,ip)
          if (dm==0) then
            call same_m(i,j,c,u,b(ip,jp),mt(i,j),minv(ip,jp),mtn(ip,jp))
          else
            call adjacent_m(i,j,c,u,drift(i,j))
          endif
          linear(i::n,j::n)=c
          up(ip::p,jp,:)=u
        enddo
      enddo
      if (dm==0) then
        gyro(:,:,1)=solve_block(id+b/2,id)
        gyro(:,:,2)=matmul(gyro(:,:,1),gyro(:,:,1))-gyro(:,:,1)
        gyro(:,:,3)=matmul(gyro(:,:,2),2*gyro(:,:,1)-id)
        response=solve_block(tau*id+(1+tau)*b,id+b)
        phi_n(first:last,first:last)=matmul(response, &
            matmul(mtn,gyro(:,:,1))-matmul(gyro(:,:,2),mtn))
        phi_perp(first:last,first:last)=matmul(response,matmul(gyro(:,:,2),minv))
      endif
      do f=0,3
        row=f*n+lower
        do l=1,3
          potential(row:f*n+upper,first:last)=potential(row:f*n+upper,first:last) + &
              matmul(up(f*p+1:(f+1)*p,:,l),gyro(:,:,l))
        enddo
      enddo
    enddo
  end subroutine

  subroutine assemble()
    real(dp), allocatable :: drift(:,:),mt(:,:),h(:,:)
    integer :: j,n
    n=kmax
    call resonant_grid()
    allocate(drift(n,n),mt(n,n),h(n,n))
    drift=0
    mt=0
    gram_error=0
    do j=1,n,nwaverad
      call input_block(j,nwaverad,drift,mt)
    enddo
    if (gram_error>1.e-7_dp) then
      write(*,'(a,es12.4)') "Gram error = ", gram_error
      error stop "Gram matrix error, increase Nr or narrow the basis"
    endif
    call spectral_abs(drift,h,symmetry_error,square_error)
    ! Spectral closure of compare_beer_spectrum.py: M_T |D| and M_T^2 |D|.
    drift=matmul(mt,h)
    h=matmul(mt,drift)
    linear(n+1:2*n,n+1:2*n)=linear(n+1:2*n,n+1:2*n)-2*ac(5)*drift
    linear(2*n+1:3*n,:n)=linear(2*n+1:3*n,:n)+2*(ac(1)+ac(2))*h
    linear(2*n+1:3*n,2*n+1:3*n)=linear(2*n+1:3*n,2*n+1:3*n)-2*ac(1)*drift
    linear(2*n+1:3*n,3*n+1:)=linear(2*n+1:3*n,3*n+1:)-2*ac(2)*drift
    linear(3*n+1:,:n)=linear(3*n+1:,:n)+2*(ac(3)+ac(4))*h
    linear(3*n+1:,2*n+1:3*n)=linear(3*n+1:,2*n+1:3*n)-2*ac(3)*drift
    linear(3*n+1:,3*n+1:)=linear(3*n+1:,3*n+1:)-2*ac(4)*drift
  end subroutine
end module

program trb_beer31
  use beer31
  implicit none
  complex(dp), allocatable :: initial(:)
  integer :: step
  read(*,nml=case31)
  call initialize()
  call assemble()
  initial=fields
  call evolve_ph
  do step=1,steps
    call t_step
  enddo
  call export_solution(initial)
end program
