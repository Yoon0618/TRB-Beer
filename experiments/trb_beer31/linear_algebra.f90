! Small dense problems without a dependency on NAG or a Fortran LAPACK ABI.
module linear_algebra
  use iso_fortran_env, only: dp => real64
  implicit none
contains
  function eye(n) result(a)
    integer, intent(in) :: n
    real(dp) :: a(n,n)
    integer :: j
    a = 0
    do j=1,n
      a(j,j) = 1
    enddo
  end function

  ! Solve a small Padé block with partial pivoting and multiple right sides.
  function solve_block(a,b) result(x)
    real(dp), intent(in) :: a(:,:), b(:,:)
    real(dp) :: x(size(b,1),size(b,2)), lu(size(a,1),size(a,2))
    real(dp) :: row(size(a,2)), scale
    integer :: n, i, j, k
    n = size(a,1)
    lu = a
    x = b
    do j=1,n
      k = j-1+maxloc(abs(lu(j:,j)),dim=1)
      if (abs(lu(k,j)) <= epsilon(1._dp)*maxval(abs(a))) error stop "singular Pade block"
      if (k/=j) then
        row=lu(k,:)
        lu(k,:)=lu(j,:)
        lu(j,:)=row
        row=x(k,:)
        x(k,:)=x(j,:)
        x(j,:)=row
      endif
      do i=j+1,n
        scale = lu(i,j)/lu(j,j)
        lu(i,j:) = lu(i,j:) - scale*lu(j,j:)
        x(i,:) = x(i,:) - scale*x(j,:)
      enddo
    enddo
    do i=n,1,-1
      do k=i+1,n
        x(i,:) = x(i,:) - lu(i,k)*x(k,:)
      enddo
      x(i,:) = x(i,:)/lu(i,i)
    enddo
    if (maxval(abs(matmul(a,x)-b))>1.e-11_dp*maxval(abs(b))) error stop "Pade solve residual"
  end function

  ! Real symmetric D = i Omega_(d,1/T). A cyclic Jacobi diagonalization gives
  ! |D| = V |Lambda| V^T including the zero modes of the odd/even m coupling.
  subroutine spectral_abs(d,h,defect,square_error)
    real(dp), intent(in) :: d(:,:)
    real(dp), intent(out) :: h(:,:), defect, square_error
    real(dp), allocatable :: a(:,:), v(:,:), temp(:)
    real(dp) :: tol, theta, c, s, t, app, aqq, normd
    integer :: p, q, n, sweep
    logical :: changed
    n = size(d,1)
    normd = norm2(d)
    h=0
    defect=0
    square_error=0
    if (normd == 0) return
    defect = norm2(d-transpose(d))/normd
    if (defect > 2.e-8_dp) error stop "drift symmetry failed, increase Nr or narrow the Hermite basis"
    allocate(a(n,n),v(n,n),temp(n))
    a = 0.5_dp*(d+transpose(d))
    v = eye(n)
    tol = 4*epsilon(1._dp)*maxval(abs(a))
    do sweep=1,80
      changed = .false.
      do p=1,n-1
        do q=p+1,n
          if (abs(a(p,q)) <= tol) cycle
          changed = .true.
          theta = (a(q,q)-a(p,p))/(2*a(p,q))
          t = sign(1._dp,theta)/(abs(theta)+hypot(1._dp,theta))
          c = 1/sqrt(1+t*t)
          s = t*c
          app = a(p,p)-t*a(p,q)
          aqq = a(q,q)+t*a(p,q)
          temp = c*a(:,p)-s*a(:,q)
          a(:,q) = s*a(:,p)+c*a(:,q)
          a(:,p) = temp
          a(p,:) = a(:,p)
          a(q,:) = a(:,q)
          a(p,p) = app
          a(q,q) = aqq
          a(p,q) = 0
          a(q,p) = 0
          temp = c*v(:,p)-s*v(:,q)
          v(:,q) = s*v(:,p)+c*v(:,q)
          v(:,p) = temp
        enddo
      enddo
      if (.not.changed) exit
    enddo
    if (changed) error stop "Jacobi diagonalization failed"
    do p=1,n
      a(:,p) = abs(a(p,p))*v(:,p)
    enddo
    h = matmul(a,transpose(v))
    a = 0.5_dp*(d+transpose(d))
    a = matmul(a,a)
    square_error = norm2(matmul(h,h)-a)/norm2(a)
    if (square_error > 1.e-10_dp) error stop "spectral absolute value residual"
  end subroutine
end module
