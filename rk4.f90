! 期末考第2題：四階 Runge-Kutta 求解二、三、四階常微分方程，並與解析解驗算
! 作法：高階 ODE 化為一階方程組 y' = f(t,y)
module odes
  implicit none
contains
  subroutine f(id, n, t, y, dy)
    integer, intent(in) :: id, n
    double precision, intent(in) :: t, y(n)
    double precision, intent(out) :: dy(n)
    select case (id)
    case (2)   ! y'' + 3y' + 2y = 0
      dy(1) = y(2)
      dy(2) = -3.d0*y(2) - 2.d0*y(1)
    case (3)   ! y''' - 6y'' + 11y' - 6y = 0
      dy(1) = y(2)
      dy(2) = y(3)
      dy(3) = 6.d0*y(3) - 11.d0*y(2) + 6.d0*y(1)
    case (4)   ! y'''' + 5y'' + 4y = 0
      dy(1) = y(2)
      dy(2) = y(3)
      dy(3) = y(4)
      dy(4) = -5.d0*y(3) - 4.d0*y(1)
    end select
  end subroutine f

  double precision function exact(id, t)
    integer, intent(in) :: id
    double precision, intent(in) :: t
    select case (id)
    case (2); exact = 2.d0*exp(-t) - exp(-2.d0*t)
    case (3); exact = exp(t) + exp(2.d0*t) + exp(3.d0*t)
    case (4); exact = cos(t)
    end select
  end function exact
end module odes

program rk4_main
  use odes
  implicit none
  integer :: id, n, s
  integer, parameter :: nsteps = 10
  double precision :: y(4), k1(4), k2(4), k3(4), k4(4), t, h, ye, maxerr
  character(len=120) :: title(2:4)
  title(2) = "二階：y'' + 3y' + 2y = 0, y(0)=1, y'(0)=0"
  title(3) = "三階：y''' - 6y'' + 11y' - 6y = 0, y(0)=3, y'(0)=6, y''(0)=14"
  title(4) = "四階：y'''' + 5y'' + 4y = 0, y(0)=1, y'(0)=0, y''(0)=-1, y'''(0)=0"
  h = 0.1d0
  do id = 2, 4
    n = id
    select case (id)
    case (2); y(1:2) = [1.d0, 0.d0]
    case (3); y(1:3) = [3.d0, 6.d0, 14.d0]
    case (4); y(1:4) = [1.d0, 0.d0, -1.d0, 0.d0]
    end select
    t = 0.d0; maxerr = 0.d0
    print '(/,A)', trim(title(id))
    print '(A)', '      t        RK4 數值       解析解         誤差'
    do s = 0, nsteps
      ye = exact(id, t)
      maxerr = max(maxerr, abs(y(1)-ye))
      if (mod(s,2) == 0) print '(F8.2,2F15.8,ES12.3)', t, y(1), ye, abs(y(1)-ye)
      if (s == nsteps) exit
      call f(id,n,t,y(1:n),k1(1:n))
      call f(id,n,t+h/2,y(1:n)+h/2*k1(1:n),k2(1:n))
      call f(id,n,t+h/2,y(1:n)+h/2*k2(1:n),k3(1:n))
      call f(id,n,t+h,y(1:n)+h*k3(1:n),k4(1:n))
      y(1:n) = y(1:n) + h/6*(k1(1:n)+2*k2(1:n)+2*k3(1:n)+k4(1:n))
      t = t + h
    end do
    print '(A,ES10.3)', '最大絕對誤差 = ', maxerr
  end do
end program rk4_main
