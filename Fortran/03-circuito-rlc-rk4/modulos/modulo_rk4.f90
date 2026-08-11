MODULE modulo_rk4
  use modulo_funcion
  implicit none
contains

  SUBROUTINE rk4(t, y, h, R0, R1, L, C, V0)
    implicit none
    real(8), intent(inout) :: t, y(2)
    real(8), intent(in) :: h, R0, R1, L, C, V0
    real(8) :: k1(2), k2(2), k3(2), k4(2), yt(2)

    call sistema(t, y, k1, R0, R1, L, C, V0)
    yt = y + 0.5d0*h*k1
    call sistema(t + 0.5d0*h, yt, k2, R0, R1, L, C, V0)
    yt = y + 0.5d0*h*k2
    call sistema(t + 0.5d0*h, yt, k3, R0, R1, L, C, V0)
    yt = y + h*k3
    call sistema(t + h, yt, k4, R0, R1, L, C, V0)

    y = y + (h/6.0d0)*(k1 + 2*k2 + 2*k3 + k4)
    t = t + h
  end SUBROUTINE rk4

end MODULE modulo_rk4
