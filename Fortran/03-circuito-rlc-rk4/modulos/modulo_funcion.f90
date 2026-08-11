MODULE modulo_funcion
  implicit none
contains

  SUBROUTINE sistema(t, y, dydt, R0, R1, L, C, V0)
    implicit none
    real(8), intent(in) :: t, y(2)
    real(8), intent(out) :: dydt(2)
    real(8), intent(in) :: R0, R1, L, C, V0

    dydt(1) = y(2)
    dydt(2) = (V0 - R0*y(2) - R1*y(2)**3 - y(1)/C) / L
  end SUBROUTINE sistema

end MODULE modulo_funcion
