program circuito_rlc
  use modulo_leer
  use modulo_funcion
  use modulo_rk4
  implicit none

  ! Variables
  real(8), allocatable :: datos(:)
  real(8) :: R0, R1, L, C, V0, tf, h
  real(8) :: t
  real(8), dimension(2) :: y
  integer :: n, i

  ! Leer parámetros desde input.dat
  call leer_filas_reales("input.dat", datos, n)

  if (n /= 7) then
     print *, "ERROR: input.dat debe tener exactamente 7 líneas con parámetros reales."
     stop
  end if

  ! Asignar parámetros
  R0 = datos(1)
  R1 = datos(2)
  L  = datos(3)
  C  = datos(4)
  V0 = datos(5)
  tf = datos(6)
  h  = datos(7)

  ! Inicializar condiciones iniciales
  y = 0.0d0
  t = 0.0d0
  n = int(tf / h) + 1

  open(unit=10, file="Q_vs_t.dat", status="replace")
  open(unit=11, file="I_vs_t.dat", status="replace")

  write(10,*) "# t        Q(t)"
  write(11,*) "# t        I(t)"

  do i = 1, n
     write(10,*) t, y(1)
     write(11,*) t, y(2)
     call rk4(t, y, h, R0, R1, L, C, V0)
  end do

  close(10)
  close(11)
  print *, "Resultados en Q_vs_t.dat e I_vs_t.dat"
end program circuito_rlc
