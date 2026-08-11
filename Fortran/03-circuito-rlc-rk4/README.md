# Circuito RLC con Runge-Kutta 4

Resolución de un circuito RLC (carga del capacitor y corriente en el tiempo) integrando el sistema de ecuaciones diferenciales con Runge-Kutta de orden 4.

## Archivos

- `codigo/circuito_rlc.f90` — programa principal.
- `modulos/modulo_leer.f90` — lectura de parámetros.
- `modulos/modulo_funcion.f90` — definición de las ecuaciones del circuito.
- `modulos/modulo_rk4.f90` — paso de integración RK4.

## Compilar

```bash
gfortran -c modulos/modulo_leer.f90 modulos/modulo_funcion.f90 modulos/modulo_rk4.f90
gfortran -I. codigo/circuito_rlc.f90 *.o -o circuito_rlc
```

## Correr

```bash
./circuito_rlc
```

Los parámetros (R0, R1, L, C, V0, tiempo final y paso h) se leen de un archivo `input.dat` con esos siete valores, uno por línea. El programa genera `Q_vs_t.dat` (carga en función del tiempo) e `I_vs_t.dat` (corriente en función del tiempo).
