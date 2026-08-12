# Fortran

Trabajos de la materia Física Computacional (Universidad Nacional del Sur). Todo está escrito en Fortran 90, organizado en módulos separados por función (lectura de datos, álgebra, métodos numéricos) y un programa principal por ejercicio.

## Contenido

- **01-spline-cubico** — interpolación con splines cúbicos, resolviendo el sistema tridiagonal para los coeficientes.
- **02-interpolacion-derivacion-integracion** — comparación entre Lagrange, Newton y splines para interpolar, derivar e integrar una misma función.
- **03-circuito-rlc-rk4** — carga y descarga de un circuito RLC resuelto con Runge-Kutta de orden 4.
- **04-ecuacion-laplace** — ecuación de Laplace en 2D por relajación (Jacobi), con distintas condiciones de borde.
- **05-proyecto-final-schrodinger-1d** — proyecto final: ecuación de Schrödinger en 1D resuelta por diferencias finitas dependientes del tiempo y por diagonalización matricial, con comparación de resultados.

## Compilar y correr

Cada carpeta trae su código en `codigo/` y los módulos que usa en `modulos/`. El patrón general es compilar primero los módulos y después el programa principal enlazándolos:

```bash
gfortran -c modulos/*.f90
gfortran -I. codigo/nombre_del_programa.f90 *.o -o ejecutable
./ejecutable
```

Los ejercicios que usan álgebra lineal (spline cúbico, interpolación) necesitan LAPACK y BLAS:

```bash
gfortran -I. codigo/splinecubico.f90 *.o -llapack -lblas -o splinecubico
```

Cada carpeta tiene su propio README con el detalle de parámetros de entrada y qué genera cada programa.

No subí los binarios compilados (`.o`, `.mod`, ejecutables) ni los archivos de salida pesados de las simulaciones — se regeneran corriendo el código.
