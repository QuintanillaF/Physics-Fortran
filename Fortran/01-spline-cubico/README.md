# Spline cúbico

Interpolación de un conjunto de puntos usando splines cúbicos naturales. El programa arma el sistema tridiagonal para los coeficientes de cada tramo, lo resuelve con las rutinas de `modulo_mat`, y evalúa el spline en un punto pedido por consola.

## Archivos

- `codigo/splinecubico.f90` — programa principal.
- `modulos/modulo_leer.f90` — lectura del archivo de datos (`datos.dat`, dos columnas: x y f(x)).
- `modulos/modulo_mat.f90` — álgebra lineal (resolución del sistema tridiagonal, usa LAPACK/BLAS).

## Compilar

```bash
gfortran -c modulos/modulo_leer.f90 modulos/modulo_mat.f90
gfortran -I. codigo/splinecubico.f90 *.o -llapack -lblas -o splinecubico
```

## Correr

```bash
./splinecubico
```

Pide el valor de x donde interpolar (con punto decimal, por ejemplo `0.25`). Devuelve el valor interpolado, lo compara contra la función real usada de referencia (`x*cos(x) - 2x² + 3x - 1`) y muestra el error absoluto.

Falta el archivo `datos.dat` con los puntos de entrada — el programa lo busca en el mismo directorio desde donde se ejecuta.
