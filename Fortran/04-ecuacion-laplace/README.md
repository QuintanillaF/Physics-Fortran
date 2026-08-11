# Ecuación de Laplace en 2D

Resolución de la ecuación de Laplace en una grilla 2D por el método de relajación (Jacobi): en cada iteración, el potencial de cada punto interior se actualiza como el promedio de sus cuatro vecinos, hasta que el cambio máximo entre iteraciones cae por debajo de una tolerancia.

Son cuatro ejercicios con distintas condiciones de borde, todos usando la misma rutina de resolución.

## Archivos

- `codigo/ejercicio4_1.f90` — condición de borde simple (un lado a potencial fijo).
- `codigo/ejercicio4_2_a.f90`, `ejercicio4_2_b.f90`, `ejercicio4_2_c.f90` — variantes con distintas configuraciones de electrodos o placas.
- `modulos/modulo_laplace.f90` — método de relajación, incluye variantes con condiciones de borde fijas en distintos puntos de la grilla.
- `modulos/modulo_leer.f90` — lectura de parámetros.

## Compilar y correr

Cada ejercicio se compila igual, cambiando el nombre del archivo:

```bash
gfortran -c modulos/modulo_laplace.f90 modulos/modulo_leer.f90
gfortran -I. codigo/ejercicio4_1.f90 *.o -o ejercicio4_1
./ejercicio4_1
```

Los parámetros (longitud del dominio, cantidad de puntos de la grilla, tolerancia, máximo de iteraciones) se leen de un archivo de entrada por ejercicio (`entrada4_1.dat`, `entrada4_2_a.dat`, etc). Cada uno genera su propio `.dat` con el potencial en toda la grilla, listo para graficar con gnuplot.

La posición de las placas o electrodos está fija en el código, no se puede cambiar desde el archivo de entrada.
