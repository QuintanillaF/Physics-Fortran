# Ecuación de Schrödinger en 1D

Proyecto final de la materia. Resuelve la ecuación de Schrödinger unidimensional dependiente del tiempo con dos métodos distintos y compara los resultados:

- **FDTD**: discretización directa en diferencias finitas, evolucionando la función de onda paso a paso en el tiempo.
- **Método matricial**: se plantea la ecuación estacionaria como un sistema de ecuaciones lineales con una matriz tridiagonal simétrica y se resuelve por autovalores/autovectores.

El potencial usado es un pozo gaussiano y la condición inicial es una función seno normalizada. El informe completo con el desarrollo teórico está en `informe/Final_Computacional.pdf`.

## Archivos

- `codigo/comparacion.f90` — programa principal, corre ambos métodos y guarda los resultados.
- `modulos/modulo_leer.f90` — lectura de parámetros.
- `modulos/modulo_schrodinger.f90` — implementación de los dos métodos (FDTD y matricial).
- `animacion/animacion.py` — script en Python que toma las salidas de Fortran y arma un gif comparando ambos métodos.
- `resultados/animacion.gif` — animación ya generada.
- `informe/Final_Computacional.pdf` — informe escrito del proyecto.

## Compilar y correr (Fortran)

```bash
gfortran -c modulos/modulo_leer.f90 modulos/modulo_schrodinger.f90
gfortran -I. codigo/comparacion.f90 *.o -o comparacion
./comparacion
```

Los parámetros (número de puntos espaciales, pasos de tiempo, dt, longitud del dominio, cada cuántos pasos guardar) se leen de `input.dat`. El programa genera tres archivos: `salida_fdtd.dat`, `salida_matriz.dat` y `potencial.dat`. Con muchos pasos de tiempo la corrida puede tardar, conviene revisar `input.dat` antes de correrlo entero.

## Animación (Python)

Con las salidas de Fortran ya generadas:

```bash
pip install numpy matplotlib
python animacion.py
```

El script lee los `.dat` de salida, que están separados en bloques por líneas en blanco (un bloque por paso de tiempo guardado), y arma el gif comparando la evolución de ambos métodos.
