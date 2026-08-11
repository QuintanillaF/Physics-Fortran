# Interpolación, derivación e integración

Comparación de tres métodos de interpolación (Lagrange, Newton con diferencias divididas, y spline cúbico) sobre una misma función, y propagación de esa interpolación a derivación e integración numérica.

La función usada es `10·exp(-0.05x²)·sin(0.9x)² + 0.05x²`, tomada como referencia para calcular el error de cada método.

## Archivos

- `codigo/ejercicio.f90` — programa principal.
- `modulos/modulo_leer.f90` — lectura de datos.
- `modulos/modulo_mat.f90` — Lagrange, Newton, spline, derivación e integración (rectángulos y trapecios).
- `resultados/` — gráficos ya generados en una corrida anterior:
  - `Todas_las_funciones.png` — función real junto a las tres interpolaciones.
  - `Derivadas_dos_pasos.png` — derivadas numéricas comparadas contra la derivada analítica.

## Compilar

```bash
gfortran -c modulos/modulo_leer.f90 modulos/modulo_mat.f90
gfortran -I. codigo/ejercicio.f90 *.o -o ejercicio
```

## Correr

```bash
./ejercicio
```

Pide el paso `h`. Con eso calcula cuántos puntos hay en el rango, interpola con los tres métodos, deriva e integra, y para cada punto marca si el error supera el 10%. Al final indica qué método tuvo menor error y genera los `.dat` para graficar.

Nota: en los bordes del intervalo, Newton y Lagrange se vuelven inestables por tratarse de polinomios de grado alto — por eso el barrido de puntos no arranca desde el extremo del rango sino un poco más adentro.
