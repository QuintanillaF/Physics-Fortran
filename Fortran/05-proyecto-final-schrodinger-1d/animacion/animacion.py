import numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.animation import PillowWriter

plt.style.use("dark_background")

def leer_datos(nombre_archivo):
    with open(nombre_archivo, 'r') as f:
        bloques = f.read().strip().split('\n\n')

    tiempos = []
    datos = []
    for bloque in bloques:
        lineas = bloque.strip().split('\n')
        tiempo = int(lineas[0])
        x = []
        psi2 = []
        for linea in lineas[1:]:
            val = list(map(float, linea.split()))
            x.append(val[0])
            psi2.append(val[1])
        tiempos.append(tiempo)
        datos.append((np.array(x), np.array(psi2)))
    return tiempos, datos

# Leer los datos generados por Fortran
t_f, datos_f = leer_datos("salida_fdtd.dat")
t_m, datos_m = leer_datos("salida_matriz.dat")

# Inicializar figura
fig, ax = plt.subplots(1,1, figsize=(8,4))
ln1, = plt.plot([], [], 'r-', lw=2, label="Método FDTD")
ln2, = plt.plot([], [], 'b--', lw=2, label="Método de Matrices")
ax.set_xlim(0, 1)
ax.set_ylim(-0.1, max(max(d[1]) for d in datos_f + datos_m)*1.1)  #  |ψ|² tiene q estar entre 0 y 1
ax.set_xlabel("$x$", fontsize=20)
ax.set_ylabel("$|\psi(x)|^2$", fontsize=20)
ax.set_title("$Densidad\\ de\\ Probabilidad$", fontsize=20)
ax.legend(loc="upper left")
plt.tight_layout()

# Función de animación
def animate(i):
    x1, y1 = datos_f[i]
    x2, y2 = datos_m[i]
    ln1.set_data(x1, y1)
    ln2.set_data(x2, y2)
    return ln1, ln2

# Crear animación
ani = animation.FuncAnimation(fig, animate, frames=len(datos_f), interval=25, blit=True)

# Guardar como gif
ani.save('comparacion.gif', writer='pillow', fps=40, dpi=100)

print("GIF guardado como comparacion.gif")