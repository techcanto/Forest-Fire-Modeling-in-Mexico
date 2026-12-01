import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch


# --- Gráfico de resumen temporal ---
archivo_resumen = "resumen_incendio.csv"
datos = pd.read_csv(archivo_resumen)

fig, ax = plt.subplots(figsize=(10, 5))
ax.plot(datos["tiempo_s"], datos["frios"], label="Fríos", color="blue")
ax.plot(datos["tiempo_s"], datos["calentando"], label="Calentándose", color="orange")
ax.plot(datos["tiempo_s"], datos["ardiendo"], label="Ardiendo", color="red")
ax.plot(datos["tiempo_s"], datos["quemados"], label="Quemados", color="black")
ax.set_xlabel("Tiempo (s)")
ax.set_ylabel("Número de árboles")
ax.set_title("Evolución del estado del bosque")
ax.grid(True)
ax.legend()
fig.tight_layout()
plt.savefig("evolucion_estados.png", dpi=150)
plt.show()

# --- Mapas de calor de temperatura ---
archivo_datos = "resultados_incendio.csv"
datos_incendio = pd.read_csv(archivo_datos)

tiempos_disponibles = sorted(datos_incendio["tiempo_s"].unique())
instantes = [
    tiempos_disponibles[0],
    tiempos_disponibles[len(tiempos_disponibles) // 4],
    tiempos_disponibles[len(tiempos_disponibles) // 2],
    tiempos_disponibles[3 * len(tiempos_disponibles) // 4],
    tiempos_disponibles[-1],
]

fig, axes = plt.subplots(2, 3, figsize=(15, 10))
axes = axes.flatten()

for idx, t in enumerate(instantes):
    datos_t = datos_incendio[datos_incendio["tiempo_s"] == t]
    if datos_t.empty:
        continue

    matriz_temp = np.full((100, 100), np.nan)
    for _, row in datos_t.iterrows():
        if row["estado"] != 0:
            matriz_temp[int(row["fila"]), int(row["columna"])] = row["temperatura_c"]

    ax = axes[idx]
    im = ax.imshow(matriz_temp, cmap="hot", origin="lower", vmin=25, vmax=400)
    ax.set_title(f"t = {t} s")
    ax.set_xlabel("Columna")
    ax.set_ylabel("Fila")
    plt.colorbar(im, ax=ax, label="Temperatura (°C)")

if len(instantes) < len(axes):
    axes[-1].axis("off")

fig.suptitle("Mapas de calor de la temperatura del incendio", fontsize=14)
fig.tight_layout()
plt.savefig("mapas_calor.png", dpi=150)
plt.show()

# --- Mapas de estado (autómata celular) con QUEMADO ---
# Estados: 0=VACIO, 1=FRIO, 2=CALENTANDO, 3=ARDIENDO, 4=QUEMADO
cmap_estados = ListedColormap(["white", "green", "yellow", "red", "black"])
etiquetas = ["Vacío", "Frío", "Calentando", "Ardiendo", "Quemado"]

fig, axes = plt.subplots(2, 3, figsize=(15, 10))
axes = axes.flatten()

for idx, t in enumerate(instantes):
    datos_t = datos_incendio[datos_incendio["tiempo_s"] == t]
    if datos_t.empty:
        continue

    matriz_estado = np.full((100, 100), np.nan)
    for _, row in datos_t.iterrows():
        matriz_estado[int(row["fila"]), int(row["columna"])] = int(row["estado"])

    ax = axes[idx]
    im = ax.imshow(matriz_estado, cmap=cmap_estados, origin="lower", vmin=0, vmax=4)
    ax.set_title(f"t = {t} s")
    ax.set_xlabel("Columna")
    ax.set_ylabel("Fila")

if len(instantes) < len(axes):
    axes[-1].axis("off")

# Leyenda compartida para los estados
parches = [Patch(facecolor=cmap_estados(i), label=etiquetas[i]) for i in range(5)]
fig.legend(handles=parches, loc="lower center", ncol=5, frameon=False)

fig.suptitle("Estados del autómata celular (incluye QUEMADO)", fontsize=14)
fig.tight_layout(rect=[0, 0.04, 1, 1])
plt.savefig("mapas_estado.png", dpi=150)
plt.show()

print("Visualizaciones generadas:")
print("  - evolucion_estados.png")
print("  - mapas_calor.png")
print("  - mapas_estado.png")


# --- 1. Gráfico de resumen temporal ---
archivo_resumen = "resumen_incendio.csv"
datos = pd.read_csv(archivo_resumen)

fig, ax = plt.subplots(figsize=(10, 5))
ax.plot(datos["tiempo_s"], datos["frios"], label="Fríos", color="blue")
ax.plot(datos["tiempo_s"], datos["calentando"], label="Calentándose", color="orange")
ax.plot(datos["tiempo_s"], datos["ardiendo"], label="Ardiendo", color="red")
ax.plot(datos["tiempo_s"], datos["quemados"], label="Quemados", color="black")
ax.set_xlabel("Tiempo (s)")
ax.set_ylabel("Número de árboles")
ax.set_title("Evolución del estado del bosque")
ax.grid(True)
ax.legend()
fig.tight_layout()
plt.savefig("evolucion_estados.png", dpi=150)
plt.show()

# --- 2. NUEVO: Gráfico de Materia Prima y CO2 ---
archivo_emisiones = "emisiones.csv"
datos_emi = pd.read_csv(archivo_emisiones)

fig, ax1 = plt.subplots(figsize=(10, 5))

# Eje Y izquierdo: Materia prima
color_madera = 'saddlebrown'
ax1.set_xlabel('Tiempo (s)')
ax1.set_ylabel('Materia prima afectada (kg)', color=color_madera)
ax1.plot(datos_emi['tiempo_s'], datos_emi['materia_quemada_kg'], color=color_madera, linewidth=3, label='Madera quemada')
ax1.tick_params(axis='y', labelcolor=color_madera)
ax1.grid(True, linestyle='--', alpha=0.6)

# Eje Y derecho: CO2 emitido (comparte el mismo eje X)
ax2 = ax1.twinx()  
color_co2 = 'dimgray'
ax2.set_ylabel('CO₂ emitido (kg)', color=color_co2)
ax2.plot(datos_emi['tiempo_s'], datos_emi['co2_emitido_kg'], color=color_co2, linewidth=3, linestyle='-.', label='CO₂ emitido')
ax2.tick_params(axis='y', labelcolor=color_co2)

# Título y leyenda unificada
fig.suptitle("Impacto Ambiental: Pérdida de Materia Prima y Emisiones de CO₂", fontsize=14)
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc='upper left')

fig.tight_layout()
plt.savefig("emisiones_co2.png", dpi=150)
plt.show()
