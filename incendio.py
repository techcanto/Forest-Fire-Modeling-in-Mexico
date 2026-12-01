import csv
import math
import random
import time

N = 100  # Tamanio de la cuadricula

# Geometría del bosque
TAM_CELDA_M = 5.0  # puede ser 10.0  (distancia fisica entre arboles vecinos)

# Temperaturas en grados Celsius
T_AMBIENTE_C = 25.0 # Punto de partida para todos los arboles
T_MAXIMA_C = 390.0 # Temperatura maxima de la llama
T_FINAL_C = 40.0 # Temperatura final de enfriamento
DELTA_T_MINIMO_C = 0.1

# Duración de la curva de un árbol
TIEMPO_MAXIMO_S = 100.0 # 250.0  # Cuanto tarda un arbol en alcanzar su tem maxima antes de enfriarse
TIEMPO_TOTAL_S = 500.0   # Cuanto tiempo fisico se simula en total

# Temperatura de ignición en Kelvin y Celsius
T_IGNICION_K = 560.9278 # Temperatura minima para que el arbol pase a ardiendo
T_IGNICION_C = T_IGNICION_K - 273.15

PI = math.pi
SIGMA = 5.670400e-8
RADIO_ARBOL_M = 4.0 # Tamanio de la copa (a mayor radio se propaga de forma mas rapido)

# PARÁMETROS AJUSTADOS PARA PROPAGACIÓN:
MASA_COPA_KG = 5.0 # 2.0 A mayor masa mas energia se necesita para subir la temperatura
# 1000:hojas secas, 1700:madera, 2500:madera humeda
CALOR_ESPECIFICO_J_KG_K = 1700.0 # Resistencia del material (mismo efecto que la masa)
ALPHA = 0.15 #  0.05 Cuanto se debilita la radiacion con la distancia
DT = 20.0 # 5.0   (cuanto tiempo fisico avanza en cada iteracion)

# Criterio de transición ARDIENDO -> QUEMADO (Opción A):
T_UMBRAL_QUEMADO_C = T_AMBIENTE_C + 10.0  # 35.0 C

# --- NUEVOS PARÁMETROS AMBIENTALES (Materia prima y CO2) ---
FRACCION_CARBONO = 0.47       # 47% de la madera seca es carbono
RATIO_CO2_CARBONO = 3.6667    # Peso molecular CO2 / C (44/12)
# Lo que da un factor de: 0.47 * 3.6667 = 1.723 kg de CO2 por kg de madera seca

# Estados discretos del autómata celular
VACIO = 0
FRIO = 1
CALENTANDO = 2
ARDIENDO = 3
QUEMADO = 4


class Arbol:
    def __init__(self):
        self.hay_arbol = 0
        self.estado = VACIO
        self.temperatura_c = T_AMBIENTE_C
        self.tiempo_ignicion_s = -1
        self.temperatura_siguiente_c = T_AMBIENTE_C


def temperatura_arbol(tiempo_s: float) -> float:
    if tiempo_s < 0.0:
        tiempo_s = 0.0

    if tiempo_s <= TIEMPO_MAXIMO_S:
        argumento = PI * tiempo_s / (2.0 * TIEMPO_MAXIMO_S)
        return T_IGNICION_C + (T_MAXIMA_C - T_IGNICION_C) * math.sin(argumento)

    proporcion_final = (T_FINAL_C - T_AMBIENTE_C) / (T_MAXIMA_C - T_AMBIENTE_C)
    k = -math.log(proporcion_final) / TIEMPO_MAXIMO_S
    tiempo_enfriamiento = tiempo_s - TIEMPO_MAXIMO_S
    return T_AMBIENTE_C + (T_MAXIMA_C - T_AMBIENTE_C) * math.exp(-k * tiempo_enfriamiento)


def radiacion_emitida(temperatura_c: float) -> float:
    temperatura_k = temperatura_c + 273.15
    return SIGMA * (temperatura_k ** 4.0)


def radiacion_recibida(temperatura_a_c: float, distancia_m: float, alpha: float) -> float:
    if distancia_m <= 0.0 or alpha < 0.0:
        return 0.0

    temperatura_k = temperatura_a_c + 273.15
    flujo_emitido = SIGMA * (temperatura_k ** 4.0)
    factor_geometrico = (RADIO_ARBOL_M * RADIO_ARBOL_M) / (distancia_m * distancia_m)
    factor_atenuacion = math.exp(-alpha * distancia_m)
    return flujo_emitido * factor_geometrico * factor_atenuacion


def potencia_interceptada(temperatura_a_c: float, distancia_m: float, alpha: float) -> float:
    flujo = radiacion_recibida(temperatura_a_c, distancia_m, alpha)
    area_frontal = PI * RADIO_ARBOL_M * RADIO_ARBOL_M
    return flujo * area_frontal


def energia_absorbida(temperatura_a_c: float, distancia_m: float, alpha: float, intervalo_s: float) -> float:
    if intervalo_s < 0.0:
        return 0.0

    potencia = potencia_interceptada(temperatura_a_c, distancia_m, alpha)
    return potencia * intervalo_s


def distancia_arboles(fila_a: int, columna_a: int, fila_b: int, columna_b: int) -> float:
    df = float(fila_b - fila_a)
    dc = float(columna_b - columna_a)
    return TAM_CELDA_M * math.sqrt(df * df + dc * dc)


def actualizar_temperatura(
    temperatura_anterior_c: float,
    energia_j: float,
    masa_kg: float,
    calor_especifico_j_kg_k: float,
) -> float:
    if energia_j < 0.0 or masa_kg <= 0.0 or calor_especifico_j_kg_k <= 0.0:
        return temperatura_anterior_c

    aumento_c = energia_j / (masa_kg * calor_especifico_j_kg_k)
    return temperatura_anterior_c + aumento_c


def inicializar_bosque():
    return [[Arbol() for _ in range(N)] for _ in range(N)]


def generar_vegetacion(bosque):
    for i in range(1, N - 1):
        for j in range(1, N - 1):
            aleatorio = random.random()  # Uniforme en [0.0, 1.0)
            if aleatorio > 0.40:
                bosque[i][j].hay_arbol = 1
                bosque[i][j].estado = FRIO
                bosque[i][j].temperatura_c = T_AMBIENTE_C
                bosque[i][j].temperatura_siguiente_c = T_AMBIENTE_C


def contar_arboles(bosque) -> int:
    total = 0
    for i in range(N):
        for j in range(N):
            if bosque[i][j].hay_arbol:
                total += 1
    return total


def iniciar_incendio(bosque, fila: int, columna: int):
    if not bosque[fila][columna].hay_arbol:
        bosque[fila][columna].hay_arbol = 1
    bosque[fila][columna].estado = ARDIENDO
    bosque[fila][columna].temperatura_c = T_IGNICION_C
    bosque[fila][columna].temperatura_siguiente_c = T_IGNICION_C
    bosque[fila][columna].tiempo_ignicion_s = 0


def calcular_energia_recibida(bosque, energia, tiempo_s: int):
    for i in range(N):
        for j in range(N):
            energia[i][j] = 0.0

    for i in range(N):
        for j in range(N):
            # Solo los árboles ARDIENDO emiten radiación.
            if bosque[i][j].estado != ARDIENDO or bosque[i][j].tiempo_ignicion_s < 0:
                continue

            edad = (tiempo_s * DT) - (bosque[i][j].tiempo_ignicion_s * DT)
            temperatura_emisor = temperatura_arbol(edad)

            # Vecindad [-4, 4] en filas y columnas para mayor alcance de radiación
            for di in range(-4, 5):
                for dj in range(-4, 5):
                    if di == 0 and dj == 0:
                        continue
                    ni = i + di
                    nj = j + dj
                    if ni < 0 or ni >= N or nj < 0 or nj >= N:
                        continue
                    
                    estado_receptor = bosque[ni][nj].estado
                    if not bosque[ni][nj].hay_arbol or estado_receptor in (ARDIENDO, QUEMADO):
                        continue

                    distancia = distancia_arboles(i, j, ni, nj)
                    energia_j = energia_absorbida(temperatura_emisor, distancia, ALPHA, DT)
                    energia[ni][nj] += energia_j


def calcular_temperaturas_siguientes(bosque, energia):
    for i in range(N):
        for j in range(N):
            arbol = bosque[i][j]
            arbol.temperatura_siguiente_c = arbol.temperatura_c
            if not arbol.hay_arbol or arbol.estado in (ARDIENDO, QUEMADO):
                continue

            arbol.temperatura_siguiente_c = actualizar_temperatura(
                arbol.temperatura_c,
                energia[i][j],
                MASA_COPA_KG,
                CALOR_ESPECIFICO_J_KG_K,
            )


def actualizar_estados_ignicion(bosque, tiempo_s: int) -> int:
    nuevas_igniciones = 0
    for i in range(N):
        for j in range(N):
            arbol = bosque[i][j]
            if not arbol.hay_arbol:
                continue

            if arbol.estado == QUEMADO:
                continue

            if arbol.estado == ARDIENDO:
                if arbol.temperatura_c <= T_UMBRAL_QUEMADO_C:
                    arbol.estado = QUEMADO
                continue

            arbol.temperatura_c = arbol.temperatura_siguiente_c

            if arbol.temperatura_c >= T_IGNICION_C:
                arbol.estado = ARDIENDO
                arbol.tiempo_ignicion_s = tiempo_s
                nuevas_igniciones += 1
            elif arbol.temperatura_c > T_AMBIENTE_C + DELTA_T_MINIMO_C:
                arbol.estado = CALENTANDO
            else:
                arbol.estado = FRIO

    return nuevas_igniciones


def simular_paso(bosque, tiempo_s: int, energia) -> int:
    calcular_energia_recibida(bosque, energia, tiempo_s)
    calcular_temperaturas_siguientes(bosque, energia)
    return actualizar_estados_ignicion(bosque, tiempo_s)


def contar_estados(bosque):
    vacios = 0
    frios = 0
    calentando = 0
    ardiendo = 0
    quemados = 0

    for i in range(N):
        for j in range(N):
            arbol = bosque[i][j]
            if not arbol.hay_arbol:
                vacios += 1
                continue

            if arbol.estado == FRIO:
                frios += 1
            elif arbol.estado == CALENTANDO:
                calentando += 1
            elif arbol.estado == ARDIENDO:
                ardiendo += 1
            elif arbol.estado == QUEMADO:
                quemados += 1
            else:
                vacios += 1

    return vacios, frios, calentando, ardiendo, quemados


def guardar_resultados(writer, bosque, tiempo_s: int):
    for i in range(N):
        for j in range(N):
            arbol = bosque[i][j]
            writer.writerow([
                tiempo_s,
                i,
                j,
                arbol.estado,
                f"{arbol.temperatura_c:.6f}",
                arbol.tiempo_ignicion_s,
            ])


def guardar_resumen(writer, bosque, tiempo_s: int):
    vacios, frios, calentando, ardiendo, quemados = contar_estados(bosque)
    writer.writerow([
        f"{tiempo_s * DT:.1f}",
        vacios,
        frios,
        calentando,
        ardiendo,
        quemados,
    ])


def main():
    inicio_ejecucion = time.perf_counter()

    random.seed(42)
    bosque = inicializar_bosque()
    energia = [[0.0 for _ in range(N)] for _ in range(N)]

    generar_vegetacion(bosque)

    fila_inicial = 43
    columna_inicial = 51
    iniciar_incendio(bosque, fila_inicial, columna_inicial)

    print(f"Bosque inicializado. Arboles: {contar_arboles(bosque)}")
    print(f"Temperatura de ignicion: {T_IGNICION_C:.2f} C")
    print(f"Masa de la copa: {MASA_COPA_KG:.2f} kg")
    print(f"Paso de tiempo (DT): {DT:.1f} s")
    print(f"Umbral ARDIENDO -> QUEMADO: {T_UMBRAL_QUEMADO_C:.2f} C")

    try:
        with (
            open("resultados_incendio.csv", "w", newline="", encoding="utf-8") as archivo_csv,
            open("resumen_incendio.csv", "w", newline="", encoding="utf-8") as resumen_csv,
            open("emisiones.csv", "w", newline="", encoding="utf-8") as emisiones_csv, # NUEVO ARCHIVO
        ):
            writer_resultados = csv.writer(archivo_csv)
            writer_resumen = csv.writer(resumen_csv)
            writer_emisiones = csv.writer(emisiones_csv) # NUEVO WRITER

            writer_resultados.writerow([
                "tiempo_s",
                "fila",
                "columna",
                "estado",
                "temperatura_c",
                "tiempo_ignicion_s",
            ])
            writer_resumen.writerow([
                "tiempo_s",
                "vacios",
                "frios",
                "calentando",
                "ardiendo",
                "quemados",
            ])
            writer_emisiones.writerow([  # NUEVO ENCABEZADO
                "tiempo_s",
                "materia_quemada_kg",
                "co2_emitido_kg",
            ])

            guardar_resultados(writer_resultados, bosque, 0)
            guardar_resumen(writer_resumen, bosque, 0)
            
            # Guardar estado inicial de emisiones (0)
            writer_emisiones.writerow(["0.0", "0.0", "0.0"])

            total_igniciones = 0
            iteraciones = int(TIEMPO_TOTAL_S / DT)

            print("\nEjecutando simulacion...")

            for paso in range(1, iteraciones + 1):
                nuevas_igniciones = simular_paso(bosque, paso, energia)
                total_igniciones += nuevas_igniciones

                # Actualizar la temperatura de los árboles ARDIENDO
                for i in range(N):
                    for j in range(N):
                        if bosque[i][j].estado == ARDIENDO:
                            edad = (paso - bosque[i][j].tiempo_ignicion_s) * DT
                            bosque[i][j].temperatura_c = temperatura_arbol(edad)

                guardar_resultados(writer_resultados, bosque, paso)
                guardar_resumen(writer_resumen, bosque, paso)

                # --- CÁLCULO DE MATERIA PRIMA Y CO2 ---
                _, _, _, _, quemados_actuales = contar_estados(bosque)
                materia_afectada_kg = quemados_actuales * MASA_COPA_KG
                carbono_kg = materia_afectada_kg * FRACCION_CARBONO
                co2_emitido_kg = carbono_kg * RATIO_CO2_CARBONO
                
                writer_emisiones.writerow([
                    f"{paso * DT:.1f}",
                    f"{materia_afectada_kg:.2f}",
                    f"{co2_emitido_kg:.2f}",
                ])
                # --------------------------------------

                if paso % 5 == 0:
                    print(
                        f"Paso {paso} (Tiempo real: {paso * DT:.0f} s). "
                        f"Nuevas igniciones: {nuevas_igniciones}"
                    )

    except OSError as exc:
        print(f"Error al crear CSV: {exc}")
        return 1

    duracion_s = time.perf_counter() - inicio_ejecucion
    print(f"\nSimulacion terminada. Total de igniciones: {total_igniciones}")
    print(f"Latencia de ejecucion: {duracion_s:.3f} s")

    # Resumen final de estados
    vacios, frios, calentando, ardiendo, quemados = contar_estados(bosque)
    print(f"\nEstado final:")
    print(f"  Vacios:     {vacios}")
    print(f"  Frios:      {frios}")
    print(f"  Calentando: {calentando}")
    print(f"  Ardiendo:   {ardiendo}")
    print(f"  Quemados:   {quemados}")
    
    area_quemada_ha = quemados * (TAM_CELDA_M ** 2) / 10000.0
    print(f"  Area quemada: {area_quemada_ha:.4f} ha")

    # Resumen final de emisiones
    materia_total_kg = quemados * MASA_COPA_KG
    co2_total_kg = materia_total_kg * FRACCION_CARBONO * RATIO_CO2_CARBONO
    print(f"  Materia prima afectada: {materia_total_kg:.2f} kg")
    print(f"  CO2 total emitido:      {co2_total_kg:.2f} kg")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())