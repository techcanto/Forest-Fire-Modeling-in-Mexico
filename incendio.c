#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>

#define N 100
#define TAM_CELDA_M 5.0

// Temperaturas en grados Celsius
#define T_AMBIENTE_C 25.0
#define T_MAXIMA_C 390.0
#define T_FINAL_C 40.0
#define DELTA_T_MINIMO_C 0.1

// Duración de la curva de un árbol
#define TIEMPO_MAXIMO_S 100.0
#define TIEMPO_TOTAL_S 500.0

// Temperatura de ignición
#define T_IGNICION_K 560.9278
#define T_IGNICION_C (T_IGNICION_K - 273.15)

#define PI 3.14159265358979323846
#define SIGMA 5.670400e-8
#define RADIO_ARBOL_M 4.0

// Parámetros ajustados
#define MASA_COPA_KG 5.0
#define CALOR_ESPECIFICO_J_KG_K 1700.0
#define ALPHA 0.15
#define DT 20.0

#define T_UMBRAL_QUEMADO_C (T_AMBIENTE_C + 10.0)

// --- NUEVOS PARÁMETROS AMBIENTALES (Materia prima y CO2) ---
#define FRACCION_CARBONO 0.47       // 47% de la madera seca es carbono
#define RATIO_CO2_CARBONO 3.6667    // Peso molecular CO2 / C (44/12)
// Lo que da un factor de: 0.47 * 3.6667 = 1.723 kg de CO2 por kg de madera seca

// Estados discretos del autómata celular
#define VACIO 0
#define FRIO 1
#define CALENTANDO 2
#define ARDIENDO 3
#define QUEMADO 4

typedef struct {
    int hay_arbol;
    int estado;
    double temperatura_c;
    int tiempo_ignicion_s;
    double temperatura_siguiente_c;
} Arbol;

// Generador de números aleatorios uniformes entre 0 y 1
double rand_uniform() {
    return (double)rand() / (double)RAND_MAX;
}

double temperatura_arbol(double tiempo_s) {
    if (tiempo_s < 0.0) tiempo_s = 0.0;

    if (tiempo_s <= TIEMPO_MAXIMO_S) {
        double argumento = PI * tiempo_s / (2.0 * TIEMPO_MAXIMO_S);
        return T_IGNICION_C + (T_MAXIMA_C - T_IGNICION_C) * sin(argumento);
    }

    double proporcion_final = (T_FINAL_C - T_AMBIENTE_C) / (T_MAXIMA_C - T_AMBIENTE_C);
    double k = -log(proporcion_final) / TIEMPO_MAXIMO_S;
    double tiempo_enfriamiento = tiempo_s - TIEMPO_MAXIMO_S;
    return T_AMBIENTE_C + (T_MAXIMA_C - T_AMBIENTE_C) * exp(-k * tiempo_enfriamiento);
}

double radiacion_emitida(double temperatura_c) {
    double temperatura_k = temperatura_c + 273.15;
    return SIGMA * pow(temperatura_k, 4.0);
}

double radiacion_recibida(double temperatura_a_c, double distancia_m, double alpha) {
    if (distancia_m <= 0.0 || alpha < 0.0) return 0.0;

    double temperatura_k = temperatura_a_c + 273.15;
    double flujo_emitido = SIGMA * pow(temperatura_k, 4.0);
    double factor_geometrico = (RADIO_ARBOL_M * RADIO_ARBOL_M) / (distancia_m * distancia_m);
    double factor_atenuacion = exp(-alpha * distancia_m);

    return flujo_emitido * factor_geometrico * factor_atenuacion;
}

double potencia_interceptada(double temperatura_a_c, double distancia_m, double alpha) {
    double flujo = radiacion_recibida(temperatura_a_c, distancia_m, alpha);
    double area_frontal = PI * RADIO_ARBOL_M * RADIO_ARBOL_M;
    return flujo * area_frontal;
}

double energia_absorbida(double temperatura_a_c, double distancia_m, double alpha, double intervalo_s) {
    if (intervalo_s < 0.0) return 0.0;
    double potencia = potencia_interceptada(temperatura_a_c, distancia_m, alpha);
    return potencia * intervalo_s;
}

double distancia_arboles(int fila_a, int columna_a, int fila_b, int columna_b) {
    double df = (double)(fila_b - fila_a);
    double dc = (double)(columna_b - columna_a);
    return TAM_CELDA_M * sqrt(df * df + dc * dc);
}

double actualizar_temperatura(double temperatura_anterior_c, double energia_j, double masa_kg, double calor_especifico) {
    if (energia_j < 0.0 || masa_kg <= 0.0 || calor_especifico <= 0.0) return temperatura_anterior_c;
    double aumento_c = energia_j / (masa_kg * calor_especifico);
    return temperatura_anterior_c + aumento_c;
}

void generar_vegetacion(Arbol **bosque) {
    for (int i = 1; i < N - 1; i++) {
        for (int j = 1; j < N - 1; j++) {
            double aleatorio = rand_uniform();
            if (aleatorio > 0.40) {
                bosque[i][j].hay_arbol = 1;
                bosque[i][j].estado = FRIO;
                bosque[i][j].temperatura_c = T_AMBIENTE_C;
                bosque[i][j].temperatura_siguiente_c = T_AMBIENTE_C;
            }
        }
    }
}

int contar_arboles(Arbol **bosque) {
    int total = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (bosque[i][j].hay_arbol) total++;
        }
    }
    return total;
}

void iniciar_incendio(Arbol **bosque, int fila, int columna) {
    if (!bosque[fila][columna].hay_arbol) bosque[fila][columna].hay_arbol = 1;
    bosque[fila][columna].estado = ARDIENDO;
    bosque[fila][columna].temperatura_c = T_IGNICION_C;
    bosque[fila][columna].temperatura_siguiente_c = T_IGNICION_C;
    bosque[fila][columna].tiempo_ignicion_s = 0;
}

void calcular_energia_recibida(Arbol **bosque, double **energia, int tiempo_s) {
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            energia[i][j] = 0.0;

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (bosque[i][j].estado != ARDIENDO || bosque[i][j].tiempo_ignicion_s < 0) continue;

            double edad = (tiempo_s * DT) - (bosque[i][j].tiempo_ignicion_s * DT);
            double temperatura_emisor = temperatura_arbol(edad);

            for (int di = -4; di <= 4; di++) {
                for (int dj = -4; dj <= 4; dj++) {
                    if (di == 0 && dj == 0) continue;
                    int ni = i + di;
                    int nj = j + dj;
                    if (ni < 0 || ni >= N || nj < 0 || nj >= N) continue;

                    int estado_receptor = bosque[ni][nj].estado;
                    if (!bosque[ni][nj].hay_arbol || estado_receptor == ARDIENDO || estado_receptor == QUEMADO) continue;

                    double distancia = distancia_arboles(i, j, ni, nj);
                    double energia_j = energia_absorbida(temperatura_emisor, distancia, ALPHA, DT);
                    energia[ni][nj] += energia_j;
                }
            }
        }
    }
}

void calcular_temperaturas_siguientes(Arbol **bosque, double **energia) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            bosque[i][j].temperatura_siguiente_c = bosque[i][j].temperatura_c;
            if (!bosque[i][j].hay_arbol || bosque[i][j].estado == ARDIENDO || bosque[i][j].estado == QUEMADO) continue;

            bosque[i][j].temperatura_siguiente_c = actualizar_temperatura(
                bosque[i][j].temperatura_c, energia[i][j], MASA_COPA_KG, CALOR_ESPECIFICO_J_KG_K
            );
        }
    }
}

int actualizar_estados_ignicion(Arbol **bosque, int tiempo_s) {
    int nuevas_igniciones = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (!bosque[i][j].hay_arbol) continue;
            if (bosque[i][j].estado == QUEMADO) continue;

            if (bosque[i][j].estado == ARDIENDO) {
                if (bosque[i][j].temperatura_c <= T_UMBRAL_QUEMADO_C) {
                    bosque[i][j].estado = QUEMADO;
                }
                continue;
            }

            bosque[i][j].temperatura_c = bosque[i][j].temperatura_siguiente_c;

            if (bosque[i][j].temperatura_c >= T_IGNICION_C) {
                bosque[i][j].estado = ARDIENDO;
                bosque[i][j].tiempo_ignicion_s = tiempo_s;
                nuevas_igniciones++;
            } else if (bosque[i][j].temperatura_c > T_AMBIENTE_C + DELTA_T_MINIMO_C) {
                bosque[i][j].estado = CALENTANDO;
            } else {
                bosque[i][j].estado = FRIO;
            }
        }
    }
    return nuevas_igniciones;
}

int simular_paso(Arbol **bosque, int tiempo_s, double **energia) {
    calcular_energia_recibida(bosque, energia, tiempo_s);
    calcular_temperaturas_siguientes(bosque, energia);
    return actualizar_estados_ignicion(bosque, tiempo_s);
}

void contar_estados(Arbol **bosque, int *vacios, int *frios, int *calentando, int *ardiendo, int *quemados) {
    *vacios = 0; *frios = 0; *calentando = 0; *ardiendo = 0; *quemados = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (!bosque[i][j].hay_arbol) {
                (*vacios)++;
                continue;
            }
            switch(bosque[i][j].estado) {
                case FRIO: (*frios)++; break;
                case CALENTANDO: (*calentando)++; break;
                case ARDIENDO: (*ardiendo)++; break;
                case QUEMADO: (*quemados)++; break;
                default: (*vacios)++; break;
            }
        }
    }
}

void guardar_resultados(FILE *fp, Arbol **bosque, int tiempo_s) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            fprintf(fp, "%d,%d,%d,%d,%.6f,%d\n",
                    tiempo_s, i, j, bosque[i][j].estado,
                    bosque[i][j].temperatura_c, bosque[i][j].tiempo_ignicion_s);
        }
    }
}

void guardar_resumen(FILE *fp, Arbol **bosque, int tiempo_s) {
    int v, f, c, a, q;
    contar_estados(bosque, &v, &f, &c, &a, &q);
    fprintf(fp, "%.1f,%d,%d,%d,%d,%d\n", tiempo_s * DT, v, f, c, a, q);
}

int main() {
    clock_t inicio_ejecucion = clock();
    srand(42);

    // Asignar memoria para la matriz bosque
    Arbol **bosque = (Arbol**)malloc(N * sizeof(Arbol*));
    for (int i = 0; i < N; i++) bosque[i] = (Arbol*)calloc(N, sizeof(Arbol));

    // Asignar memoria para la matriz energia
    double **energia = (double**)malloc(N * sizeof(double*));
    for (int i = 0; i < N; i++) energia[i] = (double*)calloc(N, sizeof(double));

    // Inicializar árboles por defecto (vacios)
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            bosque[i][j].hay_arbol = 0;
            bosque[i][j].estado = VACIO;
            bosque[i][j].temperatura_c = T_AMBIENTE_C;
            bosque[i][j].tiempo_ignicion_s = -1;
            bosque[i][j].temperatura_siguiente_c = T_AMBIENTE_C;
        }
    }

    generar_vegetacion(bosque);
    iniciar_incendio(bosque, 43, 51);

    printf("Bosque inicializado. Arboles: %d\n", contar_arboles(bosque));
    printf("Temperatura de ignicion: %.2f C\n", T_IGNICION_C);
    printf("Masa de la copa: %.2f kg\n", MASA_COPA_KG);
    printf("Paso de tiempo (DT): %.1f s\n", DT);
    printf("Umbral ARDIENDO -> QUEMADO: %.2f C\n", T_UMBRAL_QUEMADO_C);

    FILE *fp_res = fopen("resultados_incendio.csv", "w");
    FILE *fp_sum = fopen("resumen_incendio.csv", "w");
    FILE *fp_emi = fopen("emisiones.csv", "w"); // NUEVO ARCHIVO

    if (!fp_res || !fp_sum || !fp_emi) {
        printf("Error al crear los archivos CSV.\n");
        return 1;
    }

    fprintf(fp_res, "tiempo_s,fila,columna,estado,temperatura_c,tiempo_ignicion_s\n");
    fprintf(fp_sum, "tiempo_s,vacios,frios,calentando,ardiendo,quemados\n");
    fprintf(fp_emi, "tiempo_s,materia_quemada_kg,co2_emitido_kg\n"); // NUEVO ENCABEZADO

    guardar_resultados(fp_res, bosque, 0);
    guardar_resumen(fp_sum, bosque, 0);
    fprintf(fp_emi, "0.0,0.0,0.0\n"); // Emisiones iniciales

    int total_igniciones = 0;
    int iteraciones = (int)(TIEMPO_TOTAL_S / DT);

    printf("\nEjecutando simulacion...\n");

    for (int paso = 1; paso <= iteraciones; paso++) {
        int nuevas_igniciones = simular_paso(bosque, paso, energia);
        total_igniciones += nuevas_igniciones;

        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                if (bosque[i][j].estado == ARDIENDO) {
                    double edad = (paso - bosque[i][j].tiempo_ignicion_s) * DT;
                    bosque[i][j].temperatura_c = temperatura_arbol(edad);
                }
            }
        }

        guardar_resultados(fp_res, bosque, paso);
        guardar_resumen(fp_sum, bosque, paso);

        // --- CÁLCULO DE MATERIA PRIMA Y CO2 ---
        int v, f, c, a, q;
        contar_estados(bosque, &v, &f, &c, &a, &q);

        double materia_afectada_kg = q * MASA_COPA_KG;
        double carbono_kg = materia_afectada_kg * FRACCION_CARBONO;
        double co2_emitido_kg = carbono_kg * RATIO_CO2_CARBONO;

        fprintf(fp_emi, "%.1f,%.2f,%.2f\n", paso * DT, materia_afectada_kg, co2_emitido_kg);
        // --------------------------------------

        if (paso % 5 == 0) {
            printf("Paso %d (Tiempo real: %.0f s). Nuevas igniciones: %d\n",
                   paso, paso * DT, nuevas_igniciones);
        }
    }

    fclose(fp_res);
    fclose(fp_sum);
    fclose(fp_emi); // NUEVO

    clock_t fin_ejecucion = clock();
    double duracion_s = (double)(fin_ejecucion - inicio_ejecucion) / CLOCKS_PER_SEC;

    printf("\nSimulacion terminada. Total de igniciones: %d\n", total_igniciones);
    printf("Latencia de ejecucion: %.3f s\n", duracion_s);

    int v, f, c, a, q;
    contar_estados(bosque, &v, &f, &c, &a, &q);

    printf("\nEstado final:\n");
    printf("  Vacios:     %d\n", v);
    printf("  Frios:      %d\n", f);
    printf("  Calentando: %d\n", c);
    printf("  Ardiendo:   %d\n", a);
    printf("  Quemados:   %d\n", q);

    double area_quemada_ha = q * (TAM_CELDA_M * TAM_CELDA_M) / 10000.0;
    printf("  Area quemada: %.4f ha\n", area_quemada_ha);

    // Resumen final de emisiones
    double materia_total_kg = q * MASA_COPA_KG;
    double co2_total_kg = materia_total_kg * FRACCION_CARBONO * RATIO_CO2_CARBONO;
    printf("  Materia prima afectada: %.2f kg\n", materia_total_kg);
    printf("  CO2 total emitido:      %.2f kg\n", co2_total_kg);

    // Liberar memoria
    for (int i = 0; i < N; i++) {
        free(bosque[i]);
        free(energia[i]);
    }
    free(bosque);
    free(energia);

    return 0;
}
