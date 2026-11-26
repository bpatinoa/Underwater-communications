# Simulador de comunicaciones ópticas submarinas (UWOC)

Un haz de luz cruza el agua y llega deformado. Este simulador calcula cuánto y por
qué, y lo muestra en el navegador mientras mueves los controles: el haz dentro del
agua, la señal enviada frente a la recibida, el diagrama de ojo, la respuesta al
impulso y la tasa de error.

El cálculo lo hace un motor en C sin dependencias. La interfaz es una página web que
el mismo programa sirve en tu máquina.

## Arrancar

Hace falta un compilador de C y `make` (en macOS vienen con las herramientas de Xcode).

```sh
make            # compila build/uwoc
make test       # 38 comprobaciones contra fórmulas cerradas y valores publicados
make run        # abre el simulador en http://127.0.0.1:8090
```

También funciona sin navegador. Los parámetros van en unidades SI y la salida es JSON:

```sh
./build/uwoc run "a=0.295&b=1.875&range=8&rxr=0.1&photons=4000000"
```

## Qué modela

El enlace es una caja negra con una parte lineal entre dos no lineales:

```
símbolos → g_tx → [ ancho de banda TX ∗ agua h(t) ∗ ancho de banda RX ] → desvanecimiento → g_rx → + ruido
```

| Parte | Modelo | Archivo |
|---|---|---|
| Agua: atenuación y dispersión | Monte Carlo de fotones; absorción analítica `exp(-a·L)` sobre el camino recorrido | `core/mc.c` |
| Forma de la dispersión | Henyey–Greenstein, HG de dos términos y Fournier–Forand | `core/phase.c` |
| Canal | Ganancia `H0`, fracción directa, `τ_RMS`, `h(t)`, respuesta en frecuencia | `core/channel.c` |
| Turbulencia y burbujas | Lognormal, Gamma–Gamma y exponencial–Gamma generalizada (EGG), con correlación temporal | `core/channel.c` |
| Emisor y detector | Saturación suave, ancho de banda, ruido de disparo dependiente de la señal y ruido térmico | `core/link.c` |
| Decisión | BER semianalítica, símbolo a símbolo, para OOK y PAM-4 | `core/link.c` |

Las ecuaciones, las referencias, lo que está validado y lo que el modelo no hace están en
[docs/modelo.md](docs/modelo.md).

## Estructura

```
core/     motor de simulación (C11, sólo libm y pthreads)
server/   servidor HTTP local y API JSON
web/      interfaz (HTML, CSS y JavaScript sin dependencias ni compilación)
tests/    validación del motor
docs/     modelo físico y plan
```

## API

| Ruta | Devuelve |
|---|---|
| `/api/simulate?...` | canal, mapa del haz, trayectorias, formas de onda, BER y desvanecimiento |
| `/api/phase?g=0.93` | las tres funciones de fase, con su asimetría y su retrodispersión |
| `/api/meta` | tipos de agua y detectores disponibles |

El enlace «Ver los datos de esta simulación» al pie de la página abre la petición exacta
que produjo lo que se ve en pantalla.

El servidor escucha sólo en `127.0.0.1`. Para exponerlo en una red o en un servidor:
`./build/uwoc serve --host 0.0.0.0 --port 8090`. No tiene autenticación.
