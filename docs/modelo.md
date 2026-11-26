# Modelo físico

Unidades SI en todo el código. El eje del haz es `z`; el emisor está en el origen y el
plano del receptor en `z = d`.

## 1. Estructura: Hammerstein–Wiener

```
y(t) = g_rx( I · (h ∗ g_tx(x))(t) ) + n(t)
```

- `g_tx`, `g_rx`: no linealidades estáticas del emisor y del detector.
- `h`: parte lineal. Incluye el agua y el ancho de banda de los dos extremos, que es un
  filtro lineal.
- `I`: ganancia de desvanecimiento, constante durante una trama.
- `n`: ruido del detector; su varianza depende de la señal.

El medio es lineal en intensidad porque la ecuación de transferencia radiativa es lineal
en radiancia. La no linealidad viene de la electrónica de los extremos [Ljung 1999;
Kahn y Barry 1997].

## 2. El agua: Monte Carlo

Cada fotón sale con la posición y la dirección del emisor:

- Láser: perfil gaussiano de radio `w0` (1/e²) y divergencia `θd` (semiángulo 1/e²).
- LED: lambertiano generalizado, `cos^m θ`, con `m = −ln 2 / ln cos θ½`.

El camino libre se sortea sólo con la dispersión, `ℓ = −ln ξ / b`, y la absorción se aplica
de forma analítica como `exp(−a·L)` sobre el camino total `L`. Así no se pierden fotones
en eventos de absorción y cada fotón detectado lleva su tiempo de llegada, `L / v`, con
`v = c0 / n`.

En cada dispersión se sortea el ángulo polar de la función de fase y el azimut uniforme.
Un fotón se cuenta cuando cruza el plano del receptor dentro de la abertura y del campo de
visión. Se abandona cuando ya no puede llegar con más de `e^−16` del peso de un fotón
directo [Gabriel et al. 2013; Cochenour et al. 2008].

De las detecciones salen:

- `H0 = Σ w / N`, la ganancia del canal, y su error estadístico.
- La fracción directa (fotones sin dispersar).
- El retardo medio y `τ_RMS`.
- `h(t)` de la luz dispersada, en 20 intervalos por década entre 0,1 ps y 1 µs.
- `|H(f)|` y el ancho de banda a −3 dB eléctricos.
- Los coeficientes del filtro FIR con que se convoluciona la señal.

Además se guarda la irradiancia radial en el plano del receptor, un mapa lateral de
fluencia (estimador de longitud de traza, con 200 000 fotones) y 160 trayectorias para
la animación.

### Funciones de fase

| Función | Parámetros | Asimetría g | Retrodispersión |
|---|---|---|---|
| Henyey–Greenstein | `g = 0,930` | 0,930 | 1,56 % |
| HG de dos términos | `α = 0,993`, `g1 = 0,938`, `g2 = 0,311` | 0,929 | 1,86 % |
| Fournier–Forand | `n = 1,10`, `μ = 3,5835` | 0,930 | 1,83 % |

Los parámetros de Fournier–Forand son el ajuste a la partícula media de Petzold [Mobley et
al. 2002]. HG se muestrea con su inversa analítica. Fournier–Forand se muestrea con una
tabla de la función de distribución sobre 2048 ángulos en escala logarítmica, de 1 µrad
a π, con la cola por debajo de 1 µrad integrada como ley de potencia.

Con la misma asimetría, HG da la mitad de luz que Fournier–Forand a 180° y unas sesenta
veces menos a 0,1°. Eso se ve en la pestaña «Función de fase».

### Tipos de agua

| Tipo | a (1/m) | b (1/m) | c (1/m) |
|---|---|---|---|
| Mar puro | 0,053 | 0,003 | 0,056 |
| Océano claro | 0,114 | 0,037 | 0,151 |
| Costera | 0,179 | 0,219 | 0,398 |
| Puerto | 0,295 | 1,875 | 2,170 |

Son los valores habituales de la bibliografía de UWOC para la ventana azul-verde, tomados
de las medidas de Petzold [Mobley 1994]. `a` y `b` se pueden mover a mano.

## 3. Desvanecimiento

| Modelo | Uso | Índice de centelleo |
|---|---|---|
| Lognormal | turbulencia débil | parámetro `σI²` |
| Gamma–Gamma | turbulencia de débil a fuerte | `1/α + 1/β + 1/(αβ)` |
| EGG | burbujas y gradientes de temperatura | de los momentos de la densidad |

Los valores por defecto de EGG son los de burbujas a 2,4 L/min en agua dulce de Zedini et
al. 2019; dan un índice de centelleo de 0,148.

La serie temporal se genera con una cópula gaussiana: una serie normal autorregresiva de
orden 1 se lleva a la distribución marginal por su inversa. Gamma–Gamma se obtiene como
producto de dos series Gamma independientes.

## 4. Emisor, detector y ruido

- Emisor: `P(t) = P̄ · (1 + m·x)`, con `x ∈ [−1, 1]`, seguido de un limitador de Rapp.
- Detector: `i = M · R · P`, con un limitador de Rapp sobre la potencia óptica.
- Ruido: `σ² = 2q · M² · F · (R·P + I_osc) · B + 4kT·B / R_L`.

| Detector | R (A/W) | M | F | I oscura | Saturación |
|---|---|---|---|---|---|
| PIN | 0,30 | 1 | 1 | 1 nA | 10 mW |
| APD | 0,30 | 50 | 3,2 | 1 nA | 100 µW |
| SiPM | 0,15 | 10⁶ | 1,2 | 0,16 pA | 1 µW |

Estos valores son ilustrativos, de dispositivos de silicio cerca de 520 nm. No
corresponden a un componente concreto.

### Tasa de error

La BER no se cuenta: se calcula. Para cada símbolo se toma su muestra de decisión sin
ruido, que ya lleva la interferencia entre símbolos, y la varianza de ruido a ese nivel.
La probabilidad de cruzar el umbral es `Q(|y − umbral| / σ)`, y se promedia sobre la
secuencia. Así se pueden mostrar tasas de 10⁻¹² con mil símbolos. Los umbrales se ponderan
por el ruido de los dos niveles vecinos.

## 5. Validación

`make test` comprueba, entre otras cosas:

| Comprobación | Referencia |
|---|---|
| Normalización, `g` y retrodispersión de HG | forma cerrada |
| Retrodispersión de Fournier–Forand = 0,0183 | Mobley et al. 2002 |
| El muestreo reproduce los momentos de la tabla | 4 millones de muestras |
| Sin dispersión: `H0 = exp(−a·d)` × geometría | Beer–Lambert |
| Con dispersión: la parte directa = `exp(−c·d)` × geometría | Beer–Lambert |
| Desalineación con haz gaussiano | forma cerrada de abertura pequeña |
| LED lambertiano | `1 − cos^(m+1)` |
| Media e índice de centelleo de los tres modelos | momentos teóricos |
| EGG a 2,4 L/min: índice 0,1484 | Zedini et al. 2019 |
| `BER = Q(q)` en un enlace limitado por ruido | forma cerrada |

## 6. Lo que el modelo no hace

- **Una sola longitud de onda.** `a` y `b` son números, no espectros.
- **Agua homogénea.** No hay capas ni perfiles con la profundidad.
- **Sin superficie ni fondo.** No hay enlaces sin línea de vista por reflexión.
- **Sin polarización.**
- **Turbulencia y dispersión independientes.** El desvanecimiento multiplica la ganancia;
  no cambia `h(t)`. Las medidas publicadas indican que no son independientes.
- **Ruido gaussiano.** Con un SiPM y muy poca luz el conteo es de Poisson.
- **Monte Carlo analógico.** En agua muy turbia con abertura pequeña llegan pocos fotones
  y `h(t)` sale con ruido estadístico. La interfaz avisa cuando llegan menos de 400.
- **La onda es de intensidad.** Se simula la potencia óptica modulada, no el campo
  eléctrico de la portadora.

## 7. Siguientes pasos posibles

1. Reducción de varianza (estimador de evento siguiente) para aberturas pequeñas.
2. Modelo espectral de `a(λ)` y `b(λ)` con clorofila, y los tipos de Jerlov.
3. Ajuste de `h(t)` a formas cerradas (doble Gamma, impulsivo más dispersivo).
4. Identificación: estimar `H0`, `τ_RMS` y la fracción directa desde una sonda, y de ahí
   el tipo de agua.
5. Identificación conjunta de `g_tx`, `g_rx` y `h` con sondas de varias amplitudes.
6. Capas con la profundidad y enlace vertical.
7. Motor en GPU si las campañas de Monte Carlo lo piden.

## Referencias

- Cochenour, Mullen y Laux, «Characterization of the beam-spread function for underwater
  wireless optical communications links», *IEEE J. Ocean. Eng.* 33, 2008.
- Fournier y Forand, «Analytic phase function for ocean water», *Proc. SPIE* 2258, 1994.
- Gabriel et al., «Monte-Carlo-based channel characterization for underwater optical
  communication systems», *J. Opt. Commun. Netw.* 5, 2013.
- Henyey y Greenstein, «Diffuse radiation in the galaxy», *Astrophys. J.* 93, 1941.
- Jamali et al., «Statistical studies of fading in underwater wireless optical channels in
  the presence of air bubble, temperature, and salinity random variations», *IEEE Trans.
  Commun.* 66, 2018.
- Kahn y Barry, «Wireless infrared communications», *Proc. IEEE* 85, 1997.
- Ljung, *System Identification: Theory for the User*, 2.ª ed., 1999.
- Mobley, *Light and Water: Radiative Transfer in Natural Waters*, 1994.
- Mobley, Sundman y Boss, «Phase function effects on oceanic light fields», *Appl. Opt.*
  41, 2002.
- Tang, Dong y Zhang, «Impulse response modeling for underwater wireless optical
  communication links», *IEEE Trans. Commun.* 62, 2014.
- Zedini et al., «Unified statistical channel model for turbulence-induced fading in
  underwater wireless optical communication systems», *IEEE Trans. Commun.* 67, 2019.
