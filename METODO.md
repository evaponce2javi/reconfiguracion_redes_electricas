# METODO.md — Cotas probabilísticas con el rango del término de segundo orden

Este documento explica el método del paper: qué problema resuelve, cómo se construye la cota, qué garantiza, qué
cuesta y dónde está cada pieza en el código. Las cifras vienen de [RESULTS.md](RESULTS.md), secciones 27 y 28; la
sección 29 es la lista de afirmaciones con su respaldo y su límite. El texto formal está en `paper/main.tex`,
secciones 2 a 4.

---

## 1. En una página

**El problema.** Las inyecciones de potencia de un estado pronosticado no se conocen con exactitud. Para cada
barra, caída de rama y corriente de rama se quiere un intervalo que la solución AC deje fuera a lo más una
fracción α de las veces, con α chico (0,27 %, el nivel de "3σ").

**Por qué lo habitual falla.** Los métodos de flujo probabilístico linealizan en el punto AC y propagan la
incertidumbre por la forma lineal. En las colas el error de linealización domina: en PEGASE-2869, 3σ de primer
orden supera el nominal en las 25 celdas del barrido carga × δ, con hasta 23,8 % de violación. Corregir con la
media y la varianza del término de segundo orden, como hacen los métodos de segundo orden publicados, sigue
fallando en las 25 celdas (hasta 2,4 %). La razón es la forma del término cuadrático: muy asimétrico (asimetría
mediana 1,68 en barras) y de cola pesada, con la cola larga hacia voltajes bajos en el 98,9 % de las barras.

**Lo que hace el método.** Para cada objetivo:

```
cota = [ −r + mín(0, q_mín),  r + máx(0, q_máx) ]    alrededor del valor AC convergido
```

- **r** es un radio de concentración (Bernstein) de la parte lineal c·ε. Usa el soporte acotado de los símbolos
  y no supone normalidad.
- **q_mín, q_máx** son los extremos de n muestras del término de segundo orden exacto, evaluado desde un modelo
  cuadrático cerrado. No se resuelve ningún flujo de potencia.

**Qué garantiza.** Con r calculado al nivel α_L = α − 2/(n+1), la cota tiene nivel α demostrable para el modelo
de segundo orden (proposición del paper). El tercer orden no lo cubre la prueba: se mide contra 20.000 muestras
AC por caso, y ninguna celda supera el nominal.

**Qué cuesta.** En PEGASE-2869, con n = 4.000: 6,7 s para las 2.359 barras y 3.216 caídas, 10,2 s con las
corrientes de las 9.118 puntas de rama. Un Monte Carlo AC por lotes de 20.000 muestras toma 60 s y solo estima
los cuantiles.

---

## 2. Proceso paso a paso

```
estado pronosticado
   │
   ├─1─ flujo AC convergido (Newton-Raphson)                     cdhim/powerflow.py
   ├─2─ LU dispersa del Jacobiano exacto → formas afines c_i      cdhim/study.py
   │      de todas las salidas (barras, caídas, corrientes)       cdhim/affine_forms.py (TargetModel, BranchCurrents)
   ├─3─ modelo de segundo orden: Jacobiano rectangular, E y       cdhim/second_order.py (SecondOrder)
   │      un vector adjunto por barra (sin formar H_i)
   ├─4─ n muestras de ε → término no lineal de todos los          cdhim/affine_forms.py (NonlinearSampler,
   │      objetivos en una pasada; guarda q_mín y q_máx             quadratic_ranges)
   ├─5─ radio de Bernstein al nivel α_L = α − 2/(n+1)            cdhim/affine_forms.py (certified_split,
   │                                                               certified_bernstein)
   └─6─ cota [−r + mín(0,q_mín), r + máx(0,q_máx)]
```

### 2.1 Modelo de incertidumbre

Cada inyección incierta es S_k = S_k⁰ + r_k·ε_k, con r_k = δ·|S_k⁰| y ε_k ∈ [−1, 1]. La demanda activa y la
reactiva de cada carga llevan símbolos distintos (2.951 símbolos en PEGASE-2869). δ es el **semiancho real** de la
inyección, no una desviación estándar: la cota depende de eso (RESULTS.md 28.10).

Supuesto: símbolos independientes, de media cero, soporte [−1, 1] y varianza a lo más σ_ε² (1/3 por defecto, la
de la uniforme), con una ley conocida para muestrear. Las fuentes correlacionadas se escriben con símbolos
compartidos: ε_k = w·ζ_zona + (1 − w)·η_k, que sigue en [−1, 1] y cumple el supuesto sobre (ζ, η) (`FactorModel`,
RESULTS.md 28.6).

### 2.2 Formas afines dispersas

El Jacobiano exacto en el punto AC se factoriza una vez (SuperLU con ordenamiento COLAMD) y los coeficientes de
todas las inyecciones salen por sustituciones triangulares. Cada salida queda como forma afín:

- barra: Δ|V_i| ≈ c_iᵀε
- caída de rama: Δ(|V_i| − |V_j|) ≈ (c_i − c_j)ᵀε
- corriente: Δ|I_ℓ| ≈ Re(ū_ℓ (Y_b E)_ℓ) ε

La dependencia entre salidas viaja en los símbolos compartidos: la caída es la forma de la diferencia, no la resta
de dos intervalos. Por eso las caídas salen varias veces más angostas que combinar intervalos de barra
(RESULTS.md 28.1).

### 2.3 Término de segundo orden exacto

En coordenadas rectangulares las ecuaciones de flujo son exactamente cuadráticas. Para cada barra,
Δ|V_i| = c_iᵀε + εᵀH_iε + O(δ³). Las matrices H_i nunca se forman: εᵀH_iε se evalúa para todas las barras a la
vez desde ΔV₁ = Eε, el producto ΔV₁ ∘ conj(Y·ΔV₁) y un vector adjunto por barra, J⁻ᵀ ∂|V_i|/∂x, calculado una vez.
Las caídas usan la diferencia de dos de esos términos. Para las corrientes se propaga el estado de segundo orden
ΔV₁ + ΔV₂ por |I₀ + Y_b ΔV|, que mantiene el módulo exacto donde |I₀| es chica.

El modelo de segundo orden **no es aporte** (Brucoli et al. 1985; Sandoval et al. 2022). Lo nuevo es usar su
rango en lugar de sus momentos, con la garantía y la validación de cobertura a escala.

### 2.4 Radio de la parte lineal

Para L = cᵀε, Bernstein da P(|L| > r) ≤ α con

r = M·ℓ/3 + √((M·ℓ/3)² + 2σ²ℓ),  ℓ = ln(2/α),  M = máx_k |c_k|,  σ² = σ_ε² Σ c_k²,

acotado arriba por el peor caso Σ|c_k|. Hoeffding da un radio a menos de 7 % de este. Los radios que usan solo la
varianza (Chebyshev, Gauss) llegan al peor caso en casi todos los objetivos (RESULTS.md 28.4).

### 2.5 Nivel certificado

Si |L| ≤ r y q_mín ≤ Q ≤ q_máx, la salida cae en la cota. Una muestra nueva de Q supera el máximo de otras n
intercambiables con probabilidad a lo más 1/(n+1), y lo mismo para el mínimo, sea cual sea la ley. Por la cota de
la unión, P(fuera) ≤ α_L + 2/(n+1). Con n = 4.000, α_L = 0,22 % y la cota se ensancha 2,2 % en mediana frente a
la versión sin certificar (RESULTS.md 28.12).

---

## 3. Tres versiones

| Versión | Radio | Muestras de q | Garantía | Ancho frente a la certificada | PEGASE-2869, voltajes / con corrientes |
|---|---|---:|---|---:|---|
| Certificada | Bernstein a α_L | 4.000 | nivel α para el modelo de 2.º orden | 1,00 | 7,1 s / 10,5 s |
| Rápida | Bernstein a α | 1.000 | ninguna demostrada | ≈ 0,98 | 4,2 s / 5,0 s |
| Angosta | 3,44σ (√χ²₂(0,9973)) | 1.000 | ninguna; peor objetivo 0,22 % | ≈ 0,61 | 4,2 s / 5,0 s |

La rápida es la que usan la mayoría de los experimentos (B5 a B10). La angosta se sostiene por el margen de 3,44σ:
con 3σ y el mismo rango falla en 5 a 6 de las 12 celdas (RESULTS.md 28.13). Los tiempos de esta tabla son de B12;
los de la tabla de costo del paper (6,7 s / 10,2 s) vienen de otra medición.

---

## 4. Qué está validado y qué no

Validado contra 20.000 muestras AC por celda, en IEEE-33, IEEE-118, PEGASE-1354 y PEGASE-2869:

- barras, caídas y corrientes, desde 80 % de la carga base hasta 95 % del límite de cargabilidad y hasta δ = 30 %;
- fuentes correlacionadas escritas como símbolos compartidos (28.6);
- leyes no uniformes de media cero en [−1, 1] (28.10);
- frente a cumulantes con Cornish-Fisher y estimación por puntos de Hong, que no cubren (28.8, 28.9).

Límites que el paper declara:

- La garantía es por objetivo. La cobertura simultánea con un radio sin supuesto de distribución cuesta lo mismo
  que el peor caso (28.7).
- No cubre el tercer orden: se mide, no se acota.
- Con soporte fuera de [−1, 1] (δ menor que el semiancho real) no cubre (28.10).
- La cota de peor caso de segundo orden no encierra la solución AC en los vértices de una red de transmisión
  (28.2).
- El bloque de sensibilidades es denso: el método completo escala como N^1,5 (C7).

---

## 5. Para reproducir

```bash
python experiments/b11_certified.py          # versión certificada, cobertura contra AC
python experiments/b11_certified.py timing   # tabla de costo del paper
python experiments/b12_gaussian_variant.py   # versiones rápida y angosta
python experiments/check_paper_numbers.py    # cifras de paper/main.tex frente a los CSV
```

Los experimentos completos del paper están listados en el [README](README.md).
