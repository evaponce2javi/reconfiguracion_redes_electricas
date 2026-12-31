# Cotas probabilísticas certificadas de voltaje y corriente con el rango del término de segundo orden

Código, experimentos y manuscrito del paper *"Certified probabilistic voltage and branch-current bounds with the
range of the second-order term"* (E. Ponce-Fernández, J. Geraldo-Ulloa, I. Araya; Escuela de Ingeniería
Informática, PUCV), dirigido a *Electric Power Systems Research*.

**El problema.** Con inyecciones inciertas (demanda, generación renovable), se quiere acotar el voltaje de cada
barra, la caída de voltaje de cada rama y la corriente de cada rama con un nivel de violación pequeño y declarado
(0,27 %). Los métodos de flujo probabilístico linealizado (gaussiano, cumulantes, estimación por puntos) fallan en
las colas, y corregirlos con la media y la varianza del término de segundo orden tampoco basta: ese término es
muy asimétrico y de cola pesada.

**El método.** Cada salida se acota con su forma afín dispersa, un radio de concentración sin supuesto de
distribución (Bernstein) y el **rango** del término de segundo orden exacto, muestreado desde un modelo cuadrático
cerrado sin resolver flujos de potencia. Un argumento de estadísticos de orden hace demostrable el nivel de
cobertura para el modelo de segundo orden. En PEGASE-2869 las cotas de todas las barras, caídas y puntas de rama
toman unos 10 s. Explicación completa en [METODO.md](METODO.md).

## Por dónde empezar

| Documento | Qué tiene |
|---|---|
| [paper/](paper/) | El manuscrito (`main.tex`), tablas, figuras, carta al editor y lo que falta para enviar ([paper/README.md](paper/README.md)). |
| [METODO.md](METODO.md) | El método del paper explicado: problema, construcción, garantía, versiones, costo y dónde está cada pieza en el código. |
| [RESULTS.md](RESULTS.md) | Todos los resultados, generados desde los CSV. Las del paper son las **secciones 27 a 29**; la 29 es la lista de afirmaciones con su respaldo y su límite. |
| [RELATED_WORK.md](RELATED_WORK.md) | Revisión bibliográfica por pasadas; la quinta y la sexta son las del paper. |

## Cómo se llegó aquí

El repositorio empezó como la revisión de un manuscrito rechazado sobre **CD-HIM** (*Correlation-Driven Hybrid
Interval Method*: elipse o caja por rama). La auditoría de su código (`finalFinalCode.py`) encontró un error de signo
en el Jacobiano, una linealización en arranque plano, un umbral γ_th sin efecto y ninguna validación contra AC. Se
reescribió todo como el paquete `cdhim/`, con LU disperso y Monte Carlo AC (secciones 1 a 16 de RESULTS.md). Después
se exploró una versión de aritmética afín con encierros verificados (secciones 17 a 26). Ninguna de las dos daba un
aporte fuerte a escala de transmisión. La corrección de segundo orden de las cotas (sección 27) mostró que el rango
del término cuadrático, y no sus momentos, es lo que restaura la cobertura; de ahí salió el paper actual (secciones
28 y 29).

Los documentos de las etapas anteriores (auditoría `AUDIT.md`, registro de cambios `CAMBIOS.md`, plan
`CHECKLIST_AA.md` y la explicación del encierro verificado en el `METODO.md` anterior) se retiraron del árbol y
siguen en el historial de git:

```bash
git show 66b7541:AUDIT.md          # también CAMBIOS.md, CHECKLIST_AA.md, METODO.md
```

El paquete se sigue llamando `cdhim` por esa historia; el paper no usa la elipse ni la selección por rama.

## Instalación

```bash
python -m venv .venv
.venv\Scripts\activate            # Windows;  source .venv/bin/activate en Linux/macOS
pip install -r requirements.txt
```

Probado con Python 3.12, pandapower 3.5.6, NumPy 2.4.6 y SciPy 1.18.1.

## Uso: lo que necesita el paper

```bash
python -m pytest                             # 330 pruebas unitarias (poco más de 1 min)
python experiments/check_paper_numbers.py    # comprueba que las cifras de paper/main.tex coinciden con los CSV
python experiments/b4_second_order.py        # B4: corrección de segundo orden, punto de diseño, barrido y tiempos (unas 2,5 h)
python experiments/b5_affine_forms.py        # B5: cotas desde las formas afines, punto de diseño
python experiments/b5_affine_forms.py sweep  # B5: barrido carga x delta (unas 2 h); también: surrogate, radii
python experiments/b6_correlated.py          # B6: fuentes correlacionadas como símbolos compartidos (unos 30 min)
python experiments/b7_generality.py          # B7: cobertura simultánea e IEEE-118 / PEGASE-1354 (unas 2 h)
python experiments/b8_ppf_baselines.py       # B8: cumulantes y estimación por puntos (unos 40 min)
python experiments/b9_branch_currents.py     # B9: corrientes de rama (unos 40 min)
python experiments/b10_marginals.py          # B10: distribuciones no uniformes (unos 30 min)
python experiments/b11_certified.py          # B11: nivel certificado; también: timing (Tabla de costo)
python experiments/b12_gaussian_variant.py   # B12: variante angosta sin garantía (unos 40 min); también: timing
python experiments/b13_empirical_quantile.py # B13: frente al cuantil empírico (Wilks) de L + Q y de flujos AC (unos 20 min)
python experiments/b14_misspecified_law.py   # B14: ley de entrada mal especificada (1 a 1,5 h; usa B13)
python experiments/b15_hybrid_residual.py     # B15: radio lineal más rango del residuo AC (usa B14)
python experiments/b16_real_errors.py         # B16: errores reales de demanda (descarga unos 130 MB); controles: b16_control.py
python experiments/b17_wilks_margin.py        # B17: Wilks histórico con margen (usa los datos de B16)
python experiments/b18_margin_rule.py         # B18: margen fijado solo con datos pasados (usa los datos de B16)
python experiments/b19_adaptive_margin.py     # B19: margen actualizado cada mes (usa los datos de B16)
python experiments/figures_paper.py compute  # datos de la Fig. 1 (forma del término cuadrático)
python experiments/figures_paper.py          # figuras del paper en paper/figures/
python experiments/tables_paper.py           # tablas del paper en paper/tables/
python experiments/build_report.py           # reconstruye RESULTS.md desde los CSV (segundos)
```

B4 y B5 regeneran las mismas muestras AC de B1 y C1 (misma semilla), así que no hace falta correr esos antes.

Todos los parámetros (δ, nivel de confianza, tamaños de muestra, semilla) están en [config.yaml](config.yaml). Cada
CSV de `results/` lleva al lado un `.meta.json` con la semilla, el tamaño de muestra, el script que lo generó y las
versiones de las librerías.

### Experimentos de las etapas anteriores

Siguen ejecutables y alimentan las secciones 1 a 26 de RESULTS.md; el paper no los necesita, salvo C7 y C8
(escala y comparación de tiempos, que cita la sección 28.5).

```bash
python experiments/run_all.py                # A, B1 a B3 y C1 a C8: revisión de CD-HIM (2 a 2,5 h)
python experiments/run_all.py x1 x2 x3       # aritmética afín: resto de segundo orden, pocas fuentes, peor vértice
python experiments/run_all.py x4 x5 x6 x7    # los cinco aportes posibles (x7 necesita cvxpy)
python experiments/run_all.py x8 x9 x10      # encierros en distribución, Krawczyk, red trifásica
python experiments/run_all.py x12 x13 x14    # encierro verificado, escala, barras PV
python -m cdhim ieee33 --legacy              # cifras del manuscrito de CD-HIM, con el Jacobiano original
```

## Estructura

**Lo que usa el paper**

| Ruta | Contenido |
|---|---|
| `cdhim/powerflow.py` | Jacobiano disperso, Newton-Raphson y solver AC por lotes (la referencia de Monte Carlo). |
| `cdhim/study.py` | Punto de operación → LU disperso (SuperLU, COLAMD) → coeficientes afines de las inyecciones. |
| `cdhim/second_order.py` | Modelo de segundo orden exacto de \|V\| en coordenadas rectangulares (`SecondOrder`), sin formar H_i. |
| `cdhim/affine_forms.py` | El método: objetivos (barras, caídas, corrientes), radios de Bernstein y afín, rango muestreado del término no lineal (`NonlinearSampler`, `quadratic_ranges`), nivel certificado (`certified_split`, `certified_bernstein`), fuentes correlacionadas (`FactorModel`). |
| `cdhim/correction.py` | Corrección de segundo orden por momentos y por rango (sección 27): la comparación que motiva el paper. |
| `cdhim/uncertainty.py` | Leyes de los símbolos de ruido, covarianza, cópula gaussiana. |
| `cdhim/validation.py` | Violación por objetivo, por barra y a nivel sistema contra el modelo lineal y contra AC. |
| `cdhim/network.py` | Carga de casos (pandapower, PGLib, MATPOWER 7.1). |
| `cdhim/config.py`, `config.yaml` | Parámetros. |
| `experiments/b4_*` a `b12_*` | Un script por experimento del paper. |
| `experiments/figures_paper.py`, `tables_paper.py`, `check_paper_numbers.py` | Figuras, tablas y comprobación de cifras del manuscrito. |
| `experiments/build_report.py`, `results_text*.py`, `report_*.py` | Arman RESULTS.md desde los CSV. |
| `results/` | CSV y `.meta.json` de cada experimento. |
| `tests/` | Pruebas unitarias. |

**De las etapas anteriores**

| Ruta | Contenido |
|---|---|
| `cdhim/core.py`, `cdhim/geometry.py` | CD-HIM: selección Elipse/Caja por rama, G, κ, CRI. |
| `cdhim/zones.py` | Fuentes agregadas por zonas (bisección espectral). |
| `cdhim/enclosure.py`, `verified.py`, `verified_vi.py`, `certified.py` | Encierro por punto fijo y encierro verificado con redondeo dirigido (sección 26). |
| `cdhim/krawczyk.py`, `distflow.py`, `discs.py` | Líneas base de encierros: Krawczyk, Sou et al. (2026), Wang et al. (2018). |
| `cdhim/halfdisk.py`, `threephase.py`, `knomial.py` | Semidiscos de inversores, redes trifásicas, operador RAA-K. |
| `experiments/a_*`, `b1_*` a `b3_*`, `c*_`, `x*_` | Experimentos de la revisión de CD-HIM y de la versión de aritmética afín. |
| `finalFinalCode.py` | Código original de CD-HIM, sin modificar; es la referencia del modo `--legacy`. |

## Datos

`pglib_opf_case2869_pegase.m` y `pglib_opf_case1354_pegase.m` se descargan de
[PGLib-OPF](https://github.com/power-grid-lib/pglib-opf) a `data/` en el primer uso. Los casos de distribución de
las etapas anteriores se descargan de MATPOWER 7.1. Los demás vienen con pandapower.
