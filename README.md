# ¿Cuántas bicicletas pedirá Seúl en la próxima hora?

Proyecto final de **Estadística Avanzada** (ESCOM-IPN, grupo 6AM1).

- García Juanillo Alan
- Reyes León Ángel Eduardo

Predecimos el número de bicicletas que se rentan cada hora en el sistema público de Seúl a partir de la hora del día, el clima y el calendario. Usamos componentes principales, regresión lineal, mínimos cuadrados con pesos, bases de expansión (polinomios, splines y Fourier), ridge con kernel, validación cruzada, selección de variables, ridge, LASSO, LASSO adaptativo, garrote no negativo y regresión de Poisson. Todo está implementado en R.

El mejor modelo es una **regresión de Poisson** con la hora en base de Fourier y la temperatura con un polinomio de grado 3. En días que no usó para ajustarse explica el 81 % de la varianza y se equivoca unas **282 bicicletas por hora**, contra 378 de mínimos cuadrados.

---

## Contenido del repositorio

| Archivo | Qué es |
|---|---|
| `Proyecto_GJA_RLAE.ipynb` | Notebook de Jupyter (kernel de R) con todo el análisis, las gráficas y la interpretación de cada resultado. Ya viene ejecutado. |
| `proyecto.R` | El mismo código del notebook en un solo script de R, para correrlo sin Jupyter. |
| `seoul_bike.csv` | Datos: 8,760 horas del 1 de diciembre de 2017 al 30 de noviembre de 2018. |
| `instalar_paquetes.R` | Instala los paquetes de R que se necesitan. |

---

## Instalación

### 1. Requisitos

- **R 4.1 o más reciente** (probado con R 4.3 y R 4.6). Se descarga de <https://cran.r-project.org>.
- Para el notebook: **Jupyter** (por ejemplo `pip install notebook`) o Google Colab.

### 2. Clonar el repositorio

```bash
git clone https://github.com/alanGJA/seoul_bike.git
cd seoul_bike
```

### 3. Instalar los paquetes de R

Solo el script:

```bash
Rscript instalar_paquetes.R
```

Script y notebook (instala también `IRkernel` y registra el kernel de R en Jupyter):

```bash
Rscript instalar_paquetes.R jupyter
```

También se pueden instalar a mano desde R:

```r
install.packages(c("glmnet", "leaps", "boot", "corrplot", "nnGarrote"))
```

| Paquete | Para qué se usa |
|---|---|
| `glmnet` | Ridge, LASSO y LASSO adaptativo |
| `leaps` | Mejor subconjunto, selección delantera y eliminación posterior (`regsubsets`) |
| `boot` | LOOCV con `cv.glm` |
| `splines` | Splines cúbicos con `bs` (viene con R) |
| `corrplot` | Gráfica de correlaciones |
| `nnGarrote` | Garrote no negativo |

---

## Uso

**Importante:** el código lee `seoul_bike.csv` con una ruta relativa, así que se debe ejecutar desde la carpeta del repositorio.

### Opción A: script de R

```bash
Rscript proyecto.R
```

Imprime todos los resultados en la terminal y guarda las gráficas en `Rplots.pdf`. Tarda alrededor de un minuto.

Desde RStudio: abrir `proyecto.R`, ir a *Session → Set Working Directory → To Source File Location* y ejecutar todo con *Source*.

### Opción B: notebook en Jupyter

```bash
jupyter notebook Proyecto_GJA_RLAE.ipynb
```

Elegir el kernel **R** y ejecutar todas las celdas (*Run → Run All Cells*).

### Opción C: Google Colab

1. Abrir `Proyecto_GJA_RLAE.ipynb` en Colab.
2. En *Entorno de ejecución → Cambiar tipo de entorno de ejecución*, elegir **R**.
3. Subir `seoul_bike.csv` en el panel de archivos (la carpeta `/content`).
4. En una celda nueva al inicio, ejecutar:
   ```r
   install.packages(c("glmnet", "leaps", "corrplot", "nnGarrote"))
   ```
5. Ejecutar todas las celdas.

---

## Datos

*Seoul Bike Sharing Demand*, repositorio UCI (Sathishkumar V E, Park y Cho, 2020). Cada renglón es una hora. Renombramos las columnas del CSV original porque traían unidades y el símbolo °.

| Variable | Qué mide | Rango |
|---|---|---|
| `Date` | Fecha (dd/mm/aaaa) | 01/12/2017 a 30/11/2018 |
| `Bikes` | Bicicletas rentadas en la hora (**respuesta**) | 0 a 3,556 |
| `Hour` | Hora del día | 0 a 23 |
| `Temperature` | Temperatura (°C) | −17.8 a 39.4 |
| `Humidity` | Humedad relativa (%) | 0 a 98 |
| `Wind` | Velocidad del viento (m/s) | 0 a 7.4 |
| `Visibility` | Visibilidad (unidades de 10 m) | 27 a 2,000 |
| `Dew` | Temperatura de punto de rocío (°C) | −30.6 a 27.2 |
| `Solar` | Radiación solar (MJ/m²) | 0 a 3.52 |
| `Rainfall` | Lluvia (mm) | 0 a 35 |
| `Snowfall` | Nieve (cm) | 0 a 8.8 |
| `Seasons` | Estación del año | Winter, Spring, Summer, Autumn |
| `Holiday` | Día festivo | Holiday, No Holiday |
| `Functioning` | El sistema dio servicio esa hora | Yes, No |

---

## Cómo funciona el código

El análisis sigue cinco retos que salen de los datos; cada uno pide un método.

### Preparación

- Se quitan las 295 horas sin servicio (12 días completos y 7 horas de otro día), porque en todas hay 0 rentas sin importar el clima. Quedan **8,465 horas**.
- `Seasons` y `Holiday` se convierten en factores, con invierno y día normal como referencia.
- Se guarda el día de cada hora (`dia`) y se forman 10 grupos de validación cruzada con **días completos** (`folds.dia`), porque las horas de un mismo día se parecen.

### Reto 1. El clima es redundante: componentes principales (secciones 1 y 2)

- Correlación entre variables con `corrplot`.
- Componentes principales de temperatura y punto de rocío con `eigen(cov(...))`, las rectas de `y1` y `y2`, y la matriz reescalada `A*`, que recupera Σ = (A*)ᵀA*.
- Componentes de las 8 variables del clima con la matriz de correlación. El último valor propio es 0.005: el punto de rocío se obtiene casi exactamente de la temperatura y la humedad.

### Regresión lineal (secciones 3 a 5)

- Regresión simple `Bikes ~ Temperature`, intervalos de confianza y de predicción, y el cálculo a mano de β̂ = (XᵀX)⁻¹Xᵀy, errores estándar, t y p-values.
- Regresión múltiple, la varianza σ²(XᵀX)⁻¹ con matrices y el efecto de quitar `Dew` (colinealidad).
- Variable indicadora `Holiday` e interacción `Temperature * Seasons`.

### Reto 4 y 5. Supuestos: varianza y errores correlacionados (sección 6)

- Mínimos cuadrados con pesos: se ajusta |e| contra ŷ y se usa w = 1/|ê|².
- Correlación de 0.74 entre residuos de horas seguidas y la función `var.dia`, que corrige la varianza de β̂ con (XᵀX)⁻¹Xᵀ Var(ε) X(XᵀX)⁻¹ suponiendo errores correlacionados dentro de cada día.

### Reto 2. La temperatura no es lineal (sección 7)

- Polinomios de grado 2, 3 y 5 y su máximo (29 °C).
- Grado elegido con LOOCV (fórmula con `hatvalues`, comprobada contra `cv.glm`) y con validación cruzada por días.
- Spline cúbico con `bs`, smoothing spline con GCV y ridge con kernel gaussiano programado a mano (σ y λ con GCV, sobre 1,000 horas al azar porque K es de n × n).

### Reto 3. La hora es cíclica (sección 8)

- Polinomios de la hora (no cierran el ciclo).
- Base de Fourier con la hora como ángulo ω = 2π·Hour/24, estimada con (XᵀX)⁻¹Xᵀy para K = 1, 3 y 5.
- Spline cúbico con la base truncada (x − ξ)³₊ construida a mano y comparado con `bs`.

### Modelos con las 22 variables candidatas (secciones 9 a 13)

La hora se sustituye por 10 términos de Fourier (K = 5), así que quedan 22 predictoras.

- **Selección de variables:** mejor subconjunto con R² ajustado, Cp y BIC; selección delantera y eliminación posterior; validación cruzada por días.
- **Partición:** se sortea la mitad de los 353 días con servicio, 176 días (4,217 horas) para entrenar y 177 días (4,248 horas) para probar.
- **Ridge** y **LASSO** con `glmnet` y `cv.glmnet` (grupos por día).
- **LASSO por descenso por coordenadas** programado a mano con la función de umbral suave.
- **Garrote no negativo** con `cv.nnGarrote` y **LASSO adaptativo** con `penalty.factor`.
- **Regresión de Poisson** con `glm(..., family = poisson)`, el grado de la temperatura elegido con validación cruzada por días solo con los días de entrenamiento, y la revisión de la sobredispersión.

### Comparación (sección 14)

Error de cada modelo en los 177 días de prueba:

| Método | MSE | RMSE | R² en prueba | Variables |
|---|---:|---:|---:|---:|
| Media | 413,030 | 642.7 | 0.000 | 0 |
| Mínimos cuadrados | 143,120 | 378.3 | 0.653 | 22 |
| Ridge | 144,361 | 379.9 | 0.650 | 22 |
| LASSO | 144,228 | 379.8 | 0.651 | 20 |
| LASSO (`lambda.1se`) | 153,151 | 391.3 | 0.629 | 15 |
| LASSO adaptativo | 143,185 | 378.4 | 0.653 | 20 |
| Garrote no negativo | 143,096 | 378.3 | 0.654 | 22 |
| Poisson | 105,951 | 325.5 | 0.743 | 22 |
| **Poisson, temperatura grado 3** | **79,782** | **282.5** | **0.807** | **24** |

Penalizar no mejora la predicción: con 4,217 horas para 22 variables, la varianza de mínimos cuadrados ya es pequeña. Lo que sí la mejora es modelar las rentas como conteos con Poisson, cuyos efectos se multiplican y que nunca predice rentas negativas.

---

## Notas

- **Reproducibilidad:** todos los sorteos usan `set.seed(1)`, así que los resultados son los mismos en cada ejecución.
- **Garrote no negativo:** usamos `initial.model = "LS"`. Con `initial.model = "glmnet"`, la versión 1.0.4 de `nnGarrote` empareja los coeficientes iniciales desfasados una posición (a la primera variable le toca el intercepto) y da resultados incorrectos.
- **Avisos que se pueden ignorar:**
  - Con `glmnet` 5 aparece un aviso de que pasar `thresh` está en desuso.
  - R avisa si un paquete se compiló con otra versión de R.
