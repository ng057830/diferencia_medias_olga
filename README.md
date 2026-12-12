# Dos grupos. ¿Cuánta diferencia?

Laboratorio de intervalos de confianza para la diferencia de dos medias independientes, preparado para Olga el 12 de diciembre de 2026.

**Abrir:** https://ng057830.github.io/diferencia_medias_olga/

También funciona sin conexión: abrir `index.html`. No requiere instalar nada ni usa dependencias externas. Los datos son ficticios y se generan en el navegador.

## Diseño

- Población TOTAL de 40.000 personas: A presencial (20.000) y B híbrido (20.000).
- Estrés laboral de 0 a 100 puntos. Distribuciones aproximadamente normales, truncadas y redondeadas a una décima.
- Muestreo aleatorio simple independiente dentro de cada grupo, sin reemplazo. IDs únicos 1–20.000 y 20.001–40.000.
- Parámetro: Δ = μA − μB. No son medidas pareadas; no se afirma causalidad.
- Confianzas 90, 95 y 99 %. Muestras de 25, 30, 35, tamaños individuales libres de 2 a 20.000 y tamaño planificado para un margen elegido.
- t de Welch si las desviaciones poblacionales son desconocidas; Z con desviaciones conocidas como supuesto didáctico. **n ≥ 30 no obliga a usar Z**.
- Error estándar, crítico, grados de libertad, margen, amplitud, intervalo e interpretación con sustitución numérica.
- Corrección por población finita; comparación de escenarios usando prefijos de una misma permutación aleatoria.
- Simulación de cobertura con 1 o 100 estudios, historial bajo una configuración común y últimos 60 intervalos.
- Censo y muestras descargables en CSV (separador `;`, decimal `,`).

## Recorrido sugerido para la clase (15–20 minutos)

1. Dejar oculto el valor poblacional. Preguntar qué estima x̄A − x̄B y en qué unidades.
2. Extraer una muestra de 25 por grupo, identificar las dos medias y su diferencia.
3. Leer el intervalo en puntos e identificar EE, crítico y margen. Abrir «Entender el cálculo».
4. Mantener la muestra y pasar de 90 a 95 y a 99 %. Observar que el EE permanece fijo y cambia el crítico.
5. Comparar 25, 30 y 35 por grupo: no hay un cambio brusco de distribución al cruzar 30.
6. Abrir «Tamaño ideal», modificar el margen y aplicar el n calculado. Con 95 %, t y desviaciones previstas 12 y 15, ±3 puntos requiere 158 por grupo (316 en total).
7. Revelar Δ real y comprobar si el intervalo lo captura. Repetir 100 estudios y distinguir confianza teórica y cobertura observada.

## Cálculos y límites

Para t: v_g = (s_g²/n_g)(1−n_g/N_g), EE = sqrt(v_A+v_B), grados de libertad de Welch aproximados = (v_A+v_B)²/[v_A²/(n_A−1)+v_B²/(n_B−1)]. Para Z, σ² usa denominador N: v_g = (σ_g²/n_g)(N_g−n_g)/(N_g−1). Ambos grupos tienen N_g = 20.000. Si se censan ambos, EE y margen son cero.

El intervalo t con corrección finita es aproximado. La validez para n pequeño depende de formas aproximadamente normales sin extremos fuertes. Las simulaciones usan poblaciones acotadas, no normales exactas. La planificación busca el menor n equilibrado que cumple el margen previsto, recalculando el crítico; sus desviaciones son supuestos previos y no garantizan el margen de la muestra concreta.

No se calculan p-valores, decisiones de contraste ni errores de tipo I. No se estima una diferencia restando extremos de dos intervalos separados. Un fallo de cobertura significa que el intervalo no contiene el parámetro.

Referencia: [NIST · Difference of Means Confidence Interval](https://itl.nist.gov/div898/software/dataplot/refman1/auxillar/diffmean.htm).

## Verificación

`node verify.cjs` comprueba muestreo sin reemplazo, tamaño mínimo planificado y genera los casos numéricos. Para cotejar con SciPy:

```powershell
node verify.cjs | Set-Content stats-validation.json
python verify.py
```

18 cuantiles t/Z cotejados con SciPy (error máximo observado < 3×10⁻⁹). Comprobados en navegador los presets, tamaños desiguales, confianza sin remuestreo, planificación, revelado, 100 repeticiones, reinicio de historial, censo completo y validación de tamaños.

## Lotes acumulativos y convergencia

Los botones **+100**, **+1.000** y **+10.000 simulaciones** añaden nuevos estudios al historial. Cada estudio extrae dos muestras independientes sin reemplazo y calcula un nuevo intervalo. El lote se ejecuta por bloques para mantener la página utilizable; se puede detener conservando las simulaciones terminadas.

El panel muestra éxitos/total, cobertura experimental, diferencia respecto a la confianza elegida y su curva acumulada. También compara el promedio de las medias muestrales A y B y de sus diferencias con los tres parámetros poblacionales reales. Las estadísticas usan todo el historial; las curvas dibujan unos 400 puntos representativos y la vista de intervalos muestra los últimos 60. Se puede descargar el historial completo en CSV.

Aumentar repeticiones estabiliza los promedios y la proporción de éxitos; no reduce la dispersión entre muestras individuales ni el margen de sus intervalos. Cambiar tamaños, confianza, método o población detiene el lote y reinicia el historial. Un censo completo tiene error de muestreo cero y cobertura 100 %.

Las tarjetas separan nombre, notación, valor, tamaño y desviación en líneas claras. La notación de medias y diferencia usa MathML nativo, sin bibliotecas de red.

Verificación de esta ampliación: lotes acumulados de 100 + 1.000; lote de 10.000 completado; cancelación; reinicio durante ejecución; medias y éxitos calculados sobre todo el historial; censo completo; gráficos y vistas móviles sin desbordamiento horizontal.
