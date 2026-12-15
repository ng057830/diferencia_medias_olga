# Laboratorio Visual: Intervalo de Confianza para la Diferencia de Medias (\(\mu_A - \mu_B\))

Aplicativo interactivo rediseñado con el formato estándar de las sesiones con **Olga** para comparar el estrés laboral (0–100) entre **Grupo A (Presencial, $N_A = 20\,000$)** y **Grupo B (Híbrido, $N_B = 20\,000$)**.

**GitHub Pages:** https://ng057830.github.io/diferencia_medias_olga/

## Características principales
- **Diferencia real oculta ($\Delta = \mu_A - \mu_B$):** Permanece bloqueada hasta construir y verificar el primer intervalo (y vuelve a ocultarse al generar una *Nueva población*).
- **Flujo consistente de simulación:** Marcador superior de aciertos (`1 = Δ dentro` / `0 = Fuera`) y cobertura empírica, controles claros (`90 %`, `95 %`, `99 %`; `t de Welch` vs `Normal Z`; tamaños $n_A, n_B$ iguales o distintos) y botones `1. Muestrear`, `2. Verificar Δ real`, `⚡ +1 Clic`, `+5`, `+20`.
- **Lectura del 0 y conclusión automática:** Línea de referencia en `0 (igualdad)` con interpretación clara y fórmulas paso a paso en KaTeX.
- **5 pestañas integradas:** Simulador, Campana (con lectura de cola izquierda $1-\alpha/2$ estilo Walpole), Comparador `t de Welch vs Z`, Tamaño muestral ideal por grupo y Poblaciones reales.
