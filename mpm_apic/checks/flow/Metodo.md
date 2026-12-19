# Método de diagnóstico de flujo

Cada fila de los archivos de estado identifica un punto material persistente. Antes de calcular los indicadores se cotejan las coordenadas iniciales, la retícula uniforme centrada y el número de puntos de todas las muestras. Los cambios de forma se miden a partir de sus posiciones actuales. Los gráficos muestran centros materiales, sin triangulación ni interpolación de superficies.

## Qué evidencia buscar

| Diagnóstico | Evidencia útil | Qué podría confundirlo |
|---|---|---|
| Material elevado | Puntos por encima de la altura inicial H | Una cresta que sigue creciendo delante de la herramienta |
| Transporte | Los mismos identificadores cruzan en orden H + d/2 y H + d, y se renuevan con material del interior | Retorno, expulsión de puntos aislados o dependencia exclusiva de la frontera de entrada |
| Movimiento sobre el ataque | Desplazamiento tangencial relativo en una franja próxima a la cara y avance de material vecino | Puede adherirse una capa delgada mientras circula el resto de la viruta |
| Continuidad espacial | Secciones sucesivas pobladas sin vacíos importantes en la rama material | Una nube dispersa puede producir el mismo conteo que un sólido continuo |
| Superficie mecanizada | Perfil persistente en la estela, comparado con la cota nominal y la resolución del muestreo | Deformación de la esquina de entrada o pérdida de partículas por el contorno |
| Régimen aproximadamente permanente | Caudal de salida comparable al barrido, pequeña variación de masa almacenada y tendencia estable en varias ventanas | Un único cociente cercano a uno durante la aceleración de la cresta |

Estas condiciones son diagnósticas. La identificación morfológica requiere examinarlas en conjunto y comprobar además contacto, respuestas al refinamiento y balances mecánicos. El movimiento sobre el ataque puede ocurrir antes de que haya régimen permanente. El paso por una sección de altura fija tampoco es necesario para una viruta que se curva hacia atrás antes de alcanzarla.

## Volumen de control ligado a la herramienta

Se miden las coordenadas en µm. Sean u el avance del punto delantero del arco, R su radio, H la superficie antes del corte, d la profundidad sin cortar y a el ángulo de ataque positivo. La tangencia con la cara de ataque en el marco del frente está en

- xᵣ = R (cos a − 1)
- yᵣ = H − d + R (1 + sen a)

El plano de la cara corresponde a w = 0 con w = x − u − xᵣ + (y − yᵣ) tan a. La distancia normal a esa recta vale w cos a. Se analizan bandas −d/4 ≤ w < 2d y 0 ≤ y − H < z, con z igual a d/2, d y 1,5d. El pequeño margen negativo evita que la clasificación geométrica cambie por redondeo sobre la cara. No autoriza penetraciones y el control de contacto se debe verificar en el solver. También se comparan límites exteriores de 1,5d, 3d y toda la pieza. Una rama que se aleja de la cara puede salir lateralmente.

Entre dos muestras se intersecta el segmento de la trayectoria relativa con cada lado de la banda. El supuesto lineal solo interviene en el conteo de cruces y la estimación de su tiempo. Los movimientos de ida y vuelta dentro del intervalo quedan sin resolver. Los pasos ascendentes aportan +1 y los descendentes −1. Los laterales cuentan positivos al entrar. Un conteo directo de identificadores dentro de la banda verifica en cada intervalo

**Cambio del número almacenado = entrada inferior + entrada lateral neta − salida superior.**

Esta identidad controla la clasificación geométrica y el seguimiento de partículas. El cierre no valida por sí solo la ley constitutiva. La salida superior se mide por separado de la acumulación. Se incluyen cruces a cualquier distancia horizontal para detectar si el ancho elegido corta la rama. Un valor cercano al nominal puede proceder de material que entra por un lateral.

Para separación inicial h, ancho b = 1 mm y densidad física inicial de 7870 kg/m³, cada punto representa ρ₀ b h² con h en metros. Aunque el integrador utilice inercia escalada, se informa la masa de acero del volumen inicial. El caudal de referencia es ρ₀ b d Δu / Δt, con d y Δu en metros. Equivale a 327,92 mg/s para d = 100 µm y velocidad de 25 m/min. El caudal normalizado es el número neto de cruces multiplicado por h²/(d Δu). Para h = 12,5 µm y Δu = 100 µm un punto equivale a 1,56 % del caudal nominal. La tabla de ventanas usa los instantes más próximos a una longitud de avance d cada d/2 y añade la ventana final. Estas ventanas se solapan y no constituyen ensayos estadísticos independientes.

## Seguimiento y estela

- **Cruce doble.** Se registra el primer paso ascendente por H + d después de subir por H + d/2 sin haber vuelto a bajar por esta última cota. Ambas intersecciones deben estar dentro del ancho evaluado. El recorrido intermedio puede salir del ancho. Se distingue a quienes siguen por encima de H + d al cierre. El filtro X ≥ d en coordenadas iniciales excluye el primer espesor de la pieza. Este corte es una prueba de renovación y debe contrastarse también con la mediana de X de las cohortes sucesivas.
- **Desplazamiento sobre el ataque.** La coordenada tangencial s se orienta según (−sen a, cos a) desde la tangencia. Se miden episodios de muestras consecutivas con s ≥ 0 y −0,1h ≤ w cos a < 1,5h. Se calcula Δs/Δu, que ya incluye la traslación de la herramienta. La cercanía geométrica es distinta de haber recibido un impulso de contacto. Las muestras discretas pueden omitir entradas y salidas breves.
- **Continuidad.** En cada sección horizontal se usan centros a menos de h en altura, con ancho limitado como en la medición de flujo. Las amplitudes y huecos entre centros se calculan en w. Un hueco mucho mayor que h justifica inspección. La ausencia de huecos entre centros en esta proyección no demuestra continuidad física.
- **Estela.** Se mide hacia atrás a partir de x = u − R. Solo se incluyen puntos bajo la incidencia, con margen geométrico h/2. Los bines horizontales tienen ancho 2h. La altura se estima como el centro más alto más h/2, corrección exacta para el plano inicial de partículas uniformes. El CSV conserva ambos valores y la procedencia del punto superior. La corrección puede sesgarse por distorsión local o por el desplazamiento de la superficie de contacto en el integrador. El sombreado representa ±h/2 como escala de muestreo, sin interpretación estadística. El resumen usa bines entre 0,5d y 2d, con cobertura revisada en el gráfico.

## Reproducción

Usar Python 3 con NumPy, SciPy y Matplotlib, desde la carpeta del analizador.

```bash
python -B pruebas.py
python -B flujo.py RUTA_DEL_CASO --salida RESULTADOS
```

La entrada requiere `frames.csv` con las columnas frame, t, u en segundos y µm, más `s0000.csv`, `s0001.csv` y las demás muestras con X, Y, x, y en µm. Los parámetros por defecto son H = 600, d = 100, R = 25 µm, ataque 10° e incidencia 7°. Se pueden cambiar con `--H`, `--d`, `--R`, `--rake` y `--clearance`. El análisis escribe en la carpeta de destino. Se usan unidades SI para las tasas de masa y se muestran en mg/s.

Las pruebas independientes comprueban el flujo uniforme, el crecimiento bajo una sección, la entrada y salida lateral, el retorno, la reconstrucción de una superficie plana y trayectorias aleatorias con varios cruces por intervalo. La interpretación del corte se basa exclusivamente en las trayectorias del solver.

## Comprobación adicional de la cara exterior y del espesor

El límite original de 2d de ancho de la banda corta algunos marcadores de la cara externa en las primeras corridas. Se mantiene la medida principal y se añade una evaluación más ancha de 3d. La elección de la nueva anchura se hace explícita para evitar confundir la entrada lateral con aceleración de la viruta.

1. **Contorno de centros.** En la fila de mayor Y inicial se ordenan los marcadores por X y se identifica el tramo a partir de la cima hacia X creciente. Entre H + 0,5d y H + 1,5d se ajusta x − u como función afín de la altura cuando la cobertura vertical es al menos d − 2h y hay cuatro o más puntos. La inclinación es positiva si el perfil se inclina hacia −x al ascender. El ancho geométrico informado mide distancia normal a la recta de ataque desde el marcador exterior ajustado a y = H + d. El ajuste se usa solo en el diagnóstico. La fila superior es un marcador de procedencia y no una superficie libre explícita. No permite demostrar que la tracción se anule.
2. **Conectividad descriptiva.** Se crea un grafo auxiliar de puntos en −d/4 ≤ w ≤ 3d y −h ≤ y − H ≤ 1,5d + h. Se conectan temporalmente los pares separados hasta 1,25h, 1,5h o 2h. Se informa la fracción de centros en el nivel superior, 1,5d ≤ y − H ≤ 1,5d + h, cuya componente contiene también al menos un punto de y < H. Este ensayo no modifica la simulación. Que un único filamento se prolongue a lo largo de la banda es insuficiente para probar una sección transversal llena.
3. **Ocupación del interior.** Una retícula de sondeo con separación h/10 cubre el intervalo de alturas del ajuste, a distancia horizontal mayor o igual a 2h de ambos perfiles. Se halla la distancia euclídea al centro más próximo en cada sondeo. Se informa la máxima y la fracción que excede h. Esta comprobación es sensible al muestreo y al ajuste, y únicamente sirve para detectar zonas con puntos muy escasos.
4. **Ancho equivalente.** Se evalúa el área actual de los centros en el intervalo vertical de longitud d y con −d/4 ≤ w < 3d mediante Σ J h². Multiplicarla por cos a / d da un ancho normal equivalente, exacto para la geometría de una tira uniforme paralela a la cara cuando la cuadratura representa su área. Es un promedio espacial de las secciones e incluye el interior deformado. La medición a partir de los marcadores exteriores usa una sola altura y sigue centros sin añadir h/2. La diferencia entre ambas es una indicación de sensibilidad al estimador, sin significación de intervalo de confianza.
5. **Velocidad y caudal.** Se toma la media aritmética de vᵧ, equivalente a media ponderada por masa física uniforme. El movimiento vertical relativo coincide con vᵧ porque la herramienta se mueve en x. En el mismo intervalo, Σ vᵧ h² / (V d²) estima el caudal másico instantáneo normalizado promediado sobre la altura. La masa por punto se conserva y por eso no se vuelve a multiplicar por J al calcular el flujo. Se compara la media de las muestras con el conteo de cruces por una línea. Ambos estimadores usan la misma historia y muestreos diferentes en espacio y tiempo.

`frente.py` se importa desde el analizador. Los cálculos geométricos requieren también SciPy. Para generar las comparaciones de marcadores y las tablas de ocupación, ejecutar las siguientes órdenes después de `flujo.py` con las salidas por defecto.

```bash
python -B comparar.py RUTA/D25 RUTA/D20 --figura Frente_D.png
python -B comparar.py RUTA/E20 RUTA/E20p --figura Frente_E.png
python -B ocupacion.py RUTA/D25 RUTA/D20 RUTA/D15 RUTA/E25 RUTA/E20 RUTA/E20p
```

La comprobación de ocupación usa las columnas vy y J de los archivos de estado. Las columnas del CSV `ocupacion.csv` corresponden a muestras de la última ventana con ajuste definido. Para otras corridas deben sustituirse las rutas y el nombre de la figura.
