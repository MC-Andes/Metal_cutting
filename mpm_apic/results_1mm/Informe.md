# Formación de viruta con masa física hasta 1 mm

**Se obtiene una viruta continua en el cálculo. La presión local, las fuerzas y el espesor aún requieren validación.** La referencia, la nueva discretización y los tres casos de Ck45 completaron 1 mm con 5760 partículas persistentes y 7,083 mg de masa física. Corregir la transmisión a través de la herramienta y reducir la celda de fondo bajó el máximo de compresión del caso de desarrollo un 44,9 %. También cambió la fuerza de corte un 30,7 %. Un contraste geométrico independiente detecta una discrepancia de volumen en la viruta. Por ello se conservan ambas versiones y se desaconseja calibrar la fricción con los picos actuales.

![Viruta simulada a 25 m/min, sin escalado de masa](VV25.png)

## 1. Evidencia de formación y renovación

En VV25, a 25 m/min y ataque de 10°, **464 partículas** cruzaron sucesivamente las cotas de 650 y 700 µm y permanecieron por encima de la segunda al final. Las 63 que completaron estos cruces en los últimos 100 µm procedían de X inicial ≥ 100 µm. Ninguna de esas 63 partió por debajo de la cota de corte. El desplazamiento tangencial acumulado máximo observado en un episodio próximo a la cara de ataque fue 442 µm. La altura de la cima fue 481 µm sobre la superficie original. Las seis bandas de la estela dieron un sesgo mediano de −0,04 µm respecto de la cota teórica con el estimador de centro superior más media separación.

En el último tramo de VV25, el caudal neto a 100 µm sobre la superficie inicial fue **98,4 % del nominal** en la banda móvil de 200 µm. En una banda de 150 µm fue 85,9 % y en una de 300 µm fue 98,4 %. La altura por sí sola sería insuficiente. Aquí se comprueba además de dónde llega el material y cómo se renueva. La definición de las secciones y la contabilidad del inventario se conservan con los resultados. Las oscilaciones de caudal pueden incluir almacenamiento temporal y cruces laterales.

| Corrida de 1 mm | Paso final | Tiempo físico | Defecto bruto final | Partículas con doble cruce | Caudal final a 700 µm |
|---|---:|---:|---:|---:|---:|
| R1000, referencia | 1 752 800 | 2,40 ms | −0,73 % | 519 | 104,7 % |
| VV25, nueva malla y contacto | 2 804 500 | 2,40 ms | −2,21 % | 464 | 98,4 % |
| V0123 | 2 337 100 | 2,00 ms | −2,32 % | 453 | 75,0 % |
| V0124 | 2 337 100 | 2,00 ms | −2,50 % | 480 | 100,0 % |
| V0125 | 2 337 100 | 2,00 ms | −2,13 % | 472 | 98,4 % |

Un grafo de vecinos con radio de 2,5 separaciones iniciales mantuvo las 5760 partículas de VV25 y de cada réplica experimental en una única componente en las 101 salidas. En R1000 hubo como máximo una partícula fuera de la componente principal. Este criterio de ocupación no verifica cohesión mecánica.

Los cinco ensayos conservan los identificadores por orden y coordenadas de referencia en 101 salidas cada 10 µm. El cálculo usa deformación plana y ancho de 1 mm. El acero tiene densidad 7870 kg/m³. Se mantienen la superficie libre, el filo redondeado y la base con velocidad nodal prescrita. No hay erosión, trayectoria de viruta prescrita, debilitamiento previo ni fractura. El umbral de contacto entre centro y útil es media separación inicial, 6,25 µm. Las imágenes muestran posiciones medidas en cada salida, sin interpolación de la separación.

## 2. Qué cambió en presión y contacto

La ley local es p = −K ln(J)/J, positiva en compresión. Se conservaron el modelo elástico logarítmico, la plasticidad Johnson–Cook, el tratamiento térmico y la separación de partículas de 12,5 µm. La celda pasó de 25 a 15,625 µm. En nodos donde el segmento entre dos centros atraviesa el útil real se forman grupos visibles sobre nodos coincidentes. Se mantienen los pesos y gradientes de las B-splines. La partición se aplica a masa, momento, fuerzas y temperatura.

![Ensayos a igual avance con presión local](Presion.png)

A 400 µm, la referencia registró 12,40 GPa. Con solo visibilidad fueron 10,36 GPa y refinando solo la malla, 10,07 GPa. Juntos se obtuvieron 6,87 GPa y con media celda de desfase, 6,69 GPa. Se comparan extremos muestreados con la misma regla, cada 100 pasos o al final de cada salida. La variante nueva registra además máximos de cada paso. El máximo de todos los pasos de VV25 fue 6,874 GPa. La referencia carece de ese segundo registro.

La celda intermedia de 21,875 µm con visibilidad alcanzó 10,57 GPa y un defecto de -2,27 %. A los 400 µm, en la banda de 50 a 150 µm sobre la pieza, el cociente mediano de área geométrica y constitutiva es 0,987 en esa celda, 0,999 con 25 µm y visibilidad, y 0,892 con 15,625 µm y visibilidad. Reducir la celda a separación fija reduce también el número de puntos por celda. Esta comparación no constituye un estudio de convergencia a razón fija.

A 1 mm, el percentil 99 de |p| en el frente, promediado en las once muestras finales, baja de 6,41 a 2,18 GPa. En el conjunto de observaciones del frente, la fracción con |p| > 5 GPa baja del 2,149 % al 0,045 %. El frente abarca ±150 µm en x respecto del avance y ±100 µm alrededor de y = 550 µm. El umbral de 5 GPa es descriptivo. El aumento de la pérdida energética y el cambio de fuerzas impiden usar la reducción de p como prueba de convergencia. En los últimos 100 µm la referencia da 250,7 y 73,7 N/mm de corte y avance, frente a 173,6 y 39,1 N/mm en VV25.

**Verificación del contacto.** En las instantáneas de referencia se observaron hasta 44 pares con transferencia escalar a través del útil. El máximo de respuesta acoplada por fila fue 3,96 %. En VV25 la partición bloqueó 23 817 601 incidencias de par por nodo a lo largo de los pasos y registró cero incidencias incompatibles residuales según el criterio geométrico. La visibilidad no es transitiva. El peso acumulado de pares visibles también separados fue 40 998, frente a 4967 de pares ocultos. Estas cantidades suman pesos de transferencia y no equivalen a porcentajes de fuerza. La comprobación por minimización independiente de distancia sobre cuerdas, los ensayos afines y las pruebas de contacto están en el código.

El control grueso VVvis agotó 12 000 barridos a 83,54 µm. Se conservaron los archivos fallidos. Había salido antes del primer estado binario. El reintento VVvis2 reprodujo byte por byte el historial común y los estados CSV 0 a 8. Un método directo resuelve el sistema reducido con candidatos de apertura, adherencia o deslizamiento y verifica en la malla las mismas restricciones de Coulomb. Se activó seis veces y llegó a 400 µm. En doce ensayos de comparación, el residuo máximo fue 2,15 × 10⁻¹⁶ m/s y la diferencia relativa de impulso frente a PGS quedó por debajo de 10⁻⁹. La prueba verifica admisibilidad, sin demostrar unicidad.

## 3. Contraste experimental

El [caso recuperado en el historial](https://github.com/MC-Andes/Metal_cutting/blob/6026aef4401f70af853ecb0b20a8e1ec3dfb852b/cases/cutting2d/mpm_ck45_current.json) es exploratorio. Los registros contienen la tarjeta de material y la referencia bibliográfica. Se reconstruyeron las tres réplicas a la velocidad publicada más próxima conservando 0,1 mm sin cortar. El artículo no ofrece un ensayo de Ck45 a 25 m/min. Los datos se adaptaron de [Klippel et al. (2024), tablas 2, 16 y 18](https://doi.org/10.1007/s00170-024-14597-2), bajo [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Se usa el radio medio de cada ensayo, corte en seco a 30 m/min, ataque 0° e incidencia 7°. Los autores normalizan a 1 mm de ancho. La simulación representa una pieza rectangular en lugar del tubo del ensayo.

| Ensayo · radio | Fc publicada | Fc calculada | Error | Ff publicada | Ff calculada | Error |
|---|---:|---:|---:|---:|---:|---:|
| V0123 · 43,1 µm | 262,5 ± 23,4 | 247,1 | −5,85 % | 152,9 ± 15,5 | 130,8 | −14,44 % |
| V0124 · 39,0 µm | 253,2 ± 26,7 | 230,6 | −8,91 % | 144,5 ± 16,8 | 117,4 | −18,74 % |
| V0125 · 38,4 µm | 258,1 ± 25,7 | 237,4 | −8,02 % | 147,2 ± 15,7 | 118,7 | −19,36 % |

Las fuerzas en N/mm son las integrales temporales de Fx y −Fy sobre el material divididas por la duración del tramo 900–1000 µm y por el ancho. El error es 100 × (MPM/experimento − 1). El símbolo ± indica la desviación estándar de cada ensayo. Las tres Fc quedan a menos de una desviación publicada y las tres Ff quedan por debajo de ese intervalo. Esas desviaciones describen la señal experimental y no son incertidumbres de la media ni tolerancias de aceptación.

![Contraste de fuerzas y ventanas](Fuerzas.png)

La duración del cálculo experimental simulado es 2 ms. El ensayo real recorrió 3440 mm y sus fuerzas se filtraron a 30 Hz. Esta ventana corta no acredita régimen estacionario. En V0123 la fuerza de avance pasa de 93,4 a 130,8 N/mm entre los dos últimos intervalos de 100 µm. La tarjeta de Jaspers corresponde a un AISI 1045 de otro lote. Se asumió μ = 0,35 y se entregó a la pieza el 90 % del trabajo de fricción. No se modelaron desgaste, filo recrecido ni conducción a la herramienta. En una sensibilidad de V0125 entre 500 y 600 µm, subir μ de 0,35 a 0,50 eleva Fc de 245,2 a 268,5 N/mm y Ff de 122,8 a 138,8 N/mm. No se reajustó μ para los tres ensayos.

![Caso experimental V0125, estado final](V0125.png)

**Espesor.** Solo V0125 publica una medición, 147,3 µm. Al dividir el área deformada ΣJ ΔX² por la longitud de la línea de centroides del tronco, se obtienen 222,5 µm, un exceso del 51,0 %. Se promedian once estados de 900 a 1000 µm en la banda de 50 a 250 µm sobre la superficie inicial. Variar los extremos de la banda da 220,8–226,8 µm. El artículo mide el área sobre la longitud desplegada de la viruta obtenida. Aquí se dispone de un tramo de la rama ascendente. La distancia al borde exterior calculada a 100 µm sobre la pieza al cierre es 173,2 µm. Es una medida geométrica distinta. La divergencia entre estimadores es una limitación del modelo.

## 4. Por qué la presión no está resuelta

![Presión local y vecindad en V0124](Pico.png)

La reanudación de V0124 a 300 µm reprodujo exactamente las salidas de 300, 310, 320 y 330 µm. En el paso 760 485, a 325,397 µm, se registraron **10,769 GPa** en un punto con J = 0,93969, a 1,43 µm del umbral de contacto y sin impulso activo. El centro más cercano estaba a 2,46 µm y tenía −6,21 GPa. Seis de los nueve vecinos presentaron presión de signo opuesto. El segundo máximo de la pieza era 3,72 GPa. Es un extremo espacialmente aislado compatible con oscilación numérica. Las fuerzas experimentales no miden directamente esa presión.

**Consistencia entre volumen y trayectoria.** Se formaron cuadrados de cuatro centros inicialmente vecinos por encima del plano de corte. Se comparó el jacobiano calculado por diferencias de sus posiciones actuales en el centro del cuadrado con la media de los cuatro J constitutivos. En el tronco de 50 a 250 µm sobre la superficie, la mediana del cociente al cierre fue 1,002 en R1000, 0,768 en VV25 y 0,767, 0,784 y 0,765 en V0123, V0124 y V0125. En VV25, 242 de 250 grupos difieren más del 5 %. Las cuadrículas auxiliares pueden plegarse o cruzar gradientes grandes. Este es un diagnóstico a separación finita y no una medición directa de pérdida de masa. Los J constitutivos permanecen positivos. El diagnóstico desaconseja interpretar los picos reducidos y el espesor como resultados convergidos.

**Controles descartados.** En 22 pilotos con inercia multiplicada por 625, la mezcla MLS completa elevó el pico a 20,3 GPa. Proyectar el 95 % de la respuesta volumétrica redujo el máximo a 2,7 GPa, pero J cayó a 0,793. Ambos cambios quedaron desactivados. Con masa física, h = ΔX = 12,5 µm en VF124, dos partículas se separaron y el cálculo salió de la malla. Al ampliar únicamente la región de fondo desde el estado de 300 µm se reprodujo el prefijo disponible. El ensayo llegó a 400 µm con un déficit del 5,71 % y velocidades de hasta 13,1 m/s en las instantáneas. El valor de 6,95 GPa de ese control se descarta como evidencia de mejora.

## 5. Verificación y decisión

En los cinco recorridos completos, el residuo relativo de cantidad de movimiento fue menor que 2,14 × 10⁻¹³. La penetración numérica registrada fue inferior a 1,36 × 10⁻¹² µm y el indicador de velocidad de contacto no superó 10⁻⁹ m/s. Se reconstruyeron presión, calor y energía elástica a partir de las instantáneas. La discrepancia máxima de presión respecto de −K ln(J)/J fue inferior a 0,82 Pa. La variación del volumen total integrado con J fue menor del 0,071 %. El error de cierre de la contabilidad energética, incluidas las pérdidas, quedó por debajo de 8 × 10⁻¹¹ J.

**Advertencia de arranque.** El defecto bruto excedió el 5 % de la energía de entrada en algunas muestras iniciales. La última superación registrada ocurrió a 0,63 µm en R1000, 4,42 µm en VV25 y como máximo a 2,66 µm en los ensayos de Klippel. Se aplicó el umbral de referencia de 5 % más 10⁻¹² J como diagnóstico, sin excluir los datos iniciales. Por tanto, aunque el defecto final es menor del 5 %, no se acredita cumplimiento durante toda la trayectoria. Con ataque de 0° una longitud inicial de cara plana entra en contacto desde el arranque.

La referencia R1000 continúa desde 600 µm tras verificar SHA-256 e igualdad binaria y de las partículas exportadas. La nueva malla y la nueva ley de transferencia modifican la historia desde la entrada, por lo que sus corridas comienzan en cero. Los archivos de ejecución y los identificadores Slurm permiten distinguir cada versión. La rama de GitHub conserva la ruta Q4 anterior y añade el solver explícito independiente.

**Decisión científica.** La evidencia apoya formación y alimentación sostenida de viruta en el modelo. El contacto geométrico mejoró y se corrigió el estancamiento observado del solucionador. Quedan abiertos el sesgo del volumen reconstruido, las oscilaciones de presión y la subestimación de la fuerza de avance. La próxima prueba debe mantener fija la razón entre tamaño de celda y separación de partículas mientras se refinan ambas, medir la compatibilidad entre el gradiente de velocidad y el transporte de posiciones, y contrastar simultáneamente energía, presión, fuerzas y espesor antes de ajustar el material.


## Versiones de cálculo

La referencia R1000 es la continuación del solver histórico APIC desde un binario a 600 µm. El código de producción para VV25 y V0123–V0125 corresponde al commit `b456bce`, también usado por los controles VVphase, VVgrid y VVmu. La alternativa por conjuntos activos de VVvis2 y VVmid corresponde a `fba219a`. En el manifiesto ejecutable se denomina VVvis al control reparado. El nombre VF124x corresponde a una prueba descartada que se reanudó ampliando el fondo. Los archivos de estado y las rutas del clúster se mantienen fuera del repositorio. La [tabla de controles](control400.csv) usa un horizonte común. En [las ventanas](ventanas.csv) cada fila resume los 100 µm anteriores al avance indicado. La presión pmax corresponde a muestras, y pHighAll al máximo acumulado en cada paso si existe.
