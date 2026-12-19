# Volumen, presión y formación de viruta a 1 mm

**Las tres réplicas con masa física forman una viruta que se renueva. Persiste una discrepancia local de volumen y la presión sigue siendo sensible al contacto.** Al repetir el caso de radio 39 µm, el error absoluto relativo de área en el interior del tronco pasó del 26,1 % al 7,2 %. La fuerza de corte quedó un 11,7 % por encima del ensayo y la de avance un 14,8 % por debajo. Esta revisión sirve para investigar el corte. Todavía no permite predecir con confianza fuerzas, espesor o tensiones locales.

![Viruta en W0124 con radio de 39 µm y avance de 1 mm](W0124.png)

## 1. Qué se midió en la viruta

Cada punto de las imágenes conserva su identidad material. En Hypatia se integraron con masa física las tres geometrías W0123, W0124 y W0125 hasta 1 mm, equivalente a 2 ms a 30 m/min. W25 es el caso de desarrollo de 25 m/min, ataque de 10° y radio de 25 µm. Dura 2,4 ms. Cada uno conserva 5760 partículas de separación inicial 12,5 µm, con 7,083 mg en total. No se empleó erosión, eliminación de puntos ni una línea de corte predefinida.

| Caso | Cima µm | Doble cruce | Últimos 100 µm | Cerca del ataque µm | Flujo a 700 µm % | Estela µm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W25 | 541,6 | 499 | 62 | 351,9 | 96,9 | −12,32 |
| W0123 | 448,2 | 420 | 42 | 319,6 | 65,6 | −1,52 |
| W0124 | 457,0 | 421 | 45 | 321,2 | 70,3 | −5,95 |
| W0125 | 459,5 | 427 | 46 | 341,2 | 71,9 | −2,08 |

La cima se mide sobre la superficie inicial. El doble cruce cuenta las mismas etiquetas que pasan por 650 y 700 µm en orden y terminan por encima de la segunda cota. La columna siguiente restringe el recuento a quienes completaron el recorrido en los últimos 100 µm. Cerca del ataque se informa el máximo desplazamiento tangencial relativo observado durante un episodio. El flujo neto se compara con el barrido nominal en la última ventana y la estela indica el sesgo mediano de la superficie reconstruida respecto de y = 500 µm. Son medidas discretas que dependen del ancho de control y de la resolución. El vídeo muestra el incremento de masa sobre cada altura en todo el dominio. La tabla restringe el cruce a la ventana móvil de ancho 2 veces el espesor sin cortar.

En las tres réplicas, las 42, 45 y 46 etiquetas que completaron los cruces al final procedían de X inicial ≥ 100 µm y ninguna de ellas partió bajo el plano de corte. En los 101 estados de cada réplica ninguna etiqueta quedó fuera de la componente principal usando enlaces de 2,5 ΔX. La fracción conectada a la entrada con un radio entre vecinos de 1,5 ΔX fue uno al final. Esto respalda una rama material continua y renovada a esta resolución. El desplazamiento de la superficie sigue siendo relevante. En W0124 una banda de la estela se aparta 16,5 µm de la cota ideal. La conectividad geométrica tampoco demuestra una ley de fractura.

![Caso de desarrollo W25 con ataque de 10°](W25.png)

## 2. Compatibilidad volumétrica

Se descartaron dos esquemas que redistribuían volumen a posición fija. En uno de los 19 pilotos, Xa20, la discrepancia máxima respecto al determinante transportado llegó al 57,1 %. Los pilotos se ejecutaron con S = 25, que multiplica la inercia por 625, y quedan excluidos del contraste físico. En las nueve corridas principales S = 1. La nueva malla y la variable interna requieren arrancar desde la geometría inicial. Los estados históricos se conservaron para comparación y las pruebas locales continuaron desde estados compatibles.

En W el determinante J sigue la cinemática. Con L = ln J la energía volumétrica de referencia es K [(L + η)² + Hη²]/2 y la presión de Cauchy es −K(L + η)/J. El modo numérico η se actualiza a geometría fija con el operador de paso alto de los mismos pesos de transferencia que usa el movimiento. Su suma se conserva con volúmenes de referencia iguales. Entra en fuerzas, presión y energía. Elegí M = 5, orden 2 y H = 1 sin ajustar las fuerzas al artículo. La respuesta uniforme conserva K. Para un modo no uniforme totalmente relajado a soporte fijo la rigidez baja a K/2. Por eso una presión menor puede coexistir con un determinante más alejado de la unidad.

![Diagnóstico del área de grupos de cuatro centros a 1 mm](Volumen.png)

Cada grupo une para el diagnóstico cuatro centros inicialmente vecinos y del lado superior del corte. Dividimos su área firmada por ΔX² multiplicado por la media de J. La tabla incluye todos los grupos cuyo centro queda entre 50 y 250 µm sobre la superficie inicial. L1 suma los errores absolutos de área y los divide por el área constitutiva total de la misma selección. La última columna exige además que los cuatro centros estén dentro de la franja.

| Caso | Grupos | Mediana | Fuera de ±5 % | Área ≤ 0 % | L1 % | L1 interior % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| V0123 | 255 | 0,767 | 89,4 | 2,7 | 345,9 | 30,7 |
| W0123 | 257 | 0,971 | 66,1 | 0,4 | 511,7 | 11,3 |
| V0124 | 253 | 0,784 | 92,1 | 1,6 | 205,2 | 26,1 |
| Xc0 | 263 | 0,994 | 51,3 | 1,1 | 667,1 | 10,5 |
| W0124 | 268 | 0,989 | 36,9 | 0,7 | 518,8 | 7,2 |
| Wsoft | 269 | 0,984 | 51,3 | 0,4 | 393,7 | 9,1 |
| V0125 | 252 | 0,765 | 87,3 | 1,6 | 231,4 | 28,5 |
| W0125 | 263 | 0,982 | 35,0 | 0,8 | 529,5 | 5,9 |

**Qué explica los errores extremos.** En W0123, las etiquetas 4920, 4921, 5041 y 5040 partían cerca de la entrada. Al final una quedó en la estela a y = 493 µm y otras dos llegaron a y ≈ 900 µm. Una arista del diagnóstico pasó de 12,5 a 899 µm. Ese grupo aporta el 70,6 % del error absoluto del conjunto. El modelo de puntos carece de aristas que mantengan esos vecinos unidos. Esa área incluye vacío y su inversión tampoco equivale a J negativo. La estimación interior evita puentes de este tipo, aunque selecciona una zona menos afectada por la separación. Se entregan ambas medidas.

En el caso de radio 39 µm, la mayor parte de la mejora interior procede de cambiar la malla. El error L1 pasó del 26,1 % en V0124 al 10,5 % en Xc0 y al 7,2 % en W0124. La mediana interior se acerca más a la unidad en Xc0, mientras que el error absoluto medio ponderado es menor en W0124. En las tres réplicas W, entre el 32,6 % y el 65,3 % de los grupos interiores todavía se apartan más del 5 %. No hubo áreas interiores no positivas en esas tres selecciones finales. El control desplazado Wphase muestra por qué importa la duración. Su error interior subió del 3,5 % al 16,0 % entre 400 y 600 µm.

## 3. Presión y contacto

V designa el cálculo anterior con h = 15,625 µm. Xc0 cambia la malla a 25 µm manteniendo la separación inicial y la ley local. W0124 añade la relajación sobre esa misma malla. Comparar W0124 directamente con V0124 combina ambos efectos. Wsoft reduce H a 0,5. La compresión tiene signo positivo. Los extremos se acumulan en cada paso. La columna local evalúa −K ln(J)/J en la trayectoria ya calculada, por lo que no equivale a repetir el cálculo con la ley local.

| Caso | Mín. GPa | Máx. GPa | Máx. local GPa | Salto RMS GPa | Signo opuesto % | Frente >5 GPa % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| V0123 | −9,14 | 9,04 | 9,04 | 1,76 | 15,08 | 0,36 |
| W0123 | −5,27 | 6,08 | 11,22 | 1,28 | 9,11 | 0,04 |
| V0124 | −7,35 | 10,77 | 10,77 | 1,53 | 13,10 | 0,14 |
| Xc0 | −8,66 | 8,47 | 8,47 | 2,21 | 19,49 | 1,04 |
| W0124 | −7,20 | 6,22 | 11,15 | 1,32 | 9,64 | 0,07 |
| Wsoft | −4,76 | 6,42 | 17,48 | 1,10 | 6,56 | 0,02 |
| V0125 | −6,59 | 9,32 | 9,32 | 1,61 | 15,06 | 0,10 |
| W0125 | −5,81 | 6,56 | 11,99 | 1,25 | 9,03 | 0,02 |
| VV25 | −4,90 | 6,87 | 6,87 | 1,10 | 6,80 | 0,04 |
| W25 | −5,81 | 6,45 | 11,53 | 1,33 | 9,82 | 0,05 |

El salto RMS usa diferencias de presión entre centros visibles separados como máximo 18,75 µm en una caja de 300 × 200 µm centrada en el frente, y = 550 µm. Se contabilizan pares de signo opuesto con salto superior a 2 GPa y la fracción de centros con |p| superior a 5 GPa en la caja. Se muestrea cada 10 µm. Los saltos pueden incluir gradientes físicos. Las presiones hidrostáticas de las partículas y las tracciones de contacto son magnitudes diferentes.

En W0124, frente a Xc0, el máximo compresivo bajó de 8,47 a 6,22 GPa y el salto espacial cayó un 40,2 %. Sin embargo, en las mismas posiciones de W0124 la ley local daría un máximo de 11,15 GPa y un salto de 2,56 GPa. Con Wsoft ese máximo local crece a 17,48 GPa. Parte de la reducción proviene de flexibilizar la respuesta volumétrica. En el caso de desarrollo W25, el salto aumentó respecto de VV25. La mejora depende de la geometría.

![Presión cerca del filo y detalle temporal en la repetición](Presion.png)

**Variación temporal en MPa.** Se reprodujeron seis trayectorias de 300 a 330 µm. Las cuatro instantáneas por caso coincidieron byte por byte con sus originales. Se muestrea el paso más próximo cada 0,02 µm. Para cada etiqueta en la caja se resta a la presión central la media de sus dos vecinas temporales a ±b. Se incluyen el valor cuadrático medio y el máximo absoluto. La figura superior solo abarca este intervalo.

| Caso | RMS ±0,1 µm | Máx. ±0,1 µm | RMS ±1 µm | Máx. ±1 µm |
| --- | ---: | ---: | ---: | ---: |
| V0124 | 2,35 | 315,63 | 35,32 | 837,34 |
| Xc0 | 9,84 | 922,65 | 60,96 | 1457,04 |
| W0124 | 8,79 | 772,21 | 51,50 | 1287,39 |
| Wsoft | 6,53 | 612,41 | 43,32 | 885,59 |
| Wdt | 3,68 | 364,74 | 29,90 | 796,83 |
| Wphase | 8,97 | 1272,38 | 48,29 | 1480,16 |

El control Wdt con la mitad del paso reduce el detalle a ±0,1 µm de 8,79 a 3,68 MPa. En la malla sin relajación Xc0 vale 9,84 MPa y en la anterior V0124 vale 2,35 MPa. La estabilización mejora la comparación a malla fija. El cambio completo deja más variación rápida que V0124 y los máximos instantáneos siguen siendo relevantes.

**Pruebas aisladas de contacto.** Se hicieron 19 pruebas desde el mismo estado de W0124 a 300 µm. Pbase reprodujo exactamente la traza y el estado del pico. Al suprimir la separación de nodos en Poff el detalle a ±0,1 µm bajó a 0,42 MPa, pero se permiten transferencias a través de la herramienta. Esta prueba apunta a la partición del soporte como fuente de fluctuaciones. Usar solo el barrido angular izquierdo redujo el detalle a 6,76 MPa a costa de elevar el máximo de 4,63 a 5,06 GPa en ese tramo. Aumentar diez veces la movilidad y añadir una rama de Maxwell tampoco mejoraron simultáneamente las dos medidas.

El reparto continuo entre planos tangentes reprodujo campos afines en 60 posiciones de malla, pero falló en el corte. Se interrumpió exclusivamente el control adicional Fcont tras registrar un defecto del −75,3 % a 30 µm. Al añadir las derivadas de los pesos en las ramas cortas, el mejor defecto siguió en −23,3 % con un cuarto del paso. Los porcentajes de estas ramas usan el trabajo del intervalo de 30 µm y pueden superar el 100 % al liberar energía que ya estaba almacenada. Se descartaron estos cambios.

## 4. Contraste con el experimento

Se usaron las filas V0123, V0124 y V0125 de [Klippel et al., tabla 18 y ecuación 2](https://link.springer.com/article/10.1007/s00170-024-14597-2). Corte seco de Ck45 a 30 m/min, 100 µm de espesor inicial, ataque de 0°, alivio de 7° y radio medio de cada filo. Las fuerzas se normalizan a 1 mm de ancho. Se mantuvo el modelo Johnson–Cook de AISI 1045 de otro lote, μ = 0,35 y las hipótesis térmicas del repositorio. La simulación usa 90 % del trabajo plástico como calor y entrega el 90 % del trabajo de fricción a la pieza.

| Caso | R µm | Fc exp. | Fc MPM | Error % | Ff exp. | Ff MPM | Error % | Espesor MPM µm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W0123 | 43,1 | 262,5 | 277,7 | 5,8 | 152,9 | 119,4 | −21,9 | 226,7 |
| W0124 | 39,0 | 253,2 | 282,7 | 11,7 | 144,5 | 123,1 | −14,8 | 232,9 |
| W0125 | 38,4 | 258,1 | 264,0 | 2,3 | 147,2 | 106,8 | −27,5 | 236,4 |

Las fuerzas en N/mm son medias ponderadas por tiempo de Fx y −Fy entre 900 y 1000 µm. Las barras experimentales representan las desviaciones estándar publicadas. Son referencias de dispersión, sin imponer un umbral de aceptación. Los ensayos recorren 3440 mm. Entre las ventanas 800–900 y 900–1000 µm, Fc de W0124 pasó de 306,1 a 282,7 N/mm y Ff de W0125 pasó de 125,5 a 106,8 N/mm. No se ha establecido estacionariedad.

![Fuerzas por ancho y contraste de espesor](Ensayos.png)

Solo V0125 tiene espesor publicado. El artículo divide el área longitudinal de la viruta por su longitud desplegada. En el cálculo se aproxima el espesor del tronco dividiendo la suma de J ΔX² en la franja de 50 a 250 µm por la longitud de la línea de centroides de cuatro bandas. Se promedian 11 estados de 900 a 1000 µm. Se obtienen **236,4 µm frente a 147,3 µm**, un exceso del 60,5 %. La estimación anterior fue 222,5 µm. Cambiar los límites del tramo en W0125 da de 231,2 a 238,7 µm. Esta sensibilidad no explica la diferencia con el ensayo. Se comparan porciones y duraciones distintas.

![W0125, único ensayo de la terna con espesor publicado](W0125.png)

## 5. Verificación y decisión

**Comparación a 400 µm.** Las fuerzas en N/mm se promedian de 300 a 400 µm. El diagnóstico geométrico usa la franja de 50 a 150 µm. Wphase desplaza horizontalmente la malla media celda. Wref emplea 9000 puntos con h = 20 µm, ΔX = 10 µm, igual masa total y radio entre pares de 15 µm. Wdt divide por dos el paso de W0124. Son pruebas de sensibilidad con horizontes acotados.

| Caso | Fc | Ff | Máx. GPa | Salto GPa | Mediana | Fuera ±5 % | Defecto % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| V0124 | 257,0 | 136,5 | 10,77 | 1,48 | 0,927 | 73,5 | −2,51 |
| Xc0 | 283,4 | 135,3 | 7,95 | 1,91 | 0,997 | 25,0 | −1,99 |
| W0124 | 290,7 | 143,0 | 5,52 | 1,28 | 1,000 | 22,0 | −2,60 |
| Wphase | 281,0 | 140,6 | 6,19 | 1,27 | 0,995 | 25,8 | −2,69 |
| Wdt | 290,7 | 139,5 | 6,59 | 1,27 | 0,999 | 22,8 | −3,11 |
| Wref | 278,7 | 134,7 | 7,26 | 1,19 | 0,999 | 19,7 | −2,10 |
| Wsoft | 288,8 | 128,5 | 4,76 | 0,99 | 0,999 | 24,4 | −3,00 |

A igualdad de avance, el máximo compresivo pasó de 5,52 GPa en W0124 a 6,59 GPa con medio paso y 7,26 GPa al refinar. La presión extrema no muestra convergencia. Los errores de área interiores de Wdt y Wref a 400 µm fueron 3,5 % y 2,9 %. Esos resultados tempranos no se extrapolan a 1 mm.

**Energía y contacto.** El defecto es la diferencia entre energía contabilizada y trabajo externo, dividida por ese trabajo. La disipación volumétrica ya forma parte del defecto bruto. Las muestras que superaron el 5 % en valor absoluto se mantienen en la tabla. Los directos son llamadas a la solución por conjuntos activos cuando la iteración de Coulomb no alcanzó el criterio en 12 000 barridos. Se mantuvo la tolerancia de 10⁻⁹ m/s.

| Caso | Avance µm | Pasos | Defecto % | Últimos 100 µm % | Pérdida vol. % | Muestras >5 % | Última >5 % µm | Directos |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W25 | 1000 | 1752800 | −3,02 | −3,14 | 1,06 | 1 | 0,62757 | 447 |
| W0123 | 1000 | 1460700 | −3,21 | −2,29 | 0,91 | 1 | 0,00068 | 194 |
| W0124 | 1000 | 1460700 | −2,50 | −2,91 | 0,94 | 1 | 0,00068 | 3 |
| W0125 | 1000 | 1460700 | −2,65 | −3,63 | 0,86 | 1 | 0,00068 | 0 |
| Xc0 | 1000 | 1460700 | −1,81 | −2,11 | 0,00 | 1 | 0,00068 | 0 |
| Wsoft | 1000 | 1460700 | −3,29 | −2,60 | 1,45 | 1 | 0,00068 | 0 |
| Wphase | 600 | 876420 | −2,86 | −3,06 | 0,97 | 1 | 0,00068 | 0 |
| Wdt | 400 | 1168520 | −3,11 | −3,85 | 0,78 | 2 | 0,03423 | 0 |
| Wref | 400 | 730320 | −2,10 | −2,77 | 0,71 | 1 | 0,00055 | 0 |

En las nueve corridas se verificó por separado la identidad material, J positivo en las muestras, el calor, el trabajo y la presión reconstruida. La diferencia máxima de presión al releer los estados fue inferior a 0,82 Pa. La variación integral de volumen respecto del inicial no llegó al 0,08 %. El error relativo de momento fue inferior a 1,8 × 10⁻¹³ y el cierre contable a 2 × 10⁻¹¹ J. El cierre incluye las pérdidas de transferencia. El defecto físico bruto se evalúa por separado y superó el 5 % durante el arranque. La máxima penetración numérica registrada fue menor de 1,5 × 10⁻¹² µm. Se verificó la tolerancia de contacto y el registro de pares incompatibles que compartieron nodo dio cero. Persisten divisiones adicionales entre vecinos que sí podían verse.

Se contrastó el operador volumétrico con una matriz densa en 18 configuraciones. Se verificaron constantes, simetría, disipación, tensión conjugada y conservación exacta de J durante la relajación. La mayor diferencia del operador fue 3,91 × 10⁻¹⁸ o menor. El máximo error de la derivada de energía normalizado por K fue inferior a 5,6 × 10⁻¹⁴. La comprobación del algoritmo no valida por sí sola el modelo de material.

**Decisión científica.** Se conserva la revisión como caso de investigación. Para discriminar las causas del error de espesor conviene prolongar los controles de refinamiento y paso reducido hasta la misma ventana de medida y contrastar el área con un contorno reconstruido sin puentes sobre la estela. En el contacto queda por controlar el cambio de agrupación sin disipación excesiva. El pico isotrópico, el empuje y el espesor desaconsejan ajustar la fricción usando únicamente la fuerza de corte.

La versión que generó las trayectorias W está en [5b502b6](https://github.com/MC-Andes/Metal_cutting/tree/5b502b638fbf7823a2a1f8e4dfc5d1e4afd78561/mpm_apic). La comparación previa se conserva en [70597d6](https://github.com/MC-Andes/Metal_cutting/tree/70597d6/mpm_apic/results_1mm). Los registros de Slurm, las medidas por caso y los archivos de verificación distinguen los cálculos completos de los controles cortos. Los tiempos de cálculo de las tres réplicas estuvieron entre 99 y 105 minutos por caso en un núcleo.


### Archivos de reproducción

La [formulación y guía de ejecución](../Volumen.md) describe las entradas y las [pruebas sobre el estado de 300 µm](../checks/probes/README.md). Se incluyen [fuerzas y espesor](experimental.csv), [balances](balances.csv), [transporte de material](flujo.csv), [saltos de presión](jumps.csv), [variación temporal](temporal.csv), [detalle de las ramas descartadas](ramas.csv), [grupos del tronco](geometria.csv), [subconjunto interior](interior.csv) y [etiquetas de mayor discrepancia](outliers.csv).
