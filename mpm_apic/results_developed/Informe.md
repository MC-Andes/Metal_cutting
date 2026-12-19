# Desarrollo de la viruta y salida de la herramienta a 3,2 mm

**En las tres simulaciones la viruta crece, se curva hacia delante y termina doblada sobre el borde de la pieza.** El filo deja de transmitir fuerza tras unos 2,95 mm de avance. La viruta sigue conectada al material a la resolución de las partículas. La formulación no incluye fractura y estos resultados no demuestran desprendimiento.

![L0124, vista lateral al alcanzar el extremo nominal de la pieza](L0124.png)

## 1. Recorrido y formación de viruta

Se repitieron las geometrías de los ensayos V0123, V0124 y V0125 en Hypatia. Los radios del filo son 43,1, 39,0 y 38,4 µm. El avance de 3,2 mm dura 6,4 ms a 30 m/min. La pieza inicial mide 2,5 × 0,6 mm, con 1 mm de ancho. Se utilizaron 9600 partículas, 11,805 mg de masa física, h = 25 µm y ΔX = 12,5 µm. Cada trayectoria larga consta de 4 674 240 pasos y 321 estados gráficos. Se mantuvo el modelo volumétrico de W, el juego de material de referencia y μ = 0,35 para aislar el cambio de longitud.

| Caso | Cima sobre la superficie (µm) | Avance al máximo (mm) | Último contacto (mm) | Presión máxima (GPa) | Defecto energético final (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| L0123 | 861,3 | 2,09 | 2,942 | 8,03 | −2,50 |
| L0124 | 861,1 | 2,12 | 2,949 | 8,60 | −2,86 |
| L0125 | 858,0 | 2,13 | 2,968 | 7,69 | −2,66 |

La altura se mide sobre la superficie inicial y se muestrea cada 10 µm de avance. El último contacto corresponde al último paso con impulso normal positivo. En el tramo final los tres casos tienen fuerza nula. En los 321 estados, la nube permanece en una sola componente al enlazar centros separados hasta 2,5 ΔX. Se conservaron todas las etiquetas. El GIF reconstruye la superficie con la densidad de los puntos y puede suavizar huecos subpartícula. La cámara es lateral fija. Los tonos representan iluminación ilustrativa.

Entre 1,9 y 2,0 mm de avance quedan al menos 0,5 mm de pieza por delante. La tabla expresa las fuerzas medias en N/mm. El flujo se calcula por el cambio neto de masa sobre y = 700 µm, dividido por la masa nominal barrida en 100 µm. Puede variar al acumularse material o al doblarse la viruta.

| Caso | Fc | Ff | Espesor (µm) | Flujo neto (%) | Cima (µm) |
| --- | ---: | ---: | ---: | ---: | ---: |
| L0123 | 251,7 | 118,7 | 243,5 | 90,6 | 846,2 |
| L0124 | 268,0 | 129,0 | 223,4 | 82,8 | 838,6 |
| L0125 | 265,2 | 116,4 | 246,3 | 78,1 | 841,8 |

En L0124, la cima pasa de 470 µm a 1 mm de avance a 839 µm a 2 mm. El flujo neto pasa del 98,4 % al 82,8 % en esas ventanas. Al llegar el filo a 2,5 mm, el flujo sobre esa altura se hace negativo porque el material vuelve a cruzar la sección hacia abajo. El tramo de salida no representa corte estacionario.

## 2. Presión y sensibilidad al contacto

Las comparaciones de esta sección usan la pieza de 1,5 mm y masa física de 7,083 mg. E conserva la trayectoria original W hasta 1 mm. U combina la mitad del paso de tiempo con un barrido angular fijo en el agrupamiento de centros visibles. Udt cambia solo el paso. Ushift desplaza la malla de W0124 media celda y Uphase hace lo mismo para U0124. Las pruebas cortas T y las repeticiones Z se mantienen separadas de las trayectorias completas.

| Caso | Detalle RMS (MPa) | Máx. detalle (MPa) | Salto RMS (GPa) | Pico (GPa) | Fc | Ff |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| E0123 | 8,25 | 826,7 | 1,32 | 6,08 | 277,7 | 119,4 |
| U0123 | 5,87 | 527,6 | 1,36 | 6,24 | 256,1 | 129,7 |
| E0124 | 8,46 | 955,2 | 1,65 | 6,22 | 282,7 | 123,1 |
| Udt | 8,58 | 1316,0 | 1,68 | 6,59 | 282,9 | 116,7 |
| U0124 | 3,82 | 484,2 | 1,36 | 7,05 | 263,6 | 107,1 |
| Ushift | 6,56 | 558,7 | 1,08 | 6,19 | 253,9 | 135,9 |
| Uphase | 7,42 | 1382,2 | 1,30 | 8,43 | 260,3 | 114,1 |
| E0125 | 3,81 | 561,6 | 1,12 | 6,56 | 264,0 | 106,8 |
| U0125 | 4,50 | 424,9 | 1,42 | 7,70 | 256,5 | 104,3 |

El detalle temporal sigue a cada centro entre 900 y 930 µm y resta de la presión central la media de sus valores a ±0,1 µm. Las trayectorias originales se reprodujeron en Z a partir de estados guardados. El salto espacial compara pares visibles en la zona del filo entre 900 y 1000 µm. El pico es el máximo de compresión en todos los pasos hasta 1 mm. No se aplicó suavizado gráfico a estas medidas.

* Para el radio de 39 µm, el detalle RMS bajó de 8,46 a 3,82 MPa. Usar solo medio paso dio 8,58 MPa en esa misma ventana. Con radio de 38,4 µm el detalle aumentó de 3,81 a 4,50 MPa. Los picos de compresión de U crecieron en los tres radios.
* Desplazar la malla en el caso de 39 µm cambia Fc en 28,8 N/mm con la regla original y en 3,3 N/mm con U. Sin embargo, el detalle de U cambia de 3,82 a 7,42 MPa y el pico sube de 7,05 a 8,43 GPa. La menor sensibilidad de la fuerza no se extiende a la presión local.
* En las nueve ramas de 300 a 330 µm, el amortiguamiento volumétrico por sí solo redujo el detalle de 8,79 a 8,70 MPa. Con el barrido fijo y amortiguamiento intermedio se alcanzaron 6,56 MPa, pero el pico de presión subió de 4,63 a 5,06 GPa. Se descartó incorporar ese amortiguamiento a los cálculos largos.

## 3. Validación experimental y espesor

Se usaron las [tablas 9 y 18 de Klippel et al. (2024)](https://link.springer.com/article/10.1007/s00170-024-14597-2). Condiciones de corte seco de Ck45 con espesor inicial de 100 µm, ataque de 0° y alivio de 7°. Las referencias Fc y Ff en N/mm son 262,5 y 152,9 para V0123, 253,2 y 144,5 para V0124 y 258,1 y 147,2 para V0125. El ensayo recorre 3440 mm. Para mantener la comparación histórica se usan aquí 900 a 1000 µm. El signo del error corresponde al cálculo menos el experimento.

| Caso | Fc | Error Fc (%) | Ff | Error Ff (%) | Área / longitud (µm) | Ancho transversal (µm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| E0123 | 277,7 | 5,8 | 119,4 | −21,9 | 226,7 | 204,4 |
| E0124 | 282,7 | 11,7 | 123,1 | −14,8 | 232,9 | 216,8 |
| E0125 | 264,0 | 2,3 | 106,8 | −27,5 | 236,4 | 217,1 |
| L0123 | 283,0 | 7,8 | 104,0 | −32,0 | 226,6 | 215,5 |
| L0124 | 265,5 | 4,9 | 93,5 | −35,3 | 229,8 | 215,7 |
| L0125 | 267,0 | 3,5 | 121,7 | −17,3 | 232,4 | 214,0 |
| U0123 | 256,1 | −2,4 | 129,7 | −15,2 | 229,5 | 205,1 |
| U0124 | 263,6 | 4,1 | 107,1 | −25,9 | 231,0 | 212,2 |
| U0125 | 256,5 | −0,6 | 104,3 | −29,2 | 228,0 | 208,9 |
| Hmu | 227,5 | −11,9 | 111,3 | −24,4 | 203,9 | 184,0 |
| Hshear | 219,0 | −15,1 | 104,7 | −28,9 | 198,3 | 179,7 |
| K0123 | 272,9 | 4,0 | 105,0 | −31,3 | 257,5 | 249,0 |
| K0124 | 262,9 | 3,8 | 106,4 | −26,4 | 254,0 | 248,9 |
| K0125 | 293,8 | 13,8 | 119,4 | −18,9 | 255,1 | 251,9 |

Solo V0125 tiene espesor publicado, **147,3 µm**. La primera estimación divide la suma de J ΔX² por la longitud de la línea de centroides del tronco entre 50 y 250 µm sobre la pieza. La segunda mide el ancho en cuatro secciones normales a la dirección local, con una corrección de un espaciado por los extremos, sin usar J. Se promedian 11 estados. Ninguna de las dos reproduce exactamente la medición experimental sobre una viruta extraída.

* El espesor por área de E0125 fue 236,4 µm. En L0125 fue 232,4 µm a 1 mm y 246,3 µm a 2 mm. La diferencia persiste antes de la salida incluso con mayor longitud disponible.
* En Hmu se redujo μ a 0,20 como prueba. En Hshear se mantuvo μ = 0,35 y se limitó la tracción por la resistencia de corte estimada con una longitud tributaria ΔX. Hshear redujo el error de espesor del +60,5 % al +34,6 %, pero sus errores de Fc y Ff fueron −15,1 % y −28,9 %. Por ese deterioro de las fuerzas se mantuvo como prueba de sensibilidad.
* K usa el ajuste de endurecimiento y tasa del lote del artículo. Los ensayos de tracción solo cubren de 0,002 a 0,15 s⁻¹ y dejan indeterminado el exponente térmico. Extrapolar ese ajuste al corte aumentó el espesor de V0125 a 255,1 µm. Las demás series usan el acero AISI 1045 de otro lote como aproximación.

## 4. Verificación numérica y trazabilidad

El cálculo corto continuó desde 1 mm hasta 1,7 mm y luego hasta 2,1 mm con espacio libre bajo el voladizo. El reinicio de control entre 900 y 1000 µm reprodujo el estado binario original. El control entre 1,6 y 1,7 mm también coincidió. El aumento de la longitud inicial a 2,5 mm exigió arrancar D con una pieza nueva.

Las tres ejecuciones D originales se detuvieron al exceder el dominio numérico inferior entre 2,57 y 2,59 mm. L recuperó el estado de 2,3 mm y amplió la zona libre bajo el extremo de la pieza, preservando el apoyo en su base. Se comprobaron **85 instantáneas coincidentes byte por byte** en la zona de solape. Para reproducir la secuencia sin el desbordamiento, el manifiesto actual termina D a 2,3 mm y L continúa hasta 3,2 mm. El registro de Slurm conserva las tres detenciones originales.

Se verificaron 36 configuraciones de contacto, 18 del operador volumétrico, los balances de trabajo y calor, y la presión reconstruida desde los CSV. En L el residuo de contacto permaneció por debajo de 10⁻⁹ m/s, la penetración numérica no superó 1,7 × 10⁻¹² µm y no se registraron pares incompatibles compartiendo nodo. La pérdida del operador volumétrico fue aproximadamente el 1 % del trabajo y se mantiene dentro del defecto bruto. En cada trayectoria larga, el valor absoluto del defecto energético acumulado superó el 5 % del trabajo externo en una sola muestra al inicio del corte. Sin trabajo externo en la última ventana se omite la razón incremental y se conserva el defecto en julios.

**Conclusión.** La formulación reproduce la formación y la flexión de una viruta continua. Aún no queda validada la predicción de la presión local, la fuerza de avance ni el espesor. Para decidir sobre una nueva ley de contacto hacen falta mediciones independientes de longitud de contacto y deslizamiento, así como una comprobación conjunta de presión y fuerza con más de una fase de malla.

### Datos y ejecución

La [guía de reproducción](../Desarrollo.md) describe las entradas y la generación del GIF. Se entregan la [comparación experimental](controles.csv), las [ventanas de medida](ventanas.csv), el [detalle temporal](temporal.csv), las [ramas cortas](ramas.csv), los [balances](auditoria.csv), la [salida](salida.csv), el [registro de Slurm](slurm.psv) y las [revisiones de código y huellas de los archivos](origen.csv). Las casillas vacías denotan medidas que no aplican o no se calcularon.
