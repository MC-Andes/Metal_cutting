# Corte ortogonal en seco de Ck45

Datos adaptados de H. Klippel, S. Süssmaier, N. Zhang, M. Kuffa y K. Wegener (2024), [Large-scale investigation of dry orthogonal cutting experiments Ti6Al4V and Ck45](https://doi.org/10.1007/s00170-024-14597-2), tablas 2, 16 y 18 y secciones 2.1–2.3. El artículo se distribuye bajo [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [PDF editorial](https://link.springer.com/content/pdf/10.1007/s00170-024-14597-2.pdf), SHA-256 `ac0d29fc81e9f6745840319ef042bf88a81c4275b3b72f638aa3c13de93bc059`.

Se transcribieron las 232 filas de Ck45 de la tabla 18 en `ck45_table18.csv`. Se adaptaron encabezados y signos negativos, se dejaron vacías las mediciones ausentes y se omitió la temperatura inferida del color de revenido. La columna `pdf_page` cuenta páginas desde 1. Se conservan los ensayos de baja calidad con la marca original. Para comparar fuerzas se seleccionaron únicamente ensayos con marca `ok`.

El caso de desarrollo del [repositorio](https://github.com/MC-Andes/Metal_cutting/blob/6026aef4401f70af853ecb0b20a8e1ec3dfb852b/cases/cutting2d/mpm_ck45_current.json) usa 25 m/min, 100 µm de espesor sin cortar, ataque de 10° y radio de 25 µm. El artículo carece de ensayos Ck45 a esa velocidad. Se seleccionó el grupo más próximo en velocidad a igual espesor. La página 2902 del artículo (página 32 del PDF) recoge las tres repeticiones de `ck45_30mmin.csv`.

| Ensayo | Radio de filo (µm) | Fc (N/mm) | Ff (N/mm) | Espesor de viruta (µm) |
|---|---:|---:|---:|---:|
| V0123 | 43,1 ± 2,1 | 262,5 ± 23,4 | 152,9 ± 15,5 | sin dato |
| V0124 | 39,0 ± 2,9 | 253,2 ± 26,7 | 144,5 ± 16,8 | sin dato |
| V0125 | 38,4 ± 2,5 | 258,1 ± 25,7 | 147,2 ± 15,7 | 147,3 |

Los valores tras ± son desviaciones estándar publicadas por ensayo. La media de las tres fuerzas de corte es 257,93 N/mm con desviación muestral entre ensayos de 4,65 N/mm. Para la fuerza de avance resultan 148,20 y 4,29 N/mm respectivamente. El radio cambia entre ensayos. Las desviaciones publicadas no definen por sí mismas tolerancias numéricas.

## Comparación

- El inserto CCMW 09T304 H13A sin recubrimiento tiene ataque de 0° y alivio de 7°. En 2D se usa el radio medio medido en cada filo. Los 0,397 mm de la tabla 2 corresponden a la esquina del inserto.
- El experimento usa un cilindro de pared próxima a 2 mm. Las fuerzas se normalizan por milímetro de ancho. En el modelo plano se toma ancho de 1 mm y espesor inicial de 0,100 mm.
- A 30 m/min el recorrido de 1 mm dura 2 ms. Cada ensayo recorre 3440 mm. La adquisición experimental incluye un filtro de 30 Hz y muestreo a 1,1 kHz. Para contrastar fuerzas se necesita una ventana de corte desarrollado, indicador de estacionariedad y media ponderada por el tiempo si el paso varía. Los picos iniciales de presión local y las fuerzas medias experimentales representan magnitudes diferentes.
- Según la ecuación 2, el espesor medio de viruta se obtiene como área de su sección longitudinal dividida por longitud desplegada. En V0125 el cociente espesor de viruta/espesor inicial es 1,473. Se requiere identificar una porción formada y medir su longitud siguiendo la curvatura.
- Los parámetros de Johnson–Cook del caso de desarrollo proceden de un acero AISI 1045 de otro lote. La fricción, la partición de calor y las restricciones de apoyo siguen siendo hipótesis del modelo.

Para regenerar los CSV se requiere Poppler y el PDF de la editorial.

```sh
python3 extract.py final.pdf .
python3 make_klippel_cases.py ../../cases/cutting2d/mpm_ck45_current.json ck45_30mmin.csv cases
```

Las entradas JSON se preparan para el esquema `cutting2d-case-v2` de GitHub. Si el lanzador controla el horizonte, se debe indicar también `--end 0.002`. Preparar una entrada no acredita que el cálculo alcance dicho horizonte.
