# Corte ortogonal con MPM explícito

[Desarrollo y salida de la viruta a 3,2 mm](results_developed/Informe.md) · [Reproducción de las simulaciones y del GIF](Desarrollo.md)

[Resultados de volumen, presión y ensayos](results_bulk/Informe.md) · [Reproducción de la campaña W](Volumen.md)

[Resultados anteriores de 1 mm y comparación con Klippel](results_1mm/Informe.md) · [Errores por ensayo](results_1mm/comparacion.csv) · [Controles a 400 µm](results_1mm/control400.csv)

Esta ruta conserva las partículas durante el corte. La herramienta avanza en +x y la base tiene velocidad nodal nula. No hay plano de separación, erosión ni criterio de rotura. El cálculo representa deformación plana y un ancho de 1 mm. El integrador y el estado son incompatibles con el lanzador implícito Q4 del repositorio.

## Reproducción desde la raíz

Se requiere Python 3.9 o posterior y C++17. Las pruebas se ejecutan en un directorio temporal nuevo. Incluyen nueve geometrías analíticas, ocho variantes de impacto, doce comparaciones entre solvers de contacto y 234 pasos de V0125, 18 configuraciones volumétricas y 147 pasos de W0124.

```sh
bash mpm_apic/check.sh
python3 mpm_apic/run.py VV25 runs/VV25
python3 mpm_apic/run.py V0125 runs/V0125
```

Para la campaña con Slurm en Hypatia, ejecutar desde el nodo de acceso únicamente la preparación y el envío. Cada simulación utiliza un núcleo. El script de lote carga GCC 13.1.0. El directorio de destino debe ser nuevo.

```sh
for id in VV25 V0123 V0124 V0125 VVvis VVmid VVgrid VVphase VVmu; do
  python3 mpm_apic/run.py "$id" "runs/$id" --slurm
done
```

El [manifiesto](campaign.txt) recoge los argumentos de producción. Cada fila contiene el identificador, h en µm, h/ΔX, factor temporal S, fricción, CFL, holgura de centro en unidades ΔX, fracción volumétrica proyectada, fase de malla en h, espaciado de salidas y avance en µm, velocidad en m/min, radio en µm, ataque en grados, mezcla MLS y bandera de visibilidad. S² multiplica la inercia. Todos los casos del manifiesto usan S = 1. La separación inicial ΔX = 12,5 µm da 5760 partículas en 1,5 × 0,6 mm. La razón h/ΔX admite valores no enteros. La incidencia es 7° y el espesor sin cortar es 100 µm.

| Caso | Propósito | Avance |
|---|---|---|
| VV25 | Desarrollo a 25 m/min, ataque 10°, radio 25 µm y h = 15,625 µm | 1 mm |
| V0123, V0124, V0125 | [Ensayos Ck45 de Klippel et al.](experiment/KLIPPEL_2024.md) a 30 m/min, ataque 0°, radios 43,1, 39,0 y 38,4 µm | 1 mm |
| VVvis | Como VV25 con h = 25 µm | 400 µm |
| VVmid | Como VV25 con h = 21,875 µm | 400 µm |
| VVgrid | Como VV25 con campo nodal único | 400 µm |
| VVphase | Como VV25 con desplazamiento horizontal de media celda | 400 µm |
| VVmu | Sensibilidad respecto a V0125 con μ = 0,50 en vez de 0,35 | 600 µm |

El lanzador verifica la identidad de la [tarjeta histórica](../cases/cutting2d/mpm_ck45_current.json) y contrasta las geometrías con los datos transcritos. Las constantes del material y del contorno se compilan en el programa. Los parámetros de discretización y tiempo provienen del manifiesto. Los JSON opcionales de la carpeta experimental son para el lanzador histórico.

## Formulación y medidas

* APIC, B-splines cuadráticos, integración explícita y actualización local de Cayley. Elasticidad logarítmica tridimensional, retorno plástico Johnson–Cook con calentamiento adiabático y difusión por proyección. La tarjeta de AISI 1045 de Jaspers representa otro lote. Se asigna a la pieza el 90 % del trabajo de fricción. No se modela intercambio por conducción con la herramienta.
* En la campaña original, presión local positiva en compresión, p = −K ln(J)/J. No hay recorte de tensiones. Las opciones de mezcla MLS y proyección de incrementos volumétricos se conservan para ensayos descartados y están desactivadas en la campaña. Con proyección, el campo de salida se calcula con el soporte congelado al comienzo del paso y la nueva historia. No usar la auditoría de presión local para ese modo.
* [Visibilidad](Verificacion.md) mediante nodos coincidentes solo en soportes incompatibles. El PGS resuelve contacto unilateral y fricción de Coulomb. Se vuelve a comprobar el punto fijo sobre todas las restricciones tras el barrido completo. Si el residuo no baja de 10⁻⁹ m/s en 12 000 barridos, se resuelve el sistema acoplado por conjuntos activos y se repite la verificación. El cálculo se detiene si ambos métodos fallan. El límite de iteraciones aumenta respecto a la referencia y la tolerancia se mantiene.
* `history.csv` contiene intervalos de hasta 100 pasos. Las fuerzas Fx y Fy sobre el material son medias por intervalo. Para la comparación se integran Fx y −Fy con el tiempo. El ancho de 1 mm hace coincidir los valores numéricos de N y N/mm. Se registran pmin y pmax en MPa al final del intervalo, y pLowAll y pHighAll acumulan extremos de todos los pasos. El defecto bruto incluye la pérdida por transferencias y proyecciones. El cierre contable se informa por separado.
* `sNNNN.csv` conserva el orden material y las coordenadas de referencia. Posiciones en µm, velocidad en m/s, temperatura en K, p y q en MPa. Las líneas VIS del registro acumulan incidencias de pares por nodo y pesos separados. Los binarios de estado son volcados nativos para auditoría con la misma ABI. No se deben intercambiar con otras versiones.
* Una ejecución completa no demuestra convergencia, estacionariedad ni validación experimental. Hay que revisar el impacto inicial, la energía, las pérdidas, las tensiones extremas y el flujo. El avance simulado es solo una fracción del recorrido experimental.

## Verificar las salidas

Una vez alcanzado el horizonte de producción, se puede contrastar el trabajo, la presión reconstruida a partir de J, el calor y la persistencia de etiquetas, y obtener fuerzas medias y medidas geométricas. Se requiere NumPy. Ejecutar sin deshabilitar las aserciones de Python.

```sh
python3 mpm_apic/checks/audita.py runs/VV25 runs/V0125 --out runs/audit
python3 mpm_apic/checks/compara.py runs/VV25 runs/V0125 --out runs/stats
python3 mpm_apic/checks/campos.py runs/VV25 runs/V0125 --out runs/fields
```

Los estadísticos de presión de frente usan centros en |x−avance| < 150 µm y |y−550| < 100 µm. Las mediciones de área por longitud se limitan al tronco de la viruta. `t200` toma la banda de 50 a 250 µm sobre la superficie inicial. Divide la suma de J ΔX² por la longitud de la línea de centroides ponderados en franjas de 50 µm con extensión de media franja a ambos extremos. Se exige suficiente altura y ocupación en las once muestras finales. Esto no replica toda la longitud desplegada de la viruta experimental.

Para reunir las réplicas de Klippel, ejecutar los análisis sobre las tres carpetas. Se requiere SciPy para el grafo de conectividad.

```sh
set -- runs/V0123 runs/V0124 runs/V0125
python3 mpm_apic/checks/compara.py "$@" --out runs/stats
python3 mpm_apic/checks/campos.py "$@" --out runs/fields
python3 mpm_apic/checks/geometria.py "$@" --out runs/fields
python3 mpm_apic/checks/dispersion.py "$@" --out runs/fields
python3 mpm_apic/experiment/compare.py runs/stats/fisica.csv runs/fields/resumen.csv runs/comparacion.csv
```

`geometria.py` contrasta el jacobiano calculado con cuatro centros inicialmente vecinos y la media de sus determinantes constitutivos. Los cuadrados iniciales son un diagnóstico independiente de muestreo. No pertenecen al integrador. La banda de análisis abarca de 50 a 150 µm sobre la pieza a 400 y 600 µm de avance, y de 50 a 250 µm durante los 100 µm finales de las corridas de 1 mm. La conectividad de `dispersion.py` utiliza un radio de 2,5 separaciones iniciales.

Para localizar el máximo de V0124, usar el estado binario de 300 µm en la misma arquitectura y con los mismos parámetros de compilación que la corrida. En una carpeta vacía junto a `V0124`, copiar `checks/replay.cpp` y `checks/replay.sh`. En Hypatia ejecutar `sbatch replay.sh ../V0124 30 33`. El programa exige igualdad exacta de los CSV de las cuatro instantáneas. `vecinos.py` recibe el directorio del archivo `peak.csv` y mide las nueve distancias más cercanas. Este procedimiento utiliza la copia del solver de la corrida de origen.
