# Compatibilidad de volumen y estabilización de la presión

Una variación pequeña de volumen puede producir un salto grande de presión. Para estudiarlo se compara cada punto con sus vecinos, se corrige la presión y se mide cuánta energía se pierde.

La campaña W conserva las 5760 etiquetas y la separación inicial de 12,5 µm del modelo anterior. Se emplea h = 25 µm. Con cuatro centros iniciales por celda hay más puntos que muestrean cada modo de la malla. Para distinguir este efecto del cambio de ley volumétrica se compara W0124 con Xc0, en la misma malla y sin relajación. Los casos anteriores V0123 a V0125 usan h = 15,625 µm.

## Dos medidas de volumen

El determinante J sigue la cinemática de cada partícula con el incremento de Cayley. Ni J ni el tensor elástico ni las posiciones se modifican durante el subpaso de relajación. El área de los cuadriláteros de centros originalmente vecinos es un diagnóstico independiente. No hay aristas materiales que obliguen a esos centros a continuar juntos. Las celdas de diagnóstico plegadas se cuentan, sin tomar el valor absoluto del determinante. Se informa también la razón de áreas totales firmadas y el error L1 relativo, suma de errores absolutos dividida por el área constitutiva total de esos mismos cuadriláteros. Antes de aceptar un espesor hay que comprobar la mediana, la dispersión y el porcentaje de discrepancias por encima del 5 %.

## Variable interna de cálculo

Se conserva la parte desviadora del modelo. Para el modo volumétrico usamos la energía por volumen de referencia

    L = ln J
    ψ = K/2 [(L + η)² + H η²]
    τ_h = ∂ψ/∂L = K (L + η)
    p = −τ_h/J
    p_local = −K L/J

η comienza en cero. Es una variable numérica sin unidades. El campo p_local informa cuánto daría la ley sin relajación evaluada en la misma trayectoria. Para medir el cambio de trayectoria se necesita el control Xc0. La corrección isotrópica Kη entra en la fuerza interna. La salida de presión y la energía incluyen el mismo estado. El retorno plástico usa el tensor desviador y J sin corregir.

Sea W la matriz de pesos de partículas hacia nodos después de separar los soportes en sombra y D la diagonal de las sumas de columna. Con masas y volúmenes de referencia iguales, el operador S = W D⁻¹ Wᵀ es simétrico, semidefinido positivo, no negativo por entradas y preserva constantes. En los apoyos se usa la masa nodal completa para S. Su espectro está en [0,1]. La actualización explícita es

    r = L + (1 + H) η
    δη = −λ (I − S)^k r
    λ = M V Δt_acumulado / h

Se usan los pesos del paso actual, congelados durante este subpaso. Se acumulan hasta 16 pasos de tiempo para amortizar el coste. Este operador conserva la suma de η y no altera un estado uniforme. La variación de energía a cinemática fija es

    ΔE = K V₀ Σ [r δη + (1 + H) δη²/2].

Como los autovalores de (I − S)^k están en [0,1], ΔE es no positiva para λ(1+H) ≤ 2. El programa impone un máximo de 0,24, comprueba la suma de incrementos y registra la pérdida en volLoss. Es disipación numérica. No se transforma en calor ni se resta del defecto energético bruto. El contador delta del esquema anterior incluye esa pérdida, por lo que restarla una segunda vez rompería el balance. En modo uniforme K se conserva. Para un modo espacial completamente relajado de soporte fijo, la rigidez volumétrica efectiva es K H/(1 + H). La estabilización cambia la respuesta no uniforme y requiere verificación. Los parámetros M, k y H son hipótesis numéricas, sin ajuste a las fuerzas medidas.

## Casos con masa física

El [manifiesto adicional](casos/bulk_cases.txt) añade M, k y H tras los parámetros de la [campaña original](casos/campaign.txt). En la línea principal M = 5, k = 2 y H = 1. Solo Wsoft cambia H a 0,5. Xc0 usa M = 0. Xc0 y los controles Wsoft, Wdt, Wref y Wphase parten de la geometría V0124. Wphase mueve la malla media celda, Wdt reduce CFL a la mitad y Wref reduce la celda a 20 µm y la separación de partículas a 10 µm, manteniendo cuatro por celda. W25 mantiene las condiciones de desarrollo a 25 m/min. Las réplicas W0123 a W0125 tienen sus radios publicados a 30 m/min. Cada carpeta es independiente de las demás.

Desde la raíz del repositorio, con GCC 13.1.0 en Hypatia, se puede ejecutar la campaña mediante Slurm.

```sh
bash mpm_apic/check.sh
for id in W0123 W0124 W0125 W25 Xc0 Wsoft Wphase Wdt Wref; do
  python3 mpm_apic/run.py "$id" "runs/$id" --slurm
done
```

Una vez completadas las ejecuciones, se necesitan NumPy y SciPy para el análisis.

```sh
set -- runs/W0123 runs/W0124 runs/W0125 runs/W25 runs/Xc0 runs/Wsoft runs/Wphase runs/Wdt runs/Wref
for test in audita compara campos geometria outliers dispersion pressure; do
  python3 "mpm_apic/checks/$test.py" "$@" --out runs/bulk_check
done
python3 mpm_apic/experiment/compare.py runs/bulk_check/fisica.csv runs/bulk_check/resumen.csv runs/bulk_check/experimento.csv --bulk
```

La prueba [bulk_test.cpp](tests/bulk_test.cpp) construye S de dos maneras, comprueba conservación de constantes, simetría, disipación, energía y tensión conjugada en 18 configuraciones y exige que J permanezca idéntico. La auditoría externa reconstruye ψ, p y p_local a partir de los CSV.

## Fluctuaciones

El salto espacial es la raíz de la media de las diferencias de presión al cuadrado en pares visibles separados a lo sumo 1,5 ΔX. Ambos centros deben satisfacer |x−avance| < 150 µm e |y−550| < 100 µm. El radio de búsqueda es 18,75 µm para la comparación principal y 15 µm en Wref. Este salto puede contener gradientes físicos. Se informa también la fracción de pares con signos opuestos y más de 2 GPa de diferencia. Es un indicador descriptivo.

El binario de estado de esta versión tiene terminación hexadecimal 3033. Se guarda también la fase temporal del acumulador. Para reconstruir 300–330 µm copiar checks/trace.cpp y checks/trace.sh a una carpeta nueva junto al caso y ejecutar `sbatch trace.sh ../W0124 bulk`. Para el solver histórico con estado 3031 utilizar `sbatch trace.sh ../V0124 historical`. Se requieren los archivos fuente y el entorno de compilación de la corrida. Las cuatro instantáneas deben coincidir byte por byte. Para una repetición completa del máximo con el formato 3033 usar checks/replay_bulk.cpp en lugar de checks/replay.cpp.

Se muestrea el paso más próximo a cada 0,02 µm. El detalle temporal de una misma etiqueta es p(u) − [p(u−b) + p(u+b)]/2 con b de 0,1 y 1 µm. Se eligen las partículas del frente en el instante central. La opción `--trace-root` de pressure.py toma subcarpetas con trace.csv. Se trata de un contraste temporal en un intervalo concreto, sin atribuir toda la variación al error numérico.

## Revisión de los resultados

La [comparación a 1 mm](results_bulk/Informe.md) conserva el diagnóstico por centro y añade otro que exige los cuatro vértices en la franja estudiada. El script outliers.py identifica los cinco grupos de mayor discrepancia por cada selección a 1 mm. Los identificadores de las partículas empiezan en cero. Una celda que enlaza la estela con la viruta puede abarcar vacío. Tal celda debe distinguirse de una inversión de la deformación local.

Para comprobar los cruces y el perfil de la estela se requiere Matplotlib además de las dependencias anteriores. El [método](checks/flow/Metodo.md) describe el volumen de control. Ejemplo para W0124 desde la raíz del repositorio

```sh
python3 mpm_apic/checks/flow/flujo.py runs/W0124 --R 39 --rake 0 --salida runs/flujo/W0124
```

Usar 43.1 para W0123, 38.4 para W0125 y radio 25 con ataque 10 para W25. El script checks/ramas.py recoge las [pruebas diagnósticas](checks/probes/README.md) bajo una raíz que contenga ramas/CASO/trace.csv y sus registros de Slurm.

## Pruebas opcionales de presión y contacto

Los [casos T, H y U](casos/README.md) permiten separar tres efectos. El corte largo usa los valores de referencia.

- **Amortiguamiento.** Se añade una tensión proporcional a la rapidez con que cambia el volumen. El coeficiente es γ h √[ρ(K + 4G/3)]. Se mide por separado la presión que impulsa el movimiento y la que queda tras el paso. El trabajo de esta corrección puede tener ambos signos.
- **Orden de contacto.** Con 0 se prueban ambos sentidos alrededor del filo y se elige el que conserva más peso entre vecinos. Con −1 o +1 se usa un sentido fijo. La prueba de separación es la misma.
- **Rozamiento.** Hshear limita el impulso tangencial según la resistencia del acero al corte. Se estima esa resistencia dividiendo el esfuerzo de fluencia por √3. Se supone un tramo de contacto de longitud ΔX por punto. Ambos métodos de contacto conservan la tolerancia de 10⁻⁹ m/s.
