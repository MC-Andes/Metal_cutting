# Desarrollo y salida de la viruta

Los casos prolongados usan masa física, ancho de 1 mm, paso de partículas de 12,5 µm y altura inicial de 600 µm. Se avanzan 10 µm entre archivos. Las réplicas 0123, 0124 y 0125 mantienen las velocidades, ángulos y radios de la [tabla experimental](experiment/KLIPPEL_2024.md). Los identificadores con otras letras separan hipótesis y horizontes.

## Reproducción desde la raíz

Con GCC 13.1.0 y Slurm en Hypatia, cada caso se genera en una carpeta nueva. El programa rechaza la sobrescritura de destinos. El parámetro final --slurm envía el trabajo. Si se omite, solo se preparan las entradas.

```bash
bash mpm_apic/check.sh
python3 mpm_apic/long_run.py D0124 runs --slurm
```

Para reanudar W0124 a partir de 1 mm debe existir runs/W0124 con los datos originales, el manifiesto de estados, la instantánea s0100.csv y el binario nativo state0100.bin. Las entradas del caso se comprueban antes de restaurar. La huella, las coordenadas iniciales, el tamaño del estado y la igualdad byte por byte de la instantánea se verifican antes del siguiente paso. Se restaura el impulso acumulado y el tiempo anterior antes de medir las nuevas fuerzas. El número de llamadas al solucionador directo se cuenta por segmento.

```bash
python3 mpm_apic/long_run.py E0124 runs --slurm
# Tras completar la continuación
python3 mpm_apic/checks/join.py runs/W0124 runs/E0124 joined/E0124
python3 mpm_apic/checks/audita.py joined/E0124 runs/D0124 --out reports/balances
python3 mpm_apic/checks/developed.py joined/E0124 runs/D0124 --out reports
python3 mpm_apic/checks/side.py runs/D0124 reports/D0124 --exterior
```

Se requieren NumPy, SciPy y para las animaciones Pillow e imageio-ffmpeg. La vista exterior usa la isocurva de ocupación 0,5 del área J ΔX² depositada bilinealmente y convolucionada con una gaussiana de desviación ΔX. Las luces y los tonos son ilustrativos. La reconstrucción espacial suaviza huecos a escala de partícula. Al omitir --exterior cada centro se muestra como un disco de área J ΔX². En los dos modos se mantiene una cámara lateral fija y un fotograma por estado calculado, sin interpolación temporal. No se miden fuerzas ni espesores a partir de imágenes.

## Campaña

* [E](extensions.txt) restaura los estados de W a 1000 µm y avanza hasta 1700 µm sobre una pieza de 1500 µm. Echeck reitera de 900 a 1000 µm en W0124.
* [D](developed.txt) prescribe una longitud inicial de 2500 µm y un primer tramo reproducible de 2300 µm seguido por la continuación L. El cambio de geometría y masa requiere iniciar estas trayectorias sin deformación. Añadir puntos intactos a una pieza cargada alteraría las condiciones iniciales. A partir de 2000 µm queda menos margen que en el contraste histórico. El paso por la coordenada nominal del extremo no implica desprendimiento.
* [T](transient.txt) compara nueve sensibilidades a partir de una única condición W0124 a 300 µm. [Z](repeats.txt) repite de 900 a 930 µm las trayectorias W como controles temporales.
* [K y H](lot.txt) separan el efecto de las constantes de material, del límite de corte y del coeficiente de fricción. [U](stability.txt) ensaya el barrido angular en un solo sentido y la mitad del paso. Uphase desplaza la malla media celda. Udt y Ushift prolongan los controles Wdt y Wphase con su ley original.

La primera columna identifica la corrida. Los manifiestos lot, stability y repeats añaden una columna de material. Tras los [18 argumentos de W](Volumen.md) se indican longitud inicial en µm, índice inicial y carpeta de partida. La terna opcional final activa instrumentación y prescribe coeficiente de amortiguamiento, elección del barrido angular y factor de límite tangencial. Las versiones exactas de E y D corresponden a 7d15d5e, la de T a a1c48e4. Los análisis usan las salidas de esas versiones. Las utilidades de generación de ramas anteriores en checks/probes se aplican al código de c470b96.

## Controles de modelo

El término opcional de amortiguamiento añade al esfuerzo isotrópico de Kirchhoff ζ div v, con ζ = γ h √[ρ(K + 4G/3)]. Se toma la velocidad nodal transferida antes del incremento de fuerza y se anula en el apoyo. La misma fuerza entra en el balance mecánico. Se registra por separado el trabajo firmado de ese término con la velocidad final. La contribución discreta puede diferir de la disipación continua. Se distingue la presión constitutiva al final del paso y la que impulsa el paso, que incluye el término adicional. El barrido 0 elige entre ambas coberturas angulares por masa retenida. Los valores −1 y +1 fijan uno de los dos sentidos sin cambiar la prueba geométrica de visibilidad.

El límite opcional de tracción satura la magnitud del impulso tangencial en el mínimo entre μ por el impulso normal y la resistencia cortante multiplicada por el ancho, ΔX y Δt. Se usa como estimación la fluencia de referencia a la deformación plástica y temperatura presentes dividida por √3. La longitud tributaria ΔX por centro es una hipótesis. Se comprueba la misma condición en la proyección iterativa y en la resolución directa por conjuntos activos. El residuo exigido sigue siendo 10⁻⁹ m/s. La variante de límite tangencial incorpora un predictor de estados a partir de la velocidad libre y explora hasta 8192 candidatos.

En K se usan A = 392 MPa, B = 735 MPa, n = 0,304, C = 0,01 y tasa de referencia de 0,002 s⁻¹ de [Klippel et al., tabla 9](https://link.springer.com/article/10.1007/s00170-024-14597-2). La identificación cubrió 0,002 a 0,15 s⁻¹. Se trata de una extrapolación importante. El exponente térmico m = 1 y la temperatura de fusión siguen siendo hipótesis. Los otros casos conservan el juego de parámetros anterior de AISI 1045.

## Medidas

Los intervalos de fuerza abarcan los 100 µm precedentes y se ponderan por tiempo. El espesor por área utiliza la estimación del tronco de W. Se contrasta con el ancho transversal de la nube a cuatro alturas mediante una dirección local calculada sin J, diferencia de extremos más ΔX. Las medidas se omiten si no se resuelve la franja. El flujo neto corresponde al cambio de masa por encima de 700 µm en todo el dominio normalizado por la masa barrida nominal. El indicador de conectividad usa un radio de 2,5 ΔX y por sí solo no identifica fractura. El salto de presión se mide en pares visibles cada 10 µm, excluyendo el extremo inicial de cada ventana. Las trazas registran de 0 a 30 µm tras cada centena a partir de 300 µm, con el paso más próximo a cada 0,02 µm.

## Salida y fin de contacto

Los manifiestos [release](release.txt) y [full_exit](full_exit.txt) añaden el modo de espacio libre. Las coordenadas de los nodos se conservan. Se reserva espacio de almacenamiento por debajo del borde inferior y se restringe el apoyo a la huella inicial con una banda de 1,5 h por lado. Los nodos adicionales quedan libres. El solver cuenta los pasos con al menos un impulso normal positivo y la longitud final en pasos sin contacto. La pérdida de contacto se refiere a la herramienta. No se ha añadido un criterio de rotura.

El tramo D se programó originalmente hasta 2700 µm. Al rebasar la parte inferior de la malla la versión original se detuvo entre 2,57 y 2,59 mm. El manifiesto actual termina D a 2300 µm y L restaura ese estado para continuar hasta 3200 µm. El solape de las dos trayectorias permite comprobar que la ampliación no alteró el cálculo antes de encontrar el límite. Para la pieza corta, E llega hasta 1700 µm y Y hasta 2100 µm. Ycheck prueba la ampliación desde 1600 hasta 1700 µm.

Ejemplo de la secuencia larga, ejecutando cada comando tras completar el anterior y usando carpetas nuevas

```bash
python3 mpm_apic/long_run.py D0124 runs --slurm
python3 mpm_apic/long_run.py L0124 runs --slurm
python3 mpm_apic/checks/join.py runs/D0124 runs/L0124 joined/L0124
python3 mpm_apic/checks/audita.py joined/L0124 --out reports/balances
python3 mpm_apic/checks/developed.py joined/L0124 --out reports
python3 mpm_apic/checks/side.py joined/L0124 reports/L0124 --exterior
```

Si el trabajo de la última ventana es cero, la razón incremental de defecto energético se deja sin definir. Se conserva el valor absoluto en julios con su signo, además del balance acumulado.
