# Ensayo de visibilidad en el borde de corte

¿Pueden dos puntos vecinos intercambiar fuerza si el filo pasa entre ellos? El programa comprueba si la línea que los une atraviesa la herramienta. Si la atraviesa, separa sus contribuciones a la cuadrícula.

## Cálculo de la separación

Un útil convexo con dos caras seminfinitas tangentes a un arco de centro c y radio R admite normales exteriores n(θ) en [−90° − incidencia, ataque]. La visibilidad física de dos partículas se define aquí por la ausencia de intersección del segmento entre sus centros con el interior del útil real. El desplazamiento de contacto por el tamaño de partícula se usa exclusivamente en la restricción de contacto. No se amplía el útil para determinar visibilidad.

Por separación convexa, un segmento de dos centros queda en el exterior si hay una recta de soporte que separa ambos centros del interior del útil. Para el centro p, esa condición es n(θ) · (p − c) ≥ R. Su conjunto de normales es el intervalo centrado en el argumento de p − c con semiapertura arccos(R/‖p − c‖), recortado al abanico de normales del útil. Se expresa el ángulo en una rama centrada en el abanico. El código usa una guarda de 10⁻¹⁵ m en las tangencias. La relación estricta se reduce a comprobar el solapamiento de dos intervalos.

Para cada nodo de fondo, las partículas mutuamente visibles tienen un ángulo separador común, ya que la intersección dos a dos de intervalos implica intersección común. Cuando hay una intersección global no se realiza ninguna modificación. De lo contrario se elige el menor extremo derecho, se agrupan todos los intervalos que lo contienen y se itera con el resto. Cada intervalo que fija un extremo está separado de los que fijarán los extremos siguientes. Esto da una cota inferior para el número de grupos y la construcción la alcanza. Se compara con la versión simétrica que comienza por el extremo izquierdo más alto. Se retiene la partición que maximiza la suma de cuadrados de masas entre las dos alternativas. Esta regla minimiza el desacoplamiento ponderado entre esas dos coberturas. No se ha demostrado optimalidad global para el peso.

Cada grupo recibe una copia del nodo en la misma posición. Cada pareja partícula–nodo sigue aportando una sola vez. Se conservan los pesos y sus gradientes, el número de nodos por partícula y los momentos afines APIC. Se reconstruyen masa, momento, calor y presión en los nodos afectados. Fuerzas, movilidad de contacto, actualización de presión y difusión usan las mismas incidencias reasignadas. El parche deja intacto el algoritmo PGS. Solo se revisan nodos a distancia firmada menor de 2,13 h del útil, suficiente porque el radio de soporte de la B2 tensorial es 1,5√2 h y la distancia firmada es 1-Lipschitz.

## Comprobaciones

La tabla corresponde al piloto previo a optimizar el recorrido de nodos activos. La versión de campaña puede comprobarse con `bash mpm_apic/check.sh`. Para repetir las pruebas sobre las ventanas reales históricas se necesitan los CSV de esas corridas y se ejecuta `./validate ruta/caso numero_de_frame` en un directorio vacío. Se requiere la geometría de desarrollo de 25 m/min, 25 µm y 10°.

En nueve geometrías sintéticas con radios de 10, 25 y 50 µm y ataques de 0°, 10° y 25°, y en seis ventanas reales alrededor del filo, se cotejó cada incidencia de par en sombra mediante minimización unidimensional independiente de la distancia firmada sobre su cuerda. El criterio externo marca intersecciones de profundidad mayor que 10⁻¹⁴ m. Los recuentos coincidieron y el residuo fue cero. El error relativo máximo de masa, suma térmica y presión ponderada fue inferior a 4,2 × 10⁻¹⁵. La reproducción de velocidades afines quedó dentro de 6,7 × 10⁻¹⁶ m/s y la de gradientes dentro de 4 × 10⁻¹¹ s⁻¹. En las ventanas reales se usaron las coordenadas y temperaturas exportadas, con un campo de velocidad afín manufacturado y presiones artificiales de verificación. No se ejecutó un paso desde dichas instantáneas incompletas.

| Caso y fotograma | Pares por nodo en sombra | Nodos extra | Peso en sombra | Peso visible desacoplado |
|---|---:|---:|---:|---:|
| D25, 50 | 13 | 4 | 0,0261 | 0,1613 |
| E20, 75 | 44 | 4 | 0,0352 | 0,3494 |
| E20p, 75 | 48 | 5 | 0,0575 | 0,4221 |
| D15, 50 | 37 | 4 | 0,0128 | 0,1892 |
| G20, 100 | 4 | 2 | 0,00191 | 0,0219 |
| E25fis, 60 | 27 | 5 | 0,0136 | 0,1591 |

Cada par que comparte varios nodos se cuenta una vez por nodo compartido. El peso por incidencia es 2 wᵢ wⱼ/Σₖwₖ con el denominador del nodo original. Se suman por separado pares invisibles y pares visibles que al final quedan en grupos distintos. Estas sumas tienen escala de número de partículas y no son porcentajes de error en la fuerza. Las líneas VIS de las simulaciones acumulan los recuentos y los pesos de todos los pasos ejecutados.

Se cargaron cinco puntos en el arco, variando visibilidad, μ entre 0 y 0,35 y separación del centro respecto de la herramienta entre cero y medio espaciamiento. La holgura cinemática normal residual quedó por debajo de 7,88 × 10⁻¹⁰ m/s. La disipación de Coulomb se contrastó mediante el valor absoluto de jₜvₜ + μjₙ|vₜ|. La discrepancia relativa de impulso fue inferior a 9 × 10⁻¹⁶ y la del balance cinético con todas las pérdidas inferior a 1,1 × 10⁻¹⁵. Las pruebas cubren un paso por configuración. La verificación de la raíz final de PGS no prueba unicidad.

## Limitación física

La visibilidad por segmentos no es transitiva. Dos vecinos visibles pueden separarse numéricamente para evitar interacciones en sombra. El peso visible afectado puede exceder ampliamente el bloqueado cerca del arco. Cuando todos los centros se sitúan exactamente sobre el arco, cada cuerda entre centros distintos penetra el útil, de modo que se anula la comunicación nodal directa entre esos puntos. En la prueba con μ = 0,35 y separación nula esto produjo 58 incidencias bloqueadas y dos barridos PGS, frente a 152 con el campo único. Para medio espaciamiento hubo 12 incidencias bloqueadas y 84 barridos frente a 100. Esta variante constituye una sensibilidad de discretización. Requiere comparar energía, presión, integridad del flujo y fuerzas sin atribuir una mejora física automática al menor número de iteraciones.

## Resolución directa cuando el barrido se estanca

En el control de malla gruesa VVvis la versión inicial `b456bce` agotó 12 000 barridos a 83,54 µm. El reintento VVvis2 emplea la misma configuración. Conserva un estado adicional a 80 µm y activa la alternativa de `contact.hpp` únicamente al agotar los barridos. Las demás corridas se iniciaron con `b456bce`.

El problema reducido usa la matriz de movilidad Dᵢⱼ = Σₖ wᵢₖ wⱼₖ / mₖ, expresada en las bases normal y tangencial de cada par de restricciones, con masas nodales normalizadas por la masa de una partícula. La velocidad libre se restaura antes de cada evaluación. Para cada centro se prueban cuatro estados.

- Abierto, ambos impulsos nulos.
- Adherencia, velocidad normal corregida por holgura y velocidad tangencial nulas.
- Deslizamiento, velocidad normal corregida nula e impulso tangencial igual a ±μ por el impulso normal.

Se parte del estado estimado por el último barrido. Cada combinación define un sistema lineal con pivoteo parcial. Las violaciones generan estados vecinos, con un límite de 2048 candidatos. La comprobación final recalcula las velocidades en la malla, exige impulso normal no negativo, pertenencia al cono, cierre normal activo y el mismo residuo del punto fijo de Coulomb que PGS. Se aborta si se agota la búsqueda. Esta verificación no certifica unicidad ni existencia para geometrías arbitrarias.

La prueba [direct_test.cpp](tests/direct_test.cpp) inicia la búsqueda con todos los contactos abiertos, tanto con campo único como con partición, dos holguras y tres coeficientes de fricción. Compara el impulso total con PGS y verifica independientemente complementariedad y disipación. En las doce configuraciones locales, el residuo máximo resultó 2,15 × 10⁻¹⁶ m/s y la discrepancia relativa máxima de impulso 9,06 × 10⁻¹⁰.
