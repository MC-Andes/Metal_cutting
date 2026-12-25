# Elegir una simulación

Los últimos cuatro dígitos identifican el ensayo. **0123, 0124 y 0125** usan radios de filo de 43,1, 39,0 y 38,4 µm. Para ver la viruta completa usa [D y después L](../Desarrollo.md).

| Casos | Qué cambia |
|---|---|
| [V y VV](campaign.txt) | Primeros cálculos y pruebas de tamaño de celda, fricción y posición de la cuadrícula. VV25 usa 25 m/min. |
| [W y X](bulk_cases.txt) | Comparan el efecto de corregir la presión. Xc0 conserva la presión sin corregir. |
| [D](developed.txt) y [L](full_exit.txt) | Pieza de 2,5 mm. D llega a 2,3 mm de avance y L continúa hasta 3,2 mm. |
| [E](extensions.txt) e [Y](release.txt) | Prolongan W en la pieza de 1,5 mm hasta 1,7 y 2,1 mm de avance. |
| [T](transient.txt) y [Z](repeats.txt) | Repiten intervalos breves para estudiar las oscilaciones. |
| [K y H](lot.txt) | Prueban otros datos del acero o del rozamiento. |
| [U](stability.txt) | Cambian el paso de tiempo, el orden de los contactos o la posición de la cuadrícula. |

## Leer una fila

Primero viene el nombre. Algunos archivos indican también el modo de cálculo. `proxy` usa el acero de referencia, `T9` usa el ajuste del artículo y `free` deja espacio libre bajo el extremo de la pieza. Después vienen los siguientes datos en orden.

| Posición | Datos |
|---|---|
| 1–5 | Tamaño de celda (µm), celda / separación de puntos, factor de masa S, fricción y factor del paso de tiempo. La masa se multiplica por S². Todos los casos usan S = 1. |
| 6–10 | Distancia del centro al filo en separaciones de puntos, mezcla de volumen, desplazamiento de la cuadrícula en celdas, distancia entre imágenes y avance final (µm). |
| 11–15 | Velocidad (m/min), radio (µm), ángulo de ataque (°), mezcla de métodos para calcular la deformación y separación de vecinos por el filo (1 activa). |
| 16–18 | Intensidad, número de pasadas y resistencia a la corrección de presión. |
| 19–21 | Longitud de pieza (µm), imagen de reinicio y carpeta anterior. `0 -` inicia una pieza nueva. |
| 22–24 | Amortiguamiento, sentido del recorrido angular y límite de rozamiento. |

[run.py](../run.py) comprueba los datos de V y W con el [caso base](mpm_ck45_current.json) y los ensayos. [long_run.py](../long_run.py) prepara los demás casos. Las constantes del acero están en [mat.hpp](../mat.hpp). Cambiar el JSON por sí solo no modifica el material.
