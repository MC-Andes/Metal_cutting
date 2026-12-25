# Qué pasa durante el corte

El filo avanza hacia la derecha a 30 m/min y corta una capa de 0,1 mm. La pieza está sujeta por debajo. Se calcula una sección lateral de 1 mm de ancho, sin deformación en la dirección del ancho.

## Un paso de la simulación

La función `Sim::solve` de [chip.cpp](chip.cpp) repite estas operaciones.

1. **Repartir el movimiento.** Cada punto lleva su masa, velocidad, temperatura e historia. Comparte información con los nueve cruces más cercanos de una cuadrícula. Si el filo separa dos puntos, se evita que intercambien fuerzas o calor a través de él.
2. **Calcular las fuerzas.** El metal comprimido empuja a sus vecinos. La base permanece fija y el resto de la pieza puede moverse.
3. **Resolver el contacto.** El filo empuja al metal y el rozamiento se opone al deslizamiento. Su fuerza máxima en los cortes largos es el 35 % de la fuerza perpendicular a la cara del filo. Cuando la herramienta se aleja, deja de empujar. Si el cálculo se atasca, [contact.hpp](contact.hpp) prueba qué puntos se adhieren, deslizan o quedan libres.
4. **Mover y calentar el metal.** Una parte de la deformación se recupera al descargar. La parte permanente forma la viruta. El acero se endurece al deformarse y pierde resistencia al calentarse. [mat.hpp](mat.hpp) calcula este cambio. El 90 % del trabajo plástico y el 90 % del rozamiento se convierten en calor en la pieza.

La viruta surge del movimiento de los puntos. El programa conserva todos los puntos y carece de una regla de fractura. Que la herramienta deje de tocar la pieza no demuestra que la viruta se haya desprendido.

## Qué se comprueba

| Pregunta | Cómo se responde |
|---|---|
| ¿Cambia el volumen? | `J` compara el volumen actual con el inicial. Si vale 0,99, el punto se comprimió un 1 %. Se contrasta con el área entre vecinos. |
| ¿Oscila la presión? | [waves.hpp](waves.hpp) compara un mismo punto antes y después. En los casos W, D y L se corrigen diferencias locales de presión sin mover los puntos. Se registra la energía perdida. |
| ¿Cuánta fuerza hace la herramienta? | Se suman los empujes y se dividen por el tiempo. `Fc` mide la fuerza en el sentido del corte y `Ff` en la dirección perpendicular. |
| ¿Qué espesor tiene la viruta? | Se divide el área de un tramo por su longitud curva y se comprueba el ancho en cuatro secciones. El ensayo mide una viruta extraída. |

## Dónde empezar

- [Casos y parámetros](casos/README.md) · [Datos experimentales](experiment/KLIPPEL_2024.md)
- [Corte largo y animación](Desarrollo.md) · [Archivos de salida y análisis](checks/README.md)
- [Contacto en el filo](Verificacion.md) · [Volumen y presión](Volumen.md)
- Resultados del [primer corte de 1 mm](results_1mm/Informe.md), de la [revisión de presión](results_bulk/Informe.md) y de la [salida a 3,2 mm](results_developed/Informe.md).
