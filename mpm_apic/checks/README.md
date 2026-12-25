# Leer y revisar un corte

En cada carpeta de cálculo, `inputs` guarda los [parámetros](../casos/README.md). Ejecuta los análisis con Python sin la opción `-O` para mantener las comprobaciones.

| Archivo | Qué buscar |
|---|---|
| `frames.csv` | Número de imagen, tiempo en segundos y avance en µm. |
| `s0001.csv` y siguientes | Posición de cada punto en µm, velocidad en m/s, temperatura en K y presión en MPa. La compresión es positiva. |
| `history.csv` | Fuerzas medias por intervalo, energía en J y presión. `pHighAll` incluye los picos entre imágenes. |
| `state*.bin` | Datos para continuar en un entorno compatible. |

Para el [corte de 3,2 mm](../Desarrollo.md), [join.py](join.py) une los tramos, [audita.py](audita.py) comprueba trabajo, calor y presión, y [developed.py](developed.py) mide la viruta cada 10 µm y resume intervalos de 100 µm. [side.py](side.py) usa [skin.py](skin.py) para dibujar el contorno exterior.

## Comparar los tres cortes de 1 mm

Desde la raíz, una vez terminados los casos V, ejecuta estas órdenes con NumPy y SciPy.

```sh
set -- runs/V0123 runs/V0124 runs/V0125
for prueba in audita compara campos geometria dispersion pressure; do
  python3 "mpm_apic/checks/$prueba.py" "$@" --out runs/medidas_v
done
python3 mpm_apic/experiment/compare.py runs/medidas_v/fisica.csv runs/medidas_v/resumen.csv runs/comparacion.csv
```

- [Fuerzas](compara.py) y [espesor](campos.py). Se pondera cada fuerza por su duración y se mide la zona entre 50 y 250 µm sobre la pieza.
- [Área](geometria.py), [valores extremos](outliers.py) y [separación](dispersion.py). Se revisan los vecinos iniciales y se buscan grupos separados.
- [Presión entre vecinos](pressure.py) y [a lo largo del tiempo](transient.py). [trace.cpp](trace.cpp) repite pasos guardados y [vecinos.py](vecinos.py) examina los puntos junto al pico.
- [Flujo de metal](flow/Metodo.md). Requiere también Matplotlib. Las [pruebas anteriores](probes/README.md) exploran variantes del contacto.

Para los casos W sigue la [guía de volumen](../Volumen.md). Las [pruebas automáticas](../tests) comprueban la geometría, el contacto y la presión. La comparación con el acero real se hace por separado.
