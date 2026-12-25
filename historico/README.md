# Modelos anteriores

Para simular la viruta usa [el modelo actual](../mpm_apic/README.md). Aquí se conservan dos etapas del proyecto. Ejecuta sus comandos desde `historico/`. Cada modelo usa sus propios archivos de reinicio.

## Corte con cuatro esquinas (Q4)

Cada porción del metal tiene cuatro esquinas que se mueven con el material. La cuadrícula recibe sus fuerzas y devuelve el movimiento. El programa reduce el paso de tiempo cuando cuesta equilibrar las fuerzas. La [guía de Q4](RUN_MPM.md) explica cómo preparar, probar y reanudar el cálculo.

| Carpeta | Qué contiene |
|---|---|
| [cutting2d](cutting2d) | Datos de la pieza, propiedades del acero, movimiento y balance de energía. |
| [constitutive](constitutive) | Cálculo de cuánto se recupera el acero y cuánto se deforma permanentemente. |
| [verification/cutting2d](verification/cutting2d) | `cpdi_mpm_candidate` dirige los pasos. `direct_q4_candidate` calcula las fuerzas y el calor. Los demás módulos revisan forma, apoyo, rozamiento y equilibrio. |
| [reports](reports/corte_desarrollado_numerico_20260910/formulacion) | Programas que guardan una copia de las fuentes y comprueban que el reinicio usa el mismo entorno. |

## Preparación de casos con Kratos

[Los scripts](scripts) generan datos de una pieza dividida en elementos y resumen fuerzas, energía y espesor. El [informe](reports/informe_tecnico_es.md) explica qué falta para ejecutar el ejemplo original.

```sh
python3 scripts/audit_legacy_cutting_example.py
python3 scripts/generate_repro_case.py
KRATOS_ROOT=/ruta/a/kratos bash scripts/run_case.sh quick
```

La segunda orden regenera [quick y reference](cases/cutting2d). Para resumir una ejecución usa `python3 scripts/postprocess_cutting_metrics.py --help`.
