# Metal_cutting

## MPM para formación de viruta

[Desarrollo y salida de la viruta a 3,2 mm](mpm_apic/results_developed/Informe.md) · [Reproducción de las simulaciones y del GIF](mpm_apic/Desarrollo.md)

La [campaña de volumen y presión](mpm_apic/results_bulk/Informe.md) repite tres ensayos a 1 mm con masa física e incluye [instrucciones de verificación](mpm_apic/Volumen.md).

La [ruta APIC explícita en C++17](mpm_apic/README.md) incluye los casos de Klippel V0123–V0125 y pruebas de contacto. El [informe de validación](mpm_apic/results_1mm/Informe.md) reúne fuerzas, presión, espesor y limitaciones. El [modelo MPM de dominios Q4](RUN_MPM.md) conserva su lanzador y su esquema de reinicio independientes.

## Caso de corte ortogonal 2D en Kratos (PFEM Solid)

## Archivos clave

- `cases/cutting2d/case_parameters.json`: parámetros centralizados.
- `scripts/audit_legacy_cutting_example.py`: auditoría automática del caso legacy `cutting_test_rigid_2D.gid`.
- `scripts/generate_repro_case.py`: genera `quick` y `reference`.
- `scripts/run_case.sh`: ejecuta un caso con `KRATOS_ROOT`.
- `scripts/postprocess_cutting_metrics.py`: calcula métricas de fuerzas, energía y viruta.
- `reports/informe_tecnico_es.md`: informe técnico en español.

## Flujo rápido

```bash
python3 scripts/audit_legacy_cutting_example.py
python3 scripts/generate_repro_case.py
KRATOS_ROOT=/ruta/a/kratos scripts/run_case.sh quick
```

Postproceso:

```bash
python3 scripts/postprocess_cutting_metrics.py \
  --forces /ruta/forces.csv \
  --energies /ruta/energies.csv \
  --chip /ruta/chip.csv \
  --transient-cutoff-time 1.2e-5 \
  --output /ruta/summary.json
```
