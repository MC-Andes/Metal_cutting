# Repetir el corte y generar el GIF

Ejecuta los comandos desde la raíz. Usa carpetas nuevas para conservar los resultados anteriores.

## 1. Probar en el equipo local

Con Python 3.9 o posterior y un compilador C++17, ejecuta la primera línea para revisar el programa. La segunda deja un ejemplo corto en `runs/prueba`.

```sh
bash mpm_apic/check.sh
python3 mpm_apic/run.py W0124 runs/prueba --smoke
```

El ejemplo avanza 0,1 µm. Para llegar a 1 mm, quita `--smoke` y elige otra carpeta. Los cálculos completos pueden tardar horas.

## 2. Simular 3,2 mm en Hypatia

En el nodo de acceso, envía el primer tramo al sistema de trabajos Slurm.

```sh
python3 mpm_apic/long_run.py D0124 runs --slurm
```

**Espera a que termine D0124** antes de enviar la continuación.

```sh
python3 mpm_apic/long_run.py L0124 runs --slurm
```

D inicia una pieza de 2,5 mm. L recupera la imagen 230 y deja espacio bajo el borde para que la viruta se doble. [restart.hpp](restart.hpp) comprueba que los puntos y la imagen coincidan. Conserva ambos directorios en el mismo equipo. Sin `--slurm`, el comando solo prepara los archivos.

## 3. Medir y animar

Cuando termine L, desde un entorno de Python con [estas dependencias](requirements.txt), ejecuta lo siguiente.

```sh
python3 -m pip install -r mpm_apic/requirements.txt
python3 mpm_apic/checks/join.py runs/D0124 runs/L0124 joined/L0124
python3 mpm_apic/checks/audita.py joined/L0124 --out runs/balances
python3 mpm_apic/checks/developed.py joined/L0124 --out runs/medidas
python3 mpm_apic/checks/side.py joined/L0124 runs/L0124_exterior --exterior
```

Abre `runs/L0124_exterior.gif` o el MP4. Cada imagen representa 10 µm de avance. El contorno se suaviza para mostrar la superficie, por eso las medidas se toman directamente de los puntos. La carpeta `joined` enlaza los archivos originales.

Para repetir los otros dos ensayos, cambia **0124** en todos los comandos por **0123** o **0125**. Consulta los [resultados](results_developed/Informe.md) y la [lista de casos](casos/README.md).
