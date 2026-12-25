# Cómo se forma una viruta de acero

Una herramienta avanza sobre una pieza de acero Ck45. El modelo sigue pequeños puntos del metal para ver cómo se deforman, se calientan y forman la viruta. Este método se conoce como MPM.

En las tres simulaciones de **3,2 mm**, la viruta se dobla sobre el borde y sigue unida a la pieza. El modelo aún sobreestima el espesor y la presión presenta oscilaciones.

## Deformación plástica y temperatura

Los tres cortes se simularon a 30 m/min con distintos radios de filo. Cada escala se mantiene fija entre casos. El máximo corresponde al valor más alto entre las partículas de cada fotograma.

<details open>
<summary><strong>V0124 · Radio de filo de 39,0 µm</strong></summary>

![Deformación plástica equivalente acumulada en V0124](mpm_apic/results_developed/gif/L0124_Plastica.gif)

![Temperatura del acero en V0124 en grados Celsius](mpm_apic/results_developed/gif/L0124_Temperatura.gif)

</details>

<details>
<summary><strong>V0123 · Radio de filo de 43,1 µm</strong></summary>

![Deformación plástica equivalente acumulada en V0123](mpm_apic/results_developed/gif/L0123_Plastica.gif)

![Temperatura del acero en V0123 en grados Celsius](mpm_apic/results_developed/gif/L0123_Temperatura.gif)

</details>

<details>
<summary><strong>V0125 · Radio de filo de 38,4 µm</strong></summary>

![Deformación plástica equivalente acumulada en V0125](mpm_apic/results_developed/gif/L0125_Plastica.gif)

![Temperatura del acero en V0125 en grados Celsius](mpm_apic/results_developed/gif/L0125_Temperatura.gif)

</details>

## Probar el código

Desde la raíz, con Python 3.9 o posterior, Bash y un compilador C++17, ejecuta `bash mpm_apic/check.sh`. La prueba usa una carpeta temporal y hace dos cortes muy breves.

- [Cómo funciona el modelo y dónde está el código](mpm_apic/README.md)
- [Cómo repetir el corte y crear el GIF](mpm_apic/Desarrollo.md)
- [Resultados y comparación con los ensayos](mpm_apic/results_developed/Informe.md)
- [Modelos anteriores y sus instrucciones](historico/README.md)
