# Cómo se forma una viruta de acero

Una herramienta avanza sobre una pieza de acero Ck45. El modelo sigue pequeños puntos del metal para ver cómo se deforman, se calientan y forman la viruta. Este método se conoce como MPM.

![La viruta se curva al llegar al extremo de la pieza](mpm_apic/results_developed/L0124.png)

En las tres simulaciones de **3,2 mm**, la viruta se dobla sobre el borde y sigue unida a la pieza. El modelo aún sobreestima el espesor y la presión presenta oscilaciones.

## Probar el código

Desde la raíz, con Python 3.9 o posterior, Bash y un compilador C++17, ejecuta `bash mpm_apic/check.sh`. La prueba usa una carpeta temporal y hace dos cortes muy breves.

- [Cómo funciona el modelo y dónde está el código](mpm_apic/README.md)
- [Cómo repetir el corte y crear el GIF](mpm_apic/Desarrollo.md)
- [Resultados y comparación con los ensayos](mpm_apic/results_developed/Informe.md)
- [Modelos anteriores y sus instrucciones](historico/README.md)
