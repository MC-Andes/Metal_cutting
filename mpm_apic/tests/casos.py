"""Comprueba los datos de entrada sin ejecutar las simulaciones largas."""

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import long_run
import run


class Casos(unittest.TestCase):
    def test_masa_y_continuacion(self):
        cortos = run.check_inputs()
        largos = long_run.manifests()
        for datos in [*cortos.values(), *(p for p, _ in largos.values())]:
            self.assertEqual(float(datos[2]), 1, "La masa debe ser física")
        for numero in ("0123", "0124", "0125"):
            inicio, _ = largos["D" + numero]
            final, modo = largos["L" + numero]
            self.assertEqual(modo, "free")
            self.assertEqual(final[20], "../D" + numero)
            self.assertEqual(float(inicio[9]), int(final[19]) * float(final[8]))
            self.assertEqual(float(final[9]), 3200)
            self.assertEqual(inicio[18], final[18])

    def test_protege_resultados(self):
        with tempfile.TemporaryDirectory() as carpeta:
            destino = Path(carpeta) / "W0124"
            datos = run.check_inputs()["W0124"]
            run.prepare(destino, datos, "run.sh")
            with self.assertRaises(FileExistsError):
                run.prepare(destino, [], "run.sh")
            self.assertEqual((destino / "inputs").read_text().split(), datos)


if __name__ == "__main__":
    unittest.main()
