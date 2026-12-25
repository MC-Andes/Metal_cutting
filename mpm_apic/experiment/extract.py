"""Extract the Ck45 data of Klippel et al. (2024), DOI 10.1007/s00170-024-14597-2.
Table 18, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ .
Usage: python extract.py final.pdf out_directory  (requires pdftotext)
"""

from pathlib import Path
import csv
import hashlib
import re
import subprocess
import sys

source = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
print("PDF sha256", hashlib.sha256(source.read_bytes()).hexdigest())
pages = subprocess.check_output(["pdftotext", "-layout", str(source), "-"]).decode().split("\f")
header = (
    "test_id vc_m_min feed_mm_rev Fc_N_per_mm sd_Fc_N_per_mm Ff_N_per_mm sd_Ff_N_per_mm "
    "edge_radius_um sd_edge_radius_um avg_chip_um sd_avg_chip_um cut_length_mm wear force_status pdf_page"
).split()
rows = []
for i, page in enumerate(pages, 1):
    if "Table 18 " not in page:
        continue
    for line in page.splitlines():
        if not re.match(r"^V\d{4}\s+", line):
            continue
        row = line.replace("−", "-").split(maxsplit=14)
        if not 69 <= int(row[0][1:]) <= 300:
            continue
        if len(row) != 15:
            raise ValueError(line)
        del row[12]  # El color estima la temperatura de la viruta, no la del contacto.
        for value in row[1:12]:
            if value != "-":
                float(value)
        rows.append(["" if x == "-" else x for x in row] + [i])
if [r[0] for r in rows] != [f"V{i:04d}" for i in range(69, 301)]:
    raise ValueError("Unexpected data sequence")
selected = [r for r in rows if float(r[1]) == 30 and float(r[2]) == 0.1]
assert [r[0] for r in selected] == ["V0123", "V0124", "V0125"]
for name, data in [("ck45_table18.csv", rows), ("ck45_30mmin.csv", selected)]:
    with (out / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)
