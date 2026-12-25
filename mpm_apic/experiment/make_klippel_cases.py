"""Build the three Ck45 inputs closest in speed to the original f=0.1 mm case.

Use python make_klippel_cases.py mpm_ck45_current.json ck45_30mmin.csv cases
Refs. Klippel et al. (2024), doi:10.1007/s00170-024-14597-2, tables 2, 16, 18.
"""

import copy
import csv
import json
import math
from decimal import Decimal
from pathlib import Path
import sys


def make_case(template, row):
    if (
        row["force_status"] != "ok"
        or row["test_id"] not in {"V0123", "V0124", "V0125"}
        or float(row["vc_m_min"]) != 30
        or float(row["feed_mm_rev"]) != 0.1
    ):
        raise ValueError("Expected a 30 m/min Ck45 record V0123–V0125")
    case = copy.deepcopy(template)
    name = "ck45_klippel_" + row["test_id"] + "_1mm"
    case["case_id"] = name
    g = case["geometry"]
    g.update(
        width=1e-3,
        rake_angle_deg=0.0,
        clearance_angle_deg=7.0,
        edge_radius=float(Decimal(row["edge_radius_um"]) / 1000000),
        uncut_thickness=float(Decimal(row["feed_mm_rev"]) / 1000),
        tool_speed=float(row["vc_m_min"]) / 60.0,
        initial_gap=0.0,
    )
    end = 1e-3 / g["tool_speed"]
    s = case["solver"]
    s.update(t_end=end, max_steps=max(s["max_steps"], math.ceil(2 * end / s["dt_max"])))
    case["output"].update(directory="./runs/" + name, interval=end / 1000)
    case["metadata"] = {
        "status": "prepared",
        "resolution_status": "unverified",
        "purpose": "Dry cutting, Klippel et al. (2024) " + row["test_id"] + ", first 1 mm only",
        "family": "klippel_2024_ck45_30mmin",
        "baseline_id": template["case_id"],
        "source_plan": "https://doi.org/10.1007/s00170-024-14597-2",
        "variation": {k: v for k, v in g.items() if v != template["geometry"][k]},
        "assumptions": [
            "Table 2 tool angles and Table 18 test-specific mean radius, speed and feed. Width is normalized to 1 mm.",
            "Plane strain, stationary rectangular stock and rigid translating tool approximate dry turning of a thin-walled cylinder.",
            "Material parameters use the Jaspers AISI 1045 proxy. Friction, heat partition and support conditions are exploratory.",
            "No damage, built-up edge model, wear evolution or self-contact. The initial 1 mm does not establish steady cutting.",
        ],
    }
    return case


def main(template_path, csv_path, directory):
    template = json.loads(Path(template_path).read_text())
    with Path(csv_path).open(newline="") as f:
        cases = [make_case(template, row) for row in csv.DictReader(f)]
    if len(cases) != 3 or len({c["case_id"] for c in cases}) != 3:
        raise ValueError("Expected three distinct records")
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    for case in cases:
        (out / (case["case_id"] + ".json")).write_text(json.dumps(case, indent=2) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
