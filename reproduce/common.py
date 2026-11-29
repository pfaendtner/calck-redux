"""Shared helpers for the reproduction scripts."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "reproduce"))
FIG = ROOT / "results" / "figures"
TAB = ROOT / "results" / "tables"
FIG.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

from hr1d.constants import HARTREE_KCAL  # noqa: E402


def load_scan(name):
    """Return (theta_deg, V_kcal, record) for data/scans/<name>.json."""
    rec = json.loads((ROOT / "data" / "scans" / f"{name}.json").read_text())
    th = np.array([p["theta_deg"] for p in rec["points"]])
    e = np.array([p["energy_hartree"] for p in rec["points"]])
    return th, (e - e[0]) * HARTREE_KCAL, rec


def load_json(rel):
    return json.loads((ROOT / rel).read_text())


def write_table(name, text):
    (TAB / name).write_text(text)
    print(text)


def mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"figure.dpi": 150, "font.size": 9, "axes.grid": True,
                         "grid.alpha": 0.3, "savefig.bbox": "tight"})
    return plt
