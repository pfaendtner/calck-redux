"""Diagnostic for the two rotors where the paper's dispersion-corrected
barriers differ from ours (butane, 1,2-dichloroethane): optimise the gauche
conformer at the two D3 levels, so the barrier can also be expressed relative
to gauche instead of anti.  Output: data/gauche_check.json
"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import barriers as B
from barriers import driver, ROOT, KJ

out = HERE / "data" / "gauche_check.json"
res = json.loads(out.read_text()) if out.exists() else {}
for name in ("dichloroethane", "butane"):
    rec = json.loads((HERE / "data" / f"{name}.json").read_text())
    if name == "dichloroethane":
        start = rec["min_I"]["coords"]          # the RDKit start relaxed to gauche
    else:
        sc = json.loads((ROOT / "data" / "scans" / f"J_{name}_I_s15.json").read_text())
        start = sc["points"][8]["coords"]       # 120 degrees from anti
    r = res.setdefault(name, {})
    for lev in ("I", "ID", "IV", "VD"):
        if lev not in r:
            m, bs = B.LEVELS[lev]
            g = driver.optimize(f"J_{name}_gauche_{lev}", rec["symbols"], start, 0, 1, m, bs,
                                threads=2, memory="6 GB")
            anti = rec.get("min_I_lower", rec["min_I"]) if lev == "I" else rec[f"min_{lev}"]
            r[lev] = {"energy_hartree": g["energy_hartree"], "coords": g["coords"],
                      "gauche_minus_anti_kJ": (g["energy_hartree"] - anti["energy_hartree"]) * KJ}
            out.write_text(json.dumps(res, indent=1))
        print(name, lev, round(r[lev]["gauche_minus_anti_kJ"], 2), flush=True)
