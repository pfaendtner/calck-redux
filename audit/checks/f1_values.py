"""Print the reaction-example numbers used to check finding F1, unrounded, as JSON.
usage: python audit/checks/f1_values.py [repository root]   (reads only)"""
import hashlib, json, pathlib, sys
root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[2])
sys.path.insert(0, str(root / "src"))
from hr1d.reaction import Reaction
out = {"files": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                 for p in sorted((root / "examples" / "data").iterdir()) if p.is_file()}}
try:
    rx = Reaction.from_json(root / "examples" / "data" / "reaction_B.json")
    for T in (298.15, 600.0, 1000.0):
        t, k = rx.thermo(T), rx.kinetics(T)
        out[str(T)] = {"dH": t["dH"], "dG": t["dG"], "lnk_f": k["forward"]["lnk"], "lnk_r": k["reverse"]["lnk"]}
except Exception as ex:                      # report, do not hide
    out["error"] = f"{type(ex).__name__}: {ex}"
print(json.dumps(out, indent=1))
