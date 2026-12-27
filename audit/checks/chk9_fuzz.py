"""Round 8 of the review: every field of the meta.json of a prepared entry (CCN, both
programs) replaced by thirteen values of a wrong type, or removed, and the entry then
used through plan, lookup, collection, `hr1d smiles run`, the backend and `hr1d rxn`.
A trap stands in place of the set-up of Psi4; no calculation is started.  Prints
every call that ends in a Python error other than the refusals (ValueError,
SystemExit) and every call that reaches the trap.

    PYTHONPATH=<tree>/src python -B audit/checks/chk9_fuzz.py <scratch directory>
"""
import sys, json, copy, contextlib, io, tempfile
from pathlib import Path
from hr1d import smiles as L, psi4_backend as B
from hr1d.cli import main
sys.modules["psi4"] = type(sys)("psi4")
calls = []
def stop(*a, **k):
    calls.append(1); raise ValueError("setup trap")
B._setup = stop
root = Path(tempfile.mkdtemp(dir=sys.argv[1]))
BAD = [None, [], {}, "x", 1.5, True, [[]], {"a": 1}, float("nan"), -1, 0, [1, 2], ""]
n = crashes = setups = 0
for backend in ("psi4", "g16"):
    lib = root / backend
    d = L.prepare("CCN", lib, backend=backend); p = d / "meta.json"; m = json.loads(p.read_text())
    (lib / "index.json").write_text(json.dumps({m["canonical_smiles"]: d.name}))
    fields = [(k,) for k in m] + [("rotors", 0, k) for k in list(m["rotors"][0]) + ["mode"]] + [("rotors", 0), ("coords", 0), ("coords", 0, 0), ("symbols", 0), ("rotors", 0, "dihedral", 0)]
    for f in fields:
        for bad in BAD + ["<absent>"]:
            x = copy.deepcopy(m); t = x
            for k in f[:-1]: t = t[k]
            if bad == "<absent>":
                if isinstance(t, dict): t.pop(f[-1], None)
                else: continue
            else: t[f[-1]] = bad
            try: p.write_text(json.dumps(x))
            except ValueError: continue
            for action, fn in [("plan", lambda: L.plan("CCN", lib, backend=backend)), ("ensure", lambda: L.ensure("CCN", lib, backend=backend)),
                               ("collect", lambda: L.collect(d)), ("cli", lambda: main(["smiles", "run", str(d)])), ("backend", lambda: B.run(d)),
                               ("rxn", lambda: main(["rxn", "CCN>>CCN", "--lib", str(lib), "--backend", backend]))]:
                calls.clear(); n += 1
                with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                    try: fn()
                    except (ValueError, SystemExit): pass
                    except Exception as e:
                        crashes += 1; print("CRASH", backend, f, repr(bad), action, type(e).__name__, str(e)[:70], file=sys.__stdout__)
                if calls and bad != "<absent>" or (calls and f != ("backend",) and f[0] not in ("formula", "note", "smiles", "created", "hr1d_version")):
                    setups += 1; print("SETUP", backend, f, repr(bad), action, file=sys.__stdout__)
    p.write_text(json.dumps(m))
print(n, "calls;", crashes, "crashes;", setups, "reached setup")
