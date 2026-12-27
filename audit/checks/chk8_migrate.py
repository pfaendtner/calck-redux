"""Round 8: three points of the migration history that the reviewer's seventh round
corrected (supplements chk6_migrate.py and chk7_migrate.py).

usage: python -B audit/checks/chk8_migrate.py make DIR     (once, with this checkout)
       python -B audit/checks/chk8_migrate.py run DIR TREE (for each version)

`make` writes one synthetic Gaussian frequency log and one synthetic relaxed scan of
seven intervals (step 360/7, printed by Gaussian as 51.4286) for ethane into DIR,
with the fixtures of this checkout's tests.  `run` gives those same two files to
the Gaussian reader of TREE, twice: through the command `hr1d g16`, which every
version has, and through the library (smiles.collect on a copy of the entry); it says whether TREE's harmonic oscillator has an `lnq` attribute, and prints the
lines of TREE's Psi4 backend that write its two records, so that what a record of
that version holds can be read off.  No calculation is started.
"""
import contextlib
import io
import json
import re
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parents[2]
MODE, DIR = sys.argv[1], Path(sys.argv[2]).resolve()
TREE = HERE if MODE == "make" else Path(sys.argv[3]).resolve()
sys.path[:0] = [str(TREE / "src"), str(HERE / "tests")]
warnings.simplefilter("ignore")

import hr1d                                           # noqa: E402

assert Path(hr1d.__file__).resolve().is_relative_to(TREE), hr1d.__file__

if MODE == "make":
    from test_review_round5 import _entry
    S, d = _entry(DIR / "lib", backend="g16", step=360.0 / 7)
    for q in sorted(d.glob("*.log")):
        (DIR / q.name).write_bytes(q.read_bytes())
        print("wrote", q.name)
    sys.exit(0)

print(f"# hr1d {hr1d.__version__}")
from hr1d.cli import main                             # noqa: E402
from hr1d.thermo import harmonic_oscillator           # noqa: E402

print("\n## the harmonic oscillator's result: has it an attribute lnq?")
r = harmonic_oscillator(100.0, 300.0)
print("fields:", ", ".join(getattr(r, "_fields", None) or sorted(vars(r))), "| lnq:", hasattr(r, "lnq"))

print("\n## the same seven-interval Gaussian scan (step printed as 51.4286), read by `hr1d g16`")
out = DIR / f"seven_{hr1d.__version__}_{abs(hash(str(TREE))) % 10**6}.json"
err = io.StringIO()
try:
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
        main(["g16", str(DIR / "ethane_optfreq.log"), "--scan", str(DIR / "ethane_scan1.log"),
              "--sigma", "3", "-o", str(out)])
    sp = json.loads(out.read_text())
    th = sp["rotors"][0]["theta_deg"]
    print(f"accepted: {len(th)} points, last angle {th[-1]!r}")
except SystemExit as e:
    print("refused:", re.sub(r"\S*/", "", str(e.code))[:300])
except Exception as e:                                # the result on that version, whatever it is
    print(f"{type(e).__name__}: {re.sub(chr(92) + 'S*/', '', str(e))[:300]}")
for ln in err.getvalue().splitlines():
    print("   stderr:", re.sub(r"\S*/", "", ln)[:300])

print("\n## the same scan in a library entry (meta.json: step 360/7), read by smiles.collect")
import shutil                                         # noqa: E402
import tempfile                                       # noqa: E402
from hr1d import smiles as S                          # noqa: E402
work = Path(tempfile.mkdtemp(dir=DIR)) / "ethane"     # left in DIR
shutil.copytree(DIR / "lib" / "ethane", work,
                ignore=shutil.ignore_patterns("species.json", "species.provenance.json"))
try:
    res = S.collect(work)
    sp, msgs = res if isinstance(res, tuple) else (res, [])
    if sp is None:
        print("refused:", "; ".join(re.sub(r"\S*/", "", str(m))[:300] for m in msgs))
    else:
        sp = sp if isinstance(sp, dict) else json.loads(Path(sp).read_text())
        th = sp["rotors"][0]["theta_deg"]
        print(f"accepted: {len(th)} points, last angle {th[-1]!r}")
        for m in msgs:
            print("   message:", re.sub(r"\S*/", "", str(m))[:300])
except SystemExit as e:
    print("refused:", re.sub(r"\S*/", "", str(e.code))[:300])
except Exception as e:                                # the result on that version, whatever it is
    print(f"{type(e).__name__}: {re.sub(chr(92) + 'S*/', '', str(e))[:300]}")

print("\n## what the Psi4 backend of this version writes (source lines of psi4_backend.py)")
src = (TREE / "src/hr1d/psi4_backend.py").read_text().splitlines()
for n, ln in enumerate(src):
    if "json.dumps(" in ln or re.search(r'freq = \{|"step_deg"|"method": meta|"coords": geoms', ln):
        print(f"   {n + 1}: {ln.strip()[:150]}")
txt = "\n".join(src)
m = re.search(r"freq = \{.*?\}", txt, re.S)
print("frequency record names its level:", bool(m and '"method"' in m.group(0)))
scan = txt[txt.index("theta_deg"):] if "theta_deg" in txt else ""
print("scan record names its level:", '"method": meta["method"]' in scan)
print("scan record holds the geometry of every point:", '"coords": geoms' in scan)
