"""Round 10 of the review: the reviewer's three counterexamples, rebuilt here from the
description in the report (not with the reviewer's scripts), and run against one
tree.  Run it once on the reviewed commit and once on the corrected tree; the two
outputs are in audit/evidence/round11/chk11_before.out and chk11_after.out.

    PYTHONPATH=<tree>/src python audit/checks/chk11.py <tests directory of the corrected tree> <scratch directory> [<directory with the retained Gaussian logs of C>]

The synthetic files are made up in the layout of Gaussian output (N2 at HF/STO-3G:
1.10 A in the optimisation, 1.15 A in the frequency job; SYNTHETIC).  The parts
that need the retained Gaussian log of C are skipped when it is not given.  No
calculation is started.
"""
import contextlib
import io
import json
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import test_review_round11 as T  # noqa: E402  (builders of synthetic files only)
from hr1d import gaussian as G  # noqa: E402
from hr1d import psi4_backend as B  # noqa: E402
from hr1d import smiles as S  # noqa: E402
from hr1d.cli import main  # noqa: E402
from hr1d.species import Species  # noqa: E402

ROOT = Path(tempfile.mkdtemp(dir=sys.argv[2]))
REAL = Path(sys.argv[3]) if len(sys.argv) > 3 else None
B.run = lambda d, **k: (_ for _ in ()).throw(AssertionError("a calculation was started"))
N = [0]


def clean(x):
    return str(x).replace(str(ROOT), "TMP").replace("\n", " ")[:200]


def show(tag, d, log):
    """The file through the reader, a fresh collection and `hr1d g16`."""
    print(f"--- {tag}")
    try:
        r = G.parse_log(log)
        x = r["coords"]
        print(f"  reader  : first atom at ({x[0][0]:.4f}, {x[0][1]:.4f}, {x[0][2]:.4f}); charge {r['charge']}, "
              f"multiplicity {r['mult']}; symmetry number {r['sigma_ext']}; frequency job ended normally: "
              f"{r['frequencies_ended_normally']}")
    except ValueError as e:
        print("  reader  : refused:", clean(str(e).split(".log: ")[-1]))
    for name in ("species.json", S.PROVENANCE):
        (d / name).unlink(missing_ok=True)
    try:
        sp, msgs = S.collect(d)
        if sp is None:
            print("  library : not built:", clean(" | ".join(map(str, msgs)))[-170:])
        else:
            status = json.loads((d / S.PROVENANCE).read_text())["status"]
            print(f"  library : {status}; S(300 K) = {Species.from_dict(sp).thermo(300.0)['S']:.10f} cal/mol/K; "
                  f"modes replaced {[r['frequency'] for r in sp['rotors']]}")
    except ValueError as e:
        print("  library : refused:", clean(e)[-170:])
    out = ROOT / "alone.json"
    out.unlink(missing_ok=True)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        try:
            main(["g16", str(log), "-o", str(out)])
        except (SystemExit, ValueError):
            pass
    print("  hr1d g16: species written" if out.exists() else "  hr1d g16: nothing written")


def n2(tag, text):
    N[0] += 1
    _, d, log = T.n2(ROOT / f"lib{N[0]}", text)
    show(tag, d, log)


def c(tag, lines):
    d = ROOT / "C"
    if d.exists():
        shutil.rmtree(d)                                    # a directory this script made, inside ROOT
    shutil.copytree(REAL, d)
    log = d / "C_optfreq.log"
    log.write_text("\n".join(lines) + "\n")
    show(tag, d, log)


print("=== A1 (M26): charge, multiplicity and symmetry number in a title or an archive entry.  SYNTHETIC N2")
n2("intact pair, with a title", T.FIRST + T.titled(T.fjob(), " frequencies of nitrogen"))
n2("frequency job states nothing; plain title", T.FIRST + T.titled(T.fjob(state=False), " frequencies of nitrogen"))
n2("frequency job states nothing; title 'reference only Charge =  0 Multiplicity = 1'",
   T.FIRST + T.titled(T.fjob(state=False), " reference only Charge =  0 Multiplicity = 1"))
n2("frequency job states nothing; title ' Charge =  0 Multiplicity = 1'",
   T.FIRST + T.titled(T.fjob(state=False), T.STATE.format(1)))
n2("frequency job states 0, 1; title ' Charge =  0 Multiplicity = 3'", T.FIRST + T.titled(T.fjob(), T.STATE.format(3)))
plain, cases = T._sigma_cases()
n2("no symmetry number printed; plain title", plain)
for name, text in cases.items():
    n2(f"no symmetry number printed; 'Rotational symmetry number  4.' in: {name}", text)
n2("symmetry number 2 printed; title 'Rotational symmetry number  4.'", T.FIRST + T.titled(T.fjob(), T.SIGMA4))

print("\n=== A2 (M23): a fragment of another calculation after the frequency section.  SYNTHETIC N2")
n2("frequency job without its termination line (the cut alone)", T.FIRST + T.CUT)
for name, frag in T.FRAGMENTS.items():
    n2(f"cut, then: {name}, termination line", T.FIRST + T.CUT + "\n".join(frag) + "\n" + T.END + "\n")
n2("frequency job states nothing; cut, then: state, geometry, energy, termination line",
   T.FIRST + T.fjob(state=False)[:-len(T.END) - 1] + "\n".join(T.FRAGMENTS["state, geometry, energy"]) + "\n" + T.END + "\n")
n2("no symmetry number printed; cut, then: geometry, energy, 'Rotational symmetry number  4.', termination line",
   T.FIRST + T.fjob(sigma=None)[:-len(T.END) - 1]
   + "\n".join(T.FRAGMENTS["geometry and energy"] + [T.SIGMA4]) + "\n" + T.END + "\n")

print("\n=== A3 (M22): the order of the two orientation tables.  SYNTHETIC N2 (input along x, standard along z, modes along z)")
for tables in (("Input", "Standard"), ("Standard", "Input"), ("Input",)):
    n2(f"tables of the frequency job: {', '.join(tables)}", T.job(**T.OPT) + T.fq(1.15, tables=tables, coords=T.FRAMES))
n2("standard orientation at 1.22 A, then input orientation at 1.15 A (another structure)",
   T.FIRST + T.fjob(seq=(("Standard", 1.22), ("Input", 1.15), -109.1)))

if REAL is None:
    print("\n(the retained log of C was not given: the real-log parts are skipped)")
    sys.exit(0)
ln = (REAL / "C_optfreq.log").read_text(errors="replace").splitlines()
assert ln[2032] == " Charge =  0 Multiplicity = 2" and ln[3035] == " Rotational symmetry number  1."
print("\n=== the retained log of C (this work's Gaussian 16 cross-check), edited copies")
c("intact", ln)
c("A1: statement of the frequency job (line 2033) deleted", ln[:2032] + ln[2033:])
c("A1: line 2033 deleted; title (line 2030) 'reference only Charge =  0 Multiplicity = 2'",
  ln[:2029] + [" reference only Charge =  0 Multiplicity = 2"] + ln[2030:2032] + ln[2033:])
c("A1: line 2033 deleted; title ' Charge =  0 Multiplicity = 2'",
  ln[:2029] + [" Charge =  0 Multiplicity = 2"] + ln[2030:2032] + ln[2033:])
c("A1: symmetry number (line 3036) deleted", ln[:3035] + ln[3036:])
c("A1: line 3036 deleted; title 'Rotational symmetry number  4.'", ln[:2029] + [T.SIGMA4] + ln[2030:3035] + ln[3036:])
frag = [ln[2032]] + ln[281:300] + [ln[2293].replace("1077.09025028", "1077.99025028"), ln[-1]]
c("A2: last line removed (the cut alone)", ln[:-1])
c("A2: last line replaced by: state, an orientation table of the optimisation, another SCF energy, termination line",
  ln[:-1] + frag)
c("A2: the same, and line 2033 deleted", ln[:2032] + ln[2033:-1] + frag)
c("A2: the same fragment with 'Rotational symmetry number  4.', and line 3036 deleted",
  ln[:3035] + ln[3036:-1] + frag[:-1] + [T.SIGMA4, ln[-1]])
i, s = ln[2149:2168], ln[2203:2222]
assert "Input orientation" in i[0] and "Standard orientation" in s[0]
c("A3: the two orientation tables of the frequency job exchanged (lines 2150-2168 and 2204-2222)",
  ln[:2149] + s + ln[2168:2203] + i + ln[2222:])
