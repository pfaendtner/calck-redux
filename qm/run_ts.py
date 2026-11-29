"""Transition-state pipelines for Sect. 5.1 / Fig. 4 of the paper.

  A : 1,3-H shift in 2-propylperoxy, (CH3)2CH-OO. -> [TS] ; ring atoms 1-4
      (C1, O2, O3, H4); rotor = methyl about the 1-5 bond.
  B : CH3C.HCl + CH2=CHCl addition TS; forming bond 4-3 is the rotor axis.

Stages (each is skipped if its output already exists):
  pre    constrained minimisation with the reactive distances frozen
  hess   Hessian at the pre-optimised structure
  ts     saddle-point optimisation, then frequencies (one imaginary mode)
  frozen relaxed scan with the TS-defining atoms frozen ("frozen TS")
  reopt  scan re-optimising the saddle point at every angle

usage: python qm/run_ts.py A|B [stage ...] [--threads N]
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import driver
from driver import ROOT

DEF = {
    "A": dict(guess="qm/inputs/TSA_guess.json",
              pre_freeze=[(1, 4), (3, 4), (2, 3)],
              # all six distances among ring atoms 1-4 => ring internally rigid
              ts_freeze=[(1, 2), (2, 3), (3, 4), (1, 4), (1, 3), (2, 4)],
              dihedral=(2, 1, 5, 7), step=30.0),
    "B": dict(guess="qm/inputs/TSB_guess.json",
              pre_freeze=[(4, 3)], ts_freeze=[(4, 3)],
              dihedral=(5, 4, 3, 2), step=30.0),
}
EXTRA = {"soscf": True}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=DEF)
    ap.add_argument("stages", nargs="*", default=["pre", "hess", "ts", "frozen", "reopt"])
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--method", default="b3lyp")
    ap.add_argument("--basis", default="cbsb7")
    a = ap.parse_args()
    d, th = DEF[a.which], a.threads
    tag = f"TS{a.which}_{a.method}_{a.basis.replace('(', '').replace(')', '')}"
    S = ROOT / "data" / "structures"
    F = ROOT / "data" / "freqs"
    kw = dict(method=a.method, basis=a.basis, threads=th, extra=EXTRA)

    def cached(path, fn):
        if path.exists():
            return driver.load(path)
        r = fn()
        driver.save(r, path)
        return r

    g = driver.load(ROOT / d["guess"])
    if "pre" in a.stages:
        pre = cached(S / f"{tag}_pre.json", lambda: driver.optimize(
            f"{tag}_pre", g["symbols"], g["coords"], 0, 2,
            frozen_distances=d["pre_freeze"], **kw))
    if "hess" in a.stages:
        pre = driver.load(S / f"{tag}_pre.json")
        hpre = cached(F / f"{tag}_pre.json", lambda: driver.frequencies(
            f"{tag}_pre_freq", pre["symbols"], pre["coords"], 0, 2, **kw))
        print("pre-structure lowest modes:", np.round(hpre["frequencies_cm"][:4], 1))
    if "ts" in a.stages:
        pre, hpre = driver.load(S / f"{tag}_pre.json"), driver.load(F / f"{tag}_pre.json")
        ts = cached(S / f"{tag}.json", lambda: driver.optimize(
            tag, pre["symbols"], pre["coords"], 0, 2, ts=True,
            hessian_file=ROOT / hpre["hessian_file"], **kw))
        fts = cached(F / f"{tag}.json", lambda: driver.frequencies(
            f"{tag}_freq", ts["symbols"], ts["coords"], 0, 2, **kw))
        print("TS lowest modes:", np.round(fts["frequencies_cm"][:5], 1))
    if "frozen" in a.stages:
        ts = driver.load(S / f"{tag}.json")
        driver.scan(f"{tag}_frozenTS_s30", ts, d["dihedral"], d["step"],
                    frozen_distances=d["ts_freeze"], threads=th, extra=EXTRA)
    if "reopt" in a.stages:
        ts, fts = driver.load(S / f"{tag}.json"), driver.load(F / f"{tag}.json")
        driver.scan(f"{tag}_reoptTS_s30", ts, d["dihedral"], d["step"], ts=True,
                    hessian_file=ROOT / fts["hessian_file"], threads=th, extra=EXTRA)


if __name__ == "__main__":
    main()
