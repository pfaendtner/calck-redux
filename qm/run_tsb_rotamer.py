"""Relocate TS B at its lower rotamer.

The frozen-TS scan of the first TS B saddle point (data/scans/
TSB_b3lyp_cbsb7_frozenTS_s30.json) has a point 0.45 kcal/mol below the saddle
at 240 deg.  This script starts from that point: Hessian, saddle-point
optimisation, frequencies, and a frozen-TS scan about the new saddle.
Outputs carry the tag TSB2.

usage: python qm/run_tsb_rotamer.py [--threads N] [--start-angle 240]
"""
import argparse, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import driver
from driver import ROOT
from run_ts import DEF, EXTRA

ap = argparse.ArgumentParser()
ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--start-angle", type=float, default=240.0)
a = ap.parse_args()
d, tag = DEF["B"], "TSB2_b3lyp_cbsb7"
S, F = ROOT / "data" / "structures", ROOT / "data" / "freqs"
kw = dict(method="b3lyp", basis="cbsb7", threads=a.threads, extra=EXTRA)


def cached(path, fn):
    if path.exists():
        return driver.load(path)
    r = fn()
    driver.save(r, path)
    return r


fro = driver.load(ROOT / "data" / "scans" / "TSB_b3lyp_cbsb7_frozenTS_s30.json")
pt = min(fro["points"], key=lambda p: abs(p["theta_deg"] - a.start_angle))
sym = fro["symbols"]
hpre = cached(F / f"{tag}_pre.json", lambda: driver.frequencies(
    f"{tag}_pre_freq", sym, pt["coords"], 0, 2, **kw))
print("start-structure lowest modes:", np.round(hpre["frequencies_cm"][:4], 1), flush=True)
ts = cached(S / f"{tag}.json", lambda: driver.optimize(
    tag, sym, pt["coords"], 0, 2, ts=True, hessian_file=ROOT / hpre["hessian_file"], **kw))
fts = cached(F / f"{tag}.json", lambda: driver.frequencies(
    f"{tag}_freq", ts["symbols"], ts["coords"], 0, 2, **kw))
print("TS lowest modes:", np.round(fts["frequencies_cm"][:5], 1), "E =", fts["energy_hartree"], flush=True)
driver.scan(f"{tag}_frozenTS_s30", ts, d["dihedral"], d["step"],
            frozen_distances=d["ts_freeze"], threads=a.threads, extra=EXTRA)
