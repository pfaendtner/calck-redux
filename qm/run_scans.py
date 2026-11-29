"""Queue of relaxed scans on structure C.  Restartable; runs jobs in parallel.

usage: python qm/run_scans.py PHASE [--workers 3] [--threads 3]

phases
  base     B3LYP/CBSB7, 30 deg, all three rotors            (Figs. 6, 7; Tables 2, 3)
  steps    B3LYP/CBSB7, 15 and 40 deg, rotors 4-3 and 2-3   (Fig. 6, Table 2)
  fine5    B3LYP/CBSB7, 5 deg, rotors 4-3 and 2-3
  fine1    B3LYP/CBSB7, 1 deg, rotors 4-3 and 2-3           (the paper's reference)
  levels   HF, MP2, B3LYP x 3-21G, 6-31G(d), CBSB7: optimise, then 30 deg
           scans of rotors 4-3 and 4-5                       (Fig. 5, Table 1)
"""
import argparse, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rotors import ROTORS

ROOT = Path(__file__).resolve().parents[1]
DRV = [sys.executable, str(ROOT / "qm" / "driver.py")]
BASE = "C_b3lyp_cbsb7"
LEVELS = [(m, b) for m in ("hf", "mp2", "b3lyp") for b in ("3-21g", "6-31g(d)", "cbsb7")]


def tag(m, b):
    return f"C_{m}_{b.replace('(', '').replace(')', '').replace('-', '')}"


def run(cmd, log):
    (ROOT / "logs").mkdir(exist_ok=True)
    with open(ROOT / "logs" / log, "a") as fh:
        return subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=ROOT).returncode


def scan_job(level, rotor, step, threads, method=None, basis=None):
    name = f"{level}_{rotor}_s{step:g}"
    cmd = DRV + ["scan", name, f"data/structures/{level}.json", "--dihedral",
                 *map(str, ROTORS[rotor]["dihedral"]), "--step", str(step),
                 "--threads", str(threads)]
    return lambda: (name, run(cmd, name + ".log"))


def level_job(m, b, threads):
    t = tag(m, b)
    def job():
        if t != BASE and not (ROOT / "data" / "structures" / f"{t}.json").exists():
            rc = run(DRV + ["opt", t, f"data/structures/{BASE}.json", "--method", m,
                            "--basis", b, "--threads", str(threads)], t + ".log")
            if rc:
                return (t, rc)
        rcs = [scan_job(t, r, 30, threads)()[1] for r in ("r43", "r45")]
        return (t, max(rcs))
    return job


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("phase")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--threads", type=int, default=3)
    a = ap.parse_args()
    th = a.threads
    jobs = {
        "base": [scan_job(BASE, r, 30, th) for r in ROTORS],
        "steps": [scan_job(BASE, r, s, th) for s in (15, 40) for r in ("r43", "r23")],
        "fine5": [scan_job(BASE, r, 5, th) for r in ("r43", "r23")],
        "fine1": [scan_job(BASE, r, 1, th) for r in ("r43", "r23")],
        "levels": [level_job(m, b, th) for m, b in LEVELS],
    }[a.phase]
    with ThreadPoolExecutor(a.workers) as ex:
        for name, rc in ex.map(lambda j: j(), jobs):
            print(name, "ok" if rc == 0 else f"FAILED rc={rc}", flush=True)


if __name__ == "__main__":
    main()
