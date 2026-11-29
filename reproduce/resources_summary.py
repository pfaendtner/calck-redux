"""Aggregate the compute ledgers into results/tables/resources.md."""
from common import *
from collections import defaultdict

def category(job):
    if job.startswith("C_conf"): return "conformer search (structure C)"
    if job.startswith("TSA") or job.startswith("TSB"):
        if "reoptTS" in job: return "TS scans, saddle re-optimised each step"
        if "frozenTS" in job: return "TS scans, frozen TS"
        return "TS location + Hessians"
    if job.startswith("C_b3lyp_cbsb7"):
        for s in ("s1@", "s5@", "s15@", "s30@", "s40@"):
            if s in job: return f"B3LYP/CBSB7 scans, {s[1:-1]} deg"
        return "structure C optimisation / frequencies"
    if job.startswith("C_"): return "method/basis study (Table 1)"
    if job.startswith("J_"): return "paper-pair: Cervinka et al. barriers"
    if job.startswith("K_"): return "paper-pair: East & Radom entropies"
    if job.startswith(("chloroethyl", "vinyl")): return "reactants of reaction B"
    return "tests and other"

LEDGERS = [ROOT / "resources" / "compute_ledger.jsonl",
           ROOT / "experiments" / "paper-pair" / "claude" / "compute_ledger.jsonl"]
rows = [json.loads(l) for f in LEDGERS if f.exists() for l in f.read_text().splitlines() if l.strip()]
rows.sort(key=lambda r: r["timestamp"])
agg = defaultdict(lambda: [0, 0.0, 0.0, 0])
for r in rows:
    a = agg[category(r["job"])]
    a[0] += 1; a[1] += r["wall_s"]; a[2] += r["cpu_s"]; a[3] += r.get("n_opt_steps", 0)
tot = [sum(a[i] for a in agg.values()) for i in range(4)]
md = ["| category | jobs | energy+gradient evaluations | wall (h) | CPU core-hours |", "|---|---|---|---|---|"]
for k in sorted(agg):
    a = agg[k]
    md.append(f"| {k} | {a[0]} | {a[3]} | {a[1]/3600:.2f} | {a[2]/3600:.2f} |")
md.append(f"| **total** | **{tot[0]}** | **{tot[3]}** | **{tot[1]/3600:.2f}** (sum over concurrent jobs) | **{tot[2]/3600:.2f}** |")
if rows:
    md.append(f"\nLedger span: {rows[0]['timestamp']} → {rows[-1]['timestamp']}; {len(rows)} entries.")
write_table("resources.md", "\n".join(md) + "\n")
