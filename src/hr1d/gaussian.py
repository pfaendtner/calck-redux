"""Read Gaussian (03/09/16) log files and write Gaussian input files.

What is read
  parse_log(path)   optimisation + frequency job: final geometry, energy,
                    charge, multiplicity, frequencies, normal modes,
                    rotational symmetry number
  parse_scan(path)  relaxed scan (Opt=ModRedundant with an "S" line):
                    energy and geometry at every converged scan point

A log file may hold several jobs.  parse_log() selects one of them (the last that
printed frequencies) and reads every part of the record inside that job; nothing
is put together from two jobs.  All jobs of a file must be at one level of theory,
and a scan file must hold the scan job alone.  See _jobs(), _place_jobs() and
parse_log().

What is written
  optfreq_input(...) and scan_input(...) return the text of .gjf files.

Nothing here runs Gaussian.  The normal modes are those printed in the log
(two decimals by default, five with Freq=HPModes); either is enough for
matching rotors to modes.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .inertia import dihedral

ELEMENTS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu "
            "Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
_FLOAT = r"[-+]?\d+\.\d+(?:[DEde][-+]?\d+)?"


def _f(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


#: Gaussian's own last line of a job step, e.g. " Normal termination of Gaussian 16 at
#: Mon Dec  1 12:00:00 2026."  The words alone, somewhere in a line, are not one.
_NORMAL_END = re.compile(r"^\s*Normal termination of Gaussian\s+\d\d\b")
_ERROR_END = re.compile(r"^\s*Error termination\b")


def _terminations(lines):
    """(line numbers of normal termination lines, whether an error termination is there)."""
    return ([n for n, ln in enumerate(lines) if _NORMAL_END.match(ln)],
            any(_ERROR_END.match(ln) for ln in lines))


_NEW_RUN = re.compile(r"^\s*(Entering Gaussian System\b|Link1:\s+Proceeding to internal job step)")
#: Frequencies by numerical differentiation: the job prints the displaced structures
#: and their energies before the frequencies, so that "the last geometry before the
#: frequencies" is not the structure they belong to.
_NUMERICAL = re.compile(r"(^|[\s,])freq\s*=?\s*\([^)]*numer|(^|[\s,])freq\s*=\s*numer", re.I)
_STATE = re.compile(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)")
_SIGMA = re.compile(r"Rotational symmetry number\s*(\S*)")
_MP2_E = re.compile(r"EUMP2\s*=\s*(\S*)")              # "EUMP2 =", "EUMP2=", "EUMP2  ="
_SCF_LABEL = re.compile(r"SCF Done:\s+E\(([^)]+)\)")
_BASIS_LINE = re.compile(r"^\s*Standard basis:\s*(.+?)\s*$")
_CONTINUES = re.compile(r"(^|[\s,])geom\s*=?\s*\([^)]*allcheck|(^|[\s,])geom\s*=\s*allcheck", re.I)
_TABLES = ("Standard orientation:", "Input orientation:", "Z-Matrix orientation:")
_FREQ_HEAD = "Harmonic frequencies (cm**-1)"


def _substance(ln: str) -> bool:
    """A line that only a job prints: its route, a geometry, an energy, frequencies."""
    return (ln.startswith(" #") or ln.strip() in _TABLES or "SCF Done:" in ln
            or _MP2_E.search(ln) is not None or _FREQ_HEAD in ln)


def _route_at(lines, n) -> str:
    """The route that starts at line n (it may run over several lines, up to the
    dashed line that closes it)."""
    r = lines[n][1:].rstrip("\n")
    for more in lines[n + 1:n + 6]:
        if more.strip().startswith("-----"):
            break
        r += more[1:].rstrip("\n")
    return r.strip()


def _jobs(lines) -> list:
    """The jobs of a log file, in order.

    A log may hold several jobs one after the other: the optimisation and the
    frequency job that "Opt Freq" makes of one input, jobs chained with --Link1--,
    or runs appended to one file.  A job ends at its termination line (normal or
    error); the start of a new run or job step ("Entering Gaussian System",
    "Link1:  Proceeding to internal job step") inside a job that never printed one
    starts the next job.  Stretches that hold nothing a job prints (the lines
    after the last termination, a second error line) are not jobs.

    Each job is a dict: first, last (line numbers), end ("normal", "error" or None),
    route (its own, "" if it prints none), states [(line, charge, multiplicity)],
    sigmas [(line, text)], labels (the E(...) names of its "SCF Done" lines, without
    the R, U or RO in front), bases (its "Standard basis:" lines)."""
    spans, start = [], 0
    for n, ln in enumerate(lines):
        if _NORMAL_END.match(ln) or _ERROR_END.match(ln):
            spans.append((start, n, "normal" if _NORMAL_END.match(ln) else "error"))
            start = n + 1
        elif _NEW_RUN.match(ln) and any(_substance(x) for x in lines[start:n]):
            spans.append((start, n - 1, None))
            start = n
    if start < len(lines):
        spans.append((start, len(lines) - 1, None))
    jobs = []
    for a, b, end in spans:
        part = lines[a:b + 1]
        if not any(_substance(x) for x in part):
            continue
        j = {"first": a, "last": b, "end": end, "route": "", "states": [], "sigmas": [],
             "labels": set(), "bases": set()}
        for n, ln in enumerate(part, a):
            if ln.startswith(" #") and not j["route"]:
                j["route"] = _route_at(lines, n)
            m = _STATE.search(ln)
            if m:
                j["states"].append((n, int(m.group(1)), int(m.group(2))))
            m = _SIGMA.search(ln)
            if m:
                j["sigmas"].append((n, m.group(1)))
            m = _SCF_LABEL.search(ln)
            if m:
                # E(RHF), E(UHF), E(ROHF) name one method: the letters in front say how
                # the spins are treated, which follows from the multiplicity
                j["labels"].add(re.sub(r"^(RO|R|U)", "", m.group(1).strip()))
            m = _BASIS_LINE.match(ln)
            if m:
                j["bases"].add(" ".join(m.group(1).split()))
        jobs.append(j)
    return jobs


def _one_state(job, path, k):
    """(charge, multiplicity) stated by a job, (None, None) if it states none.  Two
    different statements inside one job are refused."""
    vals = sorted({(c, m) for _, c, m in job["states"]})
    if len(vals) > 1:
        raise ValueError(
            f"{path}: job {k} states its charge and multiplicity more than once, with different "
            f"values ({', '.join(f'{c} and {m}' for c, m in vals)}; lines "
            f"{', '.join(str(n + 1) for n, _, _ in job['states'])}); the file is not used")
    return vals[0] if vals else (None, None)


def _same_printed(a, b):
    """Do two jobs print the same method and basis?  True, False, or None if one of
    them does not print both (an "SCF Done" line and a "Standard basis:" line)."""
    if (a["labels"] and b["labels"] and a["labels"] != b["labels"]) or \
            (a["bases"] and b["bases"] and a["bases"] != b["bases"]):
        return False
    if a["labels"] and b["labels"] and a["bases"] and b["bases"]:
        return True
    return None


def _orientations(lines, path="log"):
    """All (line number, kind, symbols, coords) geometry blocks, and whether the file
    ends inside one.

    Every block is read to its closing line and must be whole: rows numbered 1, 2, ...
    without a gap, three finite coordinates in each, and the same atoms in the same
    order as in the first block of the file.  A block that is not is an error (the
    file is damaged); a block cut off by the end of the file is left out and reported
    (the job was still running, or was killed)."""
    out, cut = [], False
    for n, ln in enumerate(lines):
        t = ln.strip()
        if t not in _TABLES:
            continue
        sym, xyz, closed = [], [], False
        for row in lines[n + 5:]:
            if row.strip().startswith("-----"):
                closed = True
                break
            p = row.split()
            try:
                ok = len(p) == 6 and int(p[0]) == len(sym) + 1 and 0 <= int(p[1]) < len(ELEMENTS)
                vals = [float(v) for v in p[3:6]] if ok else []
            except ValueError:
                ok = False
            if not ok or not np.all(np.isfinite(vals)):
                raise ValueError(
                    f"{path}: the geometry printed at line {n + 1} is damaged (row {len(sym) + 1}: "
                    f"{row.strip()!r}); the file is not used")
            sym.append(ELEMENTS[int(p[1])])
            xyz.append(vals)
        if not closed:
            cut = True
            continue
        if not sym:
            raise ValueError(f"{path}: the geometry printed at line {n + 1} holds no atoms")
        if out and sym != out[0][2]:
            raise ValueError(
                f"{path}: the geometry printed at line {n + 1} does not hold the atoms of the "
                f"first geometry of the file, in the same order ({len(sym)} atoms against "
                f"{len(out[0][2])}, or other elements); the file is not used")
        out.append((n, t.split()[0], sym, np.array(xyz)))
    return out, cut


def route_tokens(route: str) -> list:
    """The keywords of a route line: separated by blanks or commas, with whatever
    stands in parentheses kept whole (6-31G(d,p), Opt=(CalcFC,TS), CCSD(T))."""
    toks, cur, depth = [], "", 0
    for ch in route + " ":
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if depth == 0 and (ch.isspace() or ch == ","):
            if cur:
                toks.append(cur)
            cur = ""
        else:
            cur += ch
    return toks


def route_level(route: str):
    """(method, basis) in lower case from a Gaussian route line, or None if no
    method/basis token can be read.  Parentheses are kept, so 6-31G(d,p) stays whole.

    The method is a plain name (B3LYP, HF) or one of the MP2 spellings energy_kind()
    reads: MP2(Full), MP2=Full, UMP2(FC), MP2=(Full,Direct).  The level is the
    keyword as it is written: MP2 and MP2=Full are different names (and different
    calculations).  Any other keyword with "=" or "(" in front of a "/" is an option,
    not a method (and CCSD(T) is not a method this program reads)."""
    for tok in route_tokens(route):
        tok = tok.lstrip("#")
        parts = tok.split("/")
        if len(parts) >= 2 and parts[0] and parts[1] and (
                ("=" not in parts[0] and "(" not in parts[0]) or _MP2.fullmatch(parts[0].lower())):
            return parts[0].lower(), parts[1].lower()
    return None


def _level_key(level):
    """A level for comparison: (method, basis) with the method reduced to what names
    the calculation.  The R, U or RO that Gaussian puts in front of a method in the
    routes it writes itself is dropped; the options of MP2 are read as a set, in
    either spelling (MP2(Full), MP2=Full), without FC, which is the default.  Two
    keys that differ in the method name different calculations."""
    m, b = level
    listed = m in SCF_METHODS or (m.startswith("lc-") and m[3:] in SCF_METHODS)
    short = re.sub(r"^(ro|r|u)", "", m)
    if not listed and short and (_scf_method(short) or _MP2.fullmatch(short)):
        m = short
    if _MP2.fullmatch(m):
        opts = sorted(o for o in re.split(r"[,\s]+", m[3:].strip("=()")) if o and o != "fc")
        m = "mp2" + ("=" + ",".join(opts) if opts else "")
    return m, b


#: Methods whose final energy is neither the "SCF Done" value nor the MP2 value: the
#: reader does not know their energy lines and refuses the file rather than return
#: the SCF or MP2 energy that such a job also prints.
_NOT_READ = re.compile(r"^(r|u|ro)?(mp[3-5]|ci[sd]|cc[sd]|qci|bd(\(|$)|cas|cbs-|g[1-4]|w1|eom|sac-ci|"
                       r"b2plyp|mpw2plyp|dsd|pbe0dh|pbeqidh|oniom|td(\(|=|$))")

#: Methods whose energy is the "SCF Done" value: Hartree-Fock and the density
#: functionals named here (Gaussian keywords, lower case; an R, U or RO in front and
#: an LC- prefix are allowed).  The list is closed on purpose: a method that is not
#: on it is not taken to be an SCF method, because a double hybrid or a correlated
#: method prints an SCF energy as well.
_EXCHANGE = "s xa b pw91 mpw g96 pbe o tpss revtpss brx pkzb wpbeh pbeh".split()
_CORRELATION = "vwn vwn5 lyp pl p86 pw91 b95 pbe tpss revtpss kcis brc pkzb vp86 v5lyp".split()
SCF_METHODS = frozenset(
    "hf lsda svwn svwn5 b3lyp b3p86 b3pw91 b1b95 b1lyp mpw1pw91 mpw1lyp mpw1pbe mpw3pbe b98 b971 "
    "b972 pbe1pbe hseh1pbe hse1pbe hse2pbe pbeh1pbe o3lyp x3lyp bhandh bhandhlyp tpssh thcthhyb apf "
    "apfd b97d b97d3 hcth hcth93 hcth147 hcth407 thcth vsxc m05 m052x m06 m06hf m062x m06l m08hx "
    "m11 m11l mn12l mn12sx mn15 mn15l n12 n12sx sogga11 sogga11x pw6b95 pw6b95d3 bmk wb97 wb97x "
    "wb97xd cam-b3lyp lc-wpbe lc-whpbe lc-wpbeh".split()) | frozenset(
    x + c for x in _EXCHANGE for c in _CORRELATION)

_MP2 = re.compile(r"(r|u|ro)?mp2(\(.*\)|=\S+)?")      # MP2, UMP2, MP2(Full), MP2=Full, MP2=(FC,Direct)
#: Printed energies of other kinds than SCF and MP2.  A file that holds one is not a
#: plain SCF or MP2 job, whatever its route says.
_OTHER_ENERGY = re.compile(
    r"EUMP[3-5]\s*=|UMP4\(\w+\)\s*=|E\(CORR\)\s*=|E\(CI\w*\)\s*=|CCSD\(T\)\s*=|QCISD\(T\)\s*=|"
    r"E\([A-Za-z0-9]*PLYP[A-Za-z0-9]*\)\s*=|E\(CBS-|ONIOM: extrapolated energy|E\(TD-HF/TD-DFT\)")


def _scf_method(m: str) -> bool:
    for name in (m, re.sub(r"^(ro|r|u)", "", m)):
        if name in SCF_METHODS or (name.startswith("lc-") and name[3:] in SCF_METHODS):
            return True
    return False


def energy_kind(route: str, lines=(), first: int = 0) -> str:
    """Which printed energy is the energy of the job: "scf" (HF and the density
    functionals of SCF_METHODS: the "SCF Done" line) or "mp2" (the EUMP2 value).

    Decided from the route, read keyword by keyword (blanks and commas separate).
    Nothing is assumed: a route that names another correlated or composite method, a
    method that is not recognised, no method at all, or both an SCF method and MP2, is
    refused; so is a file that prints an energy of another kind than its route names
    (MP2 or other correlated energies in an SCF job, other correlated energies in an
    MP2 job).  ``first``: the number of the first of ``lines`` in its file (for
    messages)."""
    kinds, unknown = set(), []
    for tok in route_tokens(route):
        t = tok.lstrip("#").lower()
        m = t.split("/")[0]
        if not m:
            continue
        if _NOT_READ.match(m):
            raise ValueError(
                f"the energy of a {m.upper()} calculation is not read by hr1d (only SCF and MP2 "
                "energies are): the electronic energy would be taken from the wrong line")
        if _MP2.fullmatch(m):
            kinds.add("mp2")
        elif _scf_method(m):
            kinds.add("scf")
        elif "/" in t and "=" not in m and "(" not in m:
            unknown.append(m)                      # a method/basis keyword of a method not known
    if unknown:
        raise ValueError(
            f"the route names the method {', '.join(u.upper() for u in unknown)}, which hr1d does "
            "not recognise: which printed energy is the energy of the job cannot be told, and "
            "none is taken (recognised: HF, MP2 and the density functionals listed in "
            "hr1d.gaussian.SCF_METHODS)")
    if len(kinds) != 1:
        raise ValueError(
            ("the route names both an SCF method and MP2" if kinds else
             "no method is named in the route" + ("" if route.strip() else " (no route line was found)"))
            + ": which printed energy is the energy of the job cannot be told, and none is taken")
    (kind,) = kinds
    for n, ln in enumerate(lines):
        if _OTHER_ENERGY.search(ln) or (kind == "scf" and _MP2_E.search(ln)):
            raise ValueError(
                f"the route names {'an SCF' if kind == 'scf' else 'an MP2'} calculation, but the "
                f"file prints an energy of another kind (line {first + n + 1}: {ln.strip()[:60]!r}): which "
                "energy belongs to the job cannot be told")
    return kind


def _energies(lines, kind="scf"):
    """(line number, energy in hartree) for every energy of the job's kind.  The MP2
    value is found by the pattern that energy_kind() uses to see it (any spacing
    around the "=" of EUMP2)."""
    out = []
    for n, ln in enumerate(lines):
        try:
            if kind == "scf" and "SCF Done:" in ln:
                out.append((n, float(ln.split("=")[1].split()[0])))
            elif kind == "mp2" and _MP2_E.search(ln):
                out.append((n, _f(_MP2_E.search(ln).group(1))))
        except (IndexError, ValueError):
            raise ValueError(f"line {n + 1}: the energy cannot be read ({ln.strip()!r})") from None
        if out and out[-1][0] == n and not np.isfinite(out[-1][1]):
            raise ValueError(f"line {n + 1}: the energy is not a finite number ({ln.strip()!r})")
    return out


def _version(lines) -> str:
    for ln in lines:
        m = re.search(r"Gaussian (\d\d),\s+Revision\s+(\S+?),", ln)
        if m:
            return f"Gaussian {m.group(1)} {m.group(2)}"
    return ""


def _sigma_of(job, path, k):
    """The rotational symmetry number a job prints, None if it prints none.  The whole
    printed value, as Gaussian writes it ("  2."): the digits in front of a decimal
    point were once taken for it (2.9 read as 2).  Two different values in one job
    are refused."""
    vals = set()
    for n, text in job["sigmas"]:
        tok = text[:-1] if text.endswith(".") else text
        if not (re.fullmatch(r"\d+", tok) and int(tok) >= 1):
            raise ValueError(f"{path}: line {n + 1}: the rotational symmetry number printed is not a "
                             f"whole number >= 1 ({text!r})")
        vals.add(int(tok))
    if len(vals) > 1:
        raise ValueError(
            f"{path}: job {k} prints more than one rotational symmetry number "
            f"({', '.join(map(str, sorted(vals)))}; lines "
            f"{', '.join(str(n + 1) for n, _ in job['sigmas'])}); the file is not used")
    return vals.pop() if vals else None


def _place_jobs(lines, jobs, path):
    """Give every job of a file its energy kind and its level of theory, and refuse a
    file whose jobs are not at one level.

    kind    "scf" or "mp2", from the job's own route and lines (energy_kind).  A job
            without a route, or with a route that cannot be placed, is refused,
            wherever it stands in the file: nothing is passed over.
    cont    the job continues the one before it: its route says Geom=AllCheck (title,
            charge, multiplicity and structure from the checkpoint file) and the job
            before it ended normally.  This is the frequency job Gaussian makes of
            "Opt Freq".
    level   (method, basis), or None if it is not established.  A job that stands
            alone has the level of its own route.  A continuation has the level of
            the job it continues, under the name written there (Gaussian writes the
            route of the continuation itself: UB3LYP for B3LYP, the basis of a
            compound keyword such as CBSB7 spelled out), if the two name the same
            method and either the same basis set or two names for a basis set that
            both jobs print alike ("SCF Done: E(...)" and "Standard basis:").  If
            they print different ones, or name two different SCF methods, the file
            is refused; if the names differ otherwise and the prints do not settle
            it, the level is not established (level_open says why) and nothing is
            assumed.
    Jobs that stand alone are compared in the same way (_level_key, _same_printed):
    another method, or another basis set that the prints do not show to be the same
    one under another name, and the file is refused.
    A continuation that states another charge or multiplicity than the job it
    continues contradicts it, and the file is refused."""
    for k, j in enumerate(jobs, 1):
        where = f"job {k} of {len(jobs)} (lines {j['first'] + 1}-{j['last'] + 1})"
        if not j["route"]:
            raise ValueError(
                f"{path}: {where} has no route section: which printed energy is its energy "
                "cannot be told, and the file is not used")
        try:
            j["kind"] = energy_kind(j["route"], lines[j["first"]:j["last"] + 1], j["first"])
        except ValueError as e:
            raise ValueError(f"{path}: {where}: {e}" if len(jobs) > 1 else f"{path}: {e}") from None
        j["state"] = _one_state(j, path, k)
        own = route_level(j["route"])
        prev = jobs[k - 2] if k > 1 else None
        j["cont"] = bool(prev and prev["end"] == "normal" and _CONTINUES.search(j["route"]))
        j["level"], j["level_route"], j["level_open"] = own, j["route"], None
        if own is None:
            j["level_open"] = "its route does not name a method and a basis set"
        if j["cont"]:
            if None not in j["state"] and None not in prev["state"] and j["state"] != prev["state"]:
                raise ValueError(
                    f"{path}: {where} continues the job before it (Geom=AllCheck) but states "
                    f"charge {j['state'][0]} and multiplicity {j['state'][1]}, where that job "
                    f"states charge {prev['state'][0]} and multiplicity {prev['state'][1]}: the "
                    "file contradicts itself and is not used")
            printed = _same_printed(j, prev)
            if printed is False:
                raise ValueError(
                    f"{path}: {where} continues the job before it (Geom=AllCheck) but the two do "
                    "not print the same method and basis set (" + "; ".join(
                        f"{' '.join(sorted(x['labels'])) or '?'} with {' '.join(sorted(x['bases'])) or '?'}"
                        for x in (prev, j)) + "): jobs at different levels of theory in one file "
                    "are not read")
            # named alike, or named with another word for the basis set that both print
            ko = _level_key(own) if own is not None else None
            kp = _level_key(prev["level"]) if prev["level"] is not None else None
            if ko and kp and ko[0] != kp[0] and _scf_method(ko[0]) and _scf_method(kp[0]):
                raise ValueError(
                    f"{path}: {where} continues the job before it (Geom=AllCheck) but names "
                    f"another method ({own[0]}, there {prev['level'][0]}): jobs at different "
                    "levels of theory in one file are not read")
            if ko and kp and ko[0] == kp[0] and (ko[1] == kp[1] or printed):
                j["level"], j["level_route"], j["level_open"] = prev["level"], prev["level_route"], None
            else:
                j["level"] = None
                j["level_open"] = prev["level_open"] or (
                    "its level of theory cannot be compared with that of the job it continues: "
                    f"the two are named differently ({'/'.join(own or ('?', '?'))} and "
                    f"{'/'.join(prev['level'])}) and do not both print the method and the basis "
                    "set they used")
    for k, j in enumerate(jobs, 1):
        for i, o in enumerate(jobs[:k - 1], 1):
            kj = _level_key(j["level"]) if j["level"] is not None else None
            ko = _level_key(o["level"]) if o["level"] is not None else None
            # another kind of energy; other prints; another method by name; or another
            # name for the basis set that the prints do not show to be the same one
            different = j["kind"] != o["kind"] or _same_printed(j, o) is False or (
                kj is not None and ko is not None and (
                    kj[0] != ko[0] or (kj[1] != ko[1] and _same_printed(j, o) is not True)))
            if different:
                raise ValueError(
                    f"{path}: the file holds jobs at different levels of theory (job {i}: "
                    f"{o['route']!r}; job {k}: {j['route']!r}). Only files whose jobs are at one "
                    "level are read: give each calculation its own log file")


def _frequencies(lines, natom, stop=None):
    """Frequencies and Cartesian normal modes from the last frequency section, read
    up to line ``stop`` (the last line of the job that printed it)."""
    starts = [n for n, ln in enumerate(lines) if _FREQ_HEAD in ln]
    if not starts:
        return None, None, None
    sec = lines[starts[-1]:None if stop is None else stop + 1]
    freqs, modes = [], []
    hp = any("Frequencies ---" in ln for ln in sec)
    n = 0
    while n < len(sec):
        ln = sec[n]
        if hp and "Frequencies ---" in ln:
            vals = [float(v) for v in ln.split("---")[1].split()]
            k = n + 1
            while k < len(sec) and "Coord Atom Element" not in sec[k]:
                k += 1
            block = np.array([[float(v) for v in sec[k + 1 + r].split()[3:3 + len(vals)]]
                              for r in range(3 * natom)])
            freqs += vals
            modes += list(block.T)
            n = k + 3 * natom
        elif not hp and "Frequencies --" in ln:
            vals = [float(v) for v in ln.split("--")[1].split()]
            k = n + 1
            while k < len(sec) and not sec[k].split()[:2] == ["Atom", "AN"]:
                k += 1
            rows = np.array([[float(v) for v in sec[k + 1 + r].split()[2:2 + 3 * len(vals)]]
                             for r in range(natom)])
            freqs += vals
            modes += [rows[:, 3 * c:3 * c + 3].ravel() for c in range(len(vals))]
            n = k + natom
        elif "Thermochemistry" in ln:
            break
        n += 1
    return starts[-1], np.array(freqs), np.array(modes)


def parse_log(path) -> dict:
    """Parse an Opt+Freq, Freq or single-point log.

    One job, the whole record.  A log may hold several jobs one after the other (see
    _jobs).  One of them is selected:

      the last job that printed frequencies, or,
      in a file without frequencies, the last job that printed a geometry or an energy,

    and every part of the record is read inside that job: the coordinates and the
    atoms, the energy, charge and multiplicity, the rotational symmetry number, the
    frequencies and normal modes, and how the job ended.  Nothing is taken from
    another job in its place: what the selected job does not print is missing
    (charge, mult, sigma_ext, energy_hartree are then None), and a selected job
    without a geometry of its own is refused.  The one thing read from another job
    is the *name* of the level of theory when the selected job continues that job
    (see _place_jobs), and only where the two are shown to be at one level.

    Coordinates.  Those of the evaluation the frequencies (or the energy) belong to:
    the last geometry the job prints before its frequency section (in a file without
    frequencies, its last geometry).  Gaussian prints the tables of one evaluation
    together (input or Z-matrix orientation, then the standard orientation) and the
    normal modes in the standard orientation when there is one, so of the tables of
    that evaluation the standard orientation is returned if it is there, and the
    last table otherwise (NoSymm).  A standard orientation of an earlier step, or of
    an earlier job, is never preferred to it.

    The energy.  Within the selected job it is the energy of the job's kind (SCF, or
    MP2) printed after the last geometry (and before the frequencies).  Exactly one
    such energy must be there:

      none   energy_hartree is None.  The energies of other jobs and of earlier
             steps of an optimisation belong to other structures or other jobs and are
             not taken in its place.  (An optimisation alone prints its final geometry
             once more after the last energy, so it has none; use the frequency job or
             a single point.)
      two    refused (ValueError), also when the values are equal: which of them is
             the energy of the structure cannot be told from the file.

    Refused (ValueError): a damaged geometry; jobs with different atoms; frequencies
    by numerical differentiation (Freq=Numer: displaced structures are printed
    before the frequencies); a job whose
    route is missing or cannot be placed; jobs at different levels of theory in one
    file; a continuation that contradicts the charge or multiplicity of the job it
    continues; two different statements of charge and multiplicity, or of the
    symmetry number, inside the selected job.

    Returned besides the record: route (the route that names the level: the job's
    own, or that of the job it continues), job_route (the job's own), level
    ((method, basis) or None) and level_open (why it is None), job and n_jobs (which
    job of how many), notes (said to the user: the file holds jobs that were not
    read), energy_ended_normally and frequencies_ended_normally (the selected job
    closed with a normal termination line of its own), normal_termination and
    error_termination (counted over the whole file)."""
    lines = Path(path).read_text(errors="replace").splitlines()
    geos, cut = _orientations(lines, path)
    if not geos:
        raise ValueError(f"{path}: no geometry found; is this a Gaussian log file?")
    natom = len(geos[-1][2])
    jobs = _jobs(lines)
    _place_jobs(lines, jobs, path)
    scf = [n for n, ln in enumerate(lines) if "SCF Done:" in ln]
    heads = [n for n, ln in enumerate(lines) if _FREQ_HEAD in ln]
    fline = heads[-1] if heads else None

    def inside(j, n):
        return j["first"] <= n <= j["last"]
    freqs = modes = None
    if fline is not None:
        k = next(i for i, j in enumerate(jobs) if inside(j, fline))
        what = "printed the frequencies"
        if _NUMERICAL.search(jobs[k]["route"]):
            raise ValueError(
                f"{path}: the frequencies were made by numerical differentiation "
                f"({jobs[k]['route']!r}). Such a job prints displaced structures before its "
                "frequencies, and the structure they belong to cannot be told from the others; "
                "the file is not used")
        try:
            _, freqs, modes = _frequencies(lines, natom, jobs[k]["last"])
        except (IndexError, ValueError):
            raise ValueError(f"{path}: the frequency section cannot be read (it is cut off or "
                             "damaged); the file is not used") from None
    else:
        marks = [g[0] for g in geos] + scf + [n for n, ln in enumerate(lines) if _MP2_E.search(ln)]
        k = max(i for i, j in enumerate(jobs) if any(inside(j, n) for n in marks))
        what = "is read (the last one with a geometry or an energy)"
    job = jobs[k]
    where = (f"job {k + 1} of {len(jobs)} (lines {job['first'] + 1}-{job['last'] + 1}), the job that "
             f"{what}" if len(jobs) > 1 else "the job")
    try:
        en = [(n + job["first"], e)
              for n, e in _energies(lines[job["first"]:job["last"] + 1], job["kind"])]
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None
    # the geometry: of this job, of the evaluation the frequencies belong to
    limit = fline if fline is not None else job["last"] + 1
    own = [g for g in geos if job["first"] <= g[0] < limit]
    if not own:
        raise ValueError(
            f"{path}: {where}, prints no geometry of its own"
            + (" before the frequencies" if fline is not None else "")
            + ". The geometry of another job is not taken in its place: which structure the "
            "frequencies and the energy belong to cannot be told, and the file is not used")
    last_geo = own[-1][0]
    before = max((n for n in scf if job["first"] <= n < last_geo), default=job["first"] - 1)
    tables = [g for g in own if g[0] > before]               # the tables of the last evaluation
    _, _, sym, xyz = ([g for g in tables if g[1] == "Standard"] or tables)[-1]
    found = [(n, e) for n, e in en if last_geo < n < limit]
    if len(found) > 1:
        raise ValueError(
            f"{path}: {len(found)} energies are printed for the final geometry (lines "
            f"{', '.join(str(n + 1) for n, _ in found)}): which of them is the energy of the "
            "structure cannot be told; the file is not used")
    ends, error = _terminations(lines)
    closed = job["end"] == "normal" and not cut
    # jobs of the file that are not the selected one nor the chain it continues
    first = k
    while jobs[first]["cont"]:
        first -= 1
    others = len(jobs) - (k - first + 1)
    notes = [] if not others else [
        f"{Path(path).name} holds {len(jobs)} jobs; the record is that of job {k + 1}, the job that "
        f"{what}" + (f" (with job {first + 1}, which it continues)" if first != k else "")
        + f". The other job{'s are' if others > 1 else ' is'} not read"]
    d = {"charge": job["state"][0], "mult": job["state"][1],
         "route": job["level_route"] if job["level"] is not None else job["route"],
         "job_route": job["route"], "level": job["level"], "level_open": job["level_open"],
         "job": k + 1, "n_jobs": len(jobs), "notes": notes,
         "sigma_ext": _sigma_of(job, path, k + 1), "version": _version(lines)}
    d.update({"symbols": sym, "coords": xyz,
              "energy_hartree": found[0][1] if found else None, "energy_kind": job["kind"],
              "energy_ended_normally": bool(found and closed),
              "frequencies": freqs, "modes": modes,
              "normal_termination": len(ends),
              "error_termination": error,
              # the job that printed the frequencies ran to its end
              "frequencies_ended_normally": bool(fline is not None and closed and not error),
              "truncated": cut,
              "path": str(path)})
    if freqs is None:
        d["frequencies"] = np.array([])
    return d


#: Largest difference (degrees) between the measured dihedral of a scan point and
#: the angle requested for it that is still taken as "on the grid".  Gaussian holds
#: the scanned dihedral fixed, and the dihedral recomputed from the printed geometry
#: differs from the requested angle by a small amount: in the four stored scans by
#: at most 0.00013039 to 0.00025253 degrees.  The six decimals of the printed
#: coordinates are a likely contribution; that they are the whole cause has not been
#: shown.  0.05 degrees is about 200 times the largest deviation seen and 200 times
#: smaller than the finest step in ordinary use (10 degrees), so that neither a
#: deviation of this size nor a point at a wrong grid angle is misjudged.  Scans
#: finer than those stored have not been tested against this limit.
SCAN_ANGLE_TOL_DEG = 0.05
#: A scan step must be at least this many times the angle tolerance (1 degree for
#: the default), so that a point cannot be within the tolerance of two grid angles.
MIN_STEP_FACTOR = 20


def parse_scan(path) -> dict:
    """Parse a relaxed dihedral scan.  Returns the dihedral (1-based a, b, c, d),
    theta_deg, energy_hartree and coords at every converged point.

    theta_deg is *generated*: 0 at the first point, then steps of the requested
    increment.  The dihedral *measured* in each printed geometry is in
    dihedral_deg, and max_angle_deviation_deg is the largest difference between
    the measured displacement from the first point and the generated angle
    (modulo 360).  Whether the scan can be used is decided by scan_problems().

    Every stationary point must have a geometry and an energy of its own, printed
    after the previous stationary point, and the energy must be the one evaluated at
    that geometry: exactly one energy of the job's kind (SCF, or MP2 for an MP2 scan)
    is printed between the last geometry of the point and its "Stationary point
    found" line.  An energy printed before the last geometry belongs to an earlier
    step of the optimisation and is never taken in its place.  Every geometry in the
    file must be whole (see _orientations).  Otherwise the file is refused.

    The file must hold one job, the scan: a file with a second job (an optimisation
    before the scan, a job appended after it) is refused, because the points, the
    statement of charge and multiplicity and the route are read from the whole file.

    step_deg is 360/n when the printed increment is 360/n rounded to the four
    decimals Gaussian prints (51.4286 for seven steps); the printed value is kept in
    step_printed."""
    lines = Path(path).read_text(errors="replace").splitlines()
    # points, state and route are read from the file as a whole: it must be one job
    jobs = _jobs(lines)
    if len(jobs) > 1:
        raise ValueError(
            f"{path}: the file holds {len(jobs)} jobs (job 2 starts at line {jobs[1]['first'] + 1}). "
            "A scan is read from a file that holds the scan job alone: which of the stationary "
            "points, statements and energies belong to the scan cannot be told otherwise")
    _place_jobs(lines, jobs, path)
    job = jobs[0] if jobs else {"state": (None, None), "route": "", "kind": None}
    d = {"charge": job["state"][0], "mult": job["state"][1], "route": job["route"],
         "sigma_ext": None, "version": _version(lines)}
    scan = None
    for ln in lines:
        m = re.match(r"\s*D\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+S\s+(\d+)\s+(%s|-?\d+)" % _FLOAT, ln)
        if m:
            scan = ([int(m.group(k)) for k in range(1, 5)], int(m.group(5)), _f(m.group(6)))
            break
    if scan is None:
        raise ValueError(f"{path}: no 'D a b c d S n step' scan line found; "
                         "is this an Opt=ModRedundant scan?")
    atoms, nsteps, printed = scan
    step = printed
    if nsteps >= 1 and abs(nsteps * abs(printed) - 360.0) <= nsteps * 5e-5 + 1e-9:
        step = float(np.copysign(360.0 / nsteps, printed))      # 30.0000 -> 30, 51.4286 -> 360/7
    geos, cut = _orientations(lines, path)
    try:
        kind = job["kind"] or energy_kind(d["route"], lines)
        en = _energies(lines, kind)
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None
    if geos and not (len(set(atoms)) == 4 and all(1 <= a <= len(geos[0][2]) for a in atoms)):
        raise ValueError(f"{path}: the scanned dihedral {atoms} does not name four different "
                         "atoms of the molecule")
    pts, failed, last = [], 0, -1
    for n, ln in enumerate(lines):
        if "-- Stationary point found" in ln:
            g = [x for x in geos if last < x[0] < n]
            if not g:
                raise ValueError(
                    f"{path}: stationary point {len(pts) + 1} has no geometry of its own (none is "
                    "printed since the previous point); the file is damaged")
            e = [x for x in en if g[-1][0] < x[0] < n]
            if len(e) != 1:
                raise ValueError(
                    f"{path}: stationary point {len(pts) + 1}: {len(e) or 'no'} {kind.upper()} "
                    f"energ{'y' if len(e) == 1 else 'ies'} printed between its final geometry (line "
                    f"{g[-1][0] + 1}) and the end of its optimisation (line {n + 1}); exactly one "
                    "energy, evaluated at that geometry, is expected. An energy of an earlier "
                    "step is not taken in its place; the file is not used")
            pts.append((e[0][1], g[-1][3], g[-1][2]))
            last = n
        elif "Optimization stopped" in ln or "-- Number of steps exceeded" in ln:
            failed += 1
    if not pts:
        raise ValueError(f"{path}: no converged scan point found")
    ang = [dihedral(p[1], *[a - 1 for a in atoms]) for p in pts]
    terminations, error = _terminations(lines)
    d.update({"dihedral": atoms, "step_deg": step, "step_printed": printed,
              "n_steps_requested": nsteps, "energy_kind": kind, "truncated": cut,
              "theta_deg": [k * step for k in range(len(pts))],
              "dihedral_deg": ang,
              "energy_hartree": [p[0] for p in pts], "coords": [p[1] for p in pts],
              "symbols": pts[0][2], "n_failed": failed,
              "complete": len(pts) == nsteps + 1,
              "normal_termination": len(terminations),
              "error_termination": error,
              "ended_normally": bool(terminations) and terminations[-1] > last,
              "path": str(path)})
    # the measured dihedral must follow the requested steps (NaN where the dihedral
    # is not defined: scan_problems() then refuses the scan)
    dev = [((a - ang[0] - k * step + 180) % 360) - 180 for k, a in enumerate(ang)]
    d["max_angle_deviation_deg"] = float(np.abs(dev).max()) if np.all(np.isfinite(dev)) else float("nan")
    return d


def scan_problems(s: dict, tol: float = SCAN_ANGLE_TOL_DEG) -> tuple[list[str], list[str]]:
    """Why a parsed scan cannot be used: (contradictions, unfinished).

    unfinished     : the job did not get to its end (points missing, an optimisation
                     that failed, an error termination, no normal termination after
                     the last point).  The scan is missing evidence.
    contradictions : the file is not the scan its request line describes: more points
                     than requested, a request that is not one full turn, or
                     geometries whose measured dihedral is not on the requested grid
                     (to within ``tol`` degrees, modulo 360, in the direction of the
                     step).  Such a file must not be used at all.

    The count of points and the angle labels alone say nothing about either: the
    labels are generated from the request.  Fails closed: a value that is not a
    finite number is a contradiction."""
    name = Path(str(s.get("path", "scan"))).name
    bad, unfinished = [], []
    n, step, npts = s.get("n_steps_requested"), s.get("step_deg"), len(s.get("theta_deg") or [])
    if not (isinstance(n, int) and n >= 1 and isinstance(step, float) and np.isfinite(step) and step != 0):
        return [f"{name}: the scan request (count {n!r}, step {step!r}) is not usable"], []
    if not abs(n * abs(step) - 360.0) <= 1e-6:
        bad.append(f"{name}: {n} steps of {step:.6g} deg are not one full turn")
    if not abs(step) >= MIN_STEP_FACTOR * tol:
        bad.append(f"{name}: a step of {step:.6g} deg is too small to be told from a neighbouring "
                   f"grid point with an angle tolerance of {tol:g} deg (smallest step used: "
                   f"{MIN_STEP_FACTOR * tol:g})")
    if npts > n + 1:
        bad.append(f"{name}: {npts} stationary points for a request of {n + 1}")
    dev = s.get("max_angle_deviation_deg")
    ang = np.asarray(s.get("dihedral_deg") or [], float)
    if len(ang) != npts or npts == 0 or not np.all(np.isfinite(ang)) or dev is None or not np.isfinite(dev):
        k = next((i + 1 for i, a in enumerate(ang) if not np.isfinite(a)), None)
        bad.append(f"{name}: the dihedral could not be measured at every point"
                   + (f": it is not defined at point {k} (two of its atoms coincide, or an outer "
                      "atom lies on the axis)" if k else ""))
    elif not dev <= tol:
        k = int(np.argmax(np.abs([((a - ang[0] - i * step + 180) % 360) - 180 for i, a in enumerate(ang)])))
        bad.append(f"{name}: the measured dihedral is not on the requested grid: point {k + 1} is "
                   f"{((ang[k] - ang[0]) % 360):.6f} deg from the first, {(k * step) % 360:.6f} deg was "
                   f"requested (largest deviation {dev:.6f} deg, limit {tol:g})")
    if npts < n + 1:
        unfinished.append(f"{name}: {npts} of {n + 1} scan points converged")
    if s.get("n_failed"):
        unfinished.append(f"{name}: {s['n_failed']} optimisation(s) did not converge")
    if s.get("error_termination"):
        unfinished.append(f"{name}: the job ended with an error termination")
    if s.get("truncated"):
        unfinished.append(f"{name}: the file ends inside a geometry")
    if not s.get("ended_normally"):
        unfinished.append(f"{name}: no normal termination after the last scan point")
    return bad, unfinished


# ---------------------------------------------------------------- input files
def _link0(chk, nproc, mem, oldchk=None):
    s = f"%nprocshared={nproc}\n%mem={mem}\n"
    if oldchk:
        s += f"%oldchk={oldchk}\n"
    return s + f"%chk={chk}\n"


def optfreq_input(name, symbols, coords, charge=0, mult=1, method="B3LYP", basis="CBSB7",
                  nproc=8, mem="8GB", ts=False, extra="", title=None) -> str:
    """Optimisation followed by frequencies.  ``ts=True`` asks for a
    first-order saddle point with a Hessian computed at the start."""
    opt = "Opt=(TS,CalcFC,NoEigenTest)" if ts else "Opt"
    xyz = "\n".join(f"{s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(symbols, coords))
    return (_link0(f"{name}_optfreq.chk", nproc, mem)
            + f"#P {method}/{basis} {opt} Freq {extra}".rstrip() + "\n\n"
            + f"{title or name} optimisation and frequencies (written by hr1d)\n\n"
            + f"{charge} {mult}\n{xyz}\n\n")


def scan_input(name, tag, dihedral_atoms, charge=0, mult=1, method="B3LYP", basis="CBSB7",
               step=30.0, nproc=8, mem="8GB", frozen=(), extra="", title=None) -> str:
    """Relaxed scan of one dihedral (1-based a, b, c, d) over 360 degrees,
    starting from the geometry and orbitals in <name>_optfreq.chk.

    ``frozen`` lists extra coordinates to hold fixed, e.g. "B 3 4 F" for the
    forming bond of a transition state (the paper's "frozen TS" scan).
    """
    n = int(round(360.0 / step))
    a, b, c, d = dihedral_atoms
    # four decimals where they say the step exactly (30.0000), else all digits: a step
    # of 360/7 written as 51.4286 would end at 360.0002 degrees
    inc = f"{step:.4f}" if float(f"{step:.4f}") == float(step) else f"{step:.10f}"
    mod = f"D {a} {b} {c} {d} S {n} {inc}\n" + "".join(f"{x}\n" for x in frozen)
    return (_link0(f"{name}_{tag}.chk", nproc, mem, oldchk=f"{name}_optfreq.chk")
            + f"#P {method}/{basis} Opt=ModRedundant Geom=Check Guess=Read {extra}".rstrip() + "\n\n"
            + f"{title or name} relaxed scan of dihedral {a}-{b}-{c}-{d} (written by hr1d)\n\n"
            + f"{charge} {mult}\n\n{mod}\n")
