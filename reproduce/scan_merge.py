"""Closure policy for the 30-degree scans of the 4-3 rotor (Table 1, Fig. 5).

A relaxed scan should return to its starting energy after a full turn.  One
stored scan does not: the forward HF/3-21G scan ends 1.96 kcal/mol above its
start, because a second coordinate changes well on the way (MANUSCRIPT.md,
Sect. 3.3).  That record is kept as it stands for the extra table row
"forward scan only".  It is the only scan allowed to skip the closure check;
any other scan that fails to close stops the script.

The published HF/3-21G row is the lower envelope of that scan and of the scan
made in the opposite direction.  The envelope needs both, on the complete
30-degree grid; if the reverse record is missing the script stops instead of
printing a forward-only row under the same heading.
"""
import numpy as np

from hr1d import fit_fourier

#: Scan records (data/scans/<name>.json) known not to close and kept as diagnostics.
KNOWN_OPEN_SCANS = {"C_hf_321g_r43_s30"}

#: Forward scans whose published row is the envelope with a reverse scan, and that scan.
REVERSE_OF = {"C_hf_321g_r43_s30": "C_hf_321g_r43_s30rev"}


def reverse_scan(name, loader):
    """The reverse scan that belongs to forward scan ``name``: loader(reverse name),
    or None if no reverse scan was made for it.  A reverse scan that was made and is
    not there is an error (the row would silently become a forward-only one)."""
    rev = REVERSE_OF.get(name)
    if rev is None:
        return None
    try:
        return loader(rev)
    except FileNotFoundError as e:
        raise FileNotFoundError(
            f"{rev}: the reverse scan is needed for the published row of {name} "
            "(lower envelope of the two scans) and is not there") from e


def raw_forward_fit(name, th, v):
    """Fourier fit of a forward scan as it stands.  The closure check is skipped
    for the records in KNOWN_OPEN_SCANS and enforced for every other."""
    return fit_fourier(th, v, closure="ignore" if name in KNOWN_OPEN_SCANS else "raise")


def lower_envelope(th, v, thr, vr, step=30.0):
    """Lower of a forward and a reverse scan at each angle.

    Each scan must be a pair of finite one-dimensional arrays of one length on the
    complete expected grid: the forward scan at 0, step, ..., 360 and the reverse
    scan at 0, -step, ..., -360 (to 1e-6 deg), every angle once.  Returns (theta,
    V, (forward gap, reverse gap)), where a gap is the last energy minus the first
    of that scan.  The result closes by construction (the 0-degree value is
    repeated at 360), so it cannot show that one continuous relaxed path was found.
    """
    th, v, thr, vr = (np.asarray(x, float) for x in (th, v, thr, vr))
    if not all(x.ndim == 1 for x in (th, v, thr, vr)):
        raise ValueError("scan angles and energies must be one-dimensional")
    if not (len(th) == len(v) and len(thr) == len(vr)):
        raise ValueError(f"each scan needs one energy per angle (forward {len(th)} angles and "
                         f"{len(v)} energies, reverse {len(thr)} and {len(vr)})")
    if not all(np.all(np.isfinite(x)) for x in (th, v, thr, vr)):
        raise ValueError("scan angles and energies must be finite")
    n = 360.0 / step
    if abs(n - round(n)) > 1e-9:
        raise ValueError(f"360 deg is not a whole number of steps of {step} deg")
    want = step * np.arange(int(round(n)) + 1)
    for what, got, ref in (("forward", th, want), ("reverse", thr, -want)):
        if len(got) != len(ref) or np.abs(got - ref).max() > 1e-6:
            raise ValueError(
                f"forward and reverse scans must cover the same angles over a full turn: the {what} "
                f"scan must be at {ref[0]:g}, {ref[1]:g}, ..., {ref[-1]:g} deg ({len(ref)} points), got "
                f"{len(got)} points" + ("" if len(got) != len(ref) else
                                        f", off by up to {np.abs(got - ref).max():.3g} deg"))
    fwd = sorted({int(round(t % 360)) for t in th})
    rev = sorted({int(round(t % 360)) for t in thr})
    full = (len(th) == len(fwd) + 1 and len(thr) == len(rev) + 1
            and abs(abs(th[-1] - th[0]) - 360) < 1e-6 and abs(abs(thr[-1] - thr[0]) - 360) < 1e-6)
    if fwd != rev or not full:
        raise ValueError("forward and reverse scans must cover the same angles over a full turn "
                         f"(forward {len(th)} points, reverse {len(thr)} points)")
    lo = {int(round(t % 360)): e for t, e in zip(th, v)}
    for t, e in zip(thr, vr):
        k = int(round(t % 360))
        lo[k] = min(lo.get(k, e), e)
    keys = sorted(lo)
    return (np.array(keys + [360.0]), np.array([lo[k] for k in keys] + [lo[0]]),
            (float(v[-1] - v[0]), float(vr[-1] - vr[0])))
