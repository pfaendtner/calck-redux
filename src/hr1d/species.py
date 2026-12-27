"""Whole-species thermochemistry with 1-DHR corrections ("Calctherm"-like).

A :class:`Species` holds a geometry, harmonic frequencies and a list of
:class:`Rotor` objects.  The rigid-rotor / harmonic-oscillator (RRHO) result is
corrected additively, as in Sect. 2.1.5 of the paper: for every rotor the
contribution of its matched harmonic frequency is removed and the hindered
(or free) rotor contribution is added.

Ideal gas, 1 bar standard state by default.  Energies are measured from the
bottom of the electronic well (so q, E include zero-point energy).
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .checks import numbers
from .constants import (AMU, ANGSTROM, H, HARTREE_KCAL, KB, KB_CM, KCAL_TO_CM,
                        R_CAL)
from .fourier import FourierPotential, fit_fourier
from .inertia import find_top, masses_of, reduced_moment
from .solver import solve_levels
from .thermo import (ModeThermo, free_rotor, harmonic_oscillator,
                     hindered_rotor)

#: Scott & Radom scale factors used in the paper for B3LYP/CBSB7.
SCOTT_RADOM_B3LYP_CBSB7 = {"scale_S": 1.0015, "scale_E": 0.9989,
                           "scale_Cv": 0.9989, "scale_zpe": 0.9806}


@dataclass
class Rotor:
    """One internal rotation.

    axis       : 1-based atom numbers (i, j) of the rotating bond
    top        : 1-based atom numbers of one half; found from connectivity if None
    sigma      : internal symmetry number of the top
    potential  : FourierPotential, or give ``scan`` = (theta_deg, V) to fit;
                 V is in ``scan_unit`` (kcal/mol, kJ/mol or cm-1)
    frequency  : harmonic frequency (cm^-1) replaced by this rotor
    inertia    : reduced moment (amu A^2); computed as I(2, n_inertia) if None
    scan_unit  : energy unit of ``scan`` (after the older arguments, so that
                 positional calls written before it existed keep their meaning)
    mode       : 1-based position of the harmonic mode this rotor replaces,
                 counted in ``Species.frequencies``, i.e. among the real
                 frequencies only.  A species file may list an imaginary
                 frequency (negative number); it is left out before counting:
                 with "frequencies": [-400, 100, 200], mode 1 is 100 and mode 2
                 is 200.  Needed only when ``frequency`` does not single a mode
                 out
    """

    axis: tuple[int, int]
    sigma: int = 1
    potential: FourierPotential | None = None
    scan: tuple | None = None
    top: list[int] | None = None
    frequency: float | None = None
    inertia: float | None = None
    n_inertia: int = 3
    label: str = ""
    free_rotor_below: float = 0.0   # treat as free rotor if barrier/RT is below this
    scan_unit: str = "kcal/mol"
    mode: int | None = None
    # working storage, not part of the initialiser
    _levels: np.ndarray | None = field(default=None, init=False, repr=False)
    _levels_for: tuple | None = field(default=None, init=False, repr=False)
    _n_grid: int = field(default=1001, init=False, repr=False)

    def _check_inertia(self):
        v = self.inertia
        if not (_is_number(v) and np.isfinite(v) and v > 0):
            # True was once computed as 1 amu A^2
            raise ValueError(f"rotor {self.label or self.axis}: reduced moment of inertia must be "
                             f"a positive, finite number (amu A^2), got {v!r}")

    def _state(self):
        """What the stored levels depend on."""
        self._check_inertia()
        p = self.potential
        return (float(self.inertia), np.asarray(p.a, float).tobytes(),
                np.asarray(p.b, float).tobytes(), p.unit)

    def prepare(self, symbols, coords, n_grid=1001):
        if self.inertia is not None:
            self._check_inertia()
        if self.potential is None:
            if self.scan is None:
                raise ValueError("rotor needs a potential or scan data")
            if self.scan_unit not in _UNIT_TO_CM:
                raise ValueError(f"unknown energy unit {self.scan_unit!r} for a rotor scan; "
                                 f"use one of {sorted(_UNIT_TO_CM)}")
            self.potential = fit_fourier(*self.scan, unit=self.scan_unit)
        if self.inertia is None:
            i, j = self.axis[0] - 1, self.axis[1] - 1
            top = ([t - 1 for t in self.top] if self.top
                   else find_top((symbols, coords), j, i))
            self.inertia = reduced_moment(symbols, coords, (i, j), top, self.n_inertia)
        self._check_inertia()
        self._levels = solve_levels(self.potential, self.inertia, n_grid=n_grid)
        self._levels_for, self._n_grid = self._state(), n_grid
        return self

    def thermo(self, T: float) -> ModeThermo:
        # barrier/RT, with the barrier converted from the potential's own unit
        unit = self.potential.unit
        if unit not in _UNIT_TO_CM:
            raise ValueError(f"unknown energy unit {unit!r} for a rotor potential")
        if self._levels_for != self._state():
            # the potential or the moment was changed after the levels were computed
            self._levels = solve_levels(self.potential, self.inertia, n_grid=self._n_grid)
            self._levels_for = self._state()
        barrier_cm = self.potential.checks()["barrier_max"] * _UNIT_TO_CM[unit]
        if barrier_cm / (KB_CM * T) < self.free_rotor_below:
            return free_rotor(self.inertia, T, self.sigma)
        return hindered_rotor(self._levels, T, self.sigma)


_UNIT_TO_CM = {"kcal/mol": KCAL_TO_CM, "kJ/mol": KCAL_TO_CM / 4.184, "cm-1": 1.0}

#: A rotor's ``frequency`` names a mode of the frequency list to within this (cm^-1).
MODE_MATCH_TOL = 0.05


def _is_number(x) -> bool:
    return (isinstance(x, (int, float, np.integer, np.floating))
            and not isinstance(x, (bool, np.bool_)))


#: Two assignments whose total differences agree to this (cm^-1) count as equally good.
MODE_TIE_TOL = 1e-9


def _match_modes(frequencies, rotors) -> list:
    """For every rotor, the index of the harmonic mode it replaces (None if it
    replaces none).

    A rotor names its mode by ``mode`` (1-based position in ``frequencies``, the
    list of real frequencies: imaginary ones are not in it and are not counted) or by
    ``frequency`` (a value within MODE_MATCH_TOL of a mode).  Every rotor gets
    a mode of its own.  Rotors that give a frequency are assigned together, by
    the smallest total difference.  What the thermodynamics depend on is the
    set of oscillators removed, so that set must be unique: if two equally
    good assignments would remove different frequencies, the input is refused
    and ``mode`` has to be given.  Exchanging identical copies of a frequency,
    or which rotor takes which of the same modes, changes nothing and is not
    an ambiguity.  The result does not depend on the order of the rotors or
    of the frequency list.
    """
    fr = [float(f) for f in frequencies]
    out = [None] * len(rotors)
    tol = MODE_MATCH_TOL + 1e-9          # inclusive: 300.05 names 300.00
    taken = set()
    for n, r in enumerate(rotors):
        who = r.label or r.axis
        if r.frequency is not None and not (_is_number(r.frequency) and np.isfinite(r.frequency)
                                            and r.frequency > 0):
            raise ValueError(f"rotor {who}: the replaced frequency must be "
                             f"positive and finite, got {r.frequency}")
        if r.mode is None:
            continue
        if not (isinstance(r.mode, (int, np.integer)) and not isinstance(r.mode, bool)
                and 1 <= r.mode <= len(fr)):
            raise ValueError(f"rotor {who}: mode must be a whole number from 1 to {len(fr)} "
                             "(position among the real frequencies: imaginary ones in a file "
                             f"are left out before counting), got {r.mode!r}")
        k = int(r.mode) - 1
        if k in taken:
            raise ValueError(f"rotor {who}: mode {r.mode} is already replaced by another rotor")
        if r.frequency is not None and abs(fr[k] - r.frequency) > tol:
            raise ValueError(f"rotor {who}: mode {r.mode} is {fr[k]} cm^-1, but the rotor gives "
                             f"frequency {r.frequency} cm^-1")
        taken.add(k)
        out[n] = k
    asked = [(n, r) for n, r in enumerate(rotors) if r.mode is None and r.frequency is not None]
    if not asked:
        return out
    # distinct frequency values still available, with the positions that hold each
    where = {}
    for k, f in enumerate(fr):
        if k not in taken:
            where.setdefault(f, []).append(k)
    cand = [sorted((abs(f - r.frequency), f) for f in where if abs(f - r.frequency) <= tol)
            for _, r in asked]
    best = {"cost": np.inf, "sets": {}}
    left = {f: len(v) for f, v in where.items()}

    def walk(i, cost, picked):
        if cost > best["cost"] + MODE_TIE_TOL:
            return
        if i == len(asked):
            if cost < best["cost"] - MODE_TIE_TOL:
                best["sets"] = {}
            best["cost"] = min(best["cost"], cost)
            best["sets"].setdefault(tuple(sorted(picked)), list(picked))
            return
        for dv, f in cand[i]:
            if left[f]:
                left[f] -= 1
                walk(i + 1, cost + dv, picked + [f])
                left[f] += 1

    walk(0, 0.0, [])
    if not best["sets"]:
        short = next((r for (_, r), c in zip(asked, cand) if not c), asked[-1][1])
        raise ValueError(
            f"rotor {short.label or short.axis} replaces {short.frequency} cm^-1, which is not in "
            "the frequency list (or is already replaced by another rotor)")
    if len(best["sets"]) > 1:
        sets = sorted(best["sets"])
        raise ValueError(
            "the rotors' frequencies do not single out the modes they replace: the sets "
            + " and ".join(str(list(s)) for s in sets[:3]) + " cm^-1 fit equally well and give "
            "different thermodynamics. Give each such rotor its `mode` (1-based position among "
            "the real frequencies; imaginary ones are not counted).")
    (picked,) = best["sets"].values()
    for (n, _), f in zip(asked, picked):
        out[n] = where[f].pop(0)
    return out


def principal_moments(symbols, coords) -> np.ndarray:
    m = masses_of(symbols)
    xyz = np.asarray(coords, float)
    r = xyz - (m[:, None] * xyz).sum(0) / m.sum()
    inertia = np.einsum("i,ij,ij->", m, r, r) * np.eye(3) - np.einsum("i,ij,ik->jk", m, r, r)
    return np.linalg.eigvalsh(inertia)


@dataclass
class Species:
    symbols: list[str]
    coords: np.ndarray                 # Angstrom
    frequencies: list[float]           # cm^-1 (real modes only)
    rotors: list[Rotor] = field(default_factory=list)
    sigma_ext: int = 1
    multiplicity: int = 1
    energy: float | None = None        # electronic energy, kcal/mol (any common reference;
                                       # JSON may give "energy_hartree" instead).  None =
                                       # not given: reactions and rates then refuse to run.
    scale: dict = field(default_factory=dict)
    pressure: float = 1.0e5            # Pa
    label: str = ""

    def __post_init__(self):
        if numbers(self.coords, (len(self.symbols), 3)) is None:
            raise ValueError("coordinates must be three finite numbers for every atom (text and "
                             "True/False are not numbers)")
        self.coords = np.asarray(self.coords, float)
        for name, v in (("sigma_ext", self.sigma_ext), ("multiplicity", self.multiplicity)):
            if not (_is_number(v) and np.isfinite(v) and v >= 1 and float(v).is_integer()):
                raise ValueError(f"{name} must be a whole number >= 1, got {v!r}")
        if not (_is_number(self.pressure) and np.isfinite(self.pressure) and self.pressure > 0):
            raise ValueError(f"standard pressure must be positive and finite (Pa), got {self.pressure}")
        for r in self.rotors:
            if not (_is_number(r.sigma) and np.isfinite(r.sigma) and r.sigma >= 1):
                raise ValueError(f"rotor {r.label or r.axis}: sigma must be finite and >= 1")
        self._assign()
        for r in self.rotors:
            if r._levels is None:
                r.prepare(self.symbols, self.coords)

    def _assign(self):
        """Check the frequency list and pair rotors with the modes they replace.  Done
        again whenever the list or a rotor's ``frequency``/``mode`` has been changed."""
        key = (tuple(self.frequencies), tuple((r.frequency, r.mode) for r in self.rotors))
        if getattr(self, "_replaced_for", None) == key:      # (a NaN never compares equal)
            return self._replaced
        if not all(_is_number(f) and np.isfinite(f) and f > 0 for f in self.frequencies):
            raise ValueError("frequencies must be positive and finite numbers "
                             "(leave imaginary modes out)")
        self._replaced = _match_modes(self.frequencies, self.rotors)
        self._replaced_for = key
        return self._replaced

    # --- individual contributions (ln q, S, Cv, E) -----------------------
    def _translation(self, T):
        m = masses_of(self.symbols).sum() * AMU
        lam3 = (2 * np.pi * m * KB * T / H ** 2) ** 1.5
        q = lam3 * KB * T / self.pressure
        return np.log(q), R_CAL * (np.log(q) + 2.5), 1.5 * R_CAL, 1.5 * R_CAL * T / 1000

    def _rotation(self, T):
        if len(self.symbols) == 1:   # atom: no rotation
            return 0.0, 0.0, 0.0, 0.0
        I = principal_moments(self.symbols, self.coords) * AMU * ANGSTROM ** 2
        if I[0] < 1e-3 * I[2]:   # linear
            q = 8 * np.pi ** 2 * I[2] * KB * T / (self.sigma_ext * H ** 2)
            return np.log(q), R_CAL * (np.log(q) + 1.0), R_CAL, R_CAL * T / 1000
        q = (np.sqrt(np.pi) / self.sigma_ext
             * (8 * np.pi ** 2 * KB * T / H ** 2) ** 1.5 * np.sqrt(I.prod()))
        return np.log(q), R_CAL * (np.log(q) + 1.5), 1.5 * R_CAL, 1.5 * R_CAL * T / 1000

    def _ho(self, nu, T):
        return harmonic_oscillator(nu, T, **self.scale)

    def thermo(self, T: float, hindered: bool = True) -> dict:
        """Total ln q, S, Cv, Cp (cal/mol K) and thermal E, H (kcal/mol)."""
        if not (_is_number(T) and np.isfinite(T) and T > 0):
            raise ValueError(f"temperature must be positive and finite, got {T}")
        replaced = self._assign()
        lnq, S, Cv, E = map(sum, zip(self._translation(T), self._rotation(T)))
        lnq += np.log(self.multiplicity)
        S += R_CAL * np.log(self.multiplicity)
        # ln q of each mode is taken directly (ModeThermo.lnq), not as log(q): q itself
        # can be too small for a floating-point number when ln q is perfectly ordinary
        for nu in self.frequencies:
            h = self._ho(nu, T)
            lnq += h.lnq; S += h.S; Cv += h.Cv; E += h.E
        if hindered:
            for r, k in zip(self.rotors, replaced):
                if k is not None:
                    # remove the oscillator that is in the list (the rotor's ``frequency``
                    # names it to within MODE_MATCH_TOL; the two can differ in the last digits)
                    h = self._ho(self.frequencies[k], T)
                    lnq -= h.lnq; S -= h.S; Cv -= h.Cv; E -= h.E
                t = r.thermo(T)
                lnq += t.lnq; S += t.S; Cv += t.Cv; E += t.E
        RT = R_CAL * T / 1000
        return {"T": T, "lnq": float(lnq), "S": float(S), "Cv": float(Cv),
                "Cp": float(Cv + R_CAL), "E": float(E), "H": float(E + RT),
                "G": float(E + RT - T * S / 1000)}

    # --- I/O ---------------------------------------------------------------
    @classmethod
    def from_dict(cls, d: dict):
        rotors = []
        for r in d.get("rotors", []):
            pot = None
            if "a" in r:
                pot = FourierPotential(r["a"], r.get("b", np.zeros(len(r["a"]))),
                                       r.get("unit", "kcal/mol"))
            scan = (r["theta_deg"], r["energy"]) if "theta_deg" in r else None
            rotors.append(Rotor(axis=tuple(r["axis"]), sigma=r.get("sigma", 1),
                                potential=pot, scan=scan, scan_unit=r.get("unit", "kcal/mol"),
                                top=r.get("top"), mode=r.get("mode"),
                                frequency=r.get("frequency"), inertia=r.get("inertia"),
                                n_inertia=r.get("n_inertia", 3), label=r.get("label", ""),
                                free_rotor_below=r.get("free_rotor_below", 0.0)))
        # every entry is checked before any is left out: only a finite negative number
        # (the imaginary mode of a transition state, as programs print it) is dropped
        for f in d["frequencies"]:
            if not (_is_number(f) and np.isfinite(f) and f != 0):
                raise ValueError(f"frequencies must be finite, non-zero numbers, got {f!r}")
        return cls(symbols=d["symbols"], coords=d["coords"],
                   frequencies=[f for f in d["frequencies"] if f > 0],
                   rotors=rotors, sigma_ext=d.get("sigma_ext", 1),
                   multiplicity=d.get("multiplicity", 1),
                   energy=(d["energy_hartree"] * HARTREE_KCAL if "energy_hartree" in d
                           else d.get("energy")),
                   scale=d.get("scale", {}), label=d.get("label", ""),
                   pressure=d.get("pressure", 1.0e5))

    @classmethod
    def from_json(cls, path):
        return cls.from_dict(json.loads(Path(path).read_text()))


def require_energy(sp: Species) -> float:
    """Electronic energy of a species, or an error if the input gave none."""
    if sp.energy is None or not np.isfinite(sp.energy):
        raise ValueError(
            f"species {sp.label or sp.symbols!r} has no electronic energy "
            "('energy_hartree' or 'energy' in its file): reaction energies and rate "
            "coefficients cannot be computed without it")
    return float(sp.energy)


def tst_rate(ts: Species, reactants: list[Species], T: float,
             hindered: bool = True, kappa: float = 1.0) -> float:
    """Canonical TST rate coefficient ("Calck"-like).

    k = kappa (kT/h) (Q_TS / prod Q_R) exp(-dE/RT), with all partition functions
    referenced to the bottom of their wells (ZPE inside q) and dE the difference
    of electronic energies (``Species.energy``, kcal/mol).  The imaginary mode
    of the TS must not be in ``ts.frequencies``.  Units: s^-1 (unimolecular) or
    cm^3 molecule^-1 s^-1 (bimolecular), from per-volume translational q.
    """
    kT = KB * T

    def lnq_per_volume(sp):
        # remove the kT/p volume from the translational partition function
        return sp.thermo(T, hindered)["lnq"] - np.log(kT / sp.pressure)

    for sp in (ts, *reactants):
        require_energy(sp)
    dlnq = lnq_per_volume(ts) - sum(lnq_per_volume(r) for r in reactants)
    dE = ts.energy - sum(r.energy for r in reactants)
    k_si = kappa * kT / H * np.exp(dlnq - dE * 1000 / (R_CAL * T))  # m^3(n-1)/s
    return float(k_si * 1.0e6 ** (len(reactants) - 1))


def arrhenius_fit(T, k):
    """Least-squares ln k = ln A - Ea/RT; returns (A, Ea in kcal/mol)."""
    T = np.asarray(T, float)
    slope, intercept = np.polyfit(1.0 / T, np.log(k), 1)
    return float(np.exp(intercept)), float(-slope * R_CAL / 1000)
