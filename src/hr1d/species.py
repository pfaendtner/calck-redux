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
    potential  : FourierPotential, or give ``scan`` = (theta_deg, V) to fit
    frequency  : harmonic frequency (cm^-1) replaced by this rotor
    inertia    : reduced moment (amu A^2); computed as I(2, n_inertia) if None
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
    _levels: np.ndarray | None = field(default=None, repr=False)

    def prepare(self, symbols, coords, n_grid=1001):
        if self.potential is None:
            if self.scan is None:
                raise ValueError("rotor needs a potential or scan data")
            self.potential = fit_fourier(*self.scan)
        if self.inertia is None:
            i, j = self.axis[0] - 1, self.axis[1] - 1
            top = ([t - 1 for t in self.top] if self.top
                   else find_top((symbols, coords), j, i))
            self.inertia = reduced_moment(symbols, coords, (i, j), top, self.n_inertia)
        self._levels = solve_levels(self.potential, self.inertia, n_grid=n_grid)
        return self

    def thermo(self, T: float) -> ModeThermo:
        barrier = self.potential.checks()["barrier_max"]
        if barrier / (R_CAL * T / 1000.0) < self.free_rotor_below:
            return free_rotor(self.inertia, T, self.sigma)
        return hindered_rotor(self._levels, T, self.sigma)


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
    energy: float = 0.0                # electronic energy, kcal/mol (any common reference;
                                       # JSON may give "energy_hartree" instead)
    scale: dict = field(default_factory=dict)
    pressure: float = 1.0e5            # Pa
    label: str = ""

    def __post_init__(self):
        self.coords = np.asarray(self.coords, float)
        for r in self.rotors:
            if r._levels is None:
                r.prepare(self.symbols, self.coords)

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
        lnq, S, Cv, E = map(sum, zip(self._translation(T), self._rotation(T)))
        lnq += np.log(self.multiplicity)
        S += R_CAL * np.log(self.multiplicity)
        for nu in self.frequencies:
            h = self._ho(nu, T)
            lnq += np.log(h.q); S += h.S; Cv += h.Cv; E += h.E
        if hindered:
            for r in self.rotors:
                if r.frequency is not None:
                    h = self._ho(r.frequency, T)
                    lnq -= np.log(h.q); S -= h.S; Cv -= h.Cv; E -= h.E
                t = r.thermo(T)
                lnq += np.log(t.q); S += t.S; Cv += t.Cv; E += t.E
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
                                potential=pot, scan=scan, top=r.get("top"),
                                frequency=r.get("frequency"), inertia=r.get("inertia"),
                                n_inertia=r.get("n_inertia", 3), label=r.get("label", ""),
                                free_rotor_below=r.get("free_rotor_below", 0.0)))
        return cls(symbols=d["symbols"], coords=d["coords"],
                   frequencies=[f for f in d["frequencies"] if f > 0],
                   rotors=rotors, sigma_ext=d.get("sigma_ext", 1),
                   multiplicity=d.get("multiplicity", 1),
                   energy=(d["energy_hartree"] * HARTREE_KCAL if "energy_hartree" in d
                           else d.get("energy", 0.0)),
                   scale=d.get("scale", {}), label=d.get("label", ""))

    @classmethod
    def from_json(cls, path):
        return cls.from_dict(json.loads(Path(path).read_text()))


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

    dlnq = lnq_per_volume(ts) - sum(lnq_per_volume(r) for r in reactants)
    dE = ts.energy - sum(r.energy for r in reactants)
    k_si = kappa * kT / H * np.exp(dlnq - dE * 1000 / (R_CAL * T))  # m^3(n-1)/s
    return float(k_si * 1.0e6 ** (len(reactants) - 1))


def arrhenius_fit(T, k):
    """Least-squares ln k = ln A - Ea/RT; returns (A, Ea in kcal/mol)."""
    T = np.asarray(T, float)
    slope, intercept = np.polyfit(1.0 / T, np.log(k), 1)
    return float(np.exp(intercept)), float(-slope * R_CAL / 1000)
