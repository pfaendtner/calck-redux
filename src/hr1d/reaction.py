"""Reaction thermochemistry, equilibrium constants and TST rate coefficients.

Everything here is derived from one function per species,

    G(T) = E_elec + H_thermal(T) - T S(T)          (ideal gas, standard pressure)

so the results are thermodynamically consistent by construction:

    dG  = dH - T dS                       (reaction and activation)
    Kp  = exp(-dG / RT)
    Kc  = Kp (p0 / kB T)^dn               (dn = moles products - moles reactants)
    k_f = kappa L (kB T / h) c0^(1-n) exp(-dG_f^ddagger / RT)
    k_r = same expression from the product side
    k_f / k_r = Kc L_f / L_r              (an identity of this construction; asserted)

where c0 = p0 / kB T converts the standard state from pressure to
concentration, n is the molecularity and L the reaction-path degeneracy.
With L_f = L_r this is detailed balance, k_f / k_r = Kc.  If the two path
degeneracies differ, k_f / k_r computed here differs from the Kc computed
here by exactly their ratio, whatever the symmetry numbers are, because Kc
comes from the same species data and does not contain L.  Whether a given
pair of degeneracies and symmetry numbers describes the reaction is the
user's to decide; the check cannot tell.  Because both sides come from the
same G(T), it shows that the code is consistent with itself, not that the
inputs are right.

Kp is the dimensionless ratio exp(-dG/RT) for the standard pressure p0 of
the species (1 bar by default; a species file may give another in Pa, and
all species of a reaction must share one).  It is reported as dimensionless
together with p0; the equilibrium ratio of partial pressures is Kp p0^dn.
Kc does not depend on p0.

The Arrhenius parameters reported at each temperature are local ones,
Ea = dH^ddagger + n R T and A = k exp(Ea / RT); with the Wigner correction
Ea also contains -RT (u^2/12)/(1 + u^2/24), u = h c |nu| / kT.  Ea equals
-R d ln k / d(1/T) exactly when S and H derive from one partition function,
i.e. without property-specific frequency scale factors.  With the Scott &
Radom factors it differs from the numerical slope; in the stored example
by up to 0.0034 kcal/mol, which is not a bound for other species.

When no frequency scale factors are used this is identical to the partition
function form of TST (:func:`hr1d.species.tst_rate`); `consistency()` reports
the difference.  With property-specific scale factors (Scott & Radom) the
scaled S and H no longer derive from a single partition function, and the
free-energy form used here is the one that keeps K and k_f/k_r consistent.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .constants import H, KB, KB_CM, N_A, R_CAL
from .species import Species, require_energy

RK = R_CAL / 1000.0     # kcal/mol/K


def _check_imaginary(v):
    if not (isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)
            and np.isfinite(v) and v != 0):
        raise ValueError(f"imaginary_frequency must be a finite, non-zero number (cm^-1), got {v!r}")


def wigner(imag_cm: float, T: float) -> float:
    """Wigner tunnelling correction, 1 + (h nu / kT)^2 / 24."""
    _check_imaginary(imag_cm)
    if not (isinstance(T, (int, float, np.integer, np.floating)) and not isinstance(T, (bool, np.bool_))
            and np.isfinite(T) and T > 0):
        raise ValueError(f"temperature must be positive and finite, got {T!r}")
    return 1.0 + (abs(imag_cm) / (KB_CM * T)) ** 2 / 24.0


@dataclass
class Reaction:
    reactants: list[Species]
    products: list[Species]
    ts: Species | None = None
    imaginary_frequency: float | None = None     # cm^-1, for tunnelling
    tunneling: str = "none"                      # "none" or "wigner"
    path_degeneracy: float = 1.0                 # forward
    path_degeneracy_reverse: float | None = None

    def __post_init__(self):
        for name in ("path_degeneracy", "path_degeneracy_reverse"):
            v = getattr(self, name)
            if v is None and name == "path_degeneracy":
                raise ValueError("path_degeneracy must be given (a positive number)")
            if v is not None and not (isinstance(v, (int, float, np.integer, np.floating))
                                      and not isinstance(v, (bool, np.bool_))
                                      and np.isfinite(v) and v > 0):
                raise ValueError(f"{name} must be positive and finite, got {v}")
        if self.imaginary_frequency is not None:
            _check_imaginary(self.imaginary_frequency)
        if not self.reactants or not self.products:
            raise ValueError("a reaction needs at least one reactant and one product")
        p0 = {s.pressure for s in self.reactants + self.products + ([self.ts] if self.ts else [])}
        if len(p0) != 1:
            raise ValueError(f"all species must share one standard pressure, got {sorted(p0)} Pa")
    label: str = ""
    hindered: bool = True

    # ---- species level ----------------------------------------------------
    def _props(self, sp: Species, T: float) -> dict:
        t = sp.thermo(T, self.hindered)
        Hs = require_energy(sp) + t["H"]
        return {"H": Hs, "S": t["S"], "G": Hs - T * t["S"] / 1000.0,
                "Cp": t["Cp"], "lnq": t["lnq"]}

    def _sum(self, group, T, key):
        return sum(self._props(s, T)[key] for s in group)

    # ---- reaction thermochemistry ------------------------------------------
    def thermo(self, T: float) -> dict:
        """dH, dG (kcal/mol), dS, dCp (cal/mol K), Kp (dimensionless, for the standard
        pressure returned as p0_bar), Kc ((molecule/cm^3)^dn)."""
        d = {k: self._sum(self.products, T, k) - self._sum(self.reactants, T, k)
             for k in ("H", "S", "G", "Cp")}
        dn = len(self.products) - len(self.reactants)
        p0 = self.reactants[0].pressure
        lnKp = -d["G"] / (RK * T)
        c0 = p0 / (KB * T) * 1.0e-6           # molecule / cm^3 at standard pressure
        lnKc = lnKp + dn * np.log(c0)
        return {"T": T, "dH": d["H"], "dS": d["S"], "dG": d["G"], "dCp": d["Cp"],
                "lnKp": lnKp, "Kp": float(np.exp(lnKp)), "lnKc": float(lnKc),
                "Kc": float(np.exp(lnKc)), "dn": dn,
                "p0_bar": p0 / 1.0e5,
                "Kp_unit": f"dimensionless (p0 = {p0 / 1.0e5:g} bar)",
                "Kc_unit": f"(molecule/cm^3)^{dn}" if dn else "-"}

    # ---- kinetics -----------------------------------------------------------
    def _kappa(self, T):
        if self.tunneling == "none":
            return 1.0
        if self.tunneling == "wigner":
            if self.imaginary_frequency is None:
                raise ValueError("Wigner correction needs imaginary_frequency")
            return wigner(self.imaginary_frequency, T)
        raise ValueError(f"unknown tunnelling model {self.tunneling!r}")

    def _one_way(self, side, T, L):
        n = len(side)
        act = {k: self._props(self.ts, T)[k] - self._sum(side, T, k) for k in ("H", "S", "G")}
        c0 = side[0].pressure / (KB * T) * 1.0e-6        # molecule/cm^3
        lnk = (np.log(self._kappa(T) * L * KB * T / H) + (1 - n) * np.log(c0)
               - act["G"] / (RK * T))
        Ea = act["H"] + n * RK * T        # local Arrhenius energy without tunnelling (see module docstring)
        if self.tunneling == "wigner":
            u2 = (abs(self.imaginary_frequency) / (KB_CM * T)) ** 2
            Ea -= RK * T * (u2 / 12.0) / (1.0 + u2 / 24.0)
        return {"k": float(np.exp(lnk)), "lnk": float(lnk), "dH_act": act["H"],
                "dS_act": act["S"], "dG_act": act["G"], "Ea": float(Ea),
                "A": float(np.exp(lnk + Ea / (RK * T))), "n": n}

    def kinetics(self, T: float) -> dict:
        """Forward and reverse TST rate coefficients and activation parameters.

        Units: s^-1 (unimolecular) or cm^3 molecule^-1 s^-1 (bimolecular).
        """
        if self.ts is None:
            raise ValueError("reaction has no transition state")
        Lf = self.path_degeneracy
        Lr = self.path_degeneracy if self.path_degeneracy_reverse is None \
            else self.path_degeneracy_reverse
        f = self._one_way(self.reactants, T, Lf)
        r = self._one_way(self.products, T, Lr)
        out = {"T": T, "kappa": self._kappa(T), "forward": f, "reverse": r}
        # detailed balance: k_f / k_r = Kc (L_f / L_r)
        lhs = f["lnk"] - r["lnk"]
        rhs = self.thermo(T)["lnKc"] + np.log(Lf / Lr)
        out["detailed_balance_error"] = float(abs(lhs - rhs))
        # the plain detailed-balance residual, without the path-degeneracy ratio
        out["lnkf_over_kr_minus_lnKc"] = float(lhs - self.thermo(T)["lnKc"])
        out["path_degeneracy_ratio"] = float(Lf / Lr)
        if out["detailed_balance_error"] > 1e-8:
            raise AssertionError("k_f/k_r != Kc L_f/L_r: internal consistency violated")
        return out

    def consistency(self, T: float) -> dict:
        """Internal checks at one temperature (all values should be ~0).

        dG_identity      |dG - (dH - T dS)|                           kcal/mol
        detailed_balance |ln(k_f/k_r) - ln(Kc L_f/L_r)|  (the identity built in)
        lnkf_over_kr_minus_lnKc  ln(k_f/k_r) - ln Kc, signed; equals ln(L_f/L_r),
                         so it is zero only for equal path degeneracies
        lnK_vs_q         |ln Kp - ln Kp from partition functions|; zero only
                         without property-specific frequency scale factors
        """
        th = self.thermo(T)
        out = {"dG_identity": abs(th["dG"] - (th["dH"] - T * th["dS"] / 1000.0))}
        dlnq = self._sum(self.products, T, "lnq") - self._sum(self.reactants, T, "lnq")
        dE = (sum(require_energy(s) for s in self.products)
              - sum(require_energy(s) for s in self.reactants))
        out["lnK_vs_q"] = abs(th["lnKp"] - (dlnq - dE / (RK * T)))
        if self.ts is not None:
            k = self.kinetics(T)
            out["detailed_balance"] = k["detailed_balance_error"]
            out["lnkf_over_kr_minus_lnKc"] = k["lnkf_over_kr_minus_lnKc"]
        return out

    # ---- I/O ---------------------------------------------------------------
    @classmethod
    def from_json(cls, path):
        path = Path(path)
        d = json.loads(path.read_text())

        def load(x):
            if isinstance(x, dict):
                return Species.from_dict(x)
            return Species.from_json(path.parent / x)

        ts = load(d["ts"]) if d.get("ts") else None
        return cls(reactants=[load(x) for x in d["reactants"]],
                   products=[load(x) for x in d["products"]], ts=ts,
                   imaginary_frequency=d.get("imaginary_frequency"),
                   tunneling=d.get("tunneling", "none"),
                   path_degeneracy=d.get("path_degeneracy", 1.0),
                   path_degeneracy_reverse=d.get("path_degeneracy_reverse"),
                   label=d.get("label", ""))


def per_mole(k: float, molecularity: int) -> float:
    """Convert cm^3 molecule^-1 s^-1 to cm^3 mol^-1 s^-1 (no-op if unimolecular)."""
    return k * N_A ** (molecularity - 1)
