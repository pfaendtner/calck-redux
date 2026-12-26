import sys, json, copy
import numpy as np
import pathlib
ROOT = str(pathlib.Path(__file__).resolve().parents[2]); sys.path.insert(0, ROOT+"/src")
from hr1d.reaction import Reaction, RK
from hr1d.species import Species, Rotor
from hr1d.fourier import FourierPotential
from hr1d.thermo import hindered_rotor, free_rotor
rx = Reaction.from_json(ROOT+"/examples/data/reaction_B.json")
print("rotors:", [(s.label[:25], len(s.rotors)) for s in rx.reactants+[rx.ts]+rx.products])
print("--- Ea reported vs -R d ln k/d(1/T) (central difference, dT=0.01 K)")
for T in (298.15, 600, 1000):
    h=0.01
    for side in ("forward","reverse"):
        k=rx.kinetics(T)[side]; lp=rx.kinetics(T+h)[side]["lnk"]; lm=rx.kinetics(T-h)[side]["lnk"]
        Ea_num = RK*T*T*(lp-lm)/(2*h)
        print(f"T={T} {side}: Ea reported {k['Ea']:.5f}  numerical {Ea_num:.5f}  diff {k['Ea']-Ea_num:+.5f}")
t=rx.thermo(298.15); print("dG unrounded", t["dG"], "dH", t["dH"], "dS", t["dS"])
print("--- same with scale factors removed")
rx2 = Reaction.from_json(ROOT+"/examples/data/reaction_B.json")
for s in rx2.reactants+[rx2.ts]+rx2.products: s.scale={}
for T in (298.15,1000):
    h=0.01; k=rx2.kinetics(T)["forward"]; Ea_num=RK*T*T*(rx2.kinetics(T+h)["forward"]["lnk"]-rx2.kinetics(T-h)["forward"]["lnk"])/(2*h)
    print(f"T={T}: diff {k['Ea']-Ea_num:+.2e}")
print("--- unequal path degeneracy")
rx.path_degeneracy_reverse=2.0
k=rx.kinetics(298.15); print("reported detailed_balance_error", k["detailed_balance_error"], " ln(kf/kr)-lnKc =", k["forward"]["lnk"]-k["reverse"]["lnk"]-rx.thermo(298.15)["lnKc"])
print("--- free_rotor_below with potential units")
for unit, f in (("kcal/mol",1.0),("kJ/mol",4.184),("cm-1",349.755)):
    p=FourierPotential(np.array([0.05*f]), np.array([0.0]), unit)
    r=Rotor(axis=(1,2), potential=p, inertia=5.0, free_rotor_below=0.25); r.prepare(None,None)
    print(unit, "barrier", p.checks()["barrier_max"], "q(298.15)=", r.thermo(298.15).q)
print("--- hindered_rotor sigma=-1, sigma=0")
lev=np.linspace(0,5000,500)
for s in (-1,0):
    try: print(s, hindered_rotor(lev,300,s).q)
    except Exception as ex: print(s,"raised",ex)
print("--- species without energy_hartree: any warning?")
d=json.load(open(ROOT+"/examples/data/species_C.json")); d.pop("energy_hartree"); sp=Species.from_dict(d); print("energy used:", sp.energy)
