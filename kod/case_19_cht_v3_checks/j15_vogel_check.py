# -*- coding: utf-8 -*-
"""Compares the Vogel viscosity law of the paper with the IAPWS 2008 reference viscosity (Huber et al. 2009).
Reference: the iapws package (1.5.5), _Viscosity (IAPWS 2008 formulation) with the IAPWS-95 density at p = 0.101325 MPa.
Verification point: Huber 2009 table (T = 298.15 K, rho = 998 kg/m3) mu = 889.735100 uPa s (same as the package's own test).
Output: j15_vogel_check.json"""
import sys, json
import numpy as np
from iapws import IAPWS95
from iapws._iapws import _Viscosity
sys.stdout.reconfigure(encoding="utf-8")
A, B, C = 2.414e-5, 247.8, 140.0
vogel = lambda T: A * 10 ** (B / (T - C))
chk = _Viscosity(998.0, 298.15) * 1e6
print("IAPWS 2008 verification point mu(298.15 K, 998 kg/m3) = %.6f uPa s (Huber 2009: 889.735100)" % chk)
rows = []
for Tc in range(20, 61, 5):
    T = Tc + 273.15
    w = IAPWS95(T=T, P=0.101325)
    mu = _Viscosity(w.rho, T)
    rows.append((Tc, mu, vogel(T)))
print("T[C]  mu_IAPWS[mPa s]  mu_Vogel[mPa s]  dev[%]")
for Tc, mu, v in rows: print("%4d  %.5f  %.5f  %+.2f" % (Tc, mu*1e3, v*1e3, 100*(v-mu)/mu))
dev = [100*(v-mu)/mu for _, mu, v in rows]
print("max |dev| 20-60 C: %.2f %%" % max(abs(x) for x in dev))
# logarithmic slope d ln mu/dT at 25 and 37 C: Vogel vs IAPWS
def slope(f, Tc):
    T = Tc + 273.15; h = 0.5
    return (np.log(f(T+h)) - np.log(f(T-h))) / (2*h)
iap = lambda T: _Viscosity(IAPWS95(T=T, P=0.101325).rho, T)
for Tc in (25, 37):
    print("dln(mu)/dT at %d C: Vogel %.4f 1/K, IAPWS %.4f 1/K" % (Tc, slope(vogel, Tc), slope(iap, Tc)))
# Bulk factor at 37 C relative to 25 C (used for bulk viscosity change)
print("mu(37)/mu(25): Vogel %.4f, IAPWS %.4f" % (vogel(310.15)/vogel(298.15), iap(310.15)/iap(298.15)))
print("mu(25) Vogel %.5e, IAPWS %.5e Pa s" % (vogel(298.15), iap(298.15)))
json.dump({"check_mu_uPas": chk, "rows": rows,
 "slopes": {str(Tc): [slope(vogel,Tc), slope(iap,Tc)] for Tc in (25,37)}}, open("j15_vogel_check.json","w"), indent=1)
