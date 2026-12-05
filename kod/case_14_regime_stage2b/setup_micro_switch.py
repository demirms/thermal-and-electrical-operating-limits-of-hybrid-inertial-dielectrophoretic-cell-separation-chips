"""
setup_micro_switch.py -- micro IDE unit cell (kod/case_10_thermal_pilot/setup_case10_micro.py, unchanged) for
electroThermalDEPFoam_v3 with the mechanism switches of the decomposition:
  acet   on|off : ACET body force in the momentum equation (v3 switch acetForce)
  buoy   on|off : Boussinesq body force -betaT (T - T0) g, g = (0, -9.81, 0) (y = depth, electrodes at the
                  bottom; v3 switch buoyancy); betaT given (film-temperature value, beta_film.py)
  visc   on|off : mu(T) (off: bVisc = 0)
  sigeps on|off : sigma(T), eps(T) (off: alphaSigma = alphaEps = 0). Note: with sigeps off the ACET force,
                  which is built from grad(sigma)/sigma and grad(eps)/eps, vanishes as well (model structure).
With acet on, buoy off, visc on, sigeps on the case is exactly the pilot / stage-1 case (regression G1).

Usage: python3 setup_micro_switch.py <caseDir> <level> <sigma> <Vpp> <acet> <buoy> <visc> <sigeps> <betaT>
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_case10_micro as sm  # noqa: E402


def main(case, level, sigma, vpp, acet, buoy, visc, sigeps, betaT):
    sm.setup(case, level, float(sigma), float(vpp))
    f = f"{case}/constant/electroThermalProperties"
    s = open(f).read()
    if visc == "off":
        s = re.sub(r"(bVisc \[[^\]]*\]) [^;]+;", r"\1 0;", s)
    if sigeps == "off":
        s = re.sub(r"(alphaSigma \[[^\]]*\]) [^;]+;", r"\1 0;", s)
        s = re.sub(r"(alphaEps \[[^\]]*\]) [^;]+;", r"\1 0;", s)
    s += (f"acetForce {acet};\nbuoyancy {buoy};\nbetaT {float(betaT):.8e};\ngVec (0 -9.81 0);\n")
    open(f, "w").write(s)
    p = json.load(open(f"{case}/case_params.json"))
    p.update(acet=acet, buoy=buoy, visc=visc, sigeps=sigeps, betaT=float(betaT), T0=sm.T0)
    json.dump(p, open(f"{case}/case_params.json", "w"), indent=1)
    print(s[-600:])


if __name__ == "__main__":
    main(*sys.argv[1:])
