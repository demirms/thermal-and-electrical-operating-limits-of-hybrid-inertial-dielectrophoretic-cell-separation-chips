"""
j11_setup_v3.py -- 2D streamwise x depth conjugate case of the Zhang et al.
(2018) chip for electroThermalCHTFoam_v3.

The case is that of kod/case_13_regime_stage2/setup_stage2_macro.py (imported and called unchanged: same mesh,
source, velocity, heat path, sigma(T) options); this wrapper only
  - switches the application to electroThermalCHTFoam_v3,
  - cap mode  off     : no kCap entry (version-2 behaviour; identity test against the recorded v2 runs);
              fix     : the 10 um solid cap under the lid becomes PDMS (kCap = K_PDMS = 0.15 W/(m K), field
                        0/capIndicator = 1 in the cap block) and the series resistance on the outer top face
                        carries the remaining PDMS thickness: 1/h_top = (t_PDMS - t_cap)/k_PDMS + 1/h_air, so that
                        the lid is 5 mm of PDMS in total (chosen variant);
              fixfull : PDMS cap and the unchanged h_top of the full 5 mm (lid 5.01 mm; sensitivity only);
  - ambient offset dTamb [K]: Tamb = T0 + dTamb (inlet stays at T0; Tsigma0 = T0) for the 37 C inlet /
    25 C ambient superposition runs (A3).

Usage: python3 j11_setup_v3.py <caseDir> <level> <sigma> <Vpp> <hBot> <Q_uL_min> <Le_mm> <sigmaModel> <alpha>
                               <off|fix|fixfull> <dTamb>
"""
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_stage2_macro as s2  # noqa: E402
from params_case10 import T0, K_PDMS, T_PDMS, H_AIR_TOP, H_TOP_EFF  # noqa: E402
import setup_case10_macro as base  # noqa: E402


def main(case, level, sigma, vpp, hbot, q_ul, le_mm, model, alpha, cap, dtamb):
    s2.main(case, level, sigma, vpp, hbot, q_ul, le_mm, model, alpha)
    cd = open(f"{case}/system/controlDict").read().replace("application electroThermalCHTFoam_v2;",
                                                            "application electroThermalCHTFoam_v3;")
    open(f"{case}/system/controlDict", "w").write(cd)
    pf = f"{case}/constant/chtProperties"
    txt = open(pf).read()
    tamb = T0 + float(dtamb)
    txt = re.sub(r"^Tamb\s+[^;]+;", f"Tamb                   {tamb:.10g};", txt, flags=re.M)
    h_top = H_TOP_EFF
    c = np.load(f"{case}/cells.npy")
    if cap in ("fix", "fixfull"):
        if cap == "fix":
            h_top = 1.0 / ((T_PDMS - base.T_CAP) / K_PDMS + 1.0 / H_AIR_TOP)
        txt = re.sub(r"^hFixedTop\s+[^;]+;", f"hFixedTop              {h_top:.10g};", txt, flags=re.M)
        txt += f"kCap                   {K_PDMS:.10g};\n"
        ind = (c[:, 4] == 2).astype(float)
        n = len(ind)
        body = "\n".join(f"{v:.1f}" for v in ind)
        hdr = "FoamFile\n{\n    format ascii;\n    class volScalarField;\n    object capIndicator;\n}\n"
        bcs = "\n".join(f"    {k} {{ type zeroGradient; }}" for k in ("inlet", "outlet", "outerBottom", "outerTop"))
        open(f"{case}/0/capIndicator", "w").write(
            hdr + f"\ndimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> {n}\n(\n{body}\n)\n;\n"
            f"boundaryField\n{{\n{bcs}\n    frontAndBack {{ type empty; }}\n}}\n")
    elif cap != "off":
        raise SystemExit("cap must be off, fix or fixfull")
    open(pf, "w").write(txt)
    info = json.load(open(f"{case}/case_params.json"))
    info.update(solver="electroThermalCHTFoam_v3", cap=cap, kCap=K_PDMS if cap != "off" else None,
                hTop=h_top, Tamb=tamb, dTamb=float(dtamb), t_cap=base.T_CAP)
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)
    print("j11:", json.dumps({k: info[k] for k in ("cap", "hTop", "Tamb", "sigmaModel", "Q_uL_min", "Vpp")}))


if __name__ == "__main__":
    main(*sys.argv[1:])
