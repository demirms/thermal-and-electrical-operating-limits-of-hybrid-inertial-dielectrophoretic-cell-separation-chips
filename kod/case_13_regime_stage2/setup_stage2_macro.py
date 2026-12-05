"""
setup_stage2_macro.py -- 2D streamwise x depth conjugate heat-transfer case of the Zhang et al. (2018)
chip for electroThermalCHTFoam_v2, regime-map stage 2.

Same model as the verified pilot case (kod/case_10_thermal_pilot/setup_case10_macro.py, imported and
reused unchanged) with three parameters opened:
  - flow rate Q [uL/min] -> plane-Poiseuille mean velocity Q/(W H), W x H = 200 x 40 um;
  - heated (electrode) length L_e [mm]; the number of streamwise cells over L_e is scaled with L_e so
    that the cell size stays that of the pilot (13.5 mm / 270 cells per level);
  - sigma(T) feedback of the Joule source (blocks B): sigmaModel constant | exponential | linear with
    alpha = 0.02 1/K about T_sigma0 = inlet temperature 298.15 K. E2 is kept fixed (voltage-driven IDE:
    a uniform change of sigma leaves the potential of div(sigma grad phi) = 0 unchanged; only the
    sigma variation inside one electrode period alters the field, error order alpha * dT_period).

Usage: python3 setup_stage2_macro.py <caseDir> <level> <sigma> <Vpp> <hBot> <Q_uL_min> <Le_mm>
                                     [sigmaModel] [alpha]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_case10_macro as base  # noqa: E402
from params_case10 import W, H, T0  # noqa: E402


def main(case, level, sigma, vpp, hbot, q_ul, le_mm, model="constant", alpha="0.02"):
    q = float(q_ul) * 1e-9 / 60.0
    le = float(le_mm) * 1e-3
    base.U_MEAN = q / (W * H)
    base.L_E = le
    n_e = int(round(270 * le / 13.5e-3))

    def layout(lv):
        m = int(lv)
        xb = [(base.L_UP, 30 * m, 0.05), (le, n_e * m, 1.0), (base.L_DN, 50 * m, 20.0)]
        yb = [(base.T_GLASS, 40 * m, 0.01), (H, 40 * m, 10.0), (base.T_CAP, 2 * m, 1.0)]
        return xb, yb
    base.layout = layout
    base.setup(case, level, float(sigma), float(vpp), float(hbot))
    # solver name and v2 options
    cd = open(f"{case}/system/controlDict").read().replace("application electroThermalCHTFoam;",
                                                            "application electroThermalCHTFoam_v2;")
    open(f"{case}/system/controlDict", "w").write(cd)
    with open(f"{case}/constant/chtProperties", "a") as f:
        f.write(f"sigmaModel             {model};\nalphaSigmaF            {float(alpha):.10g};\n"
                f"Tsigma0                {T0:.10g};\nuseKLocal              false;\ndivCorrection          false;\n")
    info = json.load(open(f"{case}/case_params.json"))
    info.update(Q_uL_min=float(q_ul), U_mean=base.U_MEAN, L_e=le, n_e=n_e, sigmaModel=model,
                alphaSigma=float(alpha) if model != "constant" else 0.0,
                Theta_b_const=info["P_joule_per_m_depth"] / (1000.0 * 4184.0 * base.U_MEAN * H))
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
