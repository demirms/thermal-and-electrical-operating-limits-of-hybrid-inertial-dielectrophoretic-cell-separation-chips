"""
joule_scale_case08.py -- order-of-magnitude Joule heating and electrothermal estimates for the
Zhang et al. (2018) device (no thermal runs).

Inputs: joule_factor = int |E_rms|^2 dA over one half period (40 um) of the IDE unit cell for
1 V RMS between the combs (ideM4, field_profile_case08.json).
Estimates at V_pp = 27, 48, 60 (the paper's threshold range):
  q' = sigma dV_rms^2 * joule_factor            [W per m of finger length per 40 um]
  q'' = q' / 40 um                              [W/m^2 areal heating over the electrodes]
  dT_local = sigma dV_rms^2 / k_water           (Ramos et al. 1998 local scale, order only)
  dT_1D   = q'' t_g / k_g                       (whole electrode area heated, heat through a
                                                glass slide of thickness t_g = 1 mm, named choice;
                                                upper-bound type estimate, PDMS side ignored)
  dT_adv  = q'' W L_c / (rho c_p Q)             (bulk rise of the stream over a heated channel
                                                length L_c = 50 mm, named choice)
  omega tau, the electrothermal frequency factor 1/(1 + (omega tau)^2).
Output: joule_scale_case08.json
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SIG, EPS = 1.5e-4, 78 * 8.8541878128e-12
KW, KG, RHO, CP = 0.6, 1.1, 1000.0, 4184.0
Q = 300e-9 / 60
W = 200e-6
TG, LC = 1e-3, 50e-3


def main():
    jf = json.load(open(os.path.join(HERE, "field_profile_case08.json")))["meshes"]["ideM4"]["joule_factor"]
    out = dict(joule_factor_V2=jf)
    om = 2 * np.pi * 1e6
    tau = EPS / SIG
    out["omega_tau"] = om * tau
    out["ET_frequency_factor"] = 1 / (1 + (om * tau) ** 2)
    for vpp in (27.0, 48.0, 60.0):
        dv2 = (vpp / (2 * np.sqrt(2))) ** 2
        qp = SIG * dv2 * jf
        qpp = qp / 40e-6
        out[f"Vpp_{vpp:.0f}"] = dict(dV_rms=np.sqrt(dv2), q_line_W_per_m=qp, q_area_W_per_m2=qpp,
                                     dT_local_K=SIG * dv2 / KW, dT_1D_glass_K=qpp * TG / KG,
                                     dT_adv_K=qpp * W * LC / (RHO * CP * Q))
    json.dump(out, open(os.path.join(HERE, "joule_scale_case08.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
