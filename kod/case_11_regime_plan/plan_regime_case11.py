"""
plan_regime_case11.py -- planning arithmetic for the regime map. No CFD, no trajectories.

Computes, from closed-form expressions only:
  1. map coordinates of the planned points: bulk thermal load Theta_b = P_J/(rho c_p Q) [K] (adiabatic bulk rise),
     thermal Peclet number Pe = U_mean H / alpha, Re_Dh, omega*tau, for the Zhang et al. (2018) device
     (Joule factor of the verified IDE unit cell, params_case10.py) at Q = 100 / 300 / 600 uL/min and the
     published media / voltages;
  2. threshold curves on the map: Delta T = 5 K (advection-dominated limit phi ~ 1), CEM43 = 1 min
     (residence time on the heated length, inlet 25 / 37 C), ACET/DEP = 0.1 (Coulomb scaling from the pilot);
  3. closed-form adiabatic bulk rise with sigma(T) feedback (uniform source, voltage-driven IDE):
     exponential sigma: T_out = -ln(1 - a Theta)/a ; linear sigma: T_out = (exp(a Theta) - 1)/a
     (verification target for the planned macro sigma(T) run; runaway bound a*Theta -> 1);
  4. del Rosal et al. (2013) device (Lab Chip 13, 3119; full text): field check of Eq. (1), Joule power split
     narrow / wide, Theta_b per narrow section and for the whole channel, Pe, residence time, and a crude
     conduction bound (line source over a glass slide whose bottom is held at 20 C) -- order-of-magnitude
     pre-check only (beklenti);
  5. compute budget of the planned run list from the logged durations of earlier runs.
Output: plan_regime_case11.json (same folder).
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "case_10_thermal_pilot"))
import params_case10 as P  # noqa: E402

RHOCP = P.RHO * P.CP
ALPHA_T = P.KW / RHOCP
NU = P.MU / P.RHO
PR = NU / ALPHA_T


def zhang_point(sigma, vpp, q_ulmin, L=P.L_E):
    q = q_ulmin * 1e-9 / 60.0
    u = q / (P.W * P.H)
    p_j = P.q_area(sigma, vpp) * P.W * L                      # W
    theta = p_j / (RHOCP * q)
    dh = 2 * P.W * P.H / (P.W + P.H)
    tau = P.EPS_M / sigma
    return dict(sigma=sigma, Vpp=vpp, Q_uLmin=q_ulmin, U=u, P_J_W=p_j, Theta_b_K=theta,
                Pe=u * P.H / ALPHA_T, Re_Dh=u * dh / NU, omega_tau=P.OMEGA * tau,
                Le_over_PeH=L / (u * P.H / ALPHA_T * P.H), t_res_heated_s=L / u)


def cem43_T_needed(t_s):
    """temperature (C, >= 43) at which a constant exposure of duration t_s gives CEM43 = 1 min"""
    return 43.0 + math.log2(60.0 / t_s)


def feedback(theta, a=P.ALPHA_SIG):
    exp_model = -math.log(1 - a * theta) / a if a * theta < 1 else float("inf")
    lin_model = (math.exp(a * theta) - 1) / a
    return dict(Theta_b=theta, exp_sigma=exp_model, lin_sigma=lin_model,
                exp_gain=exp_model / theta - 1, lin_gain=lin_model / theta - 1)


out = dict(water=dict(alpha_T=ALPHA_T, Pr=PR, nu=NU))

# 1. planned points on the Zhang device
media = {"P1_DI_Tween": 1.5e-4, "Tada_15mS": 0.015, "P2_Tada_40mS": 0.04, "delRosal_140mS": 0.14,
         "Tada_400mS": 0.4, "P3_PBS": 1.54}  # Park et al. 2011, p. 2899
volts = (27.0, 48.0)
flows = (100.0, 300.0, 600.0)
pts = []
for name, s in media.items():
    for v in volts:
        for qq in flows:
            d = zhang_point(s, v, qq)
            d["medium"] = name
            pts.append(d)
out["zhang_points"] = pts
# voltage at which Theta_b = 5 K, per medium and flow
out["V_for_Theta5"] = {f"{n}_Q{int(qq)}": 27.0 * math.sqrt(5.0 / zhang_point(s, 27.0, qq)["Theta_b_K"])
                       for n, s in media.items() for qq in flows}

# 2. thresholds on the map
thr = {}
for qq in flows:
    z = zhang_point(0.04, 27.0, qq)
    t16 = z["t_res_heated_s"] * (P.H * 0.25 / P.H)  # placeholder, replaced below
    # residence at 16 um height in plane Poiseuille: u(z) = 6 U z/H (1 - z/H)
    zeta = 16e-6 / P.H
    u16 = 6 * z["U"] * zeta * (1 - zeta)
    t_res16 = P.L_E / u16
    thr[f"Q{int(qq)}"] = dict(Pe=z["Pe"], Re_Dh=z["Re_Dh"], t_res16_s=t_res16,
                              T_CEM1min_C=cem43_T_needed(t_res16),
                              dT_CEM1min_inlet25=cem43_T_needed(t_res16) - 25.0,
                              dT_CEM1min_inlet37=cem43_T_needed(t_res16) - 37.0,
                              dT_valid_inlet25=60.0 - 25.0, dT_valid_inlet37=60.0 - 37.0)
# ACET/DEP = 0.1 line: pilot P2/48 (sigma V^2 = 0.04*48^2), 5 um particle ratio 0.107 -> Q-independent
sv2_acet = 0.04 * 48.0 ** 2 * 0.1 / 0.107
thr["ACET_0p1_5um"] = dict(sigmaVpp2=sv2_acet,
                           Theta_b_at_Q={f"Q{int(qq)}": zhang_point(sv2_acet / 27.0 ** 2, 27.0, qq)["Theta_b_K"]
                                         for qq in flows},
                           note="5 um bead; 13 um reaches 0.1 at ~6.7x higher sigma V^2 (pilot 0.015 at P2/48)")
thr["ACET_0p1_13um"] = dict(sigmaVpp2=0.04 * 48.0 ** 2 * 0.1 / 0.015,
                            Theta_b_at_Q300=zhang_point(0.04 * 48.0 ** 2 * 0.1 / 0.015 / 27.0 ** 2, 27.0, 300.0)["Theta_b_K"])
out["thresholds"] = thr

# 3. sigma(T) feedback, adiabatic closed form
out["feedback"] = [feedback(t) for t in (5.856, 10.0, 18.5, 20.0, 30.0, 40.0)]
out["feedback_runaway_Theta_b"] = 1.0 / P.ALPHA_SIG

# electrical viability boundary (Huang et al. 2014: E below 2 kV/cm safe; rms/peak not stated -> band)
# E_rms at the particle height (11 um) scales with V: pilot 0.17 MV/m at 27 Vpp, 0.30 MV/m at 48 Vpp
e_per_vpp = [0.17e6 / 27.0, 0.30e6 / 48.0]
ev = {}
for lab, e_thr in (("2kVcm_rms", 2.0e5), ("2kVcm_peak", 2.0e5 / math.sqrt(2))):
    ev[lab] = [e_thr / k for k in e_per_vpp]
out["electrical_boundary_Vpp"] = ev

# 4. del Rosal 2013
s_dr = 0.14
W2, L2, H2 = 53e-6, 1e-3, 67e-6          # narrow: 5 x 200 um long in total 1 mm
W1, L1 = 587e-6, 21e-3
L_sec = 200e-6
dr = {}
for E_vcm in (500.0, 800.0):
    E = E_vcm * 100.0
    V = E * (L1 * W2 / W1 + L2)
    R_n = L2 / (s_dr * W2 * H2)
    R_w = L1 / (s_dr * W1 * H2)
    I = V / (R_n + R_w)
    Pn, Pw = I ** 2 * R_n, I ** 2 * R_w
    for q_ul in (2.13, 21.0, 53.0, 200.0):
        q = q_ul * 1e-9 / 60.0
        un = q / (W2 * H2)
        uw = q / (W1 * H2)
        key = f"E{int(E_vcm)}_Q{q_ul}"
        dr[key] = dict(V_applied=V, I_A=I, P_narrow_W=Pn, P_wide_W=Pw, P_total_W=Pn + Pw,
                       wide_share=Pw / (Pn + Pw),
                       Theta_section_K=Pn / 5 / (RHOCP * q), Theta_narrow_all_K=Pn / (RHOCP * q),
                       Theta_total_K=(Pn + Pw) / (RHOCP * q),
                       Pe_narrow=un * H2 / ALPHA_T, Pe_wide=uw * H2 / ALPHA_T,
                       t_res_section_s=L_sec / un, t_diff_H_s=H2 ** 2 / ALPHA_T)
    # crude conduction bound: line source (per unit length P'_n) on glass slide (k = 1.05, t = 1 mm assumed),
    # bottom isothermal (Peltier), PDMS side insulating; dT ~ P'/(pi k) ln(2 t / r0), r0 = equivalent radius
    Pp = s_dr * E ** 2 * W2 * H2
    r0 = math.sqrt(W2 * H2 / math.pi)
    dr[f"E{int(E_vcm)}_line_source_conduction_K"] = Pp / (math.pi * P.K_GLASS) * math.log(2 * 1e-3 / r0)
out["delRosal"] = dr

# 5. compute budget (durations in s from earlier logs; planned counts from Table 7)
budget = [
    # id, count, s_each, note
    ("A_macro2D_anchor_M1", 6, 9, "2D CHT M1, logged 9 s: Q100 low/nom/high, Q600 low/nom/high"),
    ("A_macro2D_mesh_M2", 2, 58, "2D CHT M2, logged 58 s: Q100 nom, Q600 nom"),
    ("A_macro2D_Le50", 1, 30, "Q300 nom, L_e = 50 mm, estimate between M1 and M2"),
    ("B_macro_sigmaT_verif", 2, 30, "uniform-source adiabatic analytic test, exp/linear sigma (estimate 3x M1)"),
    ("B_macro_sigmaT", 5, 30, "sigma(T) feedback runs (estimate 3x M1)"),
    ("B_macro_sigmaT_M2", 1, 180, "mesh check of the strongest feedback point (estimate 3x M2)"),
    ("C_3D_CHT_M1", 4, 100, "~7e4 cells; 34 650-cell 3D CHT logged 24-49 s, x2"),
    ("C_3D_CHT_M2", 1, 670, "~2.8e5 cells; 277 200-cell 3D CHT logged 670 s"),
    ("D_micro_flag_regression", 1, 200, "solver flags off/default vs mic_P2_27_M1"),
    ("D_buoyancy_verif", 1, 150, "Boussinesq term vs parallel-flow analytic slot solution"),
    ("D_micro_runs", 13, 200, "micro M1 logged 123-201 s"),
    ("D_micro_M2", 1, 1800, "micro M2 logged up to 1800 s (time cap)"),
    ("E_traj_sets", 12, 132, "trajectory sets logged 76-138 s"),
    ("F_delRosal_E2D", 2, 25, "2D in-plane Laplace 50k/200k cells logged 2.7/25 s"),
    ("F_delRosal_3D_CHT_M1", 10, 480, "full-length 3D CHT ~2e5 cells, scaled from 277k-cell 670 s"),
    ("F_delRosal_3D_CHT_M2", 1, 1800, "local refinement of the narrow sections, cap"),
    ("F_delRosal_sigmaT", 3, 960, "800 V/cm with sigma(T) feedback (estimate 2x M1)"),
]
tot = 0.0
rows = []
for bid, n, s, note in budget:
    rows.append(dict(id=bid, n=n, s_each=s, s_total=n * s, note=note))
    tot += n * s
out["budget"] = dict(rows=rows, total_s=tot, total_h=tot / 3600.0,
                     n_runs=sum(r["n"] for r in rows),
                     n_openfoam=sum(r["n"] for r in rows if not r["id"].startswith("E_")))

with open(os.path.join(HERE, "plan_regime_case11.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=1)

# short console summary
print("alpha_T %.4e  Pr %.2f" % (ALPHA_T, PR))
for qq in flows:
    z = zhang_point(0.04, 27.0, qq)
    print("Q %4d  Pe %.1f  Re %.1f  Theta(P2,27) %.2f  Le/(PeH) %.2f  t_res %.4f" %
          (qq, z["Pe"], z["Re_Dh"], z["Theta_b_K"], z["Le_over_PeH"], z["t_res_heated_s"]))
print("thresholds", json.dumps(thr, indent=0)[:1500])
print("V for Theta=5:", {k: round(v, 1) for k, v in out["V_for_Theta5"].items()})
for fb in out["feedback"]:
    print("feedback", {k: round(v, 3) for k, v in fb.items()})
for k, v in dr.items():
    print("delRosal", k, v if isinstance(v, float) else {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
print("budget total s %.0f  h %.2f  runs %d  openfoam %d" % (tot, tot / 3600, out["budget"]["n_runs"], out["budget"]["n_openfoam"]))
for p in pts:
    if p["Q_uLmin"] == 300.0:
        print("pt", p["medium"], p["Vpp"], "Theta %.3g" % p["Theta_b_K"], "wt %.3g" % p["omega_tau"])
