"""
j11_q600_sigmaT.py -- sigma(T) feedback runs at Q = 600 uL/min
(2D conjugate section, v3 with PDMS cap, nominal heat path, alpha = 0.02 1/K, exponential and linear law) covering
the Theta_b of 0.04 S/m at 27 and 48 Vpp, 0.14 S/m at 27 Vpp and of the 5 K, dose and validity lines; g(Theta_b, 600)
and the Table III 600 column with this gain (map construction, j11_map), together with the A2 points at 100/300.
Also: Zhang grid validity flags before/after, the ratio of the field-limit crossover conductivity sigma_x at 600
(sigma_x proportional to Q * Theta_b(5 K line), crossover_band.py closed form), and the old/new comparison of the
600 column (Q = 300 gain used in v1).
Output: j11_q600_sigmaT.json, kod/params/j11_q600_sigmaT.json
"""
import json
import os

from j11_common import HERE, write_params
from j11_map import Map, old_points, new_point

NEW_A2 = ["g_Q300_s0.04_V53.5_exp", "g_Q300_s0.04_V58_exp", "g_Q300_s0.04_V53.5_lin", "g_Q300_s0.04_V58_lin",
          "g_Q100_s0.04_V31_exp", "g_Q100_s0.04_V33.5_exp", "g_Q100_s0.04_V31_lin", "g_Q100_s0.04_V33.5_lin"]  # = j11_gain_extend.NEW
NEW_B = ["q6_s0.04_V27_exp", "q6_s0.04_V32.3_exp", "q6_s0.04_V48_exp", "q6_s0.14_V27_exp", "q6_s0.04_V56.9_exp",
         "q6_s0.04_V63.1_exp", "q6_s0.04_V69.7_exp", "q6_s0.04_V75.7_exp",
         "q6_s0.04_V48_lin", "q6_s0.14_V27_lin", "q6_s0.04_V63.1_lin", "q6_s0.04_V75.7_lin"]


def build():
    old = old_points()
    aug = {k: list(v) for k, v in old.items()}
    aug[("exp", 600)], aug[("lin", 600)] = [], []
    pts = {}
    for n in NEW_A2 + NEW_B:
        m, q, p = new_point(n)
        pts[n] = p
        aug[(m, q)].append((p["Theta_b"], p["g"], n, "v3"))
    return old, aug, pts


if __name__ == "__main__":
    old, aug, pts = build()
    m_old = Map(old, q600_own=False)
    m_new = Map(aug, q600_own=True)
    t_old, t_new = m_old.table(), m_new.table()
    mono = {}
    for key in (("exp", 600), ("lin", 600)):
        s = sorted([(0.0, 1.0)] + [(a, b) for a, b, *_ in aug[key]])
        mono[f"{key[0]}_{key[1]}"] = all(s[i + 1][1] > s[i][1] for i in range(len(s) - 1))
    # g at 600 vs the Q = 300 gain used in v1 at the same Theta_b
    cmp600 = {n: dict(Theta_b=p["Theta_b"], g600=p["g"],
                      g300_used_v1=m_old.gain(p["Theta_b"], "exp" if n.endswith("exp") else "lin", 300))
              for n, p in pts.items() if n.startswith("q6_")}
    fo, fn = m_old.grid_flags(), m_new.grid_flags()
    flag_changes = [dict(sigma=a["sigma"], Vpp=a["Vpp"], Q=a["Q"], Theta_b=a["Theta_b"], old=a["flag"], new=b["flag"],
                         dTmax_exp_old=a["dTmax_exp"], dTmax_exp_new=b["dTmax_exp"])
                    for a, b in zip(fo, fn) if a["flag"] != b["flag"]]
    sx_ratio = {q: t_new[q]["dT5K_exp"] / t_old[q]["dT5K_exp"] for q in ("100", "300", "600")}
    out = dict(points_600={n: p for n, p in pts.items() if n.startswith("q6_")}, monotone=mono, g600_vs_g300=cmp600,
               table_old=t_old, table_new=t_new, grid_flag_changes=flag_changes,
               sigma_cross_ratio_new_over_old=sx_ratio,
               gain_points={f"{a}_{b}": sorted([(x[0], x[1], x[2]) for x in v]) for (a, b), v in aug.items()})
    json.dump(out, open(os.path.join(HERE, "j11_q600_sigmaT.json"), "w"), indent=1)
    write_params("j11_q600_sigmaT", dict(runs=NEW_B, Q=600, alpha=0.02, hBot=63.53, solver="electroThermalCHTFoam_v3",
                                         cap="fix"))
    for n, c in cmp600.items():
        p = pts[n]
        print(f"{n:22s} Th={c['Theta_b']:6.2f} g600={c['g600']:.4f} (g300 used {c['g300_used_v1']:.4f}) "
              f"dTmax={p['dTmax']:6.2f} res={p['residual_rel']:.1e}")
    print("monotone", mono)
    for q in ("100", "300", "600"):
        for k in ("dT5K_exp", "g_on_5K_line", "CEM43_1min_in37", "CEM43_1min_in25", "valid_in37_exp", "valid_in37_lin",
                  "valid_in25_exp", "valid_in25_lin"):
            print(q, f"{k:18s} {t_old[q][k]:8.4f} -> {t_new[q][k]:8.4f}  extrap(new) {t_new[q].get(k + '_extrapolated')}")
    print("flag changes", flag_changes)
    print("sigma_x ratio", sx_ratio)
