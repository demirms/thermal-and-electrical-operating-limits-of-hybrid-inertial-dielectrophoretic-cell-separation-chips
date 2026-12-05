"""
j11_gain_extend.py -- sigma(T) gain g at Theta_b ~ 23-27 K for Q = 100 and
300 uL/min (0.04 S/m, exponential and linear law, alpha = 0.02 1/K, nominal heat path, 2D conjugate section, v3 with
PDMS cap), so that the 25 C validity line of Table III is no longer extrapolated in g.
Checks: (a) j11_map reproduces result_map_case15.json with the recorded points (relative < 1e-12);
        (b) the new g continue the recorded curve monotonically (g rises with Theta_b at each Q and law).
Output: j11_gain_extend.json, kod/params/j11_gain_extend.json
"""
import json
import os

from j11_common import HERE, K, write_params
from j11_map import Map, old_points, new_point

NEW = ["g_Q300_s0.04_V53.5_exp", "g_Q300_s0.04_V58_exp", "g_Q300_s0.04_V53.5_lin", "g_Q300_s0.04_V58_lin",
       "g_Q100_s0.04_V31_exp", "g_Q100_s0.04_V33.5_exp", "g_Q100_s0.04_V31_lin", "g_Q100_s0.04_V33.5_lin"]
RM = json.load(open(os.path.join(K, "case_15_result_map", "result_map_case15.json")))

old = old_points()
m_old = Map(old, q600_own=False)
t_old = m_old.table()
repro = max(abs(t_old[str(q)][k] / RM["curves"][c][str(q)] - 1)
            for q in (100, 300, 600) for k, c in (("dT5K_exp", "dT5K"), ("CEM43_1min_in37", "CEM43_1min_in37"),
                                                   ("CEM43_1min_in25", "CEM43_1min_in25"),
                                                   ("valid_in25_exp", "valid_in25_exp"), ("valid_in25_lin", "valid_in25_lin"),
                                                   ("valid_in37_exp", "valid_in37_exp"), ("valid_in37_lin", "valid_in37_lin")))
new = {}
aug = {k: list(v) for k, v in old.items()}
for n in NEW:
    m, q, p = new_point(n)
    new[n] = p
    aug[(m, q)].append((p["Theta_b"], p["g"], n, "v3"))
mono = {}
for key, lst in aug.items():
    s = sorted([(0.0, 1.0)] + [(a, b) for a, b, *_ in lst])
    mono[f"{key[0]}_{key[1]}"] = all(s[i + 1][1] > s[i][1] for i in range(len(s) - 1))
m_new = Map(aug, q600_own=False)
t_new = m_new.table()
out = dict(new_points=new, monotone=mono, reproduction_max_rel=repro,
           gain_points={f"{a}_{b}": sorted([(x[0], x[1], x[2]) for x in v]) for (a, b), v in aug.items()},
           table_old=t_old, table_new_A2=t_new,
           note="Q = 600 still uses the Q = 300 gain here (as the map); the Q = 600 runs are in j11_q600_sigmaT.json")
json.dump(out, open(os.path.join(HERE, "j11_gain_extend.json"), "w"), indent=1)
write_params("j11_gain_extend", dict(runs=NEW, sigma=0.04, alpha=0.02, hBot=63.53, solver="electroThermalCHTFoam_v3",
                                     cap="fix"))
print("reproduction of the map:", repro)
for n, p in new.items():
    print(f"{n:26s} Th={p['Theta_b']:6.2f} g={p['g']:.4f} dTmax={p['dTmax']:6.2f} res={p['residual_rel']:.1e}")
print("monotone", mono)
for q in ("100", "300"):
    for k in ("CEM43_1min_in25", "valid_in25_exp", "valid_in25_lin", "valid_in37_exp", "valid_in37_lin", "dT5K_exp"):
        print(q, k, f"{t_old[q][k]:.3f} -> {t_new[q][k]:.3f}", "extrap old/new:",
              t_old[q].get(k + "_extrapolated"), t_new[q].get(k + "_extrapolated"))
