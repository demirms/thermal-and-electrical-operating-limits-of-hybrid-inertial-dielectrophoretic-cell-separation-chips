"""j21_post_m2.py -- converged fine-mesh unit cell (D_P2_48_full_M2c) vs M1 and vs the truncated M2.
Uses post_blockD.one(); mechanism effects from blockD_results.json against the new mesh difference."""
import json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
K14 = os.path.join(HERE, "..", "case_14_regime_stage2b")
sys.path.insert(0, K14)
from post_blockD import one  # noqa: E402
Q = ("dTmax", "dTmean", "P_joule", "Umax", "uy10", "uy16", "FDEP_proxy")
m1 = one(os.path.join(K14, "runs", "D_P2_48_full"))
m2c_dir = os.path.join(HERE, "runs", "D_P2_48_full_M2c")
m2c = one(m2c_dir)
old = json.load(open(os.path.join(K14, "blockD_M2.json")))
m2t = old["M2"]
log = open(os.path.join(m2c_dir, "log.run")).read()
times = re.findall(r"^Time = (\d+)s", log, re.M)
exec_t = re.findall(r"ExecutionTime = ([\d.]+) s", log)
res = {}
for f in ("Ux", "Uy", "T", "phiE", "p"):
    v = re.findall(rf"Solving for {f}, Initial residual = ([\d.e+-]+)", log)
    res[f] = float(v[-1]) if v else None
conv = re.findall(r"converged in (\d+) iterations", log)
out = dict(M1=m1, M2c=m2c, M2_truncated=m2t,
           rel_M1_minus_M2c={q: (m1[q] - m2c[q]) / m2c[q] for q in Q},
           rel_M1_minus_M2trunc=old["rel_M1_minus_M2"],
           rel_M2c_minus_M2trunc={q: (m2c[q] - m2t[q]) / m2t[q] for q in Q},
           rel_M2c_minus_M2trunc_extra={q: (m2c[q] - m2t[q]) / m2t[q] for q in ("uy16_over_uDEP_13um", "uy16_over_uDEP_5um")},
           run=dict(first_time_in_log=int(times[0]) if times else None, last_pseudo_time=int(times[-1]) if times else None,
                    steps_this_run=(int(times[-1]) - int(times[0]) + 1) if times else None,
                    total_steps_4000_plus=4000 + (int(times[-1]) - int(times[0]) + 1 if times else 0),
                    solver_executionTime_s=float(exec_t[-1]) if exec_t else None, converged_line=conv[-1] if conv else None,
                    last_initial_residuals=res, walltime=m2c["walltime"], peak_rss_GB=m2c.get("peak_rss_GB")))
BD = json.load(open(os.path.join(K14, "blockD_results.json")))["decomposition"]
pairs = (("local rise (sigma-eps)", "noSigEps", "dTmax"), ("DEP force 11um (sigma-eps)", "noSigEps", "FDEP_proxy"),
         ("u_y 16um (mu(T))", "noVisc", "uy16"), ("T change by ET flow", "noACET", "dTmax"))
eff = {}
for lab, case in (("P2_27", "0.04 S/m, 27 Vpp"), ("P2_48", "0.04 S/m, 48 Vpp"), ("S15_48", "0.015 S/m, 48 Vpp")):
    eff[case] = {}
    for name, mech, qty in pairs:
        e = BD[lab]["loo"][mech][qty]
        mn = out["rel_M1_minus_M2c"][qty]; mo = old["rel_M1_minus_M2"][qty]
        eff[case][name] = dict(effect_pct=100 * e, mesh_new_pct=100 * mn, mesh_old_pct=100 * mo,
                               ratio_new=abs(e) / abs(mn), ratio_old=abs(e) / abs(mo))
out["mechanism_vs_mesh"] = eff
json.dump(out, open(os.path.join(HERE, "j21_m2_unitcell.json"), "w"), indent=1, default=float)
for q in Q:
    print(f"{q:12s} M1={m1[q]:.8e} M2c={m2c[q]:.8e} M2trunc={m2t[q]:.8e} rel(M1-M2c)={100*out['rel_M1_minus_M2c'][q]:+.4f}% old={100*old['rel_M1_minus_M2'][q]:+.4f}% dM2={100*out['rel_M2c_minus_M2trunc'][q]:+.5f}%")
print(json.dumps(out["run"], indent=1))
for c, d in eff.items():
    for n, v in d.items(): print(c, n, {k: round(x, 4) for k, x in v.items()})
