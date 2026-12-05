"""
observed_order.py -- observed order of accuracy of the wedge verification from
runs/m1_V2, m2_V2, m3_V2 (errors.json): p = ln(e_coarse/e_fine)/ln(h_coarse/h_fine),
h ~ 1/Ntheta; also Q/V^4 of m2 runs against the exact Q/V^4 and the
initial-guess check (m2_V2 zero initial field at iteration 2000 vs exact initial guess).
Run: py kod/case_03_acet_wedge/observed_order.py
"""
import json, math, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
e = {n: json.load(open(os.path.join(R, n, "errors.json"))) for n in ("m1_V2", "m2_V2", "m3_V2")}
for q in ("eU_L2", "eQ", "eT", "egradE2_core", "egradE2Alt_core"):
    p12 = math.log(abs(e["m1_V2"][q]) / abs(e["m2_V2"][q])) / math.log(96 / 48)
    p23 = math.log(abs(e["m2_V2"][q]) / abs(e["m3_V2"][q])) / math.log(144 / 96)
    print(f"{q:16s} m1 {e['m1_V2'][q]:.4e} m2 {e['m2_V2'][q]:.4e} m3 {e['m3_V2'][q]:.4e}  p(m1,m2) {p12:.2f}  p(m2,m3) {p23:.2f}")
qex = e["m1_V2"]["Qex_continuous"] / 16
for V in (2, 4, 6, 8):
    d = json.load(open(os.path.join(R, f"m2_V{V}", "errors.json")))
    print(f"V={V}: Q/V^4 = {d['Q']/V**4:.5e}, exact max|f'|/V^4 = {qex:.5e}, rel diff {(d['Q']/V**4-qex)/qex:+.4%}")
z = json.load(open(os.path.join(R, "m2_V2_zeroInit_it2000", "errors.json")))
print(f"m2_V2 zero init (it 2000): eU_L2 {z['eU_L2']:.4e}, eQ {z['eQ']:.4e} vs exact init converged: {e['m2_V2']['eU_L2']:.4e}, {e['m2_V2']['eQ']:.4e}")
