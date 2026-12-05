"""Eqs. (6)-(8): bulk thermal load, closed form of the peak rise, crossover conductivity; numerical spot checks.
sympy only, no input files."""
import json
import math
import sympy as sp


def out(eq, cls, tex, note):
    print("SYMPY_CHECK " + json.dumps({"eq": eq, "class": cls, "tex": tex, "note": note}, ensure_ascii=False))


J, sig, V, W, Le, H, lam, rho, cp, Q = sp.symbols("J sigma V_rms W L_e H lambda rho c_p Q", positive=True)
r, g, dTs, Vlim = sp.symbols("r g DeltaT_star V_lim", positive=True)
# J = (1/V^2) * integral of |E|^2 over one electrode-pitch cell (x-z plane): dimensionless (2D Laplace is scale-free).
# Power per floor area q'' = sigma V^2 J / lambda (lambda = pitch = electrode width + gap); P_J = q'' W L_e.
PJ = sig * V ** 2 * J / lam * W * Le
theta_derived = PJ / (rho * cp * Q)
theta_ms = J * sig * V ** 2 * W * Le / (lam * rho * cp * Q)   # lambda: electrode period in the denominator
ratio = sp.simplify(theta_ms / theta_derived)
tex6 = r"\Theta_b=\frac{P_J}{\rho c_pQ}=\frac{J\,\sigma V_{rms}^2\,W L_e}{\lambda\,\rho c_pQ},\qquad Pe=\frac{UH}{\alpha},"
out("6", "VERIFIED" if ratio == 1 else "DIFFERENT", tex6,
    "with J per electrode pitch (code params_case10.q_area divides by 40e-6 m = pitch), P_J/(rho c_p Q) = "
    f"J sigma V^2 W L_e/(lambda rho c_p Q); manuscript/derived = {ratio}")
num = {J: 0.4979372732812598, W: 200e-6, Le: 13.5e-3, H: 40e-6, lam: 40e-6, rho: 1000.0, cp: 4184.0}
for q, ref in ((100, 17.57), (300, 5.857), (600, 2.928)):
    Qv = q * 1e-9 / 60
    th = float(theta_ms.subs(num).subs({sig: 0.04, V: 27 / (2 * math.sqrt(2)), Q: Qv}))
    Uv = Qv / (200e-6 * 40e-6)
    Pe = Uv * 40e-6 / (0.6 / 4.184e6)
    Re = Uv * (2 * 200e-6 * 40e-6 / 240e-6) / 1e-6
    print(f"# Q={q}: Theta_b={th:.4f} K (manuscript {ref}), Pe={Pe:.1f}, Re_Dh={Re:.2f}")

tex7 = r"\Delta T_{max}=r(Pe)\,g(\Theta_b)\,\Theta_b,"
for q, rv, gv, ref, refc in ((100, 1.019, 1.063, 4.61, 4.91), (300, 1.109, 1.060, 4.25, 4.51),
                             (600, 1.234, 1.054, 3.84, 4.05)):
    print(f"# Q={q}: 5/(r g) = {5/(rv*gv):.3f} (Table III {ref}); 5/r = {5/rv:.3f} (Table III {refc})")
out("7", "NOT_SYMBOLICALLY_VERIFIABLE", tex7,
    "definition of r and g (both from simulations, not derivable); Table III 5 K lines = 5/(r g) and 5/r within rounding")

sol = sp.solve(sp.Eq(dTs, r * g * theta_ms.subs(V, Vlim)), sig)[0]
ms8 = dTs * rho * cp * Q * lam / (r * g * J * W * Le * Vlim ** 2)
ok8 = sp.simplify(sol - ms8) == 0
tex8 = r"\sigma_\times=\frac{\Delta T^*\,\rho c_p\,Q\,\lambda}{r\,g\,J\,W L_e\,V_{lim}^2}."
out("8", "VERIFIED" if ok8 else "DIFFERENT", tex8,
    f"solved from (6) and (7) with DeltaT_max = DeltaT*, V_rms = V_lim: {ok8}")
num8 = dict(num)
num8[dTs] = 5.0
for q, rv, gv in ((100, 1.019, 1.063), (300, 1.109, 1.060), (600, 1.234, 1.054)):
    vals = [float(ms8.subs(num8).subs({r: rv, g: gv, Q: q * 1e-9 / 60, Vlim: vpp / (2 * math.sqrt(2))}))
            for vpp in (32.0, 22.46)]
    print(f"# Q={q}: sigma_x rms/peak reading = {vals[0]:.4f} / {vals[1]:.4f} S/m; "
          f"L_e = 50 mm: {vals[0]*13.5/50:.4f} / {vals[1]*13.5/50:.4f}")
for vpp in (32.0, 22.46):
    print(f"# quiescent (Castellanos Eq. (45), dT = sigma V0^2/(8k)), Vpp={vpp}: sigma = {8*0.6*5/(vpp/2)**2:.4f} S/m")

x, a, th = sp.symbols("x a Theta", positive=True)
Tf = sp.Function("T")
sol_e = sp.dsolve(sp.Eq(Tf(x).diff(x), th * sp.exp(a * Tf(x))), Tf(x), ics={Tf(0): 0})
sol_l = sp.dsolve(sp.Eq(Tf(x).diff(x), th * (1 + a * Tf(x))), Tf(x), ics={Tf(0): 0})
sol_e = sol_e[0] if isinstance(sol_e, list) else sol_e
e1 = sp.simplify(sp.exp(-a * sol_e.rhs.subs(x, 1)) - (1 - a * th))
l1 = sp.simplify(sol_l.rhs.subs(x, 1) - (sp.exp(a * th) - 1) / a)
print(f"# adiabatic outlet rise: exp law -ln(1 - a Theta)/a: {e1 == 0}; linear law (exp(a Theta) - 1)/a: {l1 == 0}")
for t in (5.86, 18.5, 20.5):
    print(f"# Theta={t}: adiabatic gain exp {(-math.log(1-0.02*t)/0.02)/t-1:.4f}, lin {(math.exp(0.02*t)-1)/0.02/t-1:.4f}")

e0 = 8.8541878128e-12
for s in (1.5e-4, 0.015, 0.04, 1.5, 1.54):
    print(f"# omega tau (78 eps0, 1 MHz), sigma={s}: {2*math.pi*1e6*78*e0/s:.4g}")
for lab, k in (("0.17 MV/m at 27 Vpp", 0.17e6 / 27), ("0.30 MV/m at 48 Vpp", 0.30e6 / 48)):
    print(f"# field per Vpp from {lab}: rms reading {2e5/k:.2f} Vpp, peak reading {2e5/math.sqrt(2)/k:.2f} Vpp")
