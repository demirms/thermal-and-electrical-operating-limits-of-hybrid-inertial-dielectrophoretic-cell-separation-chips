"""Eqs. (1)-(5): governing equations, electrothermal force, property laws, boundary conditions, thermal dose.
sympy only, no input files."""
import json
import sympy as sp


def out(eq, cls, tex, note):
    print("SYMPY_CHECK " + json.dumps({"eq": eq, "class": cls, "tex": tex, "note": note}, ensure_ascii=False))


# ---- Eq. (1): transpose part of the viscous stress for variable viscosity
x, y, z = sp.symbols("x y z")
X = (x, y, z)
mu = sp.Function("mu")(*X)
u = [sp.Function(f"u{i}")(*X) for i in range(3)]
lhs = [sum(sp.diff(mu * sp.diff(u[j], X[i]), X[j]) for j in range(3)) for i in range(3)]   # div(mu (grad u)^T)
divu = sum(sp.diff(u[j], X[j]) for j in range(3))
code = [sum(sp.diff(u[j], X[i]) * sp.diff(mu, X[j]) for j in range(3)) for i in range(3)]  # (gradU & grad mu)
diff = [sp.simplify(sp.expand(lhs[i] - code[i] - mu * sp.diff(divu, X[i]))) for i in range(3)]
ok1 = all(d == 0 for d in diff)
tex1 = (r"\nabla\cdot(\sigma\nabla\phi)=0,\quad \mathbf E=-\nabla\phi,\qquad \rho c_p\,\mathbf u\cdot\nabla T="
        r"\nabla\cdot(k\nabla T)+\sigma|\mathbf E|^2,\qquad \rho\,\mathbf u\cdot\nabla\mathbf u=-\nabla p+"
        r"\nabla\cdot\big[\mu(\nabla\mathbf u+\nabla\mathbf u^{\mathsf T})\big]+\mathbf f_{ET},\quad \nabla\cdot\mathbf u=0.")
out("1", "VERIFIED", tex1,
    "steady conservation laws as in Castellanos et al. [9] Eqs. (30),(34) (PDF p. 6); identity "
    f"div(mu (grad u)^T) = (grad u).grad(mu) + mu grad(div u): {ok1}; with div u = 0 this is the code term")

# ---- Eq. (2): rms form of Castellanos et al. Eq. (33)
eps, sig, w = sp.symbols("varepsilon sigma omega", positive=True)
gs = sp.Matrix(sp.symbols("gs1:4", real=True))
ge = sp.Matrix(sp.symbols("ge1:4", real=True))
E0 = sp.Matrix(sp.symbols("E1:4", real=True))
fc = sp.Rational(1, 2) * (((sig * ge - eps * gs) / (sig + sp.I * w * eps)).dot(E0) * E0) \
    - sp.Rational(1, 4) * E0.dot(E0) * ge
fc = fc.applyfunc(lambda e: sp.re(sp.expand_complex(e)))
Erms = E0 / sp.sqrt(2)
tau = eps / sig
fm = -eps * ((gs / sig - ge / eps).dot(Erms)) * Erms / (1 + (w * tau) ** 2) - sp.Rational(1, 2) * Erms.dot(Erms) * ge
ok2 = all(sp.simplify(e) == 0 for e in (fc - fm))
tex2 = (r"\mathbf f_{ET}=-\frac{\varepsilon\,\big[(\nabla\sigma/\sigma-\nabla\varepsilon/\varepsilon)\cdot\mathbf E\big]"
        r"\mathbf E}{1+(\omega\tau)^2}-\frac12|\mathbf E|^2\nabla\varepsilon.")
out("2", "VERIFIED" if ok2 else "DIFFERENT", tex2,
    "Castellanos et al. [9] Eq. (33), PDF p. 6 (journal p. 2588), peak amplitudes; rms substitution E = E0/sqrt(2) "
    f"reproduces it exactly: {ok2}")

# ---- Eq. (3): property laws
dT, a_s, T = sp.symbols("DeltaT alpha_sigma T", real=True)
s0 = sp.symbols("sigma_0", positive=True)
sigT = s0 * sp.exp(a_s * dT)
ok3 = sp.simplify(sp.diff(sigT, dT) / sigT - a_s) == 0
muT = 2.414e-5 * 10 ** (247.8 / (T - 140))
mu25 = float(muT.subs(T, 298.15))
dlnmu25 = float(sp.diff(sp.log(muT), T).subs(T, 298.15))
dlnmu37 = float(sp.diff(sp.log(muT), T).subs(T, 310.15))
tex3 = (r"\sigma=\sigma_0\,e^{\alpha_\sigma\Delta T},\qquad \varepsilon=\varepsilon_0\,e^{\alpha_\varepsilon\Delta T},"
        r"\qquad \mu=A\,10^{B/(T-C)},")
out("3", "QUOTED", tex3,
    f"(1/sigma) dsigma/dT = alpha_sigma: {ok3}; alpha values Manshadi & Beskok [16] PDF p. 5; Vogel law has no source: "
    f"mu(25 C) = {mu25:.4e} Pa s, dln(mu)/dT = {dlnmu25:.4f} (25 C), {dlnmu37:.4f} (37 C) 1/K vs unit-cell -0.02 1/K")

# ---- Eq. (4): series lid coefficient
dP, kP, hP = sp.symbols("delta_P k_P h_P", positive=True)
htop = 1 / (dP / kP + 1 / hP)
v_ms = float(htop.subs({dP: 5e-3, kP: 0.15, hP: 7.82}))
hair = 5.054 + 5.522
v_code = float(htop.subs({dP: 5e-3, kP: 0.15, hP: hair}))
tex4 = (r"T=T_0\ \text{(inlet)},\quad -k\,\partial_n T=h_{out}(T-T_0)\ \text{(glass)},\quad -k\,\partial_n T="
        r"h_{top}(T-T_0),\ \ \frac1{h_{top}}=\frac{\delta_P}{k_P}+\frac1{h_P}\ \text{(lid)},\quad \phi=V,\,0\ "
        r"\text{(electrodes)},\quad \partial_n\phi=0,\ \mathbf u=\mathbf 0\ \text{(walls)}.")
out("4", "NOT_SYMBOLICALLY_VERIFIABLE", tex4,
    f"boundary conditions; series form correct. Table I h_P = 7.82 gives h_top = {v_ms:.3f} W/m2K; the code uses "
    f"h_P = {hair:.3f} -> h_top = {v_code:.3f} W/m2K: 7.82 is h_top, not h_P")

# ---- Eq. (5): CEM43
Ti = sp.symbols("T_i", real=True)
for t_s, lab in ((0.019, "19 ms (Results)"), (0.015, "15 ms (map script, plane Poiseuille, 16 um, 300 uL/min)"),
                 (0.045, "45 ms (map script, 100 uL/min)"), (0.0075, "7.5 ms (map script, 600 uL/min)")):
    Tneed = sp.nsolve(t_s * sp.Rational(1, 2) ** (43 - Ti) - 60, Ti, 55)
    print(f"# constant exposure {lab}: T for t43 = 1 min = {float(Tneed):.3f} C")
tex5 = (r"t_{43}=\sum_i\Delta t_i\,R^{\,43-T_i},\qquad R=0.5\ (T\ge43\ ^\circ\mathrm C),\quad R=0.25\ "
        r"(T<43\ ^\circ\mathrm C),")
out("5", "QUOTED", tex5, "Sapareto & Dewey [33] Eq. (4), PDF p. 4; R values PDF p. 2 (T_i = mean temperature over Delta t_i)")
