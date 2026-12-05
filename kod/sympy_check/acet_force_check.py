"""
acet_force_check.py -- symbolic check of the time-averaged AC electrothermal
(ACET) body force and the Joule source used in electroThermalDEPFoam (v1) and
electroThermalDEPFoam_v2.

What it does
  1. Derives the time-averaged force from first principles:
       charge conservation  div((sigma + i omega eps) E) = 0   (phasor, E = E0 + E1,
                            div E0 = 0, E1 = O(grad sigma, grad eps)),
       free charge          rho = div(eps E),
       force density        f = rho E - 1/2 |E|^2 grad eps,
       time average over one period by explicit integration.
  2. Writes the Ramos et al. (1998) / Castellanos et al. (2003) form in field
     amplitude E0:  <f> = -1/2 [ (gs - ge).E0  eps E0 /(1+(w tau)^2)
                                 + 1/2 |E0|^2 eps ge ],  gs = grad sigma/sigma,
                                 ge = grad eps/eps,
     and checks (1) - (2) == 0.
  3. Substitutes E0 = sqrt(2) E_rms and compares with the v2 code expression
       F = - eps [(gs - ge).E] E /(1+(w tau)^2) - 1/2 |E|^2 eps ge
     (E = RMS) and with the v1 code expression
       F = eps [ (aE - aS)/(1+(w tau)^2) (gradT.E) E - 1/2 aE |E|^2 gradT ]
     for the linear and the exponential property models.
  4. Checks the Joule source: <sigma |E(t)|^2> = sigma |E_rms|^2.

Run:  py kod/sympy_check/acet_force_check.py   (prints PASS/FAIL lines)
"""
import sympy as sp

t, w = sp.symbols('t omega', positive=True)
sig, eps = sp.symbols('sigma epsilon', positive=True)
aS, aE, dT = sp.symbols('alpha_sigma alpha_eps DeltaT', real=True)
E0 = sp.Matrix(sp.symbols('E0x E0y E0z', real=True))      # field amplitude (real phasor)
Erms = sp.Matrix(sp.symbols('Ex Ey Ez', real=True))       # RMS field
gs = sp.Matrix(sp.symbols('gsx gsy gsz', real=True))      # grad sigma / sigma
ge = sp.Matrix(sp.symbols('gex gey gez', real=True))      # grad eps / eps
gT = sp.Matrix(sp.symbols('gTx gTy gTz', real=True))      # grad T
tau = eps / sig
I = sp.I

def dot(a, b):
    return (a.T * b)[0]

results = []
def report(name, expr):
    z = sp.simplify(expr)
    ok = (z == sp.zeros(*z.shape)) if hasattr(z, 'shape') else (z == 0)
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}: simplify -> {z if not ok else 0}")
    return ok

# ---- 1. first-principles derivation -------------------------------------
# div((sig + i w eps) (E0 + E1)) = 0 with div E0 = 0, to first order:
#   (grad sig + i w grad eps).E0 + (sig + i w eps) div E1 = 0
divE1 = -(sig * dot(gs, E0) + I * w * eps * dot(ge, E0)) / (sig + I * w * eps)
rho_hat = eps * dot(ge, E0) + eps * divE1            # rho = grad eps.E0 + eps div E1
# instantaneous fields: E(t) = Re[E0 e^{iwt}], rho(t) = Re[rho_hat e^{iwt}]
ewt = sp.exp(I * w * t)
E_t = E0 * sp.cos(w * t)
rho_t = sp.re(sp.expand_complex(rho_hat * ewt))
grad_eps = eps * ge
f_t = rho_t * E_t - sp.Rational(1, 2) * dot(E_t, E_t) * grad_eps
Tper = 2 * sp.pi / w
f_avg = (f_t.applyfunc(lambda c: sp.integrate(sp.expand(c), (t, 0, Tper)))) / Tper
f_avg = f_avg.applyfunc(sp.simplify)

# ---- 2. Ramos (1998) / Castellanos (2003) amplitude form -----------------
f_ramos = -sp.Rational(1, 2) * (dot(gs - ge, E0) * eps * E0 / (1 + (w * tau) ** 2)
                                + sp.Rational(1, 2) * dot(E0, E0) * eps * ge)
report("first-principles time average == Ramos/Castellanos amplitude form",
       f_avg - f_ramos)

# ---- 3. RMS substitution and code expressions -----------------------------
f_ramos_rms = f_ramos.subs({E0[i]: sp.sqrt(2) * Erms[i] for i in range(3)})
F_v2 = -eps * dot(gs - ge, Erms) * Erms / (1 + (w * tau) ** 2) \
       - sp.Rational(1, 2) * dot(Erms, Erms) * eps * ge
report("v2 code (RMS) == Ramos form with E0 = sqrt(2) E_rms", f_ramos_rms - F_v2)
# factor check: amplitude form evaluated with E_rms instead of E0 is half
report("Ramos form with E_rms (no sqrt 2) == F_v2/2 (factor-2 trap)",
       f_ramos.subs({E0[i]: Erms[i] for i in range(3)}) - F_v2 / 2)

# property models
lin = {gs[i]: aS * gT[i] / (1 + aS * dT) for i in range(3)}
lin.update({ge[i]: aE * gT[i] / (1 + aE * dT) for i in range(3)})
expo = {gs[i]: aS * gT[i] for i in range(3)}
expo.update({ge[i]: aE * gT[i] for i in range(3)})

F_v1 = eps * ((aE - aS) / (1 + (w * tau) ** 2) * dot(gT, Erms) * Erms
              - sp.Rational(1, 2) * aE * dot(Erms, Erms) * gT)
report("v1 code == exact force, exponential sigma(T), eps(T) (eps, tau from fields)",
       F_v1 - F_v2.subs(expo))
d_lin = sp.simplify(F_v1 - F_v2.subs(lin))
ok_lin = d_lin == sp.zeros(3, 1)
print(f"{'INFO'}  v1 code vs exact force, linear sigma(T), eps(T): "
      f"{'identical' if ok_lin else 'NOT identical'}")
lead = sp.series(d_lin[0], dT, 0, 2).removeO()
print("      x-component of the difference to first order in DeltaT:")
print("      ", sp.factor(sp.simplify(lead)))
print("      (zero at DeltaT = 0: v1 is consistent only to leading order in alpha*DeltaT)")

# ---- 4. Joule source -------------------------------------------------------
joule_avg = sp.integrate(sig * dot(E_t, E_t), (t, 0, Tper)) / Tper
report("<sigma |E(t)|^2> == sigma |E_rms|^2 with E0 = sqrt(2) E_rms",
       joule_avg.subs({E0[i]: sp.sqrt(2) * Erms[i] for i in range(3)})
       - sig * dot(Erms, Erms))

print("\nALL PASS" if all(results) else "\nSOME CHECKS FAILED")
