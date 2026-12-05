"""
acet_wedge_exact.py -- exact solution of the ACET flow above two coplanar
electrodes separated by an infinitesimal gap (2D wedge model, fluid in the
half plane 0 < theta < pi, gap at r = 0), in the linearised limit
alpha*DeltaT << 1 (constant properties in the electric, heat and Stokes
problems, ACET force at first order in alpha*grad T), Stokes flow (Re -> 0).

  potential (RMS)  phi = V (1 - theta/pi)          E = V/(pi r) e_theta
  temperature      k lap T + sigma |E|^2 = 0,  T = T0 on theta = 0, pi
                   T = T0 + sigma V^2 theta (pi - theta) / (2 k pi^2)
  force            F_theta = eps Lambda (1/r) dT/dtheta * V^2/(pi^2 r^2),
                   Lambda = (alpha_eps - alpha_sigma)/(1 + (omega tau)^2)
                            - alpha_eps/2,   tau = eps/sigma
  Stokes           psi = f(theta) (r-independent), u_r = f'(theta)/r, u_theta = 0
                   f'''' + 4 f'' = -2 G(theta)/mu,  G = r^3 F_theta
                   f(0) = f(pi) = 0,  f'(0) = f'(pi) = 0
  pressure         p = P(theta)/r^2, P = -mu f'''/2

The potential and temperature are the classical thin-gap results (Ramos et
al. 1998); the stream function is derived here. Running this file derives
f(theta) with sympy and checks that (u, p) satisfies both components of the
Stokes equations and continuity exactly (simplify -> 0), and that T, phi
satisfy their equations. The module also exposes numpy functions of the
exact fields for the case set-up and post-processing scripts.

Run:  python3 acet_wedge_exact.py
"""
import sympy as sp
import numpy as np

r, th = sp.symbols('r theta', positive=True)
V, sig, k, eps, mu, Lam, T0 = sp.symbols('V sigma k epsilon mu Lambda T0', positive=True)

phi_s = V * (1 - th / sp.pi)
T_s = T0 + sig * V ** 2 * th * (sp.pi - th) / (2 * k * sp.pi ** 2)
Eth_s = -sp.diff(phi_s, th) / r                      # E_theta
gradT_th = sp.diff(T_s, th) / r
Fth_s = eps * Lam * gradT_th * Eth_s ** 2            # E and grad T both along e_theta
G_s = sp.simplify(Fth_s * r ** 3)

# general solution of f'''' + 4 f'' = -2 G/mu (G linear in theta):
# homogeneous c1 + c2 th + c3 cos 2th + c4 sin 2th, polynomial particular part
c = sp.symbols('c1:5')
a3, a2 = sp.symbols('a3 a2')
fp_ = a3 * th ** 3 + a2 * th ** 2
res = sp.expand(sp.diff(fp_, th, 4) + 4 * sp.diff(fp_, th, 2) + 2 * G_s / mu)
psol = sp.solve([res.coeff(th, 1), res.coeff(th, 0)], [a3, a2], dict=True)[0]
f_gen = c[0] + c[1] * th + c[2] * sp.cos(2 * th) + c[3] * sp.sin(2 * th) + fp_.subs(psol)
bcs = [f_gen.subs(th, 0), f_gen.subs(th, sp.pi),
       sp.diff(f_gen, th).subs(th, 0), sp.diff(f_gen, th).subs(th, sp.pi)]
csol = sp.solve(bcs, c, dict=True)[0]
# The four wall conditions leave c3 free: psi = c3 (cos 2th - 1) is a
# homogeneous Stokes mode (u_r = -2 c3 sin 2th / r, antisymmetric about
# th = pi/2), the flow of a tangential point force at the gap. The forcing is
# mirror-symmetric (F_theta(pi - th) = -F_theta(th)), so the mirror-symmetric
# solution, u_r(pi - th) = u_r(th), is selected: c3 = 0.
f_s = sp.simplify(f_gen.subs(csol).subs(c[2], 0))
ur_s = sp.diff(f_s, th) / r
p_s = -mu * sp.diff(f_s, th, 3) / 2 / r ** 2


def _checks():
    ok = []
    def rep(name, e):
        z = sp.simplify(e)
        ok.append(z == 0)
        print(f"{'PASS' if z == 0 else 'FAIL'}  {name}: simplify -> {z}")
    # polar vector Laplacian with u_theta = 0
    lap = lambda g: sp.diff(r * sp.diff(g, r), r) / r + sp.diff(g, th, 2) / r ** 2
    rep("continuity", sp.diff(r * ur_s, r) / r)
    rep("r-momentum  mu(lap u)_r - dp/dr",
        mu * (lap(ur_s) - ur_s / r ** 2) - sp.diff(p_s, r))
    rep("theta-momentum  mu(lap u)_th - (1/r)dp/dth + F_th",
        mu * (2 / r ** 2) * sp.diff(ur_s, th) - sp.diff(p_s, th) / r + Fth_s)
    rep("energy  k lap T + sigma |E|^2", k * lap(T_s) + sig * Eth_s ** 2)
    rep("Laplace phi", lap(phi_s))
    for a in (0, sp.pi):
        rep(f"no-slip u_r(theta={a})", ur_s.subs(th, a))
    rep("f(0) = f(pi) (zero net radial flux)", f_s.subs(th, 0) - f_s.subs(th, sp.pi))
    rep("mirror symmetry u_r(pi - th) = u_r(th)", ur_s.subs(th, sp.pi - th) - ur_s)
    print("free constants left by the wall conditions:",
          [ci for ci in c if ci not in csol])
    print("f(theta) =", f_s)
    g = sp.simplify(sp.diff(f_s, th) / (eps * Lam * sig * V ** 4 / (k * mu)))
    print("f'(theta) / (eps Lambda sigma V^4 /(k mu)) =", g)
    gn = sp.lambdify(th, g, 'numpy')(np.linspace(0, np.pi, 3601))
    i = np.argmax(np.abs(gn))
    print(f"max |f'|/(eps Lambda sigma V^4/(k mu)) = {abs(gn[i]):.6e} at theta = "
          f"{np.linspace(0, np.pi, 3601)[i]:.5f}")
    return all(ok)


_args = (r, th, V, sig, k, eps, mu, Lam, T0)
_phi = sp.lambdify(_args, phi_s, 'numpy')
_T = sp.lambdify(_args, T_s, 'numpy')
_ur = sp.lambdify(_args, ur_s, 'numpy')
_p = sp.lambdify(_args, p_s, 'numpy')
_fp = sp.lambdify((th, V, sig, k, eps, mu, Lam), sp.diff(f_s, th), 'numpy')


def lam_factor(alpha_sigma, alpha_eps, omega, eps_, sigma_):
    tau = eps_ / sigma_
    return (alpha_eps - alpha_sigma) / (1.0 + (omega * tau) ** 2) - 0.5 * alpha_eps


def exact(xy, P):
    """Exact fields at points xy (N,2); P: dict with V, sigma, k, eps, mu, T0,
    alpha_sigma, alpha_eps, omega. Returns dict of numpy arrays."""
    x, y = xy[:, 0], xy[:, 1]
    rr = np.hypot(x, y)
    tt = np.arctan2(y, x)
    L = lam_factor(P['alpha_sigma'], P['alpha_eps'], P['omega'], P['eps'], P['sigma'])
    a = (rr, tt, P['V'], P['sigma'], P['k'], P['eps'], P['mu'], L, P['T0'])
    ur = _ur(*a) * np.ones_like(rr)
    E2 = (P['V'] / (np.pi * rr)) ** 2
    return dict(r=rr, theta=tt, phi=_phi(*a) * np.ones_like(rr), T=_T(*a),
                Ux=ur * np.cos(tt), Uy=ur * np.sin(tt), ur=ur, p=_p(*a), E2=E2,
                gradE2x=-2 * E2 / rr * np.cos(tt), gradE2y=-2 * E2 / rr * np.sin(tt),
                Lambda=L)


def fprime(theta, P):
    L = lam_factor(P['alpha_sigma'], P['alpha_eps'], P['omega'], P['eps'], P['sigma'])
    return _fp(theta, P['V'], P['sigma'], P['k'], P['eps'], P['mu'], L)


if __name__ == '__main__':
    print("ALL PASS" if _checks() else "SOME CHECKS FAILED")
