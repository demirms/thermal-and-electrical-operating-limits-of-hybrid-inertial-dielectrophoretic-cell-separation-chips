"""
omega_tau_table.py -- charge relaxation time tau = eps/sigma and omega*tau for
the medium conductivities and AC frequencies of the project (eps = 7.08e-10 F/m,
water, eps_r ~ 80), plus the ACET factor 1/(1+(omega tau)^2) and the
Lambda factor (alpha_eps - alpha_sigma)/(1+(omega tau)^2) - alpha_eps/2 with
alpha_sigma = 0.02 1/K, alpha_eps = -0.004 1/K.
Run: py kod/sympy_check/omega_tau_table.py  (prints a Markdown table)
"""
import numpy as np
eps = 7.08e-10
aS, aE = 0.02, -0.004
print("| sigma (S/m) | tau (ns) | f (kHz) | omega*tau | 1/(1+(omega tau)^2) | Lambda (1/K) |")
print("|---|---|---|---|---|---|")
for s in (0.01, 0.04, 0.1, 0.55):
    tau = eps / s
    for f in (10e3, 57.6e3, 70e3, 100e3, 1e6):
        wt = 2 * np.pi * f * tau
        lam = (aE - aS) / (1 + wt ** 2) - aE / 2
        print(f"| {s} | {tau*1e9:.2f} | {f/1e3:g} | {wt:.3g} | {1/(1+wt**2):.4f} | {lam:.4g} |")
