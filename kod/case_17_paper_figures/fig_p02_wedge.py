"""
# Paper redraw of kod/case_03_acet_wedge/fig_acet_validation.py (Fig. 2): two-column width, lettering 8 pt; no CSV written.
fig_acet_validation.py -- Figure sekil/fig05_acet_validation.(pdf|png) and the
summary table kod/case_03_acet_wedge/acet_wedge_summary.csv.

(a) r u_r / K versus theta, K = eps Lambda sigma V^4 / (k mu), for V = 2, 4, 6, 8 V
    (RMS, mesh m2), cells of the core band 2 r1 <= r <= r2/2 averaged per theta
    column, against the exact curve g(theta) = (theta^2/4 - pi theta/4
    + pi^2 sin^2(theta)/12)/pi^4 (collapse = V^4 scaling).
(b) relative L2 velocity error and |eQ| versus number of cells (V = 2 V,
    meshes m1, m2, m3).
Black-and-white line art. Reads runs/<name>/profile.csv and errors.json.
Run: py kod/case_03_acet_wedge/fig_acet_validation.py
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
FIG = os.path.join(HERE, "..", "..", "sekil", "fig_p02_wedge")
RUNS = os.path.join(HERE, "..", "case_03_acet_wedge", "runs")


def load(name):
    e = json.load(open(os.path.join(RUNS, name, "errors.json")))
    p = json.load(open(os.path.join(RUNS, name, "case_params.json")))
    d = np.loadtxt(os.path.join(RUNS, name, "profile.csv"), delimiter=",", skiprows=1)
    return e, p, d


def g_exact(th):
    return (th ** 2 / 4 - np.pi * th / 4 + np.pi ** 2 * np.sin(th) ** 2 / 12) / np.pi ** 4


plt.rcParams.update({"font.size": 8, "font.family": "serif", "pdf.fonttype": 42, "ps.fonttype": 42})
import matplotlib._mathtext as _mt
_mt.SHRINK_FACTOR = 0.9   # sub- and superscripts at 0.9 x 9 pt >= 8 pt (default factor 0.7)
fig, ax = plt.subplots(1, 2, figsize=(6.69, 2.8))
th = np.linspace(0, np.pi, 400)
ax[0].plot(th, g_exact(th) * 1e3, "k-", lw=1.0, label="exact")
markers = {2: "o", 4: "s", 6: "^", 8: "D"}
rows = []
for V in (2, 4, 6, 8):
    name = f"m2_V{V}"
    if not os.path.exists(os.path.join(RUNS, name, "errors.json")):
        continue
    e, p, d = load(name)
    K = p["eps"] * e["Lambda"] * p["sigma"] * V ** 4 / (p["k"] * p["mu"])
    r, t, run = d[:, 0], d[:, 1], d[:, 2]
    core = (r >= 2 * p["r1"]) & (r <= 0.5 * p["r2"])
    tb = np.round(t[core], 6)
    ut = np.unique(tb)
    mean = np.array([run[core][tb == u].mean() for u in ut]) / K
    ax[0].plot(ut[::4], mean[::4] * 1e3, markers[V], mfc="none", mec="k", ms=4,
               mew=0.7, label=f"V = {V} V")
    rows.append(dict(name=name, V=V, ncells=e["ncells"], Q=e["Q"],
                     Q_over_V4=e["Q"] / V ** 4, eQ=e["eQ"], eU_L2=e["eU_L2"],
                     eU_L2_core=e["eU_L2_core"], eT=e["eT"],
                     dTmax=e["dTmax_num"], Umax=e["Umax_num"],
                     egradE2_core=e["egradE2_core"],
                     egradE2Alt_core=e["egradE2Alt_core"],
                     egradE2=e["egradE2"], egradE2Alt=e["egradE2Alt"]))
ax[0].set_xlabel(r"$\theta$")
ax[0].set_ylabel(r"$10^3\, r u_r / K$")
ax[0].set_xlim(0, np.pi)
ax[0].legend(frameon=False, fontsize=8)
ax[0].text(0.02, 0.95, "(a)", transform=ax[0].transAxes, va="top")

mesh = []
for name in ("m1_V2", "m2_V2", "m3_V2"):
    if os.path.exists(os.path.join(RUNS, name, "errors.json")):
        e, p, d = load(name)
        mesh.append((e["ncells"], e["eU_L2"], abs(e["eQ"]), e["eT"]))
        if name != "m2_V2":
            rows.append(dict(name=name, V=2, ncells=e["ncells"], Q=e["Q"],
                             Q_over_V4=e["Q"] / 16, eQ=e["eQ"], eU_L2=e["eU_L2"],
                             eU_L2_core=e["eU_L2_core"], eT=e["eT"],
                             dTmax=e["dTmax_num"], Umax=e["Umax_num"],
                             egradE2_core=e["egradE2_core"],
                             egradE2Alt_core=e["egradE2Alt_core"],
                             egradE2=e["egradE2"], egradE2Alt=e["egradE2Alt"]))
if mesh:
    m = np.array(sorted(mesh))
    ax[1].loglog(m[:, 0], m[:, 1], "k-o", mfc="none", ms=4, lw=0.8,
                 label=r"$\|u-u_{ex}\|_2/\|u_{ex}\|_2$")
    ax[1].loglog(m[:, 0], m[:, 2], "k--s", mfc="none", ms=4, lw=0.8,
                 label=r"$|Q-Q_{ex}|/Q_{ex}$")
    ax[1].loglog(m[:, 0], m[:, 3], "k:^", mfc="none", ms=4, lw=0.8,
                 label=r"$\max|T-T_{ex}|/\Delta T_{max}$")
    ref = m[0, 1] * (m[:, 0] / m[0, 0]) ** -1.0
    ax[1].loglog(m[:, 0], ref, "k-", lw=0.4, alpha=0.6, label="slope $-1$ (2nd order)")
ax[1].set_xlabel("number of cells")
ax[1].set_ylabel("relative error")
lo_, hi_ = ax[1].get_ylim()
ax[1].set_ylim(lo_ / 10, hi_)   # room below the data for the 9 pt key
ax[1].legend(frameon=False, fontsize=9, loc="lower right")
ax[1].text(0.02, 0.04, "(b)", transform=ax[1].transAxes, va="bottom")
ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].set_xticks([2e3, 5e3, 1e4, 2e4])
ax[1].set_xticklabels(["2000", "5000", "10000", "20000"])
ax[1].tick_params(axis="y", labelsize=9)   # log tick labels hold mathtext exponents
for _t in fig.findobj(matplotlib.text.Text):
    if "$" in _t.get_text() and ("_" in _t.get_text() or "^" in _t.get_text()) and _t.get_fontsize() < 9:
        _t.set_fontsize(9)   # axis labels with sub- or superscripts
fig.tight_layout()
fig.savefig(FIG + ".pdf")
fig.savefig(FIG + ".png", dpi=600)

import csv
if False:
  with open("unused.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
for r_ in rows:
    print({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r_.items()})
if len(rows) >= 2:
    Vs = np.array([r_["V"] for r_ in rows if r_["name"].startswith("m2")], float)
    Qs = np.array([r_["Q"] for r_ in rows if r_["name"].startswith("m2")])
    if len(Vs) >= 2:
        print("log-log slope Q vs V (m2):", np.polyfit(np.log(Vs), np.log(Qs), 1)[0])
import sys as _s
_s.path.insert(0, os.path.join(HERE, "..", "case_17_paper_figures"))
from _common import kaydet  # noqa: E402
kaydet("Fig. 2", parametreler={"V_rms": [2, 4, 6, 8], "meshes": "three, 2000-20000 cells"},
       alan="wedge between two coplanar electrodes, core band 2 r1 <= r <= r2/2",
       betik="fig_p02_wedge.py")
