"""Shared settings of the paper figures (two-column width 6.69 in, lettering >= 8 pt, black and white)."""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
KOD = os.path.abspath(os.path.join(HERE, ".."))
ROOT = os.path.abspath(os.path.join(KOD, ".."))
FIG = os.path.join(ROOT, "sekil")
from record_params import kaydet as _kaydet  # noqa: E402


def kaydet(etiket, **kw):
    """kod/params/<label>.json (one file per figure or table of the paper), script name from the caller"""
    kw.setdefault("betik", os.path.basename(sys.argv[0]))
    kw.setdefault("params_dizin", os.path.join(KOD, "params"))
    return _kaydet(etiket, **kw)

WIDE = 6.69     # in, two-column width of the journal
NARROW = 3.37   # in, one-column width
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6,
                     "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "mathtext.fontset": "dejavuserif"})
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})   # TrueType (Type 42) fonts, no Type 3


def sub_ge_8pt(shrink=0.9):
    """mathtext sub- and superscripts at `shrink` x the text size (default 0.7): text of 9 pt or more gives >= 8 pt scripts"""
    import matplotlib._mathtext as _mt
    _mt.SHRINK_FACTOR = shrink



def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".pdf"))
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=600)


_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def decade_label(v, pos=None):
    """Tick label of a log axis without mathtext superscripts (rendered at the full font size)."""
    import math
    if v <= 0:
        return ""
    e = round(math.log10(v))
    if abs(math.log10(v) - e) > 1e-9:
        return ""
    if -2 <= e <= 3:
        return f"{v:g}"
    return "10" + str(e).translate(_SUP)


def plain_log_ticks(*axes, which="xy"):
    from matplotlib.ticker import FuncFormatter, NullFormatter
    for ax in axes:
        for w in which:
            a = ax.xaxis if w == "x" else ax.yaxis
            a.set_major_formatter(FuncFormatter(decade_label))
            a.set_minor_formatter(NullFormatter())


def raise_subscript_text(fig, size=10):
    """Text that holds a mathtext sub/superscript is set so that the subscript is >= 7 pt (0.7 x size)."""
    from matplotlib.text import Text
    for t in fig.findobj(Text):
        s = t.get_text()
        if "$" in s and ("_" in s or "^" in s) and t.get_fontsize() < size:
            t.set_fontsize(size)
