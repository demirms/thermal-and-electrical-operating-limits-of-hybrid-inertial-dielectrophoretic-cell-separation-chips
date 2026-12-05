"""Parameter-record helper of the figure and table scripts: writes one JSON file per figure or table of the paper
into kod/params/ (script name, parameters, domain, mesh, tolerance, start state, software versions, date).
Standard library only (versions of numpy, scipy, sympy, mpmath and matplotlib are read when installed)."""
import datetime
import json
import os
import platform
import re
import sys


def _versions():
    ver = {"python": platform.python_version()}
    try:
        from importlib import metadata
    except Exception:
        return ver
    for name in ("numpy", "scipy", "sympy", "mpmath", "matplotlib"):
        if name in ("numpy", "scipy") or name in sys.modules:
            try:
                ver[name] = metadata.version(name)
            except Exception:
                pass
    return ver


def _json_item(o):
    if hasattr(o, "tolist"):
        return o.tolist()
    if hasattr(o, "item"):
        return o.item()
    return str(o)


def label_filename(label):
    s = re.sub(r"[^\w\-]+", "_", label.strip(), flags=re.U).strip("_")
    return s or "item"


def kaydet(etiket, parametreler=None, alan=None, ag=None, tolerans=None, baslangic=None, betik=None, params_dizin=None):
    """Write <params_dizin>/<label>.json (label "Fig. 6" -> Fig_6.json); returns the written path.
    Without params_dizin the params/ folder next to the calling script is used. The JSON keys keep the names of the
    records in kod/params/ (etiket = label, parametreler = parameters, alan = domain, ag = mesh, tolerans = tolerance,
    baslangic = initial state, yazilim = software, tarih = date)."""
    if betik is None or params_dizin is None:
        try:
            caller = sys._getframe(1).f_globals.get("__file__") or sys.argv[0]
        except Exception:
            caller = sys.argv[0]
        caller = os.path.abspath(caller)
        if betik is None:
            betik = os.path.basename(caller)
        if params_dizin is None:
            params_dizin = os.path.join(os.path.dirname(caller), "params")
    os.makedirs(params_dizin, exist_ok=True)
    record = {"etiket": etiket, "betik": betik, "parametreler": dict(parametreler or {}), "alan": alan, "ag": ag,
              "tolerans": tolerans, "baslangic": baslangic, "yazilim": _versions(),
              "tarih": datetime.date.today().isoformat()}
    path = os.path.join(params_dizin, label_filename(etiket) + ".json")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(record, f, ensure_ascii=False, indent=1, default=_json_item)
        f.write("\n")
    return path
