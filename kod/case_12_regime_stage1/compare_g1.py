"""
compare_g1.py -- G1 regression test: final fields of a new-solver run against the
same case run with the current solver; max |a - b| / max |b| per field (criterion <= 1e-6).

Usage: py compare_g1.py <newRunDir> <refRunDir> <field> [<field> ...]   (dirs contain final/)
Appends the result to g1_results.json (same folder).
"""
import json
import os
import re
import sys

import numpy as np


def read_internal(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(", txt)
    if not m:
        m2 = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
        return np.array([float(v) for v in m2.group(1).strip("()").split()])
    n = int(m.group(2))
    body = txt[m.end():]
    if m.group(1) == "scalar":
        return np.array(body.split(None, n)[:n], float)
    vals = re.findall(r"\(([^()]+)\)", body)[:n]
    return np.array([[float(x) for x in v.split()] for v in vals])


def main():
    new, ref, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
    res = {}
    for f in fields:
        a = read_internal(os.path.join(new, "final", f))
        b = read_internal(os.path.join(ref, "final", f))
        if f == "T":
            a, b = a - 298.15, b - 298.15   # temperature rise, the quantity of interest
        d = float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))
        res[f] = dict(rel_max_diff=d, n=int(a.shape[0]), pass_1e6=d <= 1e-6)
        print(f, d)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "g1_results.json")
    allr = json.load(open(out)) if os.path.exists(out) else {}
    allr[os.path.basename(os.path.normpath(new))] = dict(ref=os.path.basename(os.path.normpath(ref)), fields=res)
    json.dump(allr, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
