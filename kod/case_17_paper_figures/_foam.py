"""Reader of ASCII OpenFOAM internal fields (same parser as case_10_thermal_pilot/post_case10.py)."""
import re
import numpy as np


def read_field(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", txt)
    if m is None:
        raise ValueError("no nonuniform internal field in " + path)
    n = int(m.group(2))
    body = txt[m.end():]
    if m.group(1) == "vector":
        vals = re.findall(r"\(([^()]+)\)", body[: body.find("\n)\n") + 3])
        arr = np.array([[float(x) for x in v.split()] for v in vals[:n]])
    else:
        arr = np.array([float(x) for x in body[: body.find(")")].split()])
    assert len(arr) == n, (path, len(arr), n)
    return arr
