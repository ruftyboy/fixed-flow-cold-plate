"""Parallel plate v0. Standalone geometry and developed flow. Standard library only."""
import hashlib
import json
import math
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def _unique(items):
    result = dict(items)
    require(len(items) == len(result), "duplicate JSON key")
    return result


def _reject(token):
    raise ValueError("nonfinite JSON value: " + token)


def read_json(path):
    with Path(path).open("rb") as f:
        raw = f.read(1_048_577)
    require(len(raw) < 1_048_577, "input exceeds one MiB")
    return json.loads(raw.decode("utf-8"), parse_float=Decimal, parse_constant=_reject,
                      object_pairs_hook=_unique)


CASE = read_json(ROOT / "case.json")
LOADS = {k: tuple(map(Q, vals)) for k, *vals in CASE["loads"]}
LIMITS = CASE["limits"]
CASE_SHA = hashlib.sha256(json.dumps(CASE, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def number(x):
    """Parse a finite decimal, rational string or small JSON number as a fraction."""
    if type(x) is Q:
        return x
    require(type(x) in (str, int, float, Decimal), "use a decimal or a rational number")
    s = str(x)
    require(len(s) <= 260 and re.fullmatch(
        r"[+-]?(?:\d{1,128}/[1-9]\d{0,127}|(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d{1,2})?)", s, re.ASCII),
        "bad number format")
    return Q(s)


def geometry(rows):
    """Rows are triples (center x, width, depth) in mm. Never round or silently reorder."""
    lo, hi = LIMITS["count"]
    require(type(rows) in (list, tuple) and lo <= len(rows) <= hi, "expected 5 through 14 ducts")
    out = []
    left = Q(LIMITS["min_side_mm"])
    for j, row in enumerate(rows):
        require(type(row) in (list, tuple) and len(row) == 3, "use [center,width,depth] per duct")
        x, w, d = map(number, row)
        require(w >= Q(LIMITS["min_width_mm"]), f"duct {j+1}: width")
        require(Q(LIMITS["depth_mm"][0]) <= d <= Q(LIMITS["depth_mm"][1]), f"duct {j+1}: depth")
        require(x-w/2 >= left, f"duct {j+1}: wall, order or gap")
        right = x+w/2
        require(right <= Q(CASE["box_mm"][0])-Q(LIMITS["min_side_mm"]), f"duct {j+1}: right wall")
        left = right+Q(LIMITS["min_ligament_mm"])
        out.append((x, w, d))
    require(sum(w*d for x, w, d in out) == Q(LIMITS["total_area_mm2"]), "total area must be exactly 8.64 mm^2")
    return tuple(out)


def canonical(rows):
    return [[str(v) for v in row] for row in geometry(rows)]


def mirror(rows):
    return geometry([(24-x, w, d) for x, w, d in reversed(geometry(rows))])


DESIGNS = {s: geometry(d) for s, d in read_json(ROOT / "designs.json").items()}
U8 = DESIGNS[CASE["reference"]]
DESIGNS["A8R"] = mirror(DESIGNS["A8"])


def duct_g(width, depth):
    """Numerical Poisson conductance integral, mm^4. A 256-term estimate."""
    a, b = sorted((float(width), float(depth)), reverse=True)
    total = math.fsum(math.tanh(math.pi*n*a/(2*b))/n**5 for n in range(1, 512, 2))
    return a*b**3/12 * (1-192*b*total/(math.pi**5*a))


def hydraulic(rows):
    ducts = geometry(rows)
    g = [duct_g(w,d) for _,w,d in ducts]
    net = math.fsum(g)
    split = [v/net for v in g]
    mu = float(CASE["water"]["mu_Pa_s"])
    length = float(CASE["box_mm"][1])*1e-3
    result = {}
    for key, (q,*_) in LOADS.items():
        rate = float(q)/60000
        dp = mu*length*rate/(net*1e-12)
        result[key] = {"Q_m3_s": rate, "delta_p_Pa": dp, "power_W": rate*dp}
    return {"G_mm4": net, "fractions": split, "by_load": result}


def objectives(candidate, reference):
    """Always pair the same load before maximizing. Both inputs are five-row mappings."""
    keys = ("mean_K", "peak_K", "power_W")
    for data in (candidate, reference):
        require(set(data) == set(LOADS), "require C1 to C5 once each")
        for r in data.values():
            require(all(k in r and math.isfinite(float(r[k])) and float(r[k]) > 0
                        and not isinstance(r[k], bool) for k in keys), "positive finite outputs required")
            require(float(r["peak_K"]) >= float(r["mean_K"]), "peak below mean")
    answer = {}
    for key, col in zip(CASE["objectives_minimize"], keys):
        answer[key] = max(float(candidate[j][col])/float(reference[j][col]) for j in LOADS)
        require(math.isfinite(answer[key]) and answer[key] > 0, "invalid ratio")
    return answer
