#!/usr/bin/env python3
"""Design matrix of a campaign from a prior written in a JSON spec: a Latin
hypercube whose rows are in greedy maximin order, so that every prefix of the
file is a usable design.

    make_campaign_design.py --spec prior.json --n 2000 --seed 1 --out design.csv

Run design points 1..N for whatever N the campaign reaches; analyse the first
N rows while the rest are queued.  (The ordering and its price, marginals
stratified only at the i.i.d. rate inside a prefix, are described in
make_design.py, whose prior is hard-wired; this script takes the prior from a
file so that open choices stay out of the code.)

The spec:

    {"axes": [
        {"name": "nucleon-width", "dist": "uniform", "low": 0.4, "high": 1.2},
        {"name": "tau", "dist": "loguniform", "low": 0.2, "high": 1.5},
        {"name": "eos_z1", "dist": "normal", "alpha": 0.01}
     ],
     "fixed": {"number_nucleons": 208, "gamma": 0.0},
     "blocks": [
        {"name": "lattice", "every": 5, "offset": 4,
         "set": {"eos_z1": 0.0, "eos_z2": 0.0}}
     ]}

axes    one design column each.  uniform and loguniform need low < high;
        normal is a standard normal coordinate (the KL coordinates of an EoS
        model, codes/eos_builder), sampled in its quantile u in
        [alpha, 1 - alpha] so the points follow the prior instead of filling a
        box whose corners the prior never visits (default alpha 0.01,
        |z| <= 2.33); "mean" and "sigma" shift and scale it.
fixed   columns copied into every row.
blocks  optional.  Rows number offset+1, offset+1+every, ... (1-based) are
        a sub-design at one value of some axes (for instance the lattice
        equation of state): the columns of "set" are constant there, and the
        other axes come from the block's own hypercube, in its own maximin
        order, so the block is spread over its free axes in every prefix.  The
        remaining rows ("main") are a maximin-ordered hypercube in all axes.
        The block of each row is recorded in the column `design_block`.

Extra columns `label` and `design_block` are ignored by MakeDictionaries.py.
With --validation M a second, independent hypercube (seed + 1, no blocks) is
written to --validation-out.  A record of the run (spec digest, seed, prefix
separations) goes to <out>.json.
"""
import argparse
import csv
import hashlib
import json
import math
import sys

import numpy as np
from scipy.spatial.distance import pdist, squareform
from scipy.stats import norm

DISTS = ("uniform", "loguniform", "normal")


def load_spec(path):
    with open(path, "rb") as f:
        raw = f.read()
    spec = json.loads(raw)
    axes = spec.get("axes") or []
    if not axes:
        raise ValueError("the spec has no axes")
    names = [a.get("name") for a in axes]
    if None in names or len(set(names)) != len(names):
        raise ValueError("axis names must be present and distinct")
    for a in axes:
        dist = a.get("dist")
        if dist not in DISTS:
            raise ValueError("axis %s: dist must be one of %s" %
                             (a["name"], ", ".join(DISTS)))
        if dist in ("uniform", "loguniform"):
            lo, hi = float(a["low"]), float(a["high"])
            if not lo < hi:
                raise ValueError("axis %s: need low < high" % a["name"])
            if dist == "loguniform" and lo <= 0:
                raise ValueError("axis %s: loguniform needs low > 0" %
                                 a["name"])
        else:
            alpha = float(a.get("alpha", 0.01))
            if not 0 < alpha < 0.5:
                raise ValueError("axis %s: need 0 < alpha < 0.5" % a["name"])
            if float(a.get("sigma", 1.0)) <= 0:
                raise ValueError("axis %s: need sigma > 0" % a["name"])
    fixed = spec.get("fixed") or {}
    clash = set(fixed) & set(names)
    if clash:
        raise ValueError("fixed columns that are also axes: %s" %
                         ", ".join(sorted(clash)))
    reserved = {"label", "design_block"} & (set(fixed) | set(names))
    if reserved:
        raise ValueError("reserved column names: %s" %
                         ", ".join(sorted(reserved)))
    blocks = spec.get("blocks") or []
    seen = {}
    for b in blocks:
        every, offset = int(b["every"]), int(b["offset"])
        if every < 2 or not 0 <= offset < every:
            raise ValueError("block %s: need every >= 2 and "
                             "0 <= offset < every" % b.get("name"))
        if not b.get("name") or b["name"] == "main":
            raise ValueError("a block needs a name other than 'main'")
        unknown = set(b.get("set") or {}) - set(names) - set(fixed)
        if not b.get("set") or unknown:
            raise ValueError("block %s: 'set' must name existing columns%s" %
                             (b["name"], " (unknown: %s)" %
                              ", ".join(sorted(unknown)) if unknown else ""))
        for other, (e2, o2) in seen.items():
            # two arithmetic progressions meet iff the offsets agree
            # modulo gcd of the periods
            if (offset - o2) % math.gcd(every, e2) == 0:
                raise ValueError("blocks %s and %s share rows" %
                                 (b["name"], other))
        seen[b["name"]] = (every, offset)
    return spec, hashlib.md5(raw).hexdigest()


def latin_hypercube(n, d, rng):
    """n points in [0, 1]^d, one per stratum of every marginal."""
    strata = (rng.random((n, d)) + np.arange(n)[:, None])/n
    return np.stack([strata[rng.permutation(n), j] for j in range(d)], axis=1)


def maximin_order(unit):
    """Farthest-point order from the point nearest the centre: each prefix is
    as spread out as a greedy construction allows."""
    dist = squareform(pdist(unit))
    start = int(np.argmin(((unit - 0.5)**2).sum(axis=1)))
    order = [start]
    nearest = dist[start].copy()
    nearest[start] = -1.0
    for _ in range(len(unit) - 1):
        nxt = int(np.argmax(nearest))
        order.append(nxt)
        np.minimum(nearest, dist[nxt], out=nearest)
        nearest[nxt] = -1.0
    return np.array(order)


def to_physical(axis, u):
    dist = axis["dist"]
    if dist == "uniform":
        lo, hi = float(axis["low"]), float(axis["high"])
        return lo + u*(hi - lo)
    if dist == "loguniform":
        lo, hi = math.log(float(axis["low"])), math.log(float(axis["high"]))
        return np.exp(lo + u*(hi - lo))
    alpha = float(axis.get("alpha", 0.01))
    z = norm.ppf(alpha + (1.0 - 2.0*alpha)*u)
    return float(axis.get("mean", 0.0)) + float(axis.get("sigma", 1.0))*z


def block_of_rows(n, blocks):
    out = ["main"]*n
    for b in blocks:
        for i in range(int(b["offset"]), n, int(b["every"])):
            out[i] = b["name"]
    return out


def fmt(v):
    if isinstance(v, (bool, str)):
        return v
    if isinstance(v, (int, np.integer)):
        return "%d" % v
    return "%.10g" % float(v)


def build(spec, n, seed, order=True, blocks=True):
    """Returns (unit, rows, which): unit[name] holds the unit-cube points of
    "main" (all axes) and of each block (its free axes), in row order."""
    axes = spec["axes"]
    names = [a["name"] for a in axes]
    fixed = spec.get("fixed") or {}
    by_name = {b["name"]: b for b in (spec.get("blocks") or [] if blocks else [])}
    which = block_of_rows(n, list(by_name.values()))
    # one generator per sub-design, so adding a block does not move the others
    unit, values = {}, {}
    for k, name in enumerate(["main"] + list(by_name)):
        m = which.count(name)
        free = [j for j, a in enumerate(axes)
                if name == "main" or a["name"] not in by_name[name]["set"]]
        u = latin_hypercube(m, len(free), np.random.default_rng([seed, k]))
        if order and m > 1 and free:
            u = u[maximin_order(u)]
        unit[name] = u
        values[name] = {names[j]: to_physical(axes[j], u[:, i])
                        for i, j in enumerate(free)}
    rows, used = [], {name: 0 for name in unit}
    for i in range(n):
        name = which[i]
        row = {"label": "design_%04d" % (i + 1), "design_block": name}
        row.update(fixed)
        row.update({k: v[used[name]] for k, v in values[name].items()})
        if name != "main":
            row.update(by_name[name]["set"])
        used[name] += 1
        rows.append(row)
    return unit, rows, which


def write(path, spec, rows):
    names = (["label", "design_block"] + list(spec.get("fixed") or {})
             + [a["name"] for a in spec["axes"]])
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(names)
        for row in rows:
            w.writerow([fmt(row[k]) for k in names])


def separations(unit, which, sizes):
    """Smallest pair distance (unit cube) inside each sub-design, for the
    rows it has within each prefix of the file."""
    out = {}
    for name, u in unit.items():
        vals = []
        for s in sizes:
            m = which[:s].count(name)
            if m >= 2 and u.shape[1]:
                vals.append((s, m, float(pdist(u[:m]).min())))
        out[name] = vals
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--spec", required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-order", action="store_true",
                    help="keep the hypercube's own order (no maximin)")
    ap.add_argument("--validation", type=int, default=0)
    ap.add_argument("--validation-out")
    a = ap.parse_args()
    if a.n < 2:
        sys.exit("--n must be at least 2")
    if a.validation and not a.validation_out:
        sys.exit("--validation needs --validation-out")
    try:
        spec, digest = load_spec(a.spec)
    except (ValueError, KeyError, TypeError) as err:
        sys.exit("%s: %s" % (a.spec, err))

    unit, rows, which = build(spec, a.n, a.seed, order=not a.no_order)
    write(a.out, spec, rows)
    sizes = sorted({s for s in (50, 100, 200, 500, 1000, 2000, a.n)
                    if 2 <= s <= a.n})
    sep = separations(unit, which, sizes)
    counts = {k: which.count(k) for k in sorted(set(which))}
    print("%s: %d points, %d axes, %s" %
          (a.out, a.n, len(spec["axes"]), counts))
    print("smallest pair distance (unit cube of the free axes) of each "
          "sub-design within a prefix:")
    for name in sep:
        for s, m, d in sep[name]:
            print("  %-10s first %5d rows: %5d points, %d axes, %.4f" %
                  (name, s, m, unit[name].shape[1], d))
    record = {"spec": a.spec, "spec_md5": digest, "n": a.n, "seed": a.seed,
              "ordered": not a.no_order, "blocks": counts,
              "prefix_separation": sep}
    if a.validation:
        _, vrows, _ = build(spec, a.validation, a.seed + 1, blocks=False)
        write(a.validation_out, spec, vrows)
        record["validation"] = {"n": a.validation, "seed": a.seed + 1,
                                "out": a.validation_out}
        print("%s: %d validation points (seed %d)" %
              (a.validation_out, a.validation, a.seed + 1))
    with open(a.out + ".json", "w", encoding="utf-8") as f:
        json.dump(record, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main()
