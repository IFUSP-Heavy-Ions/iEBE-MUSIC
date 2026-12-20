#!/usr/bin/env python3
"""Check of the derived columns of scripts/make_campaign_design.py: a spec
with a derived column gives the same design in every other column as the
spec without it, the column is exp(constant + sum of terms) times its scale
in every row (rows of a block included, with the block's own values), and a
spec that names an unknown column is refused.
Run: python3 tests/test_campaign_design.py"""
import copy
import json
import math
import os
import sys
import tempfile

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import make_campaign_design as mcd

spec = {
    "axes": [
        {"name": "tau", "dist": "uniform", "low": 0.3, "high": 2.0},
        {"name": "norm_factor", "dist": "loguniform", "low": 0.6, "high": 1.4},
        {"name": "eos_z1", "dist": "normal"},
        {"name": "eos_z2", "dist": "normal"}],
    "fixed": {"number_nucleons": 208},
    "groups": [{"name": "eos", "axes": ["eos_z1", "eos_z2"], "pool": 2000,
                "radius": 3.0}],
    "blocks": [{"name": "lattice", "every": 5, "offset": 4,
                "set": {"eos_z1": 0.25, "eos_z2": -0.5}}]}
derived = {"name": "normalization", "scale": "norm_factor", "constant": 2.9,
           "terms": {"tau": -0.05, "eos_z1": -0.06, "number_nucleons": 0.001}}
with_d = copy.deepcopy(spec)
with_d["derived"] = [derived]


def load(s):
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
        json.dump(s, f)
    try:
        return mcd.load_spec(f.name)[0]
    finally:
        os.unlink(f.name)


_, plain, which = mcd.build(load(spec), 40, 7)
_, rows, which_d = mcd.build(load(with_d), 40, 7)
assert which == which_d and which.count("lattice") == 8
for a, b in zip(plain, rows):
    assert set(b) - set(a) == {"normalization"}
    assert all(a[k] is b[k] or a[k] == b[k] for k in a)
    want = float(b["norm_factor"])*math.exp(
        2.9 - 0.05*float(b["tau"]) - 0.06*float(b["eos_z1"]) + 0.001*208)
    assert abs(b["normalization"]/want - 1.0) < 1e-12
    if b["design_block"] == "lattice":
        assert b["eos_z1"] == 0.25
# without a scale the column is the prediction itself
no_scale = copy.deepcopy(with_d)
del no_scale["derived"][0]["scale"]
_, rows2, _ = mcd.build(load(no_scale), 40, 7)
for b, c in zip(rows, rows2):
    assert abs(c["normalization"]*float(b["norm_factor"])
               / b["normalization"] - 1.0) < 1e-12
# the column is written after the axes
with tempfile.TemporaryDirectory() as tmp:
    out = os.path.join(tmp, "d.csv")
    mcd.write(out, with_d, rows)
    head = open(out).readline().strip().split(",")
    assert head[-1] == "normalization" and head[-2] == "eos_z2"
# refusals: unknown column, a name already taken, nothing to compute from
for bad in (dict(derived, terms={"nope": 1.0}), dict(derived, name="tau"),
            dict(derived, scale="nope"), {"name": "x"}):
    broken = copy.deepcopy(spec)
    broken["derived"] = [bad]
    try:
        load(broken)
    except ValueError:
        continue
    raise AssertionError("accepted %r" % (bad,))
print("test_campaign_design: all checks passed")
