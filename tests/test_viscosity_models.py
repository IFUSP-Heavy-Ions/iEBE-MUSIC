#!/usr/bin/env python3
"""Checks of codes/eos_builder/viscosity_models.py and of the files
viscosity_for_run.py writes from it.  Run: python3 tests/test_viscosity_models.py"""
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "codes", "eos_builder"))
import eos_models as em
import viscosity_models as vm
import viscosity_for_run as vr

QGP = {"model": "gp_logit_cs2", "T_grid_GeV": [0.1, 0.6, 0.005],
       "mean": {"constant": 0.15}, "cs2_max": 0.45, "n_modes": 4,
       "column_prefix": "eta_z",
       "kernel": {"type": "squared_exponential", "coordinate": "lnT",
                  "T_shift_GeV": 0.05, "length_lnT": 0.6, "sigma_phi": 1.2}}
SPEC = {"model": vm.MODEL, "qgp": QGP,
        "hadronic": {"value_at_T_ref": 0.30, "T_ref_GeV": 0.150,
                     "exponent": 1.5, "sigma_phi": 1.2, "ceiling": 1.5,
                     "column": "eta_za"},
        "window": {"half_width_GeV": 0.020, "midpoint_GeV": [0.150, 0.170],
                   "column": "eta_Tm"}}
frozen = vm.freeze(SPEC)
assert frozen["columns"] == ["eta_z1", "eta_z2", "eta_z3", "eta_z4",
                             "eta_za", "eta_Tm"]
T = np.linspace(0.10, 0.60, 100)
rng = np.random.default_rng(3)


def point(z=(0, 0, 0, 0), za=0.0, tm=0.160):
    v = {"eta_z%d" % (k + 1): z[k] for k in range(4)}
    v.update(eta_za=za, eta_Tm=tm)
    return v


# 1. above the window the curve is the QGP process alone, whatever the
#    hadronic amplitude; below it, the hadronic branch alone
qgp = em.freeze(QGP)
for _ in range(20):
    z = rng.standard_normal(4)
    tm = rng.uniform(0.150, 0.170)
    Tg, ref = em.cs2_of(qgp, z)  # on the nodes of the QGP grid
    hi = Tg >= tm + 0.020
    lo = T <= tm - 0.020
    a = vm.value_of(frozen, point(z, -2.0, tm), Tg)
    b = vm.value_of(frozen, point(z, +2.5, tm), Tg)
    assert np.allclose(a[hi], ref[hi], rtol=1e-12)
    assert np.array_equal(a[hi], b[hi])
    c = vm.value_of(frozen, point(rng.standard_normal(4), 0.7, tm), T)
    d = vm.value_of(frozen, point(z, 0.7, tm), T)
    assert np.array_equal(c[lo], d[lo])

# 2. the mean hadronic branch, its ceiling, and the sign of z_a
m = vm.value_of(frozen, point(), T)
lo = T <= 0.140
assert np.allclose(m[lo], 0.30*(0.150/T[lo])**1.5, rtol=1e-12)
assert np.allclose(m[T >= 0.180], 0.15, rtol=1e-12)
up = vm.value_of(frozen, point(za=1.0), T)
assert np.all(up[lo] > m[lo]) and np.all(up < 1.5) and np.all(up > 0)
for _ in range(200):
    v = vm.value_of(frozen, point(4*rng.standard_normal(4),
                                  4*rng.standard_normal(),
                                  rng.uniform(0.150, 0.170)), T)
    assert np.all(v > 0) and np.all(v < 1.5) and np.all(v[T >= 0.190] < 0.45)

# 3. pinning the hadron gas: the amplitude that gives 0.86 at T_ref
za = vm.amplitude_for(frozen, 0.86)
assert abs(za - 1.401) < 2e-3
assert abs(vm.value_of(frozen, point(za=za, tm=0.170),
                       np.array([0.150]))[0] - 0.86) < 1e-12
assert abs(vm.amplitude_for(frozen, 0.30)) < 1e-12

# 4. the curve is continuous with a continuous slope across the window
fine = np.linspace(0.12, 0.20, 8001)
v = vm.value_of(frozen, point(rng.standard_normal(4), 1.5, 0.163), fine)
slope = np.diff(v)/np.diff(fine)
assert np.abs(np.diff(slope)).max() < 2e-2*np.abs(slope).max()

# 5. what is refused
for bad in (point(tm=0.149), point(tm=0.171)):
    try:
        vm.value_of(frozen, bad, T)
    except ValueError:
        pass
    else:
        raise AssertionError("a midpoint outside the range was accepted")
try:
    vm.value_of(frozen, {k: v for k, v in point().items() if k != "eta_za"},
                T)
except ValueError:
    pass
else:
    raise AssertionError("a missing column was accepted")
bad_spec = dict(SPEC, hadronic=dict(SPEC["hadronic"], value_at_T_ref=1.2))
try:
    vm.freeze(bad_spec)
except ValueError:
    pass
else:
    raise AssertionError("a mean curve above the ceiling was accepted")

# 6. the files of a run: eta/s above 0.5 is written as it is, on MUSIC's nodes
with tempfile.TemporaryDirectory() as d:
    path = os.path.join(d, "eta_model.json")
    digest = em.save_frozen(frozen, path)
    assert em.load_frozen(path)["columns"] == frozen["columns"]
    coords = point((0.3, -1.1, 0.2, 0.5), za, 0.165)
    out = os.path.join(d, "out")
    vr.write_tables({"eta": {"model": path, "model_sha256": digest,
                             "coordinates": coords}}, d, out)
    pairs = np.fromfile(os.path.join(out, "shear_1DGen.bin"),
                        "<f4").reshape(-1, 2)
    assert pairs.shape == (100, 2)
    assert np.array_equal(pairs[:, 0], T.astype("<f4"))
    assert np.array_equal(pairs[:, 1],
                          vm.value_of(frozen, coords, T).astype("<f4"))
    assert pairs[:, 1].max() > 0.8

print("viscosity_models: all checks passed")
