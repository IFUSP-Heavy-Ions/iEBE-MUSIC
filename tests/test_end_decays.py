#!/usr/bin/env python3
"""Checks of the end-of-cascade decays of codes/standard_output.py (eta and
Sigma0 after UrQMD or SMASH).  Run: python3 tests/test_end_decays.py"""
import os, sys, signal
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "codes"))
import standard_output as so


def mothers(pdg, mass, y, rng, single):
    """Mothers at rapidity y; single: momenta rounded to float32, as UrQMD
    writes them (codes/standard_output.py, URQMD_DT)."""
    n = len(y)
    pt = rng.exponential(0.5, n)
    phi = rng.uniform(0, 2*np.pi, n)
    mt = np.sqrt(mass*mass + pt*pt)
    parts = np.zeros(n, so.PART_DT)
    parts["pdg"], parts["mass"] = pdg, mass
    parts["E"], parts["pz"] = mt*np.cosh(y), mt*np.sinh(y)
    parts["px"], parts["py"] = pt*np.cos(phi), pt*np.sin(phi)
    if single:
        for k in ("mass", "E", "px", "py", "pz"):
            parts[k] = parts[k].astype(np.float32)
    return parts


def total(parts):
    return np.array([parts[k].sum() for k in ("E", "px", "py", "pz")])


def timeout(signum, frame):
    raise AssertionError("end_decays did not return: a mother below its "
                         "decay threshold is stuck in the sampling loop")


signal.signal(signal.SIGALRM, timeout)
rng0 = np.random.default_rng(11)
n = 20000

# 1. 3D events: mothers near the beam rapidity of the LHC, single-precision
# momenta.  E^2 - p^2 has lost the mass (one eta in nine comes out below
# three pion masses, 4 % at zero), so the decays use the recorded mass.  They
# end, and they conserve the momentum and the energy of the mass shell.
for pdg, mass in ((221, 0.547), (3212, 1.193)):
    y = rng0.uniform(7.5, 8.6, n)*rng0.choice([-1.0, 1.0], n)
    m = mothers(pdg, mass, y, rng0, single=True)
    m_kin = np.sqrt(np.maximum(m["E"]**2 - m["px"]**2 - m["py"]**2 - m["pz"]**2, 0.0))
    assert np.mean(np.abs(m_kin - mass) > 1e-2*mass) > 0.8  # the premise
    assert np.mean(m_kin == 0) > 0.005
    signal.alarm(120)
    out, nd = so.end_decays(m, np.random.default_rng(5))
    signal.alarm(0)
    assert nd == n and not np.isin(out["pdg"], [221, 3212, -3212]).any()
    assert np.all(np.isfinite(out["E"])) and np.all(out["E"] > 0)
    p_in = total(m)
    p_in[0] = np.sqrt(m["mass"]**2 + m["px"]**2 + m["py"]**2 + m["pz"]**2).sum()
    # (to rounding: the sums over both beam directions cancel)
    assert np.max(np.abs(total(out) - p_in)) < 1e-9*p_in[0], (total(out), p_in)
    # daughters on their mass shells (double precision from here on)
    m_d = np.sqrt(np.maximum(out["E"]**2 - out["px"]**2 - out["py"]**2 - out["pz"]**2, 0.0))
    assert np.max(np.abs(m_d - out["mass"])) < 1e-3

# 2. where single precision still holds the mass (|y| < 4: every campaign with
# a boost-invariant or a mid-rapidity window) the mothers are used as recorded:
# the daughters carry the recorded energy to rounding, not the energy of the
# mass shell (which differs from it by 1e-9)
for pdg, mass in ((221, 0.547), (3212, 1.193)):
    m = mothers(pdg, mass, rng0.uniform(-4, 4, n), rng0, single=True)
    m_kin = np.sqrt(np.maximum(m["E"]**2 - m["px"]**2 - m["py"]**2 - m["pz"]**2, 0.0))
    assert np.max(np.abs(m_kin/m["mass"] - 1)) < 2e-3
    out, nd = so.end_decays(m, np.random.default_rng(5))
    assert nd == n
    e_in = m["E"].sum()
    assert abs(total(out)[0] - e_in) < 1e-13*e_in
    assert np.max(np.abs(total(out)[1:] - total(m)[1:])) < 1e-12*e_in

# 3. particles that do not decay pass through untouched
m = mothers(211, 0.138, rng0.uniform(-8, 8, 100), rng0, single=True)
out, nd = so.end_decays(m, np.random.default_rng(5))
assert nd == 0 and out is m

print("test_end_decays: all checks passed")
