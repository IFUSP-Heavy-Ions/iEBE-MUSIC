#!/usr/bin/env python3
"""Viscosity models beyond the plain bounded Gaussian process of eos_models.py.

Model "gp_logit_hadron_blend" -- eta/s(T) (or zeta/s(T)) that is a bounded
Gaussian process in the QGP and a one-parameter hadron-gas curve below the
crossover, joined over a window whose position is a coordinate:

    value(T) = c(T) / (1 + exp(phi(T)))
    phi(T)   = phi_mean(T) - [1 - w(T)] sigma_a z_a + w(T) sum_k z_k B_k(T)

    w(T)        smooth step 3x^2 - 2x^3, x = (T - T_m + d)/(2d) clipped to
                [0, 1]: 0 below T_m - d (hadron gas), 1 above T_m + d (QGP)
    c(T)        ceiling, exp[(1 - w) ln c_h + w ln c_q]
    phi_mean    ln(c/m - 1) of the mean curve
                m(T) = exp[(1 - w) ln(h_0 (T_ref/T)^p) + w ln q_0(T)]
    B_k, q_0    modes and mean of the QGP process, a "gp_logit_cs2" model of
                eos_models.py with ceiling c_q (its cs2_max)

For a fixed window this is one Gaussian process in phi with the kernel
w w' k_QGP(T, T') + (1 - w)(1 - w') sigma_a^2: the two regions are independent,
so fixing the hadronic amplitude to a microscopic model leaves the QGP prior
as it is.  z_a > 0 is a more viscous hadron gas; at z_a = 0 the hadronic
branch is h_0 (T_ref/T)^p.

Coordinates (design columns): those of the QGP process (z_k ~ N(0, 1)), the
hadronic amplitude z_a ~ N(0, 1), and the window midpoint T_m [GeV], uniform
in the spec's range.

Spec keys:
    model      "gp_logit_hadron_blend"
    qgp        a gp_logit_cs2 spec (T_grid_GeV, mean, kernel, cs2_max = c_q,
               n_modes, column_prefix); no high_T, coordinates "columns"
    hadronic   {"value_at_T_ref": h_0, "T_ref_GeV": T_ref, "exponent": p,
                "sigma_phi": sigma_a, "ceiling": c_h, "column": "eta_za"}
    window     {"half_width_GeV": d, "midpoint_GeV": [low, high],
                "column": "eta_Tm"}

Outside the QGP grid the curve is held at its end values.

    viscosity_models.py freeze <spec.json> <frozen.json>
    viscosity_models.py curve <frozen.json> <col=value,...> <out.dat>
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eos_models  # noqa: E402

MODEL = "gp_logit_hadron_blend"


def is_blend(frozen_or_spec):
    return frozen_or_spec.get("model") == MODEL


def _hadronic(spec):
    h = spec["hadronic"]
    out = {k: float(h[k]) for k in ("value_at_T_ref", "T_ref_GeV", "exponent",
                                    "sigma_phi", "ceiling")}
    if not 0 < out["value_at_T_ref"] < out["ceiling"]:
        raise ValueError("hadronic: need 0 < value_at_T_ref < ceiling")
    if out["T_ref_GeV"] <= 0 or out["sigma_phi"] <= 0:
        raise ValueError("hadronic: T_ref_GeV and sigma_phi must be positive")
    return out


def _window(spec):
    win = spec["window"]
    half = float(win["half_width_GeV"])
    low, high = (float(x) for x in win["midpoint_GeV"])
    if half <= 0 or not low <= high:
        raise ValueError("window: half_width_GeV > 0 and midpoint_GeV = "
                         "[low, high]")
    return half, low, high


def _step(T, midpoint, half):
    x = np.clip((T - (midpoint - half))/(2*half), 0.0, 1.0)
    return 3*x**2 - 2*x**3


def _parts(frozen, T, midpoint):
    """w, the ceiling c and phi_mean at T for a window at midpoint."""
    spec = frozen["spec"]
    had = _hadronic(spec)
    half, _, _ = _window(spec)
    qgp = frozen["qgp"]
    c_q = float(qgp["spec"].get("cs2_max", 1.0))
    Tg = np.asarray(qgp["T_GeV"])
    q0 = c_q/(1.0 + np.exp(np.interp(T, Tg, np.asarray(qgp["phi_mean"]))))
    w = _step(T, midpoint, half)
    c = np.exp((1 - w)*np.log(had["ceiling"]) + w*np.log(c_q))
    h0 = had["value_at_T_ref"]*(had["T_ref_GeV"]/T)**had["exponent"]
    mean = np.exp((1 - w)*np.log(h0) + w*np.log(q0))
    return w, c, mean


def freeze(spec, base_dir="."):
    """Frozen model (a JSON-able dict) from a spec."""
    if spec.get("model") != MODEL:
        raise ValueError("model must be %s" % MODEL)
    unknown = set(spec) - {"model", "qgp", "hadronic", "window"}
    if unknown:
        raise ValueError("unknown spec keys %s" % sorted(unknown))
    qspec = spec["qgp"]
    if "high_T" in qspec or qspec.get("coordinates", "columns") != "columns":
        raise ValueError("qgp: no high_T, and coordinates must be 'columns'")
    qgp = eos_models.freeze(qspec, base_dir)
    had_col = spec["hadronic"].get("column")
    win_col = spec["window"].get("column")
    if not had_col or not win_col:
        raise ValueError("hadronic and window each need a 'column' name")
    columns = list(qgp["columns"]) + [had_col, win_col]
    if len(set(columns)) != len(columns):
        raise ValueError("design columns repeat: %s" % columns)
    frozen = {"model": MODEL, "spec": spec, "qgp": qgp, "columns": columns}
    _hadronic(spec)
    half, low, high = _window(spec)
    T = np.asarray(qgp["T_GeV"])
    for midpoint in (low, high):
        _, c, mean = _parts(frozen, T, midpoint)
        if np.any(mean <= 0) or np.any(mean >= c):
            raise ValueError("the mean curve leaves (0, ceiling) for a "
                             "window at %g GeV" % midpoint)
    return frozen


def coordinates(frozen, values):
    """(z of the QGP process, z_a, T_m) from the design columns of one
    design point (a dict)."""
    cols = frozen["columns"]
    missing = [c for c in cols if str(values.get(c, "")).strip() == ""]
    if missing:
        raise ValueError("viscosity model needs the design column(s) %s"
                         % missing)
    z = np.array([float(values[c]) for c in cols[:-2]])
    z_a, midpoint = float(values[cols[-2]]), float(values[cols[-1]])
    _, low, high = _window(frozen["spec"])
    if not low - 1e-12 <= midpoint <= high + 1e-12:
        raise ValueError("%s = %g GeV is outside the model's range "
                         "[%g, %g]" % (cols[-1], midpoint, low, high))
    return z, z_a, midpoint


def value_of(frozen, values, T):
    """The curve at the temperatures T [GeV] for the design columns
    `values` (a dict)."""
    z, z_a, midpoint = coordinates(frozen, values)
    qgp = frozen["qgp"]
    Tg = np.asarray(qgp["T_GeV"])
    B = np.asarray(qgp["basis"])
    if z.shape != (B.shape[0],):
        raise ValueError("need %d QGP coordinates, got %d"
                         % (B.shape[0], z.size))
    Tc = np.clip(np.asarray(T, float), Tg[0], Tg[-1])
    w, c, mean = _parts(frozen, Tc, midpoint)
    phi = np.log(c/mean - 1.0)
    phi = phi - (1 - w)*_hadronic(frozen["spec"])["sigma_phi"]*z_a
    g = np.zeros_like(Tc)
    for k in range(B.shape[0]):  # fixed summation order
        g += z[k]*np.interp(Tc, Tg, B[k])
    return c/(1.0 + np.exp(phi + w*g))


def amplitude_for(frozen, value_at_T_ref):
    """z_a that puts the hadronic branch at value_at_T_ref at T_ref (to pin
    the hadron gas to a microscopic model)."""
    had = _hadronic(frozen["spec"])
    if not 0 < value_at_T_ref < had["ceiling"]:
        raise ValueError("value must be in (0, ceiling)")
    logit = lambda v: np.log(had["ceiling"]/v - 1.0)  # noqa: E731
    return -(logit(value_at_T_ref) - logit(had["value_at_T_ref"])) \
        / had["sigma_phi"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("freeze")
    f.add_argument("spec")
    f.add_argument("frozen")
    c = sub.add_parser("curve")
    c.add_argument("frozen")
    c.add_argument("coords", help="column=value,...")
    c.add_argument("out")
    a = ap.parse_args()
    if a.cmd == "freeze":
        spec = json.load(open(a.spec))
        frozen = freeze(spec, os.path.dirname(os.path.abspath(a.spec)))
        digest = eos_models.save_frozen(frozen, a.frozen)
        print("%s: columns %s, sha256 %s"
              % (a.frozen, ", ".join(frozen["columns"]), digest))
    else:
        frozen = eos_models.load_frozen(a.frozen)
        values = dict(item.split("=", 1) for item in a.coords.split(","))
        T = np.asarray(frozen["qgp"]["T_GeV"])
        np.savetxt(a.out, np.column_stack([T, value_of(frozen, values, T)]),
                   fmt="%.8g", header="T[GeV] value")


if __name__ == "__main__":
    main()
