#!/usr/bin/env python3
"""Speed-of-sound models: map a design point's EoS coordinates to c_s^2(T).

The chain itself only needs c_s^2(T) from T_sw up (build_eos_table.py adds
the hadron gas below T_sw and integrates).  A campaign chooses the model and
its prior in a spec file (JSON); `freeze` turns the spec into a frozen model
file holding everything needed to evaluate it (grid, mean, basis), so that
every design point, now or years later, is evaluated from the same numbers.

Model "gp_logit_cs2" -- a Gaussian process for phi = ln(1/c_s^2 - 1) (so that
0 < c_s^2 < 1), as in github.com/luizafperin/generate_gpEOS, written in its
Karhunen-Loeve form so that a design point is a short vector of coordinates:

    phi(T) = phi_mean(T) + sum_{k=1..K} z_k sqrt(lambda_k) psi_k(T),
    c_s^2(T) = 1/(1 + exp(phi(T)))

with (lambda_k, psi_k) the leading eigenpairs of the kernel on the grid and
z_k ~ N(0, 1) under the prior.  K = all grid points is the full GP.

Spec keys:
    model           "gp_logit_cs2"
    T_grid_GeV      [T_min, T_max, step]; T_min at or below every T_sw of the
                    campaign (the same z then means the same c_s^2(T) at
                    every T_sw), T_max the top of the GP (and of the table
                    unless high_T extends it)
    mean            {"constant": c} (c_s^2), or {"file": path} with columns
                    T [GeV], c_s^2 covering the grid (linear in between); the
                    file's numbers are copied into the frozen model
    kernel          {"type": "squared_exponential", "length_GeV": l,
                     "sigma_phi": s}: Cov[phi(T), phi(T')] =
                    s^2 exp(-(T - T')^2/(2 l^2)).  generate_gpEOS's
                    (l, sigma) is length_GeV = l/1000 and
                    sigma_phi = 0.05*sqrt(sigma) (its draws are scaled by 0.05).
                    With "coordinate": "lnT" and "length_lnT": l the distance
                    is ln T - ln T' instead: the correlation length grows with
                    T (l = 0.4 is a factor 1.5 in T), which keeps resolution
                    near T_c and spends few modes at high T.  An optional
                    "T_shift_GeV": T0 (below T_min) makes the distance
                    ln(T - T0) - ln(T' - T0): the correlation length in T is
                    l (T - T0), shorter still at low T (T0 = 0.12, l = 0.6:
                    18 MeV at 150 MeV, 170 MeV at 400 MeV)
    high_T          optional {"relax_to": c, "scale_GeV": w, "top_GeV": T_top}:
                    above the grid's T_max, phi relaxes smoothly (value and
                    slope continuous) to phi(c) over the scale w,
                        phi = phi_c + [A + (phi'_a + A/w)(T - T_a)] e^{-(T - T_a)/w},
                    A = phi(T_a) - phi_c, up to T_top.  Every sample then ends
                    in the same regime (c = 1/3: conformal) and the table
                    reaches energy densities far above any hydro cell, so
                    MUSIC never extrapolates (its extrapolation stops a run
                    when the table's last slope points away from 1/3)
    cs2_max         optional ceiling c (default 1): c_s^2 = c/(1 + exp(phi)),
                    so that 0 < c_s^2 < c for every z; phi = ln(c/c_s^2 - 1)
                    everywhere above (mean, high_T).  c = 1/3 keeps every
                    sample below the conformal value
    n_modes         K, or "all"
    coordinates     "columns" (default): design columns <prefix>1..<prefix>K
                    hold z; "seed": one integer column <prefix>seed, and
                    z = numpy default_rng(seed).standard_normal(K) -- draws
                    from the prior without an emulator in mind
    column_prefix   default "eos_z"

    eos_models.py freeze <spec.json> <frozen.json>
    eos_models.py cs2 <frozen.json> <z1,z2,...|seed=N> <out.dat>
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np

MODELS = ("gp_logit_cs2",)


def _grid(spec):
    t_min, t_max, step = (float(x) for x in spec["T_grid_GeV"])
    n = int(round((t_max - t_min)/step))
    if n < 2 or abs(t_min + n*step - t_max) > 1e-9:
        raise ValueError("T_grid_GeV: (T_max - T_min) must be a multiple of"
                         " the step")
    return t_min + step*np.arange(n + 1)


def _mean_cs2(spec, T, base_dir):
    mean = spec["mean"]
    if "constant" in mean:
        return np.full(T.shape, float(mean["constant"])), None
    path = mean["file"]
    if not os.path.isabs(path):
        path = os.path.join(base_dir, path)
    d = np.loadtxt(path, ndmin=2)
    if d[0, 0] > T[0] + 1e-12 or d[-1, 0] < T[-1] - 1e-12:
        raise ValueError("mean file %s covers %.4f-%.4f GeV, the grid "
                         "%.4f-%.4f" % (path, d[0, 0], d[-1, 0], T[0], T[-1]))
    return np.interp(T, d[:, 0], d[:, 1]), d[:, :2].tolist()


def freeze(spec, base_dir="."):
    """Frozen model (a JSON-able dict) from a spec."""
    if spec.get("model") not in MODELS:
        raise ValueError("model must be one of %s" % (MODELS,))
    T = _grid(spec)
    cs2_mean, mean_table = _mean_cs2(spec, T, base_dir)
    cmax = _cs2_max(spec)
    if np.any(cs2_mean <= 0) or np.any(cs2_mean >= cmax):
        raise ValueError("mean c_s^2 outside (0, %g)" % cmax)
    kern = spec["kernel"]
    if kern.get("type", "squared_exponential") != "squared_exponential":
        raise ValueError("kernel: only squared_exponential is implemented")
    sig = float(kern["sigma_phi"])
    coord = kern.get("coordinate", "T")
    if coord == "T":
        x, ell = T, float(kern["length_GeV"])
    elif coord == "lnT":
        shift = float(kern.get("T_shift_GeV", 0.0))
        if not 0 <= shift < T[0]:
            raise ValueError("kernel T_shift_GeV must be in [0, T_min)")
        x, ell = np.log(T - shift), float(kern["length_lnT"])
    else:
        raise ValueError("kernel coordinate: 'T' or 'lnT'")
    if coord != "lnT" and "T_shift_GeV" in kern:
        raise ValueError("kernel T_shift_GeV needs coordinate 'lnT'")
    C = sig**2*np.exp(-(x[:, None] - x[None, :])**2/(2*ell**2))
    if "high_T" in spec:
        _check_high_T(spec["high_T"], T[-1], cmax)
    lam, psi = np.linalg.eigh(C)
    order = np.argsort(lam)[::-1]
    lam, psi = np.clip(lam[order], 0.0, None), psi[:, order]
    K = len(T) if spec["n_modes"] == "all" else int(spec["n_modes"])
    if not 1 <= K <= len(T):
        raise ValueError("n_modes must be between 1 and the grid size")
    lam, psi = lam[:K], psi[:, :K]
    # sign convention: each mode positive where it is largest
    for k in range(K):
        if psi[np.argmax(np.abs(psi[:, k])), k] < 0:
            psi[:, k] *= -1
    total = sig**2*len(T)  # trace of C
    coords = spec.get("coordinates", "columns")
    if coords not in ("columns", "seed"):
        raise ValueError("coordinates: 'columns' or 'seed'")
    prefix = spec.get("column_prefix", "eos_z")
    frozen = {
        "model": spec["model"],
        "spec": spec,
        "mean_table": mean_table,
        "T_GeV": T.tolist(),
        "phi_mean": np.log(cmax/cs2_mean - 1.0).tolist(),
        "basis": (psi*np.sqrt(lam)[None, :]).T.tolist(),  # K rows
        "variance_fraction": (lam/total).tolist(),
        "columns": ([prefix + "seed"] if coords == "seed"
                    else ["%s%d" % (prefix, k + 1) for k in range(K)]),
    }
    return frozen


def coordinates(frozen, values):
    """z from the design columns of one design point (a dict)."""
    K = len(frozen["basis"])
    cols = frozen["columns"]
    missing = [c for c in cols if str(values.get(c, "")).strip() == ""]
    if missing:
        raise ValueError("EoS model needs the design column(s) %s" % missing)
    if frozen["spec"].get("coordinates", "columns") == "seed":
        seed = int(float(values[cols[0]]))
        return np.random.default_rng(seed).standard_normal(K)
    return np.array([float(values[c]) for c in cols])


def cs2_of(frozen, z):
    """(T [GeV], c_s^2) of the model at the coordinates z."""
    z = np.asarray(z, float)
    B = np.asarray(frozen["basis"])
    if z.shape != (B.shape[0],):
        raise ValueError("need %d coordinates, got %d" % (B.shape[0], z.size))
    phi = np.asarray(frozen["phi_mean"]).copy()
    for k in range(B.shape[0]):  # fixed summation order
        phi += z[k]*B[k]
    T = np.asarray(frozen["T_GeV"])
    cmax = _cs2_max(frozen["spec"])
    high = frozen["spec"].get("high_T")
    if high:
        T, phi = extend_high_T(T, phi, high, cmax)
    return T, cmax/(1.0 + np.exp(phi))


HIGH_T_STEP = 0.002  # GeV, spacing of the c_s^2 points above the GP


def _cs2_max(spec):
    cmax = float(spec.get("cs2_max", 1.0))
    if not 0 < cmax <= 1:
        raise ValueError("cs2_max must be in (0, 1]")
    return cmax


def _check_high_T(high, t_a, cmax=1.0):
    c = float(high["relax_to"])
    if not 0 < c < cmax:
        raise ValueError("high_T relax_to: c_s^2 in (0, %g)" % cmax)
    if float(high["scale_GeV"]) <= 0:
        raise ValueError("high_T scale_GeV must be positive")
    if float(high["top_GeV"]) <= t_a:
        raise ValueError("high_T top_GeV must be above the GP grid's T_max")


def extend_high_T(T, phi, high, cmax=1.0):
    """(T, phi) continued above T[-1] by a relaxation of phi to
    phi(relax_to) over scale_GeV, with value and slope continuous at T[-1],
    up to top_GeV (see high_T in the module doc)."""
    _check_high_T(high, T[-1], cmax)
    c, w, top = (float(high[k]) for k in ("relax_to", "scale_GeV", "top_GeV"))
    phi_c = np.log(cmax/c - 1.0)
    t_a = T[-1]
    a = phi[-1] - phi_c
    slope = (phi[-1] - phi[-2])/(T[-1] - T[-2])
    n = int(np.ceil((top - t_a)/HIGH_T_STEP))
    t_up = t_a + (top - t_a)*np.arange(1, n + 1)/n
    u = t_up - t_a
    phi_up = phi_c + (a + (slope + a/w)*u)*np.exp(-u/w)
    return np.concatenate((T, t_up)), np.concatenate((phi, phi_up))


def save_frozen(frozen, path):
    with open(path, "w") as f:
        json.dump(frozen, f, sort_keys=True)
    return sha256_of(path)


def load_frozen(path):
    with open(path) as f:
        return json.load(f)


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("freeze")
    f.add_argument("spec")
    f.add_argument("frozen")
    c = sub.add_parser("cs2")
    c.add_argument("frozen")
    c.add_argument("coords", help="z1,z2,... or seed=N")
    c.add_argument("out")
    a = ap.parse_args()
    if a.cmd == "freeze":
        spec = json.load(open(a.spec))
        frozen = freeze(spec, os.path.dirname(os.path.abspath(a.spec)))
        digest = save_frozen(frozen, a.frozen)
        vf = np.cumsum(frozen["variance_fraction"])
        print("%s: %d modes, prior variance kept %.4f, columns %s, sha256 %s"
              % (a.frozen, len(frozen["basis"]), vf[-1],
                 ",".join(frozen["columns"]), digest))
    else:
        frozen = load_frozen(a.frozen)
        if a.coords.startswith("seed="):
            z = coordinates(frozen, {frozen["columns"][0]: a.coords[5:]})
        else:
            z = [float(x) for x in a.coords.split(",")]
        T, cs2 = cs2_of(frozen, z)
        np.savetxt(a.out, np.column_stack((T, cs2)), fmt="%.10e")
    return 0


if __name__ == "__main__":
    sys.exit(main())
