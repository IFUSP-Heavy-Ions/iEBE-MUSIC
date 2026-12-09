#!/usr/bin/env python3
"""Does the sampler's beta_4 (and beta_2, beta_3) produce the multipole moments
of a deformed Woods-Saxon with R(theta) = R (1 + sum beta_l Y_l0)?

Same seeds for every shape (common random numbers), so differences between
shapes are much more precise than the moments themselves.
    ISOBAR_SAMPLER_EXEC=<Isobar-Sampler>/exec python3 scripts/check_deformation_moments.py [n_nuclei]

Needs the sampler's Python modules (run it in the chain image).
"""
import os, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from scipy.special import eval_legendre
sys.path.insert(0, os.environ.get("ISOBAR_SAMPLER_EXEC", "codes/isobar_sampler_code/exec"))
import build_isobars as bi

A, R, a = 208, 6.62, 0.546
LS = (2, 3, 4, 6)

def Yl0(l, c):
    return np.sqrt((2*l + 1)/(4*np.pi))*eval_legendre(l, c)

def potentials(R, a):
    rmin, rmax = R/10, 3*R
    out = []
    for l in (2, 3, 4):
        res = solve_ivp(fun=lambda t, y: bi.diff_eq(t, y, R, a, l), y0=[rmax, 1, 1, 0],
                        t_span=[rmax, rmin], rtol=1e-10, atol=1e-10)
        k = res.y[1, -1]/res.y[3, -1]
        out.append(interp1d(res.t, res.y[0] - k*res.y[2]))
        out.append(interp1d(res.t, res.y[1] - k*res.y[3]))
    return out

def moments_xyz(xyz):
    r = np.linalg.norm(xyz, axis=-1); c = xyz[..., 2]/np.where(r > 0, r, 1)
    m = {"r2": (r**2).mean()}
    for l in LS:
        m[l] = (r**l*Yl0(l, c)).mean()
    return m

def moments_ws(b2, b3, b4, R=R, a=a):
    """Per-nucleon moments of rho = 1/(1 + exp((r - R(theta))/a))."""
    c, wc = np.polynomial.legendre.leggauss(96)
    r = np.linspace(0, 3*R, 6001)[1:]; dr = r[1] - r[0]
    Rt = R*(1 + b2*Yl0(2, c) + b3*Yl0(3, c) + b4*Yl0(4, c))
    rho = 1/(1 + np.exp((r[:, None] - Rt[None, :])/a))
    w = rho*r[:, None]**2*wc[None, :]*dr
    n = w.sum()
    m = {"r2": (w*r[:, None]**2).sum()/n}
    for l in LS:
        m[l] = (w*r[:, None]**l*Yl0(l, c)[None, :]).sum()/n
    return m

def beta_eff(m, l):   # standard: beta_l = 4 pi <r^l Y_l0> / (3 R^l)
    return 4*np.pi*m[l]/(3*R**l)

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
    R_step, w = bi.Rst_w_from_WS(R, a)
    print("step+Gauss fit of the WS: R_step %.4f w %.4f" % (R_step, w))
    f = potentials(R, a)
    rng = np.random.default_rng(20261209)
    seeds = bi.generate_seed_rows(8675309, rng.integers(0, 2**32, n), A)
    t0 = time.time()
    base = np.empty((n, A, 3))
    for k, row in enumerate(seeds):
        for i in range(A):
            base[k, i] = bi.place_nucleon(R_step, w, row[i])
    print("placed %d nuclei in %.0f s" % (n, time.time() - t0))
    m0, w0 = moments_xyz(base), moments_ws(0, 0, 0)
    print("spherical: sampled <r2> %.4f, WS %.4f; sampled beta_eff l=2,3,4: %+.4f %+.4f %+.4f (noise level)" % (
        m0["r2"], w0["r2"], beta_eff(m0, 2), beta_eff(m0, 3), beta_eff(m0, 4)))
    SHAPES = [(0, 0, 0.05), (0, 0, 0.10), (0, 0, -0.10), (0, 0, 0.20), (0.06, 0, 0.0), (0.06, 0, 0.05), (0.06, 0.1, 0.05),
              (0.28, 0, 0.0), (0.28, 0, 0.09), (0, 0.1, 0.0)]
    print("%-18s | %s | %s | %s" % ("beta2 beta3 beta4", "sampled - spherical: l=2      l=3      l=4      l=6   d<r2>",
                                    "deformed WS - WS:  l=2      l=3      l=4      l=6   d<r2>", "ratio l=2 l=3 l=4"))
    for b2, b3, b4 in SHAPES:
        nuc = base.copy()
        for k in range(n):
            nuc[k] = bi.deform_nucleus(nuc[k], R, b2, 0.0, b3, b4, *f)
        m, ws = moments_xyz(nuc), moments_ws(b2, b3, b4)
        s = [beta_eff(m, l) - beta_eff(m0, l) for l in LS]; t = [beta_eff(ws, l) - beta_eff(w0, l) for l in LS]
        rat = ["%5.3f" % (s[i]/t[i]) if abs(t[i]) > 5e-3 else "  -  " for i in range(3)]
        print("%5.2f %5.2f %5.2f  | %s %+.4f | %s %+.4f | %s" % (b2, b3, b4, " ".join("%+.4f" % v for v in s), m["r2"] - m0["r2"],
              " ".join("%+.4f" % v for v in t), ws["r2"] - w0["r2"], " ".join(rat)), flush=True)
