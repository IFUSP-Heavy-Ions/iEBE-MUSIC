#!/usr/bin/env python3
"""Fit the per-event hydro box rule of a campaign, one set of coefficients
per design point, from a calibration run.

    fit_box_rules.py --design design.csv --out box_rules.json cal.csv [...]

The driver's "lnmult" rule (codes/hydro_plus_UrQMD_driver.py,
plan_lnmult_half_width) sizes the transverse box of each event as

    need = max(R999 + floor_offset, a + b ln(mult) + n_sigma sigma)
    half-width = need + pad

where mult and R999 are the sum and the 99.9 % radius of the TRENTo profile.
How far the freeze-out surface reaches depends on everything that drives the
expansion (equation of state, viscosity, free-streaming time, T_freeze,
nucleon width), so (a, b, sigma) are fitted per design point.

Calibration: a few events per design point (a dozen spread over the
centrality range is enough) run in a box that is certainly large enough, e.g.
with the "default" entry of an earlier rule or a fixed wide box.  Each row of
the calibration files is one event, with the columns of the driver's
grid_extent_<id>.csv plus the design point:

    design_point  1-based row of the design
    mult, R999_trento, max_abs_x, max_abs_y
                  (or `need` instead of the last two; `R999` of the
                  free-streamed profile is not used)

Rows whose surface reached the box (grid_attempts > 1 is fine: the last
attempt is the one recorded) need no special treatment.

The fit, per design point with at least --min-events events:

    need = max(R999_trento + floor_delta, a + b ln(mult))     least squares
    sigma = max(kappa b, own rms, --sigma-min)

kappa is the rms of residual/b pooled over all points, so that a point whose
dozen events happen to lie on the line does not get a box without margin.
Points without enough events, and points added to the design later, use the
"default" entry: the envelope of all fitted lines, i.e. the widest box any
calibrated point asks for.  A wrong prediction costs time, not events: the
driver reruns an event whose surface reaches the edge in a wider box.

--loo refits each point without each of its events in turn and reports how
many events the rule would have sent to a rerun, and how much wider than
needed the box is on average.

The output is read by MakeDictionaries.py --box-rules, which writes each
design point's own coefficients into its parameter dictionary.  It records
the md5 of the design it was fitted for; MakeDictionaries refuses another.
"""
import argparse
import csv
import hashlib
import json
import math
import sys

import numpy as np
from scipy.optimize import least_squares

RULE = {
    "rule": "lnmult",
    "n_sigma": 2.5,
    "pad": 0.6,
    "floor_quantile": 0.999,
    "floor_offset": 1.5,
    "max_half_width": 28.0,
    "retry_growth": 1.15,
    "max_retries": 3,
}


def read_calibration(paths):
    by_point = {}
    for p in paths:
        with open(p, newline="") as f:
            for r in csv.DictReader(f):
                if r.get("need") not in (None, ""):
                    need = float(r["need"])
                else:
                    need = max(float(r["max_abs_x"]), float(r["max_abs_y"]))
                mult = float(r["mult"])
                if not (mult > 0 and math.isfinite(need) and need > 0):
                    continue
                by_point.setdefault(int(r["design_point"]), []).append(
                    (need, mult, float(r["R999_trento"])))
    return {k: np.array(v) for k, v in by_point.items()}


def hinge(need, mult, floor):
    """Least squares of need = max(floor, a + b ln(mult))."""
    x = np.log(mult)
    best = None
    for b0 in (1.5, 2.5, 4.0, 6.5):
        fit = least_squares(
            lambda p: need - np.maximum(floor, p[0] + p[1]*x),
            [np.max(need - b0*x), b0],
            bounds=([-200, 0.5], [50, 12.0]))
        if best is None or fit.cost < best.cost:
            best = fit
    return best.x


def fit_point(ev, floor_delta):
    """(a, b, residuals of the events on the linear branch)."""
    need, mult, r999 = ev.T
    floor = r999 + floor_delta
    a, b = hinge(need, mult, floor)
    line = a + b*np.log(mult)
    return a, b, (need - np.maximum(floor, line))[line > floor]


def sigma_of(b, res, kappa, sigma_min):
    own = float(np.sqrt(np.mean(res**2))) if res.size else 0.0
    return max(kappa*b, own, sigma_min)


def half_width(entry, mult, r999, rule):
    a, b, sigma = entry
    need = max(a + b*math.log(mult) + rule["n_sigma"]*sigma,
               r999 + rule["floor_offset"])
    return min(need + rule["pad"], rule["max_half_width"])


def pooled_kappa(fits):
    rel = np.concatenate([f[2]/f[1] for f in fits.values()])
    return float(np.sqrt(np.mean(rel**2))) if rel.size else 0.0


def default_entry(fits, kappa, sigma_min, mult_range):
    """The line above every fitted line over the multiplicity range."""
    lm = np.log(np.geomspace(mult_range[0], mult_range[1], 12))
    env = np.max([[f[0] + f[1]*x for x in lm] for f in fits.values()], axis=0)
    b0, a0 = np.polyfit(lm, env, 1)
    a0 += float(np.max(env - (a0 + b0*lm)))
    smax = max(sigma_of(f[1], f[2], kappa, sigma_min) for f in fits.values())
    return [round(float(a0), 3), round(float(b0), 3), round(smax, 3)]


def leave_one_out(cal, fits, rule, floor_delta, sigma_min, min_events):
    """Events that would have hit the edge, and box/need, with each event's
    own point refitted without it (kappa from the other points' full fits)."""
    reruns, ratio, n = 0, [], 0
    for d, ev in cal.items():
        if d not in fits:
            continue
        others = {k: v for k, v in fits.items() if k != d}
        for i in range(len(ev)):
            rest = np.delete(ev, i, axis=0)
            if len(rest) < max(3, min_events - 1):
                continue
            a, b, res = fit_point(rest, floor_delta)
            trial = dict(others)
            trial[d] = (a, b, res)
            kappa = pooled_kappa(trial)
            entry = (a, b, sigma_of(b, res, kappa, sigma_min))
            need, mult, r999 = ev[i]
            half = half_width(entry, mult, r999, rule)
            # the surface must stay `pad` inside the box
            reruns += need + rule["pad"] > half
            ratio.append(half/(need + rule["pad"]))
            n += 1
    return n, reruns, np.array(ratio)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("calibration", nargs="+")
    ap.add_argument("--design", required=True,
                    help="the design the points are rows of (for its md5)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-events", type=int, default=6)
    ap.add_argument("--floor-delta", type=float, default=0.55,
                    help="need - R999_trento of an event whose surface never "
                    "grows (fm); the fit's floor, not the rule's")
    ap.add_argument("--sigma-min", type=float, default=0.35)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="override a rule setting (%s)" %
                    ", ".join(k for k in RULE if k != "rule"))
    ap.add_argument("--loo", action="store_true")
    a = ap.parse_args()

    rule = dict(RULE)
    for item in a.set:
        key, _, val = item.partition("=")
        if key not in RULE or key == "rule":
            sys.exit("--set: unknown setting %r" % key)
        rule[key] = type(RULE[key])(float(val))
    with open(a.design, "rb") as f:
        raw = f.read()
    n_design = max(0, len(raw.strip().splitlines()) - 1)

    cal = read_calibration(a.calibration)
    bad = [d for d in cal if not 1 <= d <= n_design]
    if bad:
        sys.exit("design points outside the design (1..%d): %s" %
                 (n_design, sorted(bad)[:10]))
    fits = {d: fit_point(ev, a.floor_delta) for d, ev in sorted(cal.items())
            if len(ev) >= a.min_events}
    if not fits:
        sys.exit("no design point has %d calibration events" % a.min_events)
    kappa = pooled_kappa(fits)
    by_point = {}
    for d, (pa, pb, res) in fits.items():
        by_point[str(d)] = [round(float(pa), 3), round(float(pb), 3),
                            round(sigma_of(pb, res, kappa, a.sigma_min), 3)]
    mult = np.concatenate([ev[:, 1] for ev in cal.values()])
    out = dict(rule)
    out["default"] = default_entry(fits, kappa, a.sigma_min,
                                   (float(mult.min()), float(mult.max())))
    out["by_point"] = by_point
    out["design_md5"] = hashlib.md5(raw).hexdigest()
    out["fit"] = {"kappa": round(kappa, 4), "floor_delta": a.floor_delta,
                  "sigma_min": a.sigma_min, "min_events": a.min_events,
                  "events": int(sum(len(ev) for ev in cal.values())),
                  "mult_range": [float(mult.min()), float(mult.max())]}
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")

    sig = np.array([v[2] for v in by_point.values()])
    print("%d of %d design points fitted (%d events), sigma/b pooled %.3f, "
          "sigma %.2f-%.2f fm" % (len(fits), n_design, out["fit"]["events"],
                                  kappa, sig.min(), sig.max()))
    print("default (envelope): a %.2f b %.2f sigma %.2f" %
          tuple(out["default"]))
    short = sorted(d for d in cal if d not in fits)
    if short:
        print("fewer than %d events, left to the default: %s%s" %
              (a.min_events, short[:20], " ..." if len(short) > 20 else ""))
    if a.loo:
        n, reruns, ratio = leave_one_out(cal, fits, rule, a.floor_delta,
                                         a.sigma_min, a.min_events)
        print("leave-one-out over %d events: %d would be rerun (%.1f %%); "
              "box/(need + pad) mean %.2f, area ratio mean %.2f" %
              (n, reruns, 100.0*reruns/max(n, 1), ratio.mean(),
               (ratio**2).mean()))
        dflt = np.array([half_width(out["default"], m, r, rule)/(nd + rule["pad"])
                         for ev in cal.values() for nd, m, r in ev])
        print("with the default entry instead: box/(need + pad) mean %.2f, "
              "area ratio mean %.2f" % (dflt.mean(), (dflt**2).mean()))


if __name__ == "__main__":
    main()
