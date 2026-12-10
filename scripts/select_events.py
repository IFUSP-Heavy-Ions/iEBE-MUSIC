#!/usr/bin/env python3
"""Phase 1, second step: from the drawn events to the list that gets simulated.

Reads the tables written by scripts/draw_events.py for one design point,
calibrates the estimator-to-centrality map on them, applies the campaign's
event selection (codes/event_selection.py) and writes

    <out>.csv   the accepted events, one per line, in event-id order:
                event_id, weight, p_acc, centrality, estimator, u.  This is
                the list the full chain runs from (IEBE_EVENT_LIST).
                With --order rank the lines are sorted by rank = u/p_acc
                (a further column) instead: see below
    <out>.npz   the same plus u and b, and the calibration table
    <out>.json  what is needed to interpret them: the selection, the master
                seed, how many events were drawn and how many collided, the
                accepted count and the effective sample size per bin

Those files replace the full minimum-bias record, which is not kept: it
regenerates from the event ids.

    python3 scripts/select_events.py --draws 'draws_dp0001_*.npz' \\
        --selection campaigns/<name>/event_selection.json --out selection_dp0001

--order rank is for a campaign that runs in stages.  For an accepted event
u/p_acc is uniform in [0, 1) whatever its centrality, so the list sorted by it
is in random order and its first n lines are what the same draws give when
every acceptance is scaled by rank_n (the rank of line n): an unbiased sample
with the same weights, up to that common factor.  Run positions [0, n) of the
list first and [n, m) later (the generator's -event_start_id), and merge with
merge_qn.py --first.

The selection file is the `event_selection` dictionary described in
codes/event_selection.py, without the calibration (it is computed here), e.g.
    {"mode": "bins", "centrality_bins": [0, 0.2, 1, 2, 5, 10, 20, 40, 70]}

One list for a whole campaign (--shared, implied by more than one --draws).
When the initial state varies between design points, drawing minimum-bias
events at every point costs as much as the pilot's whole phase 1 per point.
The weights 1/p_acc are unbiased at *any* design point as long as p_acc is a
function of the event id alone, so one list can serve all of them:

    python3 scripts/select_events.py --shared \
        --draws 'ref1/draws_*.npz' --coverage 0.746 \
        --draws 'ref2/draws_*.npz' --coverage 0.751 \
        --selection event_selection.json --out selection_shared \
        --check-draws 'other/draws_*.npz' --check-coverage 0.74

Each --draws is the same event ids drawn at one reference parameter set (a
few sets spread over the initial-state prior, e.g. the first rows of a
maximin-ordered design).  An event's centrality is computed at each, and its
acceptance is the selection's at the *smallest* of them: the event is kept if
it is wanted at any reference.  What this costs at a design point is
efficiency, never correctness: an event that is more central there than at
every reference carries a larger weight than its neighbours.  --check-draws
measures that on the same ids drawn at a parameter set that is not a
reference: the effective number of events per centrality class relative to a
selection made for that set itself.  For Pb-Pb with the pilot's curve, four
references keep it above 0.9 down to 0.001 % at 9 % more events.  It rests on
events being common between parameter sets, which for TRENTo needs
trento_dict['fluctuation-quantile'] when the fluctuation parameter varies.

A shared list differs from a design point's own list in three ways:
  * it keeps accepted events that collide at no reference (they may elsewhere);
  * the columns centrality and estimator are absent, since they are not the
    design point's: `centrality_ref` is the smallest centrality over the
    references, and the driver's comparison of each event's multiplicity with
    the one it was selected on is off;
  * centrality at a design point comes from the weighted simulated sample:
    the events above an event in multiplicity carry
        c = 100 (pi b_max^2 / sigma_inel) sum(weights) / n_drawn
    percent, with b_max and sigma_inel of that design point
    (scripts/cross_section; pi b_max^2/sigma_inel = frac_below_bmax /
    p_hit_below_bmax) and n_drawn from <out>.json.
"""

import argparse
import csv
import glob
import hashlib
import json
import os
import sys

import numpy as np

sys.path.insert(
    0,
    os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                 "codes"))
import event_selection as es  # noqa: E402


def sha256(name):
    h = hashlib.sha256()
    with open(name, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def resolve_coverage(xsec_table, given, dp, ids, est, b, b_max):
    """Fraction of the inelastic cross section inside b_max, and where from.

    Centrality is a fraction of the *whole* inelastic cross section, but the
    draws only reach b_max.  If collisions still happen at b_max the sample
    misses the most peripheral ones, and a selection that ignores that puts
    every percentile too high by 1/coverage.  The draws cannot measure what
    lies beyond b_max, so the number has to come from outside; what they can
    do is show that it is needed.
    """
    n = len(ids)
    hit = est > 0
    # b^2 is uniform up to b_max^2, so the outer shell b > x b_max holds
    # n (1 - x^2) draws; b is recorded for the ones that collided
    x = 0.95
    p_edge = float(np.sum(hit & (b > x * b_max)) / (n * (1 - x * x)))
    if xsec_table:
        if given is not None:
            sys.exit("give --coverage or --xsec-table, not both")
        if dp is None:
            sys.exit("--xsec-table needs --dp")
        row = None
        with open(xsec_table, newline="") as fh:
            for r in csv.DictReader(fh):
                if int(r["dp"]) == dp:
                    row = r
                    break
        if row is None:
            sys.exit("design point {} is not in {}".format(dp, xsec_table))
        if abs(float(row["b_max"]) - b_max) > 1e-6 * b_max:
            sys.exit("b_max of the draws ({}) is not the table's ({})".format(
                b_max, row["b_max"]))
        coverage = float(row["frac_below_bmax"])
        source = "frac_below_bmax of {} (sha256 {}), dp {}".format(
            os.path.basename(xsec_table), sha256(xsec_table), dp)
        # the table also predicts how many draws collide; a disagreement means
        # the table belongs to other nuclei or another cross section
        if "p_hit_below_bmax" in row:
            p_tab = float(row["p_hit_below_bmax"])
            p_obs = float(np.mean(hit))
            err = np.sqrt(max(p_tab * (1 - p_tab), 1e-12) / n)
            if abs(p_obs - p_tab) > 5 * err + 1e-3:
                sys.exit("collided fraction of the draws {:.4f} disagrees "
                         "with the table's {:.4f}".format(p_obs, p_tab))
    elif given is not None:
        coverage = given
        source = "given on the command line"
    else:
        if p_edge > 0.01:
            sys.exit(
                "b_max cuts into the collision range: {:.0f}% of the draws "
                "with b > {} b_max still collide.  The coverage (fraction of "
                "the inelastic cross section inside b_max) is needed: "
                "--xsec-table/--dp from scripts/cross_section, or --coverage."
                .format(100 * p_edge, x))
        coverage = 1.0
        source = ("assumed 1: {:.2g} of the draws with b > {} b_max collide"
                  .format(p_edge, x))
    if not 0.0 < coverage <= 1.0:
        sys.exit("coverage must be in (0, 1]")
    return coverage, source


def load_draws(pattern, estimator):
    """The draw tables of one parameter set, in event-id order."""
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit("no draw tables match " + pattern)
    tabs = [np.load(f) for f in files]
    ids = np.concatenate([t["event_id"] for t in tabs])
    if len(np.unique(ids)) != len(ids):
        sys.exit("the draw tables overlap in event id: " + pattern)
    order = np.argsort(ids)
    seeds = {int(t["master_seed"]) for t in tabs}
    b_maxes = {float(t["b_max"]) for t in tabs}
    if len(seeds) != 1 or len(b_maxes) != 1:
        sys.exit("the draw tables disagree on master_seed or b_max: "
                 + pattern)
    return {
        "pattern": pattern,
        "ids": ids[order],
        "est": np.concatenate([t[estimator] for t in tabs])[order],
        "b": np.concatenate([t["b"] for t in tabs])[order],
        "master_seed": seeds.pop(),
        "b_max": b_maxes.pop(),
    }


def nth(values, k, what, n):
    """Entry k of an option given once per --draws (or not at all)."""
    if not values:
        return None
    if len(values) != n:
        sys.exit("{} must be given once per draws option ({}), or not at "
                 "all".format(what, n))
    return values[k]


def class_efficiency(cent_own, p_own, p_used, edges):
    """Expected effective size of each centrality class of a parameter set
    when events are accepted with p_used, relative to its own selection
    p_own: sum(1/p_own)/sum(1/p_used) over the drawn events of the class.
    None for a class without events."""
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (cent_own >= lo) & (cent_own < hi)
        out.append(float(np.sum(1.0 / p_own[m]) / np.sum(1.0 / p_used[m]))
                   if m.any() else None)
    return out


def write_shared(args, refs, config):
    """One list for every design point: acceptance at the smallest centrality
    an event has over the reference parameter sets."""
    if config.get("mode", "none") == "none":
        sys.exit("a shared list needs a selection (mode is none)")
    if args.estimator != "mult":
        # a design point's centrality comes from its own value of the
        # estimator, and events_drawn records only mult
        sys.exit("a shared list needs --estimator mult")
    ids, master_seed = refs[0]["ids"], refs[0]["master_seed"]
    for r in refs:
        r["table"] = es.calibrate(r["est"], coverage=r["coverage"])
        r["cent"] = es.centrality(r["est"], r["table"])
        r["p_own"] = es.acceptance(r["cent"], config)
    cent = np.min([r["cent"] for r in refs], axis=0)
    p = es.acceptance(cent, config)
    if np.any(p <= 0.0):
        sys.exit("the selection has zero acceptance somewhere: a shared list "
                 "must represent every event (no cut)")
    u = np.array([es.uniform(master_seed, g) for g in ids])
    accepted = u < p
    weight = 1.0 / p[accepted]
    # b/b_max is the same at every parameter set; b is recorded for the
    # events that collided
    with np.errstate(invalid="ignore"):
        x = np.array([r["b"] / r["b_max"] for r in refs])
    first = np.argmax(~np.isnan(x), axis=0)
    b_over_bmax = x[first, np.arange(len(ids))]
    cols = {
        "event_id": ids[accepted],
        "weight": weight,
        "p_acc": p[accepted],
        "u": u[accepted],
        "centrality_ref": cent[accepted],
    }
    if args.order == "rank":
        cols["rank"] = cols["u"] / cols["p_acc"]
    extra = {
        "b_over_bmax": b_over_bmax[accepted],
        "centrality_refs": np.array([r["cent"][accepted] for r in refs]).T,
        "estimator_refs": np.array([r["est"][accepted] for r in refs]).T,
    }
    if args.order == "rank":
        by_rank = np.lexsort((cols["event_id"], cols["rank"]))
        cols = {k: v[by_rank] for k, v in cols.items()}
        extra = {k: v[by_rank] for k, v in extra.items()}
    np.savez_compressed(args.out + ".npz", **cols, **extra,
                        n_drawn=len(ids),
                        coverage_refs=np.array([r["coverage"] for r in refs]),
                        b_max_refs=np.array([r["b_max"] for r in refs]))

    names = ["event_id", "weight", "p_acc", "centrality_ref", "u"]
    fmt = "{:d},{:.10g},{:.10g},{:.6f},{:.10f}"
    if args.order == "rank":
        names.append("rank")
        fmt += ",{:.10f}"
    with open(args.out + ".csv", "w") as fh:
        fh.write(",".join(names) + "\n")
        for row in zip(*(cols[k] for k in names)):
            fh.write(fmt.format(*row) + "\n")

    edges = [float(v) for v in args.report_bins.split(",")]
    checks = []
    for k, pattern in enumerate(args.check_draws):
        c = load_draws(pattern, args.estimator)
        if not np.array_equal(c["ids"], ids) or c["master_seed"] != master_seed:
            sys.exit("{} was not drawn on the event ids of the reference "
                     "sets".format(pattern))
        c["coverage"], c["coverage_source"] = resolve_coverage(
            args.xsec_table,
            nth(args.check_coverage, k, "--check-coverage",
                len(args.check_draws)),
            nth(args.check_dp, k, "--check-dp", len(args.check_draws)), ids,
            c["est"], c["b"], c["b_max"])
        c["cent"] = es.centrality(
            c["est"], es.calibrate(c["est"], coverage=c["coverage"]))
        c["p_own"] = es.acceptance(c["cent"], config)
        checks.append(c)

    def describe(r):
        return {
            "draws": r["pattern"],
            "b_max": r["b_max"],
            "coverage": r["coverage"],
            "coverage_source": r["coverage_source"],
            "n_collided": int(np.sum(r["est"] > 0)),
            "own_list": float(np.sum(r["p_own"][r["est"] > 0])),
            "efficiency": class_efficiency(r["cent"], r["p_own"], p, edges),
        }

    summary = {
        "format_version": 1,
        "shared": True,
        "selection": config,
        "references": [describe(r) for r in refs],
        "checks": [describe(c) for c in checks],
        "report_bins": edges,
        "acceptance": "the selection's at the smallest centrality the event "
                      "has over the references (centrality_ref)",
        "uniform": "numpy Philox(key=master_seed, counter=[event_id, "
                   "0x53454C45, 0, 0]).random(); accepted if u < p_acc",
        "weight": "1/p_acc, not normalised and the same at every design "
                  "point: the sum of weights estimates the number of drawn "
                  "events (n_drawn), collided or not",
        "centrality": "at a design point, the events above an event in "
                      "multiplicity carry 100 (pi b_max^2/sigma_inel) "
                      "sum(weights)/n_drawn percent, with b_max and "
                      "sigma_inel of that design point",
        "efficiency": "expected effective size of a centrality class "
                      "(report_bins, at that parameter set) relative to a "
                      "selection made for that set itself; own_list is the "
                      "expected length of that selection's list",
        "order": args.order,
        "estimator": args.estimator,
        "master_seed": master_seed,
        "event_ids": [int(ids[0]), int(ids[-1])],
        "n_drawn": int(len(ids)),
        "n_accepted": int(accepted.sum()),
        "n_accepted_no_collision": int(
            np.sum(accepted & np.all([r["est"] <= 0 for r in refs], axis=0))),
        "effective_size": es.effective_size(weight),
        "sum_of_weights": float(weight.sum()),
    }
    with open(args.out + ".json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print("{}: shared list from {} reference set{}: drew {}, accepted {} "
          "({:.2f}%)".format(args.out, len(refs), "" if len(refs) == 1 else "s",
                             len(ids), summary["n_accepted"],
                             100.0 * summary["n_accepted"] / len(ids)))
    print("effective size per class relative to a selection made for the "
          "parameter set itself\n  classes [%]: " +
          "  ".join("{:g}-{:g}".format(lo, hi)
                    for lo, hi in zip(edges[:-1], edges[1:])))
    for kind, group in (("reference", summary["references"]),
                        ("check", summary["checks"])):
        for d in group:
            print("  {:9s} {}: own list {:.0f}\n    ".format(
                kind, d["draws"], d["own_list"]) + "  ".join(
                    "  -  " if e is None else "{:5.2f}".format(e)
                    for e in d["efficiency"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument(
        "--draws", required=True, action="append",
        help="glob of draw tables.  Repeat, once per reference parameter "
        "set, for a list shared by a campaign (see --shared)")
    ap.add_argument(
        "--shared", action="store_true",
        help="write a list for every design point of a campaign instead of "
        "the list of the parameter set the draws were made at.  Implied by "
        "more than one --draws")
    ap.add_argument("--selection", required=True, help="selection JSON file")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--estimator", default="mult", choices=["mult", "entropy"])
    ap.add_argument(
        "--coverage",
        type=float, action="append",
        help="(once per --draws) fraction of the inelastic cross section inside b_max.  Needed "
        "whenever b_max cuts into the range where nuclei still collide; "
        "centralities are wrong by 1/coverage without it.  Give it here, or "
        "let --xsec-table supply it")
    ap.add_argument(
        "--xsec-table",
        help="summary_<campaign>.csv of scripts/cross_section: the coverage "
        "is read from its frac_below_bmax column, row --dp")
    ap.add_argument("--dp", type=int, action="append",
                    help="(once per --draws) design point, for --xsec-table")
    ap.add_argument(
        "--check-draws", action="append", default=[],
        help="glob of draw tables of the same event ids at a parameter set "
        "that is not a reference: reports what the list costs there")
    ap.add_argument("--check-coverage", type=float, action="append",
                    help="(once per --check-draws) its coverage")
    ap.add_argument("--check-dp", type=int, action="append",
                    help="(once per --check-draws) its row of --xsec-table")
    ap.add_argument(
        "--report-bins", default="0,0.001,0.01,0.1,1,5,10,20,40,60",
        help="centrality classes (percent) of the efficiency report of a "
        "shared list")
    ap.add_argument(
        "--calibration",
        help="take the estimator-to-centrality table from this earlier "
        "<out>.npz instead of computing it from --draws.  A frozen table "
        "keeps earlier decisions unchanged when more events are drawn later "
        "(an augmentation batch), and lets design points share one table")
    ap.add_argument(
        "--order", default="event_id", choices=["event_id", "rank"],
        help="order of the list: by event id, or by rank = u/p_acc, which "
        "makes every prefix of the list an unbiased sample (staged runs)")
    args = ap.parse_args()

    refs = [load_draws(pattern, args.estimator) for pattern in args.draws]
    shared = args.shared or len(refs) > 1
    if shared and args.calibration:
        sys.exit("--calibration is for one parameter set's own list")
    ids, est, b = refs[0]["ids"], refs[0]["est"], refs[0]["b"]
    master_seed, b_max = refs[0]["master_seed"], refs[0]["b_max"]
    for r in refs[1:]:
        if not np.array_equal(r["ids"], ids):
            sys.exit("the reference sets were not drawn on the same event "
                     "ids: {} and {}".format(refs[0]["pattern"], r["pattern"]))
        if r["master_seed"] != master_seed:
            sys.exit("the reference sets disagree on master_seed")

    with open(args.selection) as fh:
        config = json.load(fh)
    for k, r in enumerate(refs):
        r["coverage"], r["coverage_source"] = resolve_coverage(
            args.xsec_table, nth(args.coverage, k, "--coverage", len(refs)),
            nth(args.dp, k, "--dp", len(refs)), ids, r["est"], r["b"],
            r["b_max"])
    if shared:
        write_shared(args, refs, config)
        return
    coverage, coverage_source = refs[0]["coverage"], refs[0]["coverage_source"]
    if args.calibration:
        ref = np.load(args.calibration)
        table = {"percent": ref["calibration_percent"].tolist(),
                 "estimator": ref["calibration_estimator"].tolist()}
        calibration = {
            "file": os.path.basename(args.calibration),
            "sha256": sha256(args.calibration),
            "n_drawn": int(ref["n_drawn"]) if "n_drawn" in ref else None,
            "coverage": float(ref["coverage"]) if "coverage" in ref else None,
        }
        # A table built on another coverage puts the percentiles on another
        # scale: the same mistake as a wrong --coverage.
        if calibration["coverage"] is None:
            sys.exit("{} does not record the coverage it was built with; "
                     "redo that selection first".format(args.calibration))
        if abs(calibration["coverage"] - coverage) > 1e-9:
            sys.exit("the calibration table assumes coverage {}, this "
                     "selection {}".format(calibration["coverage"], coverage))
        calibration_source = "external"
    else:
        table = es.calibrate(est, coverage=coverage)
        calibration = {"n_drawn": int(len(ids)), "coverage": coverage}
        calibration_source = "own"
    config = dict(config, calibration=table)
    cent = es.centrality(est, table)
    p = es.acceptance(cent, config)
    if config.get("mode", "none") == "none":
        u = np.full(len(ids), np.nan)
        accepted = np.ones(len(ids), dtype=bool)
    else:
        u = np.array([es.uniform(master_seed, g) for g in ids])
        accepted = u < p
    # an event that does not collide has nothing to simulate
    accepted &= est > 0
    weight = 1.0 / p[accepted]
    cols = {
        "event_id": ids[accepted],
        "weight": weight,
        "p_acc": p[accepted],
        "u": u[accepted],
        "centrality": cent[accepted],
        "estimator": est[accepted],
        "b": b[accepted],
    }
    if args.order == "rank":
        if config.get("mode", "none") == "none":
            sys.exit("--order rank needs a selection (mode is none)")
        cols["rank"] = cols["u"] / cols["p_acc"]
        # ties (none in practice) broken by event id
        by_rank = np.lexsort((cols["event_id"], cols["rank"]))
        cols = {k: v[by_rank] for k, v in cols.items()}

    np.savez_compressed(args.out + ".npz",
                        **cols,
                        n_drawn=len(ids),
                        coverage=coverage,
                        calibration_percent=np.array(table["percent"]),
                        calibration_estimator=np.array(table["estimator"]))

    # The list the full chain runs from (IEBE_EVENT_LIST): one line per
    # accepted event, in event-id order.  A job owns a range of its lines.
    # With --order rank the lines are in rank order and carry the rank.
    names = ["event_id", "weight", "p_acc", "centrality", "estimator", "u"]
    fmt = "{:d},{:.10g},{:.10g},{:.6f},{:.10e},{:.10f}"
    if args.order == "rank":
        names.append("rank")
        fmt += ",{:.10f}"
    with open(args.out + ".csv", "w") as fh:
        fh.write(",".join(names) + "\n")
        for row in zip(*(cols[k] for k in names)):
            fh.write(fmt.format(*row) + "\n")

    # Percent of the inelastic cross section, like every centrality here; the
    # drawn sample itself ends at 100 * coverage.
    covered = es.covered_range(config)
    covered[1] = min(covered[1], 100.0 * coverage)
    summary = {
        "format_version": 1,
        "selection": {k: v
                      for k, v in config.items() if k != "calibration"},
        # where events can be accepted at all; [0, 100] unless there is a cut
        "covered_centrality": covered,
        # the estimator-to-centrality table: "own" (computed from these
        # draws) or "external" (a frozen table from an earlier selection)
        "calibration_source": calibration_source,
        "calibration": calibration,
        "coverage_source": coverage_source,
        # the same number for the same event id at every design point
        "uniform": "numpy Philox(key=master_seed, counter=[event_id, "
                   "0x53454C45, 0, 0]).random(); accepted if u < p_acc",
        "weight": "1/p_acc, not normalised: the sum of weights estimates the "
                  "number of collided events in the covered range",
        "order": args.order,
        "estimator": args.estimator,
        "coverage": coverage,
        "master_seed": master_seed,
        "b_max": b_max,
        "event_ids": [int(ids[0]), int(ids[-1])],
        "n_drawn": int(len(ids)),
        "n_collided": int(np.sum(est > 0)),
        "n_no_collision": int(np.sum(est <= 0)),
        "n_accepted": int(accepted.sum()),
        "effective_size": es.effective_size(weight),
        "sum_of_weights": float(weight.sum()),
    }
    edges = config.get("centrality_bins")
    if edges:
        c_acc = cent[accepted]
        rows = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (c_acc >= lo) & (c_acc < hi)
            rows.append({
                "bin": [lo, hi],
                "accepted": int(m.sum()),
                "drawn": int(np.sum((cent >= lo) & (cent < hi) & (est > 0))),
                "effective_size": es.effective_size(weight[m]),
                "p_acc": float(weight[m].size and 1.0 / weight[m].mean())
            })
        summary["bins"] = rows
        m = (c_acc >= edges[-1]) | (c_acc < edges[0])
        summary["outside_bins"] = {
            "accepted": int(m.sum()),
            "drawn": int(np.sum(((cent >= edges[-1]) | (cent < edges[0]))
                                & (est > 0))),
            "p_acc": float(weight[m].size and 1.0 / weight[m].mean())
        }
    with open(args.out + ".json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print("{}: drew {}, collided {}, accepted {} ({:.2f}%), effective size {:.0f}"
          .format(args.out, summary["n_drawn"], summary["n_collided"],
                  summary["n_accepted"],
                  100.0 * summary["n_accepted"] / summary["n_drawn"],
                  summary["effective_size"]))
    for r in summary.get("bins", []):
        print("  {:>5g}-{:<5g}%  accepted {:6d} of {:7d} drawn   p = {:.4f}".
              format(r["bin"][0], r["bin"][1], r["accepted"], r["drawn"],
                     r["p_acc"]))
    if "outside_bins" in summary:
        r = summary["outside_bins"]
        print("  outside the bins  accepted {:6d} of {:7d} drawn   p = {:.4f}".
              format(r["accepted"], r["drawn"], r["p_acc"]))


if __name__ == "__main__":
    main()
