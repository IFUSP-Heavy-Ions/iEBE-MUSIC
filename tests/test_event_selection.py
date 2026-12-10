#!/usr/bin/env python3
"""Checks of codes/event_selection.py.  Run: python3 tests/test_event_selection.py"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "codes"))
import event_selection as es

SEED = 8675309
rng = np.random.default_rng(7)

# a toy minimum-bias sample: estimator falls with impact parameter, with noise
n = 400000
b = np.sqrt(rng.random(n))                       # b/b_max, flat in area
est = np.clip(1000 * (1 - b**1.5) * rng.gamma(20, 1 / 20, n), 0, None)
est[b > 0.97] = 0.0                              # some never collide
obs = np.sqrt(est) + rng.normal(0, 1, n)         # an "observable"
ids = np.arange(n)

# 1. the default accepts everything with weight 1 and draws nothing
d = es.decide(5, 123.0, {}, SEED)
assert d["accepted"] and d["weight"] == 1.0 and d["p_acc"] == 1.0

# 2. the decision is a pure function of (seed, event id)
assert es.uniform(SEED, 42) == es.uniform(SEED, 42) != es.uniform(SEED, 43)
u = np.array([es.uniform(SEED, i) for i in range(20000)])
assert abs(u.mean() - 0.5) < 0.01 and abs(np.mean(u < 0.1) - 0.1) < 0.01

# 3. calibration: percentiles of the calibration sample are flat in [0, 100]
table = es.calibrate(est)
c = es.centrality(est, table)
coll = est > 0
assert abs(np.mean(c[coll] < 1.0) - 0.01) < 5e-4 and abs(np.mean(c[coll] < 50) - 0.5) < 2e-3
assert np.all(c[~coll] == 100.0)
# 3b. ... also at the very top, where the estimator is a thin tail (2001 even
# knots alone put 0 of the ~38 events of 0-0.01% there)
for top in (0.001, 0.01, 0.1):
    want = top / 100 * coll.sum()
    assert abs(np.sum(c[coll] < top) - want) <= 2 + 0.01 * want, (top, np.sum(c[coll] < top), want)

# 4. "bins" gives about equal accepted counts per bin, and unbiased averages
cfg = {"mode": "bins", "centrality_bins": [0, 0.2, 1, 2, 5, 10, 20, 40, 70],
       "min_acceptance": 0.0, "outside": 0.0, "calibration": table}
p = es.acceptance(c, cfg)
uu = np.array([es.uniform(SEED, i) for i in ids])
acc = uu < p
w = np.where(acc, 1 / np.maximum(p, 1e-300), 0.0)
edges = np.array(cfg["centrality_bins"])
counts = np.histogram(c[acc], edges)[0]
print("accepted per bin:", counts.tolist(), " of", n, "drawn ->", acc.sum(), "simulated (%.1f%%)" % (100 * acc.mean()))
assert counts.max() / counts.min() < 1.25
for lo, hi in zip(edges[:-1], edges[1:]):
    full = (c >= lo) & (c < hi)
    truth = obs[full].mean()
    est_w = np.sum(w[full] * obs[full]) / np.sum(w[full])
    err = obs[full & acc].std() / np.sqrt(max(1, (full & acc).sum()))
    assert abs(est_w - truth) < 5 * err, (lo, hi, est_w, truth, err)
# the weighted count reproduces the number of events in every bin
assert np.allclose(np.histogram(c[acc], edges, weights=w[acc])[0], np.histogram(c, edges)[0], rtol=0.05)

# 4b. beyond the last edge: the last bin's acceptance unless a cut is asked for
cfg_floor = {k: v for k, v in cfg.items() if k != "outside"}
assert np.allclose(es.acceptance([69.0, 71.0, 99.0], cfg_floor), 0.2 / 30)
assert np.all(es.acceptance([71.0, 99.0], cfg) == 0.0)
assert es.covered_range(cfg) == [0.0, 70.0]
assert es.covered_range(cfg_floor) == [0.0, 100.0]
assert es.covered_range({"mode": "none"}) == [0.0, 100.0]
# with every region represented the weights add up to the collided events
pf = es.acceptance(c, cfg_floor)
tot = np.sum(1 / pf[(uu < pf) & coll])
assert abs(tot / coll.sum() - 1) < 0.03, tot / coll.sum()

# 5. an explicit curve, and two design points sharing the draw
cfg2 = {"mode": "curve", "curve": [[0, 1.0], [1, 1.0], [10, 0.05], [100, 0.05]], "calibration": table}
pA = es.acceptance(c, cfg2)
est_B = est * 1.3 * rng.gamma(200, 1 / 200, n)   # another design point: rescaled, slightly reshuffled
tabB = es.calibrate(est_B)
pB = es.acceptance(es.centrality(est_B, tabB), cfg2)
accA, accB = uu < pA, uu < pB
both = np.mean(accA & accB) / np.mean(accA | accB)
print("two design points, common draw: overlap of accepted sets %.3f (independent draws would give %.3f)"
      % (both, np.mean(pA * pB) / np.mean(pA + pB - pA * pB)))
assert both > 0.85

# 6. coverage: a sample cut in impact parameter does not reach 100%
t60 = es.calibrate(est[b < 0.6], coverage=0.6)
assert abs(max(t60["percent"]) - 60.0) < 1e-9

# 7. staged runs (select_events.py --order rank): the accepted events sorted by
# rank = u/p_acc; a prefix is the selection with every acceptance scaled by its
# last rank, in random order, and gives the same weighted averages
rank = uu[accA] / pA[accA]
by_rank = np.argsort(rank)
ids_A, wA, obs_A, c_A = ids[accA][by_rank], 1 / pA[accA][by_rank], obs[accA][by_rank], c[accA][by_rank]
m = len(ids_A) // 4
r_m = np.sort(rank)[m]                           # rank of the first line left out
assert set(ids_A[:m]) == set(ids[uu < r_m * pA])
assert abs(r_m - 0.25) < 0.01
assert abs(np.corrcoef(np.arange(len(c_A)), c_A)[0, 1]) < 0.02     # order unrelated to centrality
full = np.sum(wA * obs_A) / np.sum(wA)
part = np.sum(wA[:m] * obs_A[:m]) / np.sum(wA[:m])
assert abs(part / full - 1) < 0.01, (part, full)
assert abs(np.sum(wA[:m]) / r_m / n - 1) < 0.03, np.sum(wA[:m]) / r_m / n   # sum of weights / rank = drawn events

# 8. one list for a campaign (select_events.py --shared): acceptance at the
# smallest centrality an event has over a few reference parameter sets.  The
# weights are unbiased at a parameter set that is not a reference, and at a
# reference no event weighs more than in that set's own selection
import json, subprocess, tempfile
def other_set(scale, k, seed):                   # same events, estimator rescaled and reshuffled
    e = est * scale * np.random.default_rng(seed).gamma(k, 1 / k, n)
    return e, es.centrality(e, es.calibrate(e))
(est_1, c_1), (est_2, c_2), (est_3, c_3) = other_set(0.8, 150, 11), other_set(1.2, 150, 12), other_set(1.0, 150, 13)
curve = {"mode": "curve", "curve": [[0, 1.0], [0.05, 1.0], [1, 0.2], [10, 0.02], [100, 0.02]]}
p_sh = es.acceptance(np.minimum(c_1, c_2), curve)
assert np.all(p_sh >= es.acceptance(c_1, curve)) and np.all(p_sh >= es.acceptance(c_2, curve))
acc_sh = uu < p_sh
obs_3 = np.sqrt(est_3) + rng.normal(0, 1, n)
for lo, hi in ((0, 0.05), (0.05, 0.5), (0.5, 2), (2, 10), (10, 50)):
    full = (c_3 >= lo) & (c_3 < hi)
    sel = full & acc_sh
    wsel = 1 / p_sh[sel]
    assert abs(wsel.sum() / full.sum() - 1) < 5 / np.sqrt(es.effective_size(wsel)), (lo, hi, wsel.sum() / full.sum())
    err = obs_3[sel].std() / np.sqrt(es.effective_size(wsel))
    assert abs(np.sum(wsel * obs_3[sel]) / wsel.sum() - obs_3[full].mean()) < 5 * err, (lo, hi)
# ... and the script: same list whatever the order of the references, no
# centrality or estimator column, events that collide nowhere are kept
script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "select_events.py")
with tempfile.TemporaryDirectory() as tmp:
    m = 60000
    for name, e in (("r1", est_1), ("r2", est_2), ("r3", est_3)):
        np.savez(os.path.join(tmp, name + ".npz"), event_id=ids[:m], b=np.where(e[:m] > 0, b[:m], np.nan), mult=e[:m],
                 entropy=e[:m], b_max=1.0, master_seed=SEED)
    with open(os.path.join(tmp, "sel.json"), "w") as fh:
        json.dump(curve, fh)
    def run(out, *names):
        cmd = [sys.executable, script, "--selection", os.path.join(tmp, "sel.json"), "--out", os.path.join(tmp, out)]
        for nm in names:
            cmd += ["--draws", os.path.join(tmp, nm + ".npz"), "--coverage", "1"]
        subprocess.run(cmd + ["--check-draws", os.path.join(tmp, "r3.npz"), "--check-coverage", "1"], check=True,
                       stdout=subprocess.DEVNULL)
        with open(os.path.join(tmp, out + ".csv")) as fh:
            return fh.read(), json.load(open(os.path.join(tmp, out + ".json"))), np.load(os.path.join(tmp, out + ".npz"))
    text_a, info, tab = run("a", "r1", "r2")
    text_b, _, _ = run("b", "r2", "r1")
    assert text_a == text_b
    assert text_a.splitlines()[0] == "event_id,weight,p_acc,centrality_ref,u"
    assert info["shared"] and info["n_drawn"] == m and len(info["references"]) == 2 and len(info["checks"]) == 1
    cm = np.minimum(es.centrality(est_1[:m], es.calibrate(est_1[:m])), es.centrality(est_2[:m], es.calibrate(est_2[:m])))
    want = uu[:m] < es.acceptance(cm, curve)
    assert np.array_equal(tab["event_id"], ids[:m][want]) and np.allclose(tab["centrality_ref"], cm[want])
    assert info["n_accepted_no_collision"] == np.sum(want & (est_1[:m] <= 0) & (est_2[:m] <= 0)) > 0
    assert all(e is None or e >= 1 - 1e-9 for r in info["references"] for e in r["efficiency"])
    assert min(e for e in info["checks"][0]["efficiency"] if e is not None) > 0.5
    # one reference without --shared is that set's own list, as before
    subprocess.run([sys.executable, script, "--selection", os.path.join(tmp, "sel.json"), "--out", os.path.join(tmp, "own"),
                    "--draws", os.path.join(tmp, "r1.npz"), "--coverage", "1"], check=True, stdout=subprocess.DEVNULL)
    own = open(os.path.join(tmp, "own.csv")).read().splitlines()[0]
    assert own == "event_id,weight,p_acc,centrality,estimator,u"
print("shared list: %d events from two references, efficiency at a third set %s"
      % (info["n_accepted"], " ".join("%.2f" % e for e in info["checks"][0]["efficiency"] if e is not None)))

print("effective size of the accepted sample: %.0f of %d" % (es.effective_size(w[acc]), acc.sum()))
print("all checks passed")
