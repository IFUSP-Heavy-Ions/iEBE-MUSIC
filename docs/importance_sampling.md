# Importance sampling of events

Hydrodynamics is the expensive stage, and a minimum-bias sample spends nearly
all of it far from the narrow centrality classes one wants to measure (a 0–0.2 %
class gets one event in 500). With importance sampling the chain simulates a
chosen subset of the events and records, per event, the weight that makes
averages over the subset unbiased.

It is off by default: with no selection configured every event is simulated
with weight 1, as in every campaign before this existed.

## The idea

Each event is accepted for simulation with a probability `P` that depends on
its centrality, estimated from the TRENTo initial condition alone, and carries
the weight `w = 1/P`:

    <O> = sum_i w_i O_i / sum_i w_i          over the simulated events

`P` only has to be positive and recorded, so a poor centrality estimate costs
efficiency, never correctness.

The random number that decides event `g` depends only on `(master_seed, g)`.
Every design point therefore makes the same draw for the same event, and the
accepted sets of two design points differ only where their acceptance
probabilities differ. That keeps the common-random-number pairing between
design points that the emulator relies on.

## Two phases

The decision is made **once**, before any hydrodynamics, and never again on a
worker: two machines do not agree on the initial multiplicity to the last bit
(up to 4e-7 relative between a local host and OSG workers), so an event next to
a class edge could be kept on one machine and dropped on another.

**Phase 1 — draw and select** (sampler + TRENTo only, about 13 ms per event for
A = 96, i.e. 3.5 CPU-hours per million events and design point):

```bash
# inside the image; any number of these in parallel, on disjoint id blocks
python3 scripts/draw_events.py --param <dictionary of design point N> \
    --first-id 0 --n 200000 --out draws_dp0001_0.npz

# then, per design point
python3 scripts/select_events.py --draws 'draws_dp0001_*.npz' \
    --selection campaigns/<name>/event_selection.json --out selection_dp0001
```

`draw_events.py` runs the events in batches (one sampler call and one TRENTo
call per thousand events). With a nucleus pool (`control_dict['nucleus_pool_size']`,
docs/chain.md, event identity) draw by slots instead, `--pool-slots R0 W
--pool-q Q`: each slot is sampled once and used by Q events, which for A = 208
cuts the cost per event from about 0.4 s to about 15 ms.
`scripts/osg_draws.sh` is the OSG job (pbpb5020-eos: 128 jobs of 2048 slots,
Q = 58). They are the *same* events the chain later
regenerates one at a time from their ids: `tests/sampler_stride.sh` and
`tests/trento_event_id_mode.sh` check that digit for digit, and have to be
re-run for a new collision system or a new TRENTo (done for A = 96 and for
Pb-208 at 2.76 TeV).

`select_events.py` builds the multiplicity-to-centrality table from that design
point's own draws, applies the selection, and writes

| file | content |
|---|---|
| `selection_dpNNNN.csv` | the accepted events: `event_id, weight, p_acc, centrality, estimator, u` |
| `selection_dpNNNN.json` | counts (`n_drawn`, `n_collided`, `n_no_collision`, `n_accepted`), `b_max`, the selection, the centrality range it covers, accepted and effective counts per bin |
| `selection_dpNNNN.npz` | the same list plus the calibration table |

The full minimum-bias record is not kept; it regenerates from the event ids.

The table's knots are 2001 even percentiles plus geometric ones over the most
central 1% of the sample, down to its 10th event. The geometric part matters
whenever bins narrower than about 0.05% are used: with even knots alone the
first segment spans 0.037% (coverage 0.746), the estimator's top tail is thin,
and linear interpolation in it put 2 of the 1019 events of 0-0.005% there on
15M Pb-Pb draws. Weights stayed correct, but the ultra-central bins got 1/300
of their events. A table from before this change (2026-11-25) has no
geometric knots; check the first entries of `calibration_percent` before
freezing one.

By default the centrality table is recomputed from whatever draws are given.
To add events to a design point later without changing any earlier decision,
freeze it: `select_events.py --calibration selection_dp0001.npz` reuses the
table of an earlier selection (the summary records which).

**Phase 2 — simulate the list.** Stage as usual, pointing at the lists:

```bash
python3 scripts/stage_campaign.py --selection-dir <dir with selection_dpNNNN.csv> ...
```

Each design point gets as many jobs as its list needs; a job owns *positions*
of the list (`IEBE_EVENT_LIST`), while every file is still named by event id.
The driver checks that the multiplicity it regenerates is the one the event was
selected on (`selection_check` in `events_drawn.csv`).

This path was run end to end on the OSPool on 2026-11-17 (design point 583 of
zr96-c2, image `iebe-music_slim_6604e5f_2271081a.sif`): two runs of 13 and 14
accepted events, three jobs each, at six sites. Every event passed its
`selection_check`. Events that landed on hardware like the local host's were
bit-identical to local runs (8 of 27); the others differed by 1e-9 to 1e-8 in
initial multiplicity and by 0.05 % (rms, 0.1 % at most) in pion yield, the usual cross-machine
level.

## Choosing the selection

`event_selection.json` is one of

```json
{"mode": "none"}

{"mode": "bins", "centrality_bins": [0, 0.2, 1, 2, 5, 10, 20, 40, 70],
 "min_acceptance": 0.02}

{"mode": "curve", "curve": [[0, 1.0], [1, 1.0], [10, 0.05], [100, 0.05]]}
```

* `bins` gives about the same number of simulated events in every listed bin:
  a bin of width `d` percent gets `P = d_min/d`, the narrowest bin is fully
  accepted, and `min_acceptance` is a floor. The number of events to draw in
  phase 1 follows from the narrowest bin: a 0.2 % bin with 1,000 events needs
  500,000 collisions drawn.
* `curve` is the acceptance probability as a function of centrality percent,
  interpolated linearly between the points given.
* Beyond the last bin edge the acceptance is that of the last bin, unless
  `"outside"` is given. `"outside": 0` is a hard cut: cheaper, but those
  events do not exist in the output, and classes defined on final-state
  multiplicity are biased within a few percent of the cut because the initial
  and final ordering of events differ. The summary records the range as
  `covered_centrality`.

Example, 200,000 draws at one A = 96 design point with bins
`[0, 0.5, 1, 2, 5, 10, 20, 40, 70]` and `min_acceptance` 0.02: 8,823 events
simulated (4.4 %), 895–1,135 per bin, against 188,416 for the same statistics
in the 0–0.5 % bin without selection. (Those counts were made on the sample's
own percentiles; with the coverage of that design point, 0.900, the same
selection keeps 9,424 events, about 1,050 per bin.)

### `b_max` and the coverage

Centrality is a fraction of the whole inelastic cross section, but events are
only drawn up to `b_max`. There are two consistent ways to set up a campaign:

* **`b_max` beyond the collision range** (collisions at `b_max` are
  negligible). The draws then cover everything and nothing else is needed.
  With importance sampling this costs little: the extra peripheral events are
  rejected in phase 1, at milliseconds each.
* **`b_max` inside the collision range**, as in zr96-c2, whose `b_max` holds
  74–94 % of the cross section, depending on the design point. The selection then needs the *coverage*, the
  fraction of the inelastic cross section inside `b_max`, which the draws
  cannot measure themselves. `scripts/cross_section/` computes it per design
  point (`frac_below_bmax`):

  ```bash
  python3 scripts/select_events.py ... --xsec-table summary_<campaign>.csv --dp N
  ```

  or pass the number with `--coverage`. Without it every percentile would be
  too high by 1/coverage, so `select_events.py` refuses to run when more than
  1 % of the draws near `b_max` still collide and no coverage is given. All
  centralities in the output are then on the true scale, and
  `covered_centrality` ends at 100 × coverage.

A frozen table (`--calibration`) must have been built with the same coverage;
the summary records both (`coverage_source`, `calibration_source`,
`calibration`).

## What the results carry

Per event (`spvn_results_<id>.h5`, and the merged file), as attributes of the
event group: `event_weight`, `selection_p_acc`, `selection_centrality`,
`selection_estimator`. **An event without `event_weight` has weight 1.**

`events_drawn.csv` lists only the accepted events in such a campaign, with the
extra columns `weight, p_acc, centrality, selection_check`. Its `status`
column says how far each event got: `ok`, `no_collision`, `no_surface` (a real
collision whose fireball never reached the freeze-out temperature), or
`hydro_failed`.

Merging with the selection attached,

```bash
python3 scripts/merge_dp_h5.py <dir with the per-event files> dpNNNN.h5 --selection selection_dpNNNN
```

copies the counts and the selection into root attributes of `dpNNNN.h5`
(`n_drawn`, `n_collided`, `n_no_collision`, `n_accepted`, `b_max`,
`covered_centrality`, `selection`) and puts the three selection files next to
it, the list gaining a `status` column:

| status | meaning | treatment |
|---|---|---|
| `ok` | simulated; its group is in the merged file | use with its weight |
| `no_surface` | collided, nothing to particlize | an event with no particles, with its weight |
| `failed` | nothing came back (lost job, crash) | re-run; never count as empty |

## Running in stages

A campaign that wants a first, smaller sample and more events later uses one
list in a random order of which every prefix is a valid sample.

```bash
python3 scripts/select_events.py ... --order rank --out sel
```

sorts the accepted events by `rank = u/p_acc` (a further column of `sel.csv`).
For an accepted event the rank is uniform in [0, 1) whatever its centrality,
so the first `n` lines are exactly what the same draws give with every
acceptance multiplied by the rank of line `n`: the same weights, the same
shape in centrality, `n/n_accepted` of the events in every bin (up to counting
noise).

* A stage is a range of positions of the list. Stage it with
  `stage_campaign.py --selection sel.csv --offsets <first position> --n-jobs
  <positions / --n-events>`. Offsets must be multiples of 2000: the archive
  names carry the offset only then.
* Design points may be at different stages. An event is the same event at
  every design point, whatever its position.
* Merge a design point with `merge_qn.py ... --selection sel --first N`, `N`
  the number of positions it has run. Events from further down the list are
  left out even if they are back: which of an unfinished stage's events have
  arrived depends on how long they ran, which depends on centrality.
* The merged file gets `selection_first = N` and `selection_fraction =
  N/n_accepted`. Weighted averages need nothing else. Where a sum of weights
  is compared with a count of drawn events, divide it by `selection_fraction`:
  the fraction of the cross section above a multiplicity `M` is
  `sum(w_i [M_i > M]) / (selection_fraction n_collided)`.

## One list for a campaign

When the initial state varies between design points, the minimum-bias draws
of phase 1 would have to be repeated at every point (about 130 CPU-hours each
at the pilot's 15M draws). They need not be. The weights `1/p_acc` are
unbiased at any design point provided `p_acc` depends on the event id alone,
so one list can serve the whole campaign:

```bash
python3 scripts/select_events.py --shared --order rank \
    --draws 'ref1/draws_*.npz' --draws 'ref2/draws_*.npz' ... \
    --xsec-table summary.csv --dp 1 --dp 2 ... \
    --selection event_selection.json --out selection_shared \
    --check-draws 'other/draws_*.npz' --check-dp 37
```

* Each `--draws` is the same event ids drawn at one *reference* parameter
  set. An event's centrality is computed at each reference, and it is accepted
  with the selection's probability at the smallest of them: it is kept if any
  reference wants it.
* Every design point runs that one list (`stage_campaign.py --selection`),
  with the same weights. All design points then simulate exactly the same
  events, which is the strongest form of common random numbers.
* The price is efficiency at a design point where the order of events in
  multiplicity differs from every reference's: an event more central there
  than at the references carries a larger weight than its neighbours.
  `--check-draws` measures it on a parameter set that is not a reference.
  Measured for Pb-Pb with the pbpb5020-eos curve over wide changes of
  `sigma_k`, `p`, `w` and the nuclear shape (500,000 common events, 2026-12):
  effective size per class relative to a selection made for the point itself
  0.83-0.99 below 0.1 % and above 0.92 beyond with one central reference;
  at least 0.90 everywhere with four references, at 9 % more events.
* It requires events that are common between parameter sets in more than
  their ids. TRENTo's default gamma weights are not: its rejection sampler
  gives a nucleon unrelated weights at two values of the fluctuation
  parameter, and the same test gives 0.06-0.2 in the ultra-central classes.
  Set `trento_dict['fluctuation-quantile'] = True` (TRENTo fork 23f7e4a or
  later) for any campaign in which `sigma_k` varies, shared list or not.
* Per design point only the cross section is needed
  (`scripts/cross_section`): `merge_qn.py --selection selection_shared
  --coverage <frac_below_bmax>`.

What differs in the output of a design point:

* The list has `centrality_ref` (the smallest centrality over the
  references) instead of `centrality` and `estimator`, so `/events/centrality`
  and `/events/estimator` are NaN and `selection_check` is empty. The design
  point's own TRENTo multiplicity is `/events/mult` as always.
* `n_drawn` is the campaign's. `n_collided` is `n_drawn` minus the summed
  weights of the listed events that did not collide at this design point
  (`n_collided_source` says so), and `coverage` is the value given to the
  merger. With those, "Using the weights" below applies unchanged:
  `sum(w_i [M_i > M]) / n_collided` is the fraction of the collided events
  inside `b_max` above a multiplicity `M`, and times `coverage` it is a
  fraction of the inelastic cross section.
* The summary (`selection` attribute) has `shared: true`, the references and
  checks with their efficiencies, and no `b_max`, `coverage`,
  `covered_centrality` or `n_collided` of its own: read the root attributes.
  The merger refuses a shared list without `--coverage`.
* `/drawn` has rows with status `no_collision` (listed events that did not
  collide at this design point; their weights are what `n_no_collision`
  sums) and the column `centrality_ref`. The estimator is always `mult`, so
  `/drawn/mult` is the design point's own estimator value for every listed
  draw that came back; it is NaN for status `failed`, for which
  `centrality_ref` is the only centrality there is.

## Using the weights

* Every event average is `sum(w O)/sum(w)`.
* The minimum-bias denominator for centrality percentiles is `n_collided`
  from the summary, not the number of simulated events and not `sum(w)`:
  `sum(w)` estimates the number of collided events only inside
  `covered_centrality`. The fraction of the cross section above a multiplicity
  `M` is `sum(w_i [M_i > M]) / n_collided`.
* The statistical power of a set of events is its effective size,
  `(sum w)^2 / sum w^2`. Thresholds on "number of events" should count
  simulated events, not summed weights.
* Within one listed bin all weights are equal, so weighting only matters for
  classes that straddle bin edges and for anything integrated over centrality.
