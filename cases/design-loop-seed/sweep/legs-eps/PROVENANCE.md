# legs-eps sweep provenance

The first gated geometry/performance sweep this repo has run. It is the
implementation rung of the design-loop seed: the batch sweep runner
(`tools/sweep_runner.py`) and the first trade it marches, the Rao bell
expansion ratio eps against marched thrust coefficient and wall duty on the
engine-integrated-legs lane.

Anchor. The binding contracts are the two design docs merged in PR #64 at
base `ba192e3`:

- `cases/design-loop-seed/10-runner-design.md` (the runner: manifest schema,
  per-case receipts, failure isolation, systemd-run budget, MPI awareness)
- `cases/design-loop-seed/20-trade-sweep-design.md` (the trade: the eps axis,
  the per-point gate, the negative controls, the budget)

This sweep implements what those docs scope. Where the design was wrong or
silent, the corrected behavior ships here and is logged in section 7, never
silently.

## 1. What the sweep is

| key | value | role |
|---|---|---|
| axis | Rao bell expansion ratio eps | the one geometry knob a committed generator parameterizes |
| generator | `cases/engine-clustered-pilot/rao_gen.py` | proven to reproduce the committed eps=4.0 contour byte-identically at this tip |
| variants | eps 3.5, 4.0, 6.0, 8.0, 10.0 | five points, low end to high end |
| lane | engine-integrated-legs | gated thrust + wall duty, serial, 9.9 s/point measured |
| budget | 120 s per case, 900 s total | the design's budget table; measured 17 to 19 s per point |
| post chain | extract.py then thrust.py then gates.py | the case's own scripts, copied byte-identical, no new gate code |

Each variant regenerates its polygon from the committed generator with its eps
override, splices the verts (and the generator's declared domain x1, see
section 7) into a per-variant `case.toml`, marches under a systemd user unit,
then runs the case's own `extract.py` -> `thrust.py` -> `gates.py` chain on that
variant's receipts. The per-point gate is the existing
`engine-integrated-legs/gates.py`: the bit-exact thrust re-derivation
(`gates.py:379-380`, `rel_tol=0.0, abs_tol=0.0`) plus the wall-duty
presence/sign/ordering checks (`gates.py:404-432`) plus the settle-window
qualification. No new gate code is written.

## 2. The self-check (the red/green anchor)

The eps=4.0 variant is the committed case. The design is explicit that a sweep
whose committed point does not re-derive to the shipped receipt is a broken
sweep, not a new result, so eps=4.0 is the anchor the whole batch is judged
against. It re-derives.

The eps=4.0 variant's receipts are byte-identical to the committed case's
receipts, field for field:

| receipt | eps4.0 variant vs committed |
|---|---|
| `history.csv` | identical (md5 `b0db961e3a96...`) |
| `profile.csv` | identical (md5 `8289022ec084...`) |
| `settled.json` | identical (md5 `db9d9ab43928...`) |
| `thrust.json` | identical (md5 `aa765544169a...`) |
| `wall-duty.csv` | identical (md5 `a29f6e4092e2...`) |
| `case.toml` | identical except `interval_steps` (1200 -> 1, the receipt recipe, section 7) |
| verts line | identical |

The headline numbers re-derive to the digit the design names: thrust 11788 N,
Cf 1.2419, wall duty 1.008 MW. The full field-for-field comparison rides in
`eps4.0/receipts/self-check.txt` (nine thrust fields and seven wall-duty
fields, every one `==`, and the design's named anchor `(11788, 1.2419, 1.008)`
as MATCH). The self-check is green, so the runner is not broken and the rest of
the sweep is measuring, not hallucinating.

## 3. The measured trend

The design's expected-shape table (20-trade-sweep-design.md:44-49) predicted
"Cf rises with eps, wall duty rises with eps" and said so in as much:
provisional, nothing measured there, each row becomes a receipt or it is
dropped. The measurement falsifies the Cf half.

| eps | status | thrust N | Cf | Isp s | exit ve m/s | exit p MPa | exit area m2 | wall duty MW |
|---|---|---|---|---|---|---|---|---|
| 3.5 | PASS | 12598.8 | 1.3269 | 292.9 | 2927.3 | 0.487 | 0.00430 | 0.969 |
| 4.0 | PASS | 11788.0 | 1.2419 | 278.3 | 2842.5 | 0.456 | 0.00560 | 1.008 |
| 6.0 | FAIL | 11251.3 | 1.1861 | 261.7 | 3072.6 | 0.262 | 0.00789 | 0.986 |
| 8.0 | PASS | 10197.4 | 1.0758 | 237.2 | 3215.8 | 0.174 | 0.01056 | 1.099 |
| 10.0 | FAIL | 9481.7 | 0.9936 | 223.7 | 3266.4 | 0.203 | 0.01363 | 1.212 |

Read honestly, two things are true at once.

Cf FALLS with eps, monotonically, from 1.3269 at eps=3.5 to 0.9936 at eps=10.0.
The design expected it to rise. The mechanism is in the receipts: this case runs
at a high ambient (back pressure 0.543 MPa, about 5.4 atm), so every bell is
over-expanded (`exit p < ambient`). Thrust is `mdot*ve + (pe-pa)*ae`
(`gates.py:247`). The momentum term `mdot*ve` does rise with eps (12839 N at
3.5 to 14117 N at 10.0), exactly as the design's mechanism anticipated, but the
pressure-deficit term `(pe-pa)*ae` grows faster and goes more negative as the
exit area opens and the exit pressure falls (from -240 N at 3.5 to -4635 N at
10.0). The deficit dominates, so net thrust and Cf fall. The design's "Cf rises"
was a vacuum/low-ambient idealization; at this lane's ambient, over-expansion
wins. That is a measured falsification of a provisional expectation, which is
what the sweep is for.

Wall duty RISES with eps, as the design expected, from 0.969 MW at 3.5 to
1.212 MW at 10.0 (the eps=4.0 committed point at 1.008 MW sits on the curve). A
larger bell presents more wall to the hot gas. This half of the expected shape
survives the measurement.

The eps=6.0 and eps=10.0 rows carry thrust and Cf values that re-derive
bit-exactly (their `gate.txt` shows the bit-exact check PASS), but their point
status is FAIL because their settle window does not qualify (section 5). The
trend above is therefore measured at all five points, with two points carrying a
settle-quality caveat.

## 4. The per-point gate and the negative controls

Every variant runs the case's own `gates.py` on its own receipts, and every
variant gets the design's per-point negative control (20-trade-sweep-design.md:87-91):
a copy of that variant's `thrust.json` perturbed by +0.1% must fail the
bit-exact re-derivation, then be restored byte-exact and the gate re-run to
confirm the restore returns the variant to its baseline verdict. All five bit
and all five restore. From each `receipts/control.txt`:

| variant | perturbed gates.py | bit-exact check | restored md5 | post-restore exit (baseline) |
|---|---|---|---|---|
| eps3.5 | exit 1 | BIT | `5ac690ce...` == `5ac690ce...` | 0 (0) |
| eps4.0 | exit 1 | BIT | `aa765544...` == `aa765544...` | 0 (0) |
| eps6.0 | exit 1 | BIT | `485f1881...` == `485f1881...` | 1 (1) |
| eps8.0 | exit 1 | BIT | `0be20b86...` == `0be20b86...` | 0 (0) |
| eps10.0 | exit 1 | BIT | `c264487d...` == `c264487d...` | 1 (1) |

The control bites the bit-exact re-derivation specifically (the runner requires
the literal `FAIL the thrust post re-derives bit-exactly` line in the tampered
output), so it cannot pass by riding a settle-window failure. On eps6.0/10.0 the
baseline gate already exits 1 on the settle window, and the post-restore exit
matches that baseline (1), confirming the restore is clean.

## 5. The honest FAILs (eps 6.0 and 10.0)

eps=6.0 and eps=10.0 march clean (the solver's own detector fires and the march
exits 0 at step 52) but FAIL the gate. The failing check is the gate's
settle-window qualification, replayed on the committed `:.6e` snapshot series:

| variant | window mean kg/s | noise | drift bias | slope sigma | tolerance | verdict |
|---|---|---|---|---|---|---|
| eps6.0 | 4.3900 | 0.6955% | 0.1600% | 2.19 | 2.0 | FAIL |
| eps10.0 | 4.3643 | 0.0800% | 0.0180% | 2.14 | 2.0 | FAIL |

The trailing window's fitted slope stands 2.19 and 2.14 standard errors from
flat against a 2.0 tolerance. This is the precision-wall class the committed
case's own PROVENANCE section 5 documents: the solver's detector reads the full
f64 state and its residual screen holds the latch, while the gate's text replay
reads the `:.6e` snapshots and cannot model the residual screen, so a marginal
window can qualify for the solver and fail the replay. At eps=6.0 and 10.0 the
march is genuinely a little less settled at the fire step than at eps=3.5/4.0/8.0
(slopes 1.05, 0.06, 1.84), and eps=8.0 at 1.84 sigma is a thin pass. The
detector's fire-step replay also returns None for these two (the re-derived fire
step is unboundable within one step of the recorded 52), which is the second
FAIL line.

These are shipped as honest FAIL receipts, not tuned to pass. The design and the
commission both name this outcome as acceptable: a variant whose honest march
will not settle is reported as a clean FAIL with its diagnosis, and the
settle-detector, mesh, and timing are never tuned to force a pass. The
bit-exact thrust re-derivation and the wall-duty checks PASS at eps=6.0/10.0;
only the settle window fails.

## 6. Budget receipt

All five points marched under `systemd-run --user` transient units at
`nice -19`, each within its 120 s per-case cap, the whole batch inside the 900 s
total cap. Measured wall per point (from `summary.csv`):

| variant | wall s | per-case cap | unit exit |
|---|---|---|---|
| eps3.5 | 17.2 | 120 | 0 |
| eps4.0 | 18.1 | 120 | 0 |
| eps6.0 | 19.1 | 120 | 0 |
| eps8.0 | 17.3 | 120 | 0 |
| eps10.0 | 17.0 | 120 | 0 |

Total measured wall 88.7 s, about a tenth of the 900 s window, so the total cap
never binds. No march was ever parented to the sweeping shell (the recorded
mem-guard lesson); each ran as a user unit that survives the shell, with
`RuntimeMaxSec` and `MemoryMax` as the budget.

## 7. Deviation log

The design is the contract. Where the implementation had to depart from it, the
departure is logged here with its reason. None of these is a tuning change; none
touches a mesh, a settle detector, a timing constant, or a gate tolerance.

1. **x1 spliced alongside the verts.** The design scopes the variant splice as
   "verts" (10-runner-design.md). The committed case's `x1 = 0.210769` is
   exactly the eps=4.0 bell-exit extent the generator declares, so the domain
   x1 tracks the bell. Splicing only the verts would leave every eps != 4.0
   variant with a domain that clips its own bell exit (eps=10.0 needs
   x1 = 0.282271, well past the committed 0.210769). The runner splices the
   generator's declared domain x1 with the verts, so each variant's domain
   contains its bell. Verified: the eps=4.0 spliced x1 is 0.210769, the
   committed value, and its receipts re-derive byte-identically.

2. **`case_overrides` with `interval_steps = 1`.** The design's manifest schema
   has no key for rewriting a case.toml scalar. The receipt chain needs the
   per-step `snapshots.csv` an `interval_steps = 1` march writes (`extract.py`
   reads it); the committed case ships `interval_steps = 1200` but its own
   PROVENANCE section 7 documents the same interval-1 receipt recipe and notes
   the settled field is byte-identical across the two settings. The runner adds
   an optional `case_overrides` key and uses it for `interval_steps = 1`. This
   is the receipt recipe, not tuning: the eps=4.0 self-check re-derives
   byte-identically under it (section 2).

3. **`self_check` manifest key.** The design requires the eps=4.0 self-check
   (20-trade-sweep-design.md:112-114) but its manifest schema cannot name the
   committed case the anchor re-derives against. The runner adds an optional
   `self_check` key naming `cases/engine-integrated-legs`, and the eps=4.0
   variant's receipts are compared field-for-field against that case's receipts.

4. **`wall-duty.csv` at the variant root, not under `receipts/`.** The design's
   illustrative receipt tree (10-runner-design.md:115) lists `wall-duty.csv`
   under `receipts/`. The existing gate reads it from the case root
   (`gates.py:51`, `WALL_DUTY = os.path.join(HERE, "wall-duty.csv")`), the
   committed case keeps it at the case root, and "no new gate code" forbids
   moving the read path. The runner therefore keeps `wall-duty.csv` at the
   variant root, matching the committed case's own convention. The design tree
   was illustrative; the code's convention wins.

5. **CLI filename `sweep_runner.py`.** The design's illustrative CLI name is
   `tools/sweep.py` (10-runner-design.md:202, marked "design, not shipped").
   The commission delivers `tools/sweep_runner.py`. Same shape, different name.

6. **The CI hooks ride `tools/case_gates.sh`, not the workflow file.** The
   design sanctions a bounded runner-level CI hook (smoke + summary gate). A
   direct `.github/workflows/ci.yml` edit is not shippable from a worker app:
   the App identity lacks `workflows:write` and GitHub refuses the push
   outright (the recorded wall, worker-pool PROTOCOL). The proven substitute is
   enforcement inside machinery CI already runs: the structure job executes
   `bash tools/case_gates.sh` on every PR, so the two hooks now run at the end
   of that suite, zero permission grant. Verified: `bash tools/case_gates.sh`
   exits 0 with both hooks PASS at head.

## 8. Reproducibility

`receipts/SOURCES.md5` in each variant lists the md5 of every committed file in
that variant, the same role `engine-integrated-legs/receipts/SOURCES.md5`
plays. The restart binary and the marched VTK are gitignored by policy
(`cases/**/*.nuf2`, `cases/**/*.vtk`); the committed text receipts and their md5
carry reproducibility instead. Re-derive one variant with:

    python3 tools/sweep_runner.py cases/design-loop-seed/sweep/legs-eps/manifest.toml --only eps4.0

or run the case's own chain in a variant dir:

    python3 extract.py <run-dir> case.toml   # history/profile/settled
    python3 thrust.py                         # thrust.json
    python3 gates.py                          # the fourteen checks

The runner's failure-isolation receipt (the CRASH/FAIL/BUDGET status
vocabulary exercised without a march) runs with `--self-test`; the bounded CI
hooks are `tools/sweep_runner_smoke.py` (manifest parse + status vocabulary) and
`tools/sweep_summary_gate.py` (summary.csv shape + the eps=4.0 self-check row).