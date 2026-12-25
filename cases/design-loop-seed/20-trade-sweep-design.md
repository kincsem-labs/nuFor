---
title: Gated geometry/performance trade sweep - design
---

Research/design artifact only. NO code, NO gates, NO benchmarks produced here.
Base: origin/main 2843add. This section names ONE trade from an existing gated
family, states its expected shape, the per-point gate, and the negative
controls. The alternative families are killed with reasons. No march exists.

## the chosen trade

Rao bell expansion ratio eps against marched thrust coefficient and wall duty,
on the engine-integrated-legs lane. eps is the one geometry knob a committed
generator already parameterizes: the bell contour comes from
engine-clustered-pilot/rao_gen.py, whose EPS anchor is the sweep axis
(rao_gen.py:54, `EPS = 4.0`). The committed legs polygon is the eps=4.0 output.

Why this trade and not another knob:

| criterion | evidence |
|---|---|
| a committed generator emits the geometry | rao_gen.py writes verts.toml; tree stayed clean after a regen run |
| the contour is gated by an existing post | engine-integrated-legs/thrust.py + gates.py, bit-exact |
| cheap enough to march | 9.9 s per point (receipts/STDOUT.txt:6) |
| a real geometry to performance curve | Cf rises with eps, wall duty rises with eps |
| no new post code for the first sweep | thrust.py, gates.py, wall-duty sampler all exist |

The generator-reproduces claim is verified, not asserted. Running
`python3 rao_gen.py` in engine-clustered-pilot regenerated verts.toml and
meridian.csv, and `git status` came back clean: the regenerated contour is
byte-identical to the committed one at eps=4.0. So the sweep's variant
machinery (regenerate verts from EPS, splice into case.toml) rides a generator
already proven to reproduce the committed geometry.

## the geometry to performance mechanism

A larger expansion ratio lets the bell expand the exhaust to a higher exit
velocity, which raises momentum thrust and the thrust coefficient. A larger bell
also presents more wall to the hot gas, so the wall duty rises. The trade is
monotone in both: more eps buys thrust and pays heat. That is a real
geometry-to-performance curve with a clean trend, the shape the commission asks
for. Expected shape, provisional (nothing measured here):

| eps | thrust Cf | wall duty | trend |
|---|---|---|---|
| 3.5 | rising | rising | low-thrust, low-duty end |
| 4.0 | committed point | committed point | the shipped case |
| 6.0 | higher | higher | mid sweep |
| 10.0 | highest | highest | high-thrust, high-duty end |

The eps=4.0 row is the committed case: thrust 11788 N, Cf 1.2419, wall duty
1.008 MW (README.md:19-20). The other rows are the sweep's targets, not results.

## the gate that proves each point

Each variant's gate is the EXISTING engine-integrated-legs gate, re-run on that
variant's own receipts. No new gate code. The thrust post re-derives
bit-exactly from the variant's profile.csv and case.toml:

```text
cases/engine-integrated-legs/gates.py:247  thrust = mdot * ve + (pe - pa) * ae
cases/engine-integrated-legs/gates.py:379  exact = all(
cases/engine-integrated-legs/gates.py:380      math.isclose(mine[k], posted[k], rel_tol=0.0, abs_tol=0.0)
```

The `rel_tol=0.0, abs_tol=0.0` comparison (gates.py:380) is the per-point
bitwise re-derivation the commission requires. For each eps variant the sweep
runs `python3 extract.py`, then `thrust.py`, then `gates.py` on the variant's
receipts (the re-derivation chain the case documents at PROVENANCE.md:89-91).
A point passes only if its thrust.json re-derives to the digit and its settle
window qualifies. The wall duty row is the solver's own sampler, checked for
presence, sign, and ordering (gates.py:404-432), the same check every variant
inherits.

## negative controls (tampered receipt per point)

Every gated case ships tampered-receipt controls that must fail their gate, the
pattern engine-integrated-legs already proves. PROVENANCE.md:66-69 lists four:

| control | result |
|---|---|
| linear ramp on the last 12 steps | FAIL, window slope 1879 sigma |
| thrust receipt perturbed 0.1% | FAIL, bit-exact re-derivation bites |
| wall-duty row removed | FAIL, presence check bites |
| chamber mach tampered supersonic | FAIL, contract bites |

The sweep inherits the second control per point: for each eps variant, a copy
of thrust.json perturbed by 0.1% must fail gates.py's bit-exact re-derivation.
The control is the proof the gate bites on that variant, not a one-time case
check. Each tampered copy is restored byte-exact after the control runs, the
case's own discipline (PROVENANCE.md:62).

## the march budget for the first sweep

Five variants, each 9.9 s measured, under a 120 s per-case cap and a 900 s total
cap (10-runner-design.md budget table). Each point finishes in about ten seconds
on an idle host, so the whole first sweep is minutes, not hours, and the total
cap never binds.

| variant | eps | measured wall | cap | role |
|---|---|---|---|---|
| eps3.5 | 3.5 | 9.9 s (proxy) | 120 s | low end |
| eps4.0 | 4.0 | 9.9 s | 120 s | committed case, self-check |
| eps6.0 | 6.0 | 9.9 s (proxy) | 120 s | mid |
| eps8.0 | 8.0 | 9.9 s (proxy) | 120 s | mid-high |
| eps10.0 | 10.0 | 9.9 s (proxy) | 120 s | high end |

Only the eps=4.0 wall is measured at main. The others are proxy-capped from the
same 9.9 s receipt because the grid, lane, and settle detector are unchanged;
only the contour changes.

The eps=4.0 variant reproduces the committed case, which is the sweep's own
self-check. A sweep whose committed point does not re-derive to the shipped
receipt is a broken sweep, not a new result.

## killed alternative families

The commission named four candidate families. Three are killed with reasons;
the fourth (engine-integrated-legs) is the chosen trade above. The aeroshell
family survives as the runner's later operating-condition sweep, not as the
first geometry sweep.

| family | verdict | reason |
|---|---|---|
| engine-integrated-legs | CHOSEN | gated thrust + wall duty, 9.9 s, generator-parameterized eps |
| ramjet-duct | killed | net-negative thrust (-1894 N), zero wall flux, 249 s/point |
| chamber-throat | killed | hand-sampled contour, no parameter generator, eps not a knob |
| aeroshell-h* | killed (as geometry) | identical polygons across all four cases; sweeps altitude, not geometry |

ramjet-duct is killed because it posts no usable performance trade. Its thrust
receipt is honest net drag: "net negative: constant-area heating decelerates
supersonic flow (Rayleigh); a bare duct carries net drag, thrust needs a nozzle"
(receipts/thrust.json:16-17, net_thrust_n -1894.27). Its wall flux is exactly zero,
adiabatic slip walls (receipts/wall-flux.json, q_wall_w_m2 0.0). A sweep needs a
geometry-to-performance curve; a duct that carries drag and no wall heat has
neither end of the trade.

It is also expensive. At 249 s per point (receipts/STDOUT.txt:886) the duct
costs about 25x the legs point, so a multi-variant duct sweep would burn hours
to measure a quantity the receipt already calls net drag.

chamber-throat is killed because its contour is not parameterizable. The
committed polygon is hand-sampled, not generated: "The chamber-throat case uses
a hand-sampled 110-vertex polygon with eps ~= 2.0" (rao_gen.py:34-35). There is
no EPS anchor to sweep, so no geometry knob regenerates the body. It is the
generator's reference case, not the generator's product.

The aeroshell-h* family is killed as the FIRST sweep because its four cases are
the same geometry at four altitudes. Verified at main: all four
aeroshell-h*-a22.5 case.toml carry an identical body polygon. The family sweeps
altitude (h=30.0 to 42.5 km), a freestream condition, not a body geometry.

It is the natural target for the runner's later operating-condition sweep, where
the variant knob is the inflow state, but it is not a geometry-to-performance
trade. Its receipts also live in field mode: gates.json regenerates from a fresh
sweep (claim-register.md:26), so the family needs marched fields, not just
committed text receipts.

## what the first sweep must NOT claim

The expected-shape table above is provisional. No eps variant other than 4.0 has
been marched. The thrust and duty columns for eps 3.5, 6.0, 8.0, 10.0 are design
targets, stated so the runner has a falsifiable prediction, not measured values.
When the sweep marches, each row becomes a receipt or it is dropped. The
bit-exact gate and the tampered controls are the discipline that keeps a swept
number from drifting away from its march without the gate noticing.