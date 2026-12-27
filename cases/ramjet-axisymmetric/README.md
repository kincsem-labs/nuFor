# ramjet-axisymmetric

Settled supersonic-inflow reacting ramjet flowpath — inlet diffusion +
constant-area reacting core + converging-diverging nozzle — axisymmetric
(`euler_axi`, combustion eos `li2004-h2`, chemistry on), marched 8000 steps.

This is the 2D axisymmetric rung of the ramjet ladder commissioned under
AUTO-GOAL v6 lane 1. `cases/ramjet-flowpath` (net +288.9 N settled, PR #69)
is the receipt baseline and geometry reference; this case reuses its
diffuser-throat-bell contour and station sequence, then adds the cold-air
leg (chemistry off) first and the reacting leg second, with biting negative
controls in `gates.py`.

## the case

| item | value |
|---|---|
| equations | euler_axi, combustion eos, li2004-h2, chemistry on |
| cold leg | `case-cold.toml`: eos = "perfect", chemistry off, no reaction |
| grid | 128x18, x 0..1 m, y 0..0.12 m |
| contour | r(x): lip 0.095 -> diffuser throat 0.052@0.16 -> core 0.078@0.32..0.62 -> nozzle throat 0.060@0.72 -> exit 0.100@1.0 (81 stations) |
| fill (mass) | H2 0.008731, O2 0.230983, N2 0.760286 |
| inflow | supersonic: 1200 K, 20 kPa, 2083 m/s, mach 2.761 |
| numerics | hllc, muscl, cfl 0.3, 4 threads |
| run | 8000 steps, quasi-steady (~1% shock breathing), not converged |

## cold-air leg first

`case-cold.toml` marches the same geometry/freestream with eos=perfect and
no reaction: it isolates the duct's adiabatic (inviscid) momentum+pressure
thrust from the reacting heat release. It runs before the reacting leg;
`gates.py` asserts the cold interior h0 stays flat (no source) while the
reacting leg carries the heat release as an h0 rise through the chamber
(cold-vs-reacting energy check).

## honest verdicts (gated, not tuned)

- net thrust sign is the march's; `gates.py` asserts the sign the march
  produced so a regression flips the gate — never a target.
- `q_wall = 0` is structural: adiabatic slip walls, inviscid, no wall
  temperature (wall-duty post).
- conservation audit is bounded/partial (inlet-BC non-closure localized at
  the supersonic-inflow lip), stated plainly per the flowpath baseline's
  precedent.
- never tune to force positive thrust; an honest negative ships as written
  if the march says so.

## run

```
python3 cases/ramjet-axisymmetric/gates.py
```

Exit 0 = PASS: 12 checks re-derive thrust.json, audit.json and wall-flux.json
bit-exactly through the producing scripts' own arithmetic, plus 6 end-to-end
disk controls (tamper -> child exit 1; md5-verified byte-exact restore ->
exit 0). Wired into `tools/case_gates.sh` as `cases/ramjet-axisymmetric
committed`. `receipts/SOURCES.md5` covers every receipt (`md5sum -c`).

The march itself needs the built solver; the gate does not. Run products
(vtk fields, run-log, progress, report) are gitignored local artifacts; the
committed record is in `receipts/`.
