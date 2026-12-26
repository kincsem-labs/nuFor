# ramjet-flowpath provenance

settled supersonic-inflow reacting flowpath: inlet diffusion + constant-area
reacting core + converging-diverging nozzle, marched 8000 steps. This is the
thrust-bearing rung of the ramjet ladder; the honest verdicts it ships
(positive net thrust, bounded/partial conservation audit) are locked by
gates.py and stated plainly, not dressed up.

## 1. anchors

| anchor | what it fixed | relation to this case |
|---|---|---|
| #58 (`docs/research/ramjet-feasibility.md`) | code-reading assessment: air side solved, fuel side and inlet physics the gaps | named the rung this case walks: a single-stream flowpath march |
| #60 (`cases/ramjet-duct`) | the bare reacting duct receipt; net momentum thrust NEGATIVE (-1894 N, Rayleigh deceleration) | the contrast: this flowpath adds the nozzle the duct lacks and flips net thrust positive |
| #62 (PR, `axi.rs` supersonic-inflow energy ghost) | ghost composition-coherence fix; duct re-marched hot, energy ledger closes to 2.8e-5 | the fix is present and intact here (`axi.rs` ~L1657, ghost evaluated at the inflow fill, never the edge cell); this case did NOT regress it |

## 2. deviation log

| deviation | reason | receipt |
|---|---|---|
| planar -> axisymmetric | the commission's predecessor intended a planar (euler_2d) case. The planar combustion lane (`advance2d_combustion_rk2`, `combustion_march.rs` ~L279) takes no body closure and has no solid restore; only `euler_axi` enforces a solid body with combustion (`advance2d_combustion_axi_rk2` takes the body closure; wall-argument at ~L388, solid-interior restore ~L506). A duct with a contoured wall is only marchable on the axi lane, so the case is `euler_axi`. The contour is a radius profile r(x) of a planar-style flowpath (axisymmetric area = pi r^2); there is no swirl. | case.toml `equations = "euler_axi"` |
| predecessor deaths x2 | two commissioned children loop-died on this lane (model failure, not physics). The march itself completed under a systemd user unit (exit 0). The finishing child re-verified every inherited artifact against disk before trusting it: gates.py re-run green, receipts md5-checked, audit.json resolution re-read. No claim in this file rests on a predecessor's word alone. | branch history; CHECKPOINT discipline |
| no re-march at finish | the finish lane is paperwork+land only. No march was relaunched, no contour/grid/timing/constant was tuned to force audit closure. The bounded/partial verdict ships as measured. | this file, section 4 |

## 3. the march

- case.toml: `euler_axi`, combustion eos, li2004-h2, chemistry on,
  hllc flux, muscl, cfl 0.3, 128x18 grid, x 0..1 m, y 0..0.12 m,
  max_steps 8000.
- fill (mass fractions): H2 0.008731, O2 0.230983, N2 0.760286 —
  the ramjet-duct fill carried forward unchanged (#60/#62 provenance).
- inflow: supersonic, 1200 K, 20 kPa, 2083.13 m/s, rho 0.05807,
  mach 2.761. Outflow: supersonic. Walls: slip (adiabatic, inviscid).
- mesh stations (mesh_gen.py, r(x) piecewise-linear, 81 stations,
  83 body verts including the two domain-top closure points):

| x (m) | r (m) | segment |
|---|---|---|
| 0.00 | 0.095 | inlet lip |
| 0.16 | 0.052 | inlet throat (diffuser convergence) |
| 0.32 | 0.078 | subsonic diffuser exit |
| 0.62 | 0.078 | constant-area reacting core |
| 0.72 | 0.060 | nozzle throat |
| 1.00 | 0.100 | nozzle exit (expansion ~2.8:1 by area) |

  Area ratios follow the 1-D cycle: inlet convergence ~ the isentropic
  M 2.76 -> M 1 area ratio; nozzle expansion ~2.8:1.
- run: 8000 steps, t = 5.206e-3 s, 172.7 s wall (run-log.csv,
  committed under receipts/). march.log / vtk fields / progress.json
  are run products and stay out of the tree (gitignored); the receipts
  are the committed record.

## 4. the conservation audit (receipts/audit.json, verdict bounded_partial)

The predecessor posted thrust.json carrying `continuity_rel_error`
0.5234 (exit vs inlet mdot 52% apart) and profile.csv whose h0 rises
~38% from the freestream to the settled field. audit.py resolves both
from the committed bytes alone; gates.py re-derives audit.json
bit-exactly and asserts every predicate below.

### mass: the 52% gap is a REFERENCE artifact

- col 0 is the inlet column sitting BEHIND the inlet shock: subsonic
  (mach 0.281) at 15.2x the freestream pressure. A column mass-flux
  integral there is not the duct's mass flow.
- the duct interior (cols 1..127) conserves column mdot: interior
  spread 2.65%, exit vs interior mean 0.62%.
- the freestream column flux is ~3.31 kg/s; the interior plateau is
  ~1.57 kg/s: the inlet ingests ~47% of the freestream column flux,
  the remainder being inlet spillage at the shock. The kept local
  snapshots (vtk-0006000..008000, run products) hold total sum(rho)
  within 2.1% over that window, per-400-step change decaying
  +6.4e-3 -> +2.4e-3: the transient interior compression settling
  out, not drainage.
- verdict: the posted error compares the exit to a shock-affected
  reference column. The duct interior DOES conserve mass.

### energy: flat interior, non-closure localized at the inlet

- h0 col 0 -> exit: flat to 0.86% (< 1%). The energy equation is
  purely advective with no source, so the interior is energy-
  conservative, as it must be.
- h0 freestream -> col 0: rises 38.5% (3.222e6 -> 4.463e6 J/kg).
  The non-closure does NOT close like the #62 duct ledger (2.8e-5).
  It is localized at the inlet, where the supersonic_inflow boundary
  condition is inconsistent with the shocked subsonic state it
  produces at the lip — the same inlet anomaly the mass finding shows.
- the #62 ghost fix is present and intact; the solver is not at fault.
  Resolving this needs a redesigned inlet (subsonic-inflow boundary
  matched to the post-shock state, or inlet geometry containing the
  shock outside the marched domain) — beyond reuse, stop-line taken.
- verdict: bounded/partial. Stated plainly in the receipts and the
  claim register, not fixed, not tuned away.

### settledness: quasi-steady, not converged

- run-log tail (steps 6400..8000): rho_ratio spread 1.02%, p_peak
  spread 1.16% — shock breathing, not a drift to zero residual.
- the 8000-step state is QUASI-STEADY. No claim in this case requires
  zero-residual convergence; the gate pins the ~1% breathing band.

### the e_int fill provenance (stated, not re-derivable)

audit.json's `e_int_fill_1200k_j_per_kg` (708083.5) is the unburned-fill
internal energy at 1200 K, transferred from the ramjet-duct inlet-probe
receipt (#60: same fill, same temperature). It is not re-derivable from
the committed flowpath receipts alone — it needs the Fortran closure —
so the freestream h0 reference carries that provenance note in the
receipt itself. Same honesty class as the duct's inlet-probe record.

## 5. what is NOT claimed

- no validation against experiment or analytic performance; this is a
  marched receipt of the solver's own flowpath physics.
- no wall heat duty: adiabatic slip walls, inviscid. q_wall = 0 is
  structural, not measured heat transfer (wall-flux.json says so).
- no inlet unstart/starting transient study, no fuel-injector
  modeling: the single-stream approximation #58 named stands.
- no converged-residual claim: quasi-steady at 8000 steps.
- the net-thrust number is the march's exit-plane momentum+pressure
  statement at this grid and contour; it is gated bitwise, not
  validated.

## 6. reproduction

The march itself needs the built solver and the marched field; the
gate does not. From the repo root:

    python3 cases/ramjet-flowpath/gates.py

Exit 0 = PASS: 11 checks over the committed receipts plus 4 end-to-end
disk controls (tamper a receipt -> child exits 1; md5-verified
byte-exact restore -> child exits 0). Wired into tools/case_gates.sh
as "cases/ramjet-flowpath committed": the artifacts live in the
repository, so a skip there is a failure. receipts/SOURCES.md5 covers
every receipt (`md5sum -c receipts/SOURCES.md5`).