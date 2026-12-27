# ramjet-axisymmetric provenance

settled supersonic-inflow reacting ramjet flowpath: inlet diffusion (bell
diffuser) + constant-area reacting core + converging-diverging nozzle,
axisymmetric (`euler_axi`, combustion eos `li2004-h2`, chemistry on),
marched 8000 steps. Net thrust +270.287 N positive (gross 3548.019 N,
ram 3277.732 N). Cold-air reference leg (eos = perfect, chemistry off)
marched to +271.659 N. Honest verdicts locked by `gates.py`, stated
plainly, not tuned.

## 1. anchors

| anchor | what it fixed | relation to this case |
|---|---|---|
| #58 (`docs/research/ramjet-feasibility.md`) | code-reading assessment: air side solved, fuel side and inlet physics the gaps | named the rung this case walks: a flowpath march |
| #60/#62 (`cases/ramjet-duct`) | the bare reacting duct: net drag NEGATIVE (-1894 N, Rayleigh deceleration) | the contrast: this flowpath adds the nozzle the duct lacks and flips net thrust positive |
| #69 (`cases/ramjet-flowpath`) | settled reacting flowpath receipt baseline (+288.934 N), bounded/partial conservation audit | this case reuses its geometry/station sequence (bell diffuser r(x): lip 0.095 -> throat 0.052@0.16 -> core 0.078@0.32..0.62 -> nozzle throat 0.060@0.72 -> exit 0.100@1.0, 81 stations) |

## 2. deviation log

| deviation | reason | receipt |
|---|---|---|
| planar (`euler_2d`) -> axisymmetric (`euler_axi`) | the planar combustion lane (`advance2d_combustion_rk2`) takes no body closure and has no solid restore; only `euler_axi` enforces a solid body with combustion (`advance2d_combustion_axi_rk2` takes the body closure). A duct with a contoured wall is only marchable on the axi lane. The contour is a radius profile r(x) of a planar-style flowpath (axisymmetric area = pi r^2); there is no swirl. | `case.toml` `equations = "euler_axi"` |
| cold-air leg added | the commission's lane-1: cold air first, reacting second; the cold leg isolates the duct's inviscid momentum+pressure thrust from the reacting heat release and names the cold-vs-reacting discriminator (exit mach signature, no species state on cold) | `case-cold.toml` (eos = "perfect", chemistry off) |
| contour regenerated with bell diffuser | `mesh_gen.py` replaces the flowpath's piecewise-linear throat with a smoothstep (zero wall slope at lip and throat); station sequence and area ratios match the baseline's 1-D cycle | `mesh_gen.py`, `contour.csv`, `verts.txt` |
| h0 extraction artifact | area-weighted p mixed with column-mean rho/u makes the per-column h0 drift a few % across the domain; row-wise h0 identity closes exactly (worst 2.1e-16), so the honest ledger statement is "flat col0->exit within 1%" not "zero residual" | `audit.py` cold_vs_reacting block |
| honest negative not tuned | the flowpath baseline posts +288.9 N and the duct ladder posts -1894 N; this case's reacting march lands at +270.3 N, the cold leg at +271.7 N. the sign is the march's; the gate asserts the march's verdict, never a target. no constant was tuned to force positive thrust. | `thrust.json`, `thrust-cold.json` |
| net thrust positive (not negative) | reacting gross 3548.019 N, ram 3277.732 N, net +270.287 N, Isp 2006.25 s on fuel flow; cold leg gross 3191.932 N, ram 2920.272 N, net +271.659 N | `receipts/thrust.json`, `receipts/thrust-cold.json` |

## 3. conservation audit (receipts/audit.json, verdict bounded_partial)

### mass: the freestream-to-exit mdot gap is a REFERENCE artifact
- col 0 is the inlet column sitting BEHIND the inlet shock: subsonic
  (mach 0.278) at 15.1x the freestream pressure. A column mass-flux
  integral there is not the duct's mass flow.
- the duct interior (cols 1..127) conserves column mdot: interior spread
  2.66%, exit vs interior mean 0.84%.
- freestream column flux ~3.31 kg/s; interior plateau ~1.59 kg/s: the
  inlet ingests ~48% of the freestream column flux, the rest being inlet
  spillage at the shock.
- verdict: the posted continuity error compares the exit to a
  shock-affected reference column. The duct interior DOES conserve mass.

### energy: flat col0->exit, non-closure localized at the inlet
- h0 col 0 -> exit: flat to 0.85% (< 1%). The energy equation is purely
  advective with no source, so the interior is energy-conservative on
  BOTH legs (row-wise h0 identity worst 2.1e-16).
- h0 freestream -> col 0: rises 39.9% (3.222e6 -> 4.508e6 J/kg).
  The non-closure does NOT close like the #62 duct ledger (2.8e-5).
  Localized at the inlet, where the supersonic_inflow boundary condition
  is inconsistent with the shocked subsonic state it produces at the lip.
  Resolving it needs a redesigned inlet (subsonic-inflow boundary matched
  to the post-shock state, or inlet geometry containing the shock outside
  the marched domain) — beyond reuse, stop-line taken.
- verdict: bounded/partial. Stated plainly in the receipts and the claim
  register, not fixed, not tuned away.

### cold-vs-reacting control
- cold leg carries no species state (pure perfect gas, eos = perfect,
  chemistry off); reacting leg carries combustion composition (OH max
  3.9e-02, exit H2O 0.0450).
- reacting leg DECELERATES the nozzle flow relative to the cold leg at
  the same geometry: cold exit flux mach 2.167 vs reacting 1.642 — the
  Rayleigh thermal-choking signature of heat release, the honest proof
  the combustion leg differs from cold.
- both legs' per-row h0 identities close row-wise.

### settledness: quasi-steady, not converged
- run-log tail (steps 6400..8000): rho_ratio spread 3.8e-4, p_peak
  spread 9.1e-4 — far below the 2% gate band, shock breathing settled out.
- the 8000-step state is QUASI-STEADY. No claim requires zero-residual
  convergence; the gate pins the band.

## 4. wall heat duty

q_wall = 0 W/m^2 is structural: inviscid euler_axi with adiabatic slip
walls (no wall_temperature, no viscosity). The wetted contour length is
1.013 m for context; the flux through it is zero because the wall is
adiabatic. A real ramjet wall duty needs a viscous cooled-wall case
(engine-wall-bracket pattern), out of scope for this receipt.

## 5. what is NOT claimed

- no validation against experiment or analytic performance; this is a
  marched receipt of the solver's own flowpath physics.
- no wall heat duty: adiabatic slip walls, inviscid. q_wall = 0 is
  structural, not measured heat transfer.
- no inlet unstart/starting transient study, no fuel-injector modeling:
  the single-stream approximation #58 named stands.
- no converged-residual claim: quasi-steady at 8000 steps.
- the net-thrust number is the march's exit-plane momentum+pressure
  statement at this grid and contour; it is gated bitwise, not validated.

## 6. reproduction

    python3 cases/ramjet-axisymmetric/gates.py

Exit 0 = PASS: 12 checks over the committed receipts plus 6 end-to-end
disk controls (tamper a receipt -> child exits 1; md5-verified byte-exact
restore -> child exits 0). Wired into `tools/case_gates.sh` as
"cases/ramjet-axisymmetric committed". receipts/SOURCES.md5 covers every
receipt (`md5sum -c receipts/SOURCES.md5`).

The march itself needs the built solver; the gate does not. Run products
(vtk fields, run-log, progress, report) are gitignored local artifacts;
the committed record is in `receipts/`.
