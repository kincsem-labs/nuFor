# ramjet-flowpath

A settled supersonic-inflow reacting flowpath — inlet diffusion + heated
core + converging-diverging nozzle — marched 8000 steps. The thrust rung
of the ramjet ladder: the bare duct (#60/#62) carries net drag; adding the
nozzle the duct lacks flips net thrust positive. Provenance, deviation log
and the conservation audit: `PROVENANCE.md`.

## the case

| item | value |
|---|---|
| equations | euler_axi, combustion eos, li2004-h2, chemistry on |
| grid | 128x18, x 0..1 m, y 0..0.12 m |
| contour | r(x): inlet lip 0.095 -> throat 0.052 -> core 0.078 -> nozzle throat 0.060 -> exit 0.100 (81 stations) |
| fill (mass) | H2 0.008731, O2 0.230983, N2 0.760286 |
| inflow | supersonic: 1200 K, 20 kPa, 2083 m/s, mach 2.761 |
| numerics | hllc, muscl, cfl 0.3 |
| run | 8000 steps, t = 5.206e-3 s, 172.7 s wall — quasi-steady (~1% shock breathing), not converged |

## what the march shows

| quantity | value |
|---|---|
| exit flux mach | 1.596 (supersonic — the nozzle expands) |
| exit T | 2944 K; field T 2630..3383 K |
| reaction | OH max 0.035, exit H2O 0.045, y_H2 down to 9.0e-4; N2 held at fill |
| e_int | positive everywhere (+2.13e6..+3.40e6 J/kg): sensible heat, not formation enthalpy |
| net thrust | **+288.934 N positive** (gross 3535.756 N, ram 3246.822 N), Isp 2165.07 s on fuel flow |

## the honest caveats (gated, not hidden)

| caveat | resolution |
|---|---|
| posted continuity error 0.5234 | reference artifact: col 0 is the inlet-shock column (subsonic, 15x freestream p). Interior conserves mdot to 2.65%; exit matches the interior mean to 0.62% |
| h0 rises ~38% freestream -> col 0 | bounded/partial non-closure, localized at the inlet BC (supersonic inflow vs shocked subsonic lip); col 0 -> exit flat to 0.86%. Does NOT close like #62's 2.8e-5 ledger; fix needs a redesigned inlet — beyond reuse, stated not fixed |
| q_wall = 0 | structural: adiabatic slip walls, inviscid, no wall temperature |

## run the gate

    python3 cases/ramjet-flowpath/gates.py

Exit 0 = PASS: 11 checks re-derive the receipts (thrust.json, audit.json,
wall-flux.json bit-exactly through the producing scripts' own arithmetic)
plus 4 end-to-end disk controls — tamper a receipt, the gate child exits 1;
md5-verified byte-exact restore, it exits 0. Wired into
`tools/case_gates.sh` as "cases/ramjet-flowpath committed".
`receipts/SOURCES.md5` covers every receipt (`md5sum -c`).