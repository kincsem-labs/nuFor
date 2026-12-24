# combustion-stability

The driven half of the combustion-stability rung. The chamber is the
bracket's adiabatic reference leg (`case-baseline.toml` is byte-identical
to `../engine-wall-bracket/wall-adiabatic.toml`); this case drives it by
oscillating the reservoir-inflow stagnation pressure, pt(t) = pt*(1 +
a*sin(2*pi*f*t)), at the chamber's own ring frequency, then reads the
throat mass-flow response. The zero-amplitude half of the experiment —
a = 0 must be bit-identical to the unforced march — is held by a Rust
gate, `crates/nufor-cli/tests/combustion_stability_gate.rs`, which runs
with the rest of `cargo test --workspace`.

## Cases

    case-baseline.toml   the unforced reference leg (settles, drives nothing)
    case-driven.toml     the driven experiment: 1% of pt at 1200 Hz for one
                         period, then off, with a decay tail

The driven case is the baseline plus a `[boundaries.modulation]` block and
a driven step budget; the physics, mesh, initial condition and body are
unchanged, so the only difference from the reference leg is the drive.

## Run

    nufor run case-driven.toml

The settle detector fires at step 52 on the unforced leg (window 12,
warmup 40, tolerance 2.0 sigma, decision mode); the driven march runs to
step 9000, one drive period on plus a decay tail. Wall: 88 min on the
bench box for the full driven record.

## Receipts

    receipts/history.csv      per-snapshot throat mass flow + drive factor
    receipts/driven.json      the driven-experiment post (driven_post.py)
    receipts/STDOUT.txt       the driven march's verdict
    receipts/settle/          the settle verdict on the unforced leg
    receipts/SOURCES.md5      every committed file's md5

The marched VTK and restart are gitignored by policy; the text receipts
carry reproducibility. Re-derive with:

    python3 extract.py <run-dir> case-driven.toml   # history.csv
    python3 driven_post.py                          # driven.json
    python3 gates.py                                # six checks

## Gate

    python3 gates.py

Six checks on the committed record: the drive factor follows the solver's
modulation rule exactly inside and outside the on-window (worst error
5e-10), the drive bites, the response stays bounded around the choked-flow
baseline (0.944..1.003 of 3.836 kg/s), the mass flow carries a fundamental
at the drive frequency, the off-tail window re-settles under the solver's
own stationarity rule (the growth-rate sign is decay), and the posted
`driven.json` re-derives from `history.csv` bit-exactly. Two negative
controls bite (PROVENANCE.md section 5).

What this case does NOT claim: a resolved resonant gain or an n-tau pair.
One drive period cannot separate a resonance from the chamber's own
broadband ring; the lock-in sits at the ring's noise level. The method
note (`../../docs/research/combustion-stability-method.md`) sketches the
multi-frequency sweep that would resolve it; this rung gates the drive
contract, the bounded response, and the growth-rate sign, and defers the
gain. The honest negatives live in PROVENANCE.md.