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
    case-sweep-{1200,2400,3600}.toml
                         the frequency sweep: the same drive at three
                         frequencies, each budgeted for >= 2 clean drive
                         periods after the startup transient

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
    receipts/sweep/           the frequency sweep: per-frequency history.csv +
                              run-log.csv, and sweep.json (the transfer
                              function + the resolve/unresolve verdict)
    receipts/SOURCES.md5      every committed file's md5

The marched VTK and restart are gitignored by policy; the text receipts
carry reproducibility. Re-derive with:

    python3 extract.py <run-dir> case-driven.toml   # history.csv
    python3 driven_post.py                          # driven.json
    python3 gates.py                                # six driven + ten sweep checks

## Gate

    python3 gates.py

The driven record carries six checks: the drive factor follows the
solver's modulation rule exactly inside and outside the on-window (worst
error 5e-10), the drive bites, the response stays bounded around the
choked-flow baseline (0.944..1.003 of 3.836 kg/s), the mass flow carries a
fundamental at the drive frequency, the off-tail window re-settles under
the solver's own stationarity rule (the growth-rate sign is decay), and
the posted `driven.json` re-derives from `history.csv` bit-exactly. Two
negative controls bite (PROVENANCE.md section 5).

The frequency sweep carries ten more checks (`sweep_gates.py`, run through
`gates.py` check 6): the drive contract at every frequency, the clean
window at least two periods, the bounded response, the bitwise
re-derivation, and the verdict consistency, plus four negative controls:
shuffled drive (none of 50 permutations resolves), injected resonance (the
machinery recovers a known tone riding the chamber's drift), off-resonance
floor (no peak is fabricated), and the Crocco n-tau round-trip (PROVENANCE
section 8.4).

What this case does NOT claim: a resolved resonant gain or an n-tau pair.
The sweep ran at 1200, 2400 and 3600 Hz at a = 1% and the response stays
at the chamber's own broadband level at every frequency (best SNR 0.56
against a 2.0 threshold), so the gain and the pair stay withheld. The
high-amplitude rung then ran the same contract at the commissioned
a = 3% and 5% (1200/2400 Hz, 4 clean periods): still unresolved at both
amplitudes — the 5% ring clears the SNR bar (2.25) but shows no peak,
and the harmonic check certifies the response stays linear over
3%..5% (harmonic amplitudes amplitude-invariant: no saturation at 5%).
The a = 5% bracket then ran its third point (3600 Hz), the resolver the
2-point rung named: still withheld, now on a non-degenerate fit (best
|G| 0.0723 vs median 0.0630, 1.15x against the 1.5x peak threshold; the
3-point phase line is incoherent, fitted tau -10.6 us unphysical). A
longer record at fixed amplitude is the remaining stated resolver,
unrun. This rung gates the drive contract, the bounded response, the
growth-rate sign, and the sweeps' honest negatives. The receipts and the
full accounting live in PROVENANCE.md (section 8 for the sweep, section 9
for the high-amplitude rung, section 10 for the a = 5% bracket).