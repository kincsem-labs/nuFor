# engine-integrated-legs

The legged twin of `engine-integrated`: the same integrated engine march
(injector, chamber, converging, throat, Rao bell eps=4, clustered cut-cell
grid) with the wall legs engaged — a 400 K radiating wall and a 2000 W/m2K
film coefficient on the cut-cell combustion lane. The march pays a wall duty,
and the case posts marched thrust and wall heat flux.

## Run

    nufor run case.toml

The settle detector fires at step 53 (window 12, warmup 40, tolerance
2.0 sigma, decision mode). Wall: 11 s on the bench box.

## The posts

Thrust (`thrust.py` -> `receipts/thrust.json`), the chamber-throat
convention: 11788 N, Cf 1.2419, Isp 278.3 s. Wall heat flux (the solver's
own duty row, `wall-duty.csv`): 1.008 MW total at the settled state —
0.137 conductive, 0.663 radiative, 0.473 film.

## Receipts

    receipts/history.csv    per-step sonic mass flow (interval_steps=1 march)
    receipts/profile.csv    settled column states
    receipts/settled.json   settled-state summary
    receipts/thrust.json    the thrust post
    receipts/STDOUT.txt     the canonical march's verdict line
    wall-duty.csv           the solver's wall duty row
    receipts/SOURCES.md5    every committed file's md5

The restart binary and the marched VTK are gitignored by policy; the text
receipts and the manifest carry reproducibility. Four independent marches
wrote the same restart, md5 4d45782b385f7f6c6deb3d06ee945098.

## Gate

    python3 gates.py

Fourteen checks on the committed text artifacts: the detector fired, the
window qualifies under the ported stationarity rule, the re-derived fire
step sits within one of the recorded one (the :.6e snapshots and the
residual screen bound the replay; PROVENANCE.md section 5), the contracts
hold (throat area 1.83% off analytic, chamber subsonic, exit supersonic,
steady mdot, pressure ordering), the thrust post re-derives bit-exactly,
and the wall-duty row checks sign, window placement and surface
temperature. Four negative controls bite (PROVENANCE.md section 4).

Method chain, the mu coupling, the conjugate-leg exclusion, and the
honest negatives live in PROVENANCE.md.