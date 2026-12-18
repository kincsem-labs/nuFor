# Provenance - absolute-cf diagnosis

Diagnosis behind the "absolute cf vs in-band DNS" finding of PR #36:
why does the solver sit above the staged JAXA/KTH references, and what
of that is fixable? Analysis-only: no solver code changed, no march
rerun, zero new simulation CPU. Every input is either the frozen
`cases/uplus-validation/data/` receipt set (md5-manifested, checked
byte-for-byte by the gate) or the derivation script next door.

## Inputs

- Frozen sim columns and grid: `../uplus-validation/data/`
  (`sim_profiles_t6.csv`, `sim_stations_t6.csv`, `grid_wallnormals.csv`).
  MANIFEST.md5 verified intact at gate time (23 files).
- Staged references: the four JAXA ZPG-TBL files and the two KTH Li et
  al. mean files staged verbatim by PR #36 (fetch dates, URLs, md5s and
  citations live in `../uplus-validation/PROVENANCE.md`; nothing new
  was fetched for this case, so no new access dates are recorded).
- Derivation: `scripts/derive_cf_diagnosis.py` (stdlib, offline,
  deterministic; byte-identical reruns asserted by the gate).

## Experiment log

| step | what ran | wall time | outcome |
|------|----------|-----------|---------|
| explore1-7 (scratch, pre-case-dir) | quadrature audit, extraction replication, ref parsing, settle-fit probes | ~2 min total | located the thickness-quadrature defect; confirmed cf replication to 1e-7 |
| quad_cert | analytic-profile certification of three quadrature rules | <1 s | published rule -52..-54 pct low; trap/hermite <0.35 pct |
| derive_cf_diagnosis.py v1..v4 | full table generation incl. estimator machinery | ~1 s per run | final 11-table set; one dead end removed (see below) |

Dead end, recorded for audit: the first u* decomposition attempt fitted
the log-layer amplitude directly on the references' plus-unit rows with
a bracketed golden-section search. Two defects surfaced: plus-unit rows
carry no independent amplitude information once u* has been scaled out
(the fit recovered garbage at rms 16 u+), and the bracket locked onto
its edge from half the seeds. Replaced by (a) a fixed-point least-squares
amplitude fit certified on planted ground truth to 4.7e-12 pct relative
(`tables/ustar_estimator_certification.csv`), and (b) a free
slope+intercept calibration line on the reference profiles themselves
(`tables/loglayer_shape_refs.csv`) instead of pretending fixed constants
are neutral on that family.

## Tier decisions (per commission)

- TIER 0: run in full, from frozen CSVs only. Zero march CPU.
- TIER 1: DECLINED. Stop-line "TIER 0 fully explains the gap: no
  marches". Measured facts leave no artifact candidate standing:
  extraction replicates to 1.4e-7, the wall is resolved (y+ 0.56-0.68,
  sublayer linear within 0.2 pct), and the internal momentum budget
  closes on the filtered arm (grad/integral 1.00-1.28). A t=6->8
  extension or first-cell halving could only move cf within the +/-6 pct
  late-march spread already measured in the frozen cf series, an order
  of magnitude short of a 60-80 pct gap; neither projection justifies
  spending shared-box CPU. Nothing else was skipped silently.
- TIER 2: NO CODE CHANGE. The only concrete defect found (the thickness
  quadrature) lives in the analysis tool of the sibling case, not in
  crates/. Changing `../uplus-validation/analyze.py` would move frozen
  published tables owned by another settled lane; the corrected values
  ship here alongside the defect certification instead. No SA constant
  was touched.

## Findings carried by the tables

| table | finding |
|-------|---------|
| quadrature_certification.csv | published thickness rule is a half-right-endpoint sum despite its "trapezoid" docstring: -54.3 / -51.9 pct low on two analytic shapes; corrected rules recover them within 0.35 pct |
| extraction_crosscheck.csv | solver cf route replicated to 1.4e-7 rel; 3-pt Lagrange == 2-pt weights exactly; 4-pt stencil within 1.4 pct; corrected Re_theta 666/1134/1788 (published 303/516/821) |
| self_consistency.csv | cf vs Schlatter fit at each arm's own corrected Re_theta: +66/+66/+79 pct (filtered); theta runs 1.19-1.35x the equilibrium trend |
| wall_resolution.csv | first-cell y+ 0.56-0.68; filtered sublayer linear within 0.17 pct |
| admissibility.csv | overshoot rule: filtered 3/3 admissible; unfiltered 1/3 (mid 1.046, downstream 1.303 U_inf); theta-sign flips between quadrature schemes at the downstream unfiltered station, so theta-sign is NOT used as a discriminator |
| structure_vs_refs.csv | corrected-H 1.33-1.44 vs JAXA-int 1.47-1.49; dstar ratio 0.91-0.97 (filtered); cf/JAXA at corrected Re_theta 1.59-1.68 (gap WIDENS vs the +36..+49 pct published at understated Re_theta) |
| ustar_estimator_certification.csv | planted-truth recovery worst 4.7e-12 pct over 3 amplitudes x 3 seeds |
| loglayer_shape_refs.csv | canonical log-law slope on the staged refs spans 1.03..1.40 x 1/kappa: fixed-constant log fits are NOT shape-neutral on this reference family |
| wall_shear_routes.csv | log-window amplitude vs wall-gradient u*: 0.79-0.81 (filtered), 0.65-0.86 (unfiltered); read jointly with the calibration row above, not standalone |
| layer_structure_matched_yplus.csv | filtered u+ sits 18-33 pct below the ref mean at every matched y+ from 15 to 300 |
| jaxa_h_validation.csv | JAXA integrated H vs KTH provided H: -1.1 / -0.5 pct (carried over from the #36-era check, recomputed here) |

## Mechanism verdict (what the receipts support)

Not extraction (replicated exactly), not wall resolution (measured),
not quadrature (fixing it widens the matched-Re_theta gap). What remains
is a layer-structure difference: the SA-filtered layer carries H ~ 1.33-1.44
against DNS 1.47-1.51, delta* 3-9 pct thin, and a matched-y+ u+ deficit of
18-33 pct through the overlap region, while its own von Karman budget
closes internally. Read plainly: the closure produces a self-consistent
boundary layer whose near-wall momentum content differs from the DNS
family; the absolute cf offset is a model-form property at this Reynolds
range, not a bookkeeping error. Confidence high on the eliminations
(measured, certified); moderate on the positive model-form attribution,
which is inferential from the eliminated set plus the internal-budget
closure.
