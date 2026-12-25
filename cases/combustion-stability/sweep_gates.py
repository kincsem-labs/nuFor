#!/usr/bin/env python3
"""the frequency-sweep gate.

the sweep rung drives the settled chamber (PR #61's case-driven contract,
amplitude held at a = 0.01) at several frequencies bracketing the chamber's
ring and reads the throat mass-flow lock-in per frequency, assembling the
transfer function |G(omega)| and phase. this gate holds the sweep on the
committed receipts and re-derives everything from them bitwise, on the
standard library alone, through the same pure computation the post ran
(sweep_post.compute_frequency / assemble / fit_n_tau).

the checks:

- the drive contract per frequency: the committed drive factor equals the
  solver's modulation rule (crates/nufor-core/src/feed_system.rs) to
  tolerance inside and outside the on-window.
- the drive bites per frequency: the factor leaves 1 inside the window.
- the response stays bounded per frequency: the throat mass flow stays in a
  band around the bracket's choked-flow baseline over the whole record.
- the clean window per frequency spans at least two drive periods after the
  startup transient is dropped (the brief's minimum; one period overstates
  via the transient, PR #61 PROVENANCE section 6).
- the posted sweep.json re-derives from the committed history.csv files:
  every numeric field recomputed equals the receipt's digits exactly.
- the verdict is consistent with the re-derived criteria: the posted
  resolved/withheld state matches what the SNR and peak criteria say, and
  the n-tau field is present iff the verdict is resolved.
- negative control, shuffled drive: EVERY record's clean-window response,
  shuffled (fixed seed base) and re-assembled as a full sweep, must not
  reproduce the verdict. the demand branches on the real data: when the real
  verdict is resolved, the real best SNR must beat every shuffled draw (the
  resolution is coherence, not the value distribution -- shuffling preserves
  the distribution, so a strong tone leaves residual incoherent amplitude and
  an unbranchable "no draw resolves" would be false on strong data); when the
  real verdict is unresolved, no shuffled draw may resolve (the gate is not
  trigger-happy).
- negative control, injected resonance (anti-vacuity): a fully synthetic
  two-frequency sweep built from the ring record's own time grid and off-tail
  noise, with a coherent tone of KNOWN amplitude and phase at the ring
  frequency plus a noise-only record at twice it, must flip the verdict to
  RESOLVED with the amplitude and phase recovered. this control is independent
  of the committed data's verdict: an always-unresolved gate fails here, and
  the recovery proves the machinery measures a real resonance, not merely
  withholds.
- negative control, off-resonance: the fundamental fitted at harmonics and
  subharmonics of every drive tone must stay at the chamber's own broadband
  level; a fit that fabricates peaks anywhere would fail here.
- the Crocco fit round-trip: fit_n_tau recovers a synthetic (n, tau) pair
  fed through the transfer function exactly, so the fit machinery the
  resolved branch would use is certified before any n-tau claim rests on it.

usage:
    python3 sweep_gates.py
"""
import json
import math
import os
import random
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
SWEEP_DIR = os.path.join(RECEIPTS, "sweep")
SWEEP_JSON = os.path.join(SWEEP_DIR, "sweep.json")

sys.path.insert(0, HERE)
import driven_post  # noqa: E402
import sweep_post  # noqa: E402

# contract tolerances, each with its measured source in PROVENANCE.md
DRIVE_CONTRACT_TOL = 1.0e-6   # the factor matches the solver's rule to ~5e-10
MDOT_MIN_OVER_BASELINE = 0.85  # PR #61 measured 0.944; margin for a bounded march
MDOT_MAX_OVER_BASELINE = 1.10  # a runaway or collapse would leave this band
MIN_CLEAN_PERIODS = 2.0        # the brief's minimum clean drive periods
SHUFFLE_DRAWS = 50             # the shuffled-drive control's draw count
SHUFFLE_SEED = 20261224        # fixed: the control is reproducible digit-for-digit
HARM_TOL = 4.0                 # harmonic amplitudes stay below 4x the noise floor
INJECT_AMP = 0.05              # kg/s, the anti-vacuity injection amplitude (~1.3% of mean)
INJECT_PHASE_DEG = -60.0       # the injected tone's phase, drive-relative convention
INJECT_AMP_TOL = 0.25          # the injection must be recovered within 25%
INJECT_PHASE_TOL = 20.0        # ... and within 20 degrees
# the secular re-equilibration drift the anti-vacuity injection rides on,
# kg/s per s. the real records carry 33..48 kg/s/s of common-mode seed
# relaxation (the mean climbs ~1% over the clean window and keeps climbing
# after drive-off). the injection adds the SAME drift on top of the tone, so
# the control certifies the exact condition the data is in: a real resonance
# present WHILE the chamber drifts is still recovered -- detrending removes
# the nuisance without hiding the signal.
INJECT_DRIFT_SLOPE = 40.0      # kg/s/s, mid-range of the measured 33..48


def same_number(a, b):
    """exact digit equality for the re-derivation check (bools exact too)."""
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b or a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return a == b
    return a == b


def diff_tree(mine, posted, path=""):
    """the first leaf where the re-derived tree differs from the posted one."""
    if isinstance(mine, dict) and isinstance(posted, dict):
        if set(mine) != set(posted):
            return f"{path}: key sets differ ({sorted(set(mine) ^ set(posted))})"
        for k in mine:
            d = diff_tree(mine[k], posted[k], f"{path}.{k}" if path else k)
            if d:
                return d
        return None
    if isinstance(mine, list) and isinstance(posted, list):
        if len(mine) != len(posted):
            return f"{path}: lengths differ ({len(mine)} vs {len(posted)})"
        for i, (a, b) in enumerate(zip(mine, posted)):
            d = diff_tree(a, b, f"{path}[{i}]")
            if d:
                return d
        return None
    if isinstance(mine, float) or isinstance(posted, float):
        if not same_number(mine, posted):
            return f"{path}: {mine!r} != {posted!r}"
        return None
    if not same_number(mine, posted):
        return f"{path}: {mine!r} != {posted!r}"
    return None


def shuffle_all_records(mods_by_freq, freqs, seed):
    """shuffle every record's clean-window response, then re-assemble the whole
    sweep. shuffling ONE record in isolation leaves the peak criterion
    meaningless (a single frequency has no median to compare against), so the
    control destroys the coherence of the FULL sweep and runs the verdict on
    the shuffled set: a gate that still says resolved on a fully-incoherent
    sweep would call a resonance from noise alone.
    """
    rng = random.Random(seed)
    shuffled = []
    for f in freqs:
        rows, mod = mods_by_freq[f]
        shuffled.append(compute_frequency_shuffled(rows, mod, f, rng))
    return sweep_post.assemble(shuffled)


def compute_frequency_shuffled(rows, mod, freq, rng):
    """compute_frequency on a copy whose clean-window response is permuted."""
    clean_vals = []
    clean_slots = []
    first = rows[0][0]
    for i, (s, t, y, d) in enumerate(rows):
        if y is not None and d != 1.0 and s >= first + sweep_post.TRANSIENT_STEPS:
            clean_vals.append(y)
            clean_slots.append(i)
    vals = list(clean_vals)
    rng.shuffle(vals)
    slot_set = set(clean_slots)
    it = iter(vals)
    out = [
        (s, t, (next(it) if i in slot_set else y), d)
        for i, (s, t, y, d) in enumerate(rows)
    ]
    return sweep_post.compute_frequency(out, mod, freq)


def synthetic_sweep(rows_ref, mod_ref, amp, phase_deg, seed):
    """a fully synthetic two-frequency sweep: a strong coherent tone at the
    ring frequency plus a noise-only record at a second frequency. the tone's
    amplitude and phase are known, so the anti-vacuity control can check the
    machinery RECOVERS them and FLIPS the verdict to resolved, independent of
    whether the committed data resolves. built from the reference record's own
    time grid and off-tail noise, so it exercises the real code path.
    """
    rng = random.Random(seed)
    rows = []
    start = mod_ref["start_time"]
    stop = mod_ref["stop_time"]
    f_ring = mod_ref["frequency_hz"]
    f_other = f_ring * 2.0
    psi = math.radians(phase_deg)
    # off-tail noise statistics from the reference record
    off = [y for _, t, y, _ in rows_ref if y is not None and t >= stop]
    noise = statistics.pstdev(off) if len(off) > 2 else 0.003
    mean = statistics.mean(off) if off else 3.82
    for s, t, _, _ in rows_ref:
        if t < start:
            y = mean - 0.04 + rng.gauss(0, noise)
            d = 1.0
        elif t < stop:
            # the ring record carries the tone ON TOP OF the chamber's secular
            # re-equilibration drift, exactly the condition the real data is
            # in: a real resonance present while the mean still climbs. the
            # detrending in compute_frequency must remove the drift and still
            # recover the tone, or the anti-vacuity control fails here.
            drift = INJECT_DRIFT_SLOPE * (t - start)
            y = (
                mean
                + drift
                + amp * math.cos(2.0 * math.pi * f_ring * t - psi)
                + rng.gauss(0, noise)
            )
            d = 1.0 + sweep_post.DRIVE_AMPLITUDE * math.sin(2.0 * math.pi * f_ring * t)
        else:
            y = mean + rng.gauss(0, noise)
            d = 1.0
        rows.append((s, t, y, d))
    mod_ring = {
        "amplitude": sweep_post.DRIVE_AMPLITUDE,
        "frequency_hz": f_ring,
        "start_time": start,
        "stop_time": stop,
    }
    rec_ring = sweep_post.compute_frequency(rows, mod_ring, f_ring)
    # the noise-only record: same grid, no tone, a different drive frequency
    rows2 = []
    for s, t, _, _ in rows_ref:
        if t < start:
            y = mean - 0.04 + rng.gauss(0, noise)
            d = 1.0
        elif t < stop:
            y = mean + rng.gauss(0, noise)
            d = 1.0 + sweep_post.DRIVE_AMPLITUDE * math.sin(2.0 * math.pi * f_other * t)
        else:
            y = mean + rng.gauss(0, noise)
            d = 1.0
        rows2.append((s, t, y, d))
    mod_other = {
        "amplitude": sweep_post.DRIVE_AMPLITUDE,
        "frequency_hz": f_other,
        "start_time": start,
        "stop_time": stop,
    }
    rec_other = sweep_post.compute_frequency(rows2, mod_other, f_other)
    return [rec_ring, rec_other], f_ring, f_other


def fit_at(rows, mod, freq):
    """the clean-window fundamental amplitude at an arbitrary frequency.

    detrended with the same sweep_post.detrend_linear the main lock-in fit
    uses, so the off-resonance control runs the identical arithmetic the
    receipt did: the chamber's slow re-equilibration drift is a near-DC
    nuisance that leaks into a short-window single-tone fit, and removing it
    here too is what makes the control comparable to the posted numbers.
    """
    start, stop = mod["start_time"], mod["stop_time"]
    on_rows = [(s, t, y) for s, t, y, _ in rows if y is not None and start <= t < stop]
    clean_from = rows[0][0] + sweep_post.TRANSIENT_STEPS
    clean = [(t, y) for s, t, y in on_rows if s >= clean_from]
    if len(clean) < 10:
        return None
    ts = [t for t, _ in clean]
    ys = [y for _, y in clean]
    ys, _, _ = sweep_post.detrend_linear(ts, ys)
    A, B, mean = driven_post.fit_fundamental(ts, ys, freq)
    return math.hypot(A, B)


def run_checks(check):
    """run every sweep check, reporting through the caller's check(name, ok,
    detail). the committed case gate (gates.py) calls this so the case-gate
    suite runs the sweep gate through its own collector; the standalone
    main() below wraps it with its own."""
    freqs = sweep_post.sweep_frequencies()
    if not freqs:
        check(
            "the frequency sweep was run",
            False,
            "no swept frequencies under receipts/sweep/: the sweep was never run",
        )
        return
    with open(SWEEP_JSON) as handle:
        posted = json.load(handle)

    # re-derive every per-frequency record from the committed history files,
    # then rebuild the COMPLETE tree the post writes (the post's assemble
    # mutates each per-frequency record by adding its transfer entry before
    # serializing, so the copies here go through the same mutation).
    per_freq = []
    mods = {}
    for f in freqs:
        ftag = str(int(round(f)))
        rows = sweep_post.read_history(os.path.join(SWEEP_DIR, ftag, "history.csv"))
        mod = sweep_post.read_modulation(os.path.join(HERE, f"case-sweep-{ftag}.toml"))
        mods[f] = (rows, mod)
        per_freq.append(sweep_post.compute_frequency(rows, mod, f))
    mine_per = [dict(r) for r in per_freq]
    mine_summary = sweep_post.assemble(mine_per)
    mine = {
        "case": "combustion-stability frequency sweep",
        "drive_amplitude": sweep_post.DRIVE_AMPLITUDE,
        "transient_steps_dropped": sweep_post.TRANSIENT_STEPS,
        "frequencies_hz": freqs,
        "per_frequency": mine_per,
        "summary": mine_summary,
    }

    # 1. the drive contract, the bite, the bounded response, the clean window.
    worst_contract = 0.0
    all_bounded = True
    all_bite = True
    min_clean = min(
        (r["clean_window"]["clean_periods"] for r in per_freq), default=0.0
    )
    for r in per_freq:
        wc = max(
            r["drive_contract"]["worst_error_inside_on_window"],
            r["drive_contract"]["worst_error_outside_on_window"],
        )
        worst_contract = max(worst_contract, wc)
        resp = r["response"]
        if not (MDOT_MIN_OVER_BASELINE <= resp["mdot_min_over_baseline"]
                <= resp["mdot_max_over_baseline"] <= MDOT_MAX_OVER_BASELINE):
            all_bounded = False
        # the bite: the on-window factor spans +/- the amplitude
        ftag = str(int(round(r["frequency_hz"])))
        rows, mod = mods[r["frequency_hz"]]
        start, stop = mod["start_time"], mod["stop_time"]
        span = max(
            (abs(d - 1.0) for _, t, _, d in rows if start <= t < stop), default=0.0
        )
        if span <= 0.5 * mod["amplitude"]:
            all_bite = False
    check(
        "the drive factor follows the solver's rule at every frequency",
        worst_contract <= DRIVE_CONTRACT_TOL,
        f"worst error {worst_contract:.2e} over {len(freqs)} frequencies "
        f"(tolerance {DRIVE_CONTRACT_TOL:.0e})",
    )
    check(
        "the drive bites at every frequency",
        all_bite,
        f"the on-window factor spans +/-1% of pt at each of {freqs}",
    )
    check(
        "the response stays bounded at every frequency",
        all_bounded,
        f"mdot stays in {MDOT_MIN_OVER_BASELINE}..{MDOT_MAX_OVER_BASELINE} of the "
        f"{driven_post.BASELINE_MDOT} kg/s baseline over every record",
    )
    check(
        "the clean window spans at least two drive periods per frequency",
        min_clean >= MIN_CLEAN_PERIODS - 0.01,
        f"shortest clean window {min_clean:.3f} periods "
        f"(minimum {MIN_CLEAN_PERIODS}; the 50-step snapshot grid quantizes the "
        f"span, so the margin is reported, not hidden)",
    )

    # 2. the posted receipt re-derives bitwise from the committed records.
    d = diff_tree(mine, posted)
    check(
        "the posted sweep.json re-derives from the committed history bitwise",
        d is None,
        d if d else f"every field of {len(freqs)} per-frequency records and the "
        f"summary recomputed from history.csv equals the receipt's digits",
    )

    # 3. the verdict is consistent with the re-derived criteria.
    v_post = posted["summary"]["verdict"]
    v_mine = mine["summary"]["verdict"]
    consistent = (
        v_post["resolved"] == v_mine["resolved"]
        and v_post["snr_criterion_met"] == v_mine["snr_criterion_met"]
        and v_post["peak_criterion_met"] == v_mine["peak_criterion_met"]
    )
    n_tau_present = v_post.get("n_tau_fit") is not None
    check(
        "the posted verdict matches the re-derived criteria",
        consistent and n_tau_present == bool(v_mine["resolved"]),
        f"resolved={v_post['resolved']}, best SNR "
        f"{posted['summary']['snr']['best_snr']:.3f} at "
        f"{posted['summary']['snr']['best_frequency_hz']:g} Hz, n-tau fit "
        f"{'present' if n_tau_present else 'withheld'} (matches the verdict)",
    )

    # 4. negative control: the shuffled drive cannot reproduce the verdict.
    # SHUFFLE_DRAWS independent permutations of EVERY record's clean-window
    # response, re-assembled as a full sweep each time. the control branches on
    # whether the real data actually carries a peak, because shuffling preserves
    # the value distribution: a strong real tone leaves residual INCOHERENT
    # amplitude (a permutation still projects ~ tone/sqrt(N) onto the drive
    # frequency), so "no draw resolves" is only the right demand when the real
    # data has no tone. the scenario-independent form:
    #   - real verdict resolved  -> the real best SNR must exceed EVERY shuffled
    #     draw's best SNR (a coherence margin). a resolution any permutation of
    #     the same values could reproduce is not coherence-driven.
    #   - real verdict unresolved -> NO shuffled draw may resolve. a gate that
    #     calls a resonance out of fully-incoherent data is trigger-happy.
    # the seed base is fixed, so the draw set is reproducible digit-for-digit.
    real_best_snr = mine_summary["snr"]["best_snr"]
    shuf_best_snr = 0.0
    shuf_resolved_draws = 0
    for draw in range(SHUFFLE_DRAWS):
        s = shuffle_all_records(mods, freqs, SHUFFLE_SEED + draw)
        shuf_best_snr = max(shuf_best_snr, s["snr"]["best_snr"])
        if s["verdict"]["resolved"]:
            shuf_resolved_draws += 1
    if v_mine["resolved"]:
        ok = real_best_snr > shuf_best_snr
        detail = (
            f"resolved: the real best SNR {real_best_snr:.2f} exceeds every one of "
            f"the {SHUFFLE_DRAWS} full-sweep permutations' best (worst shuffled "
            f"{shuf_best_snr:.2f}, margin {real_best_snr - shuf_best_snr:+.2f}); "
            f"the resolution is drive-response coherence, not the value distribution"
            if ok
            else f"resolved, but a shuffled draw matched/beat the real SNR "
            f"({shuf_best_snr:.2f} vs {real_best_snr:.2f}): the verdict is not "
            f"coherence-driven"
        )
    else:
        ok = shuf_resolved_draws == 0
        detail = (
            f"unresolved: none of the {SHUFFLE_DRAWS} full-sweep permutations "
            f"(seeds {SHUFFLE_SEED}..{SHUFFLE_SEED + SHUFFLE_DRAWS - 1}) resolves; "
            f"worst shuffled SNR {shuf_best_snr:.2f} stays under the "
            f"{sweep_post.RESOLVE_SNR:g} threshold -- the gate does not call a "
            f"resonance out of incoherent data"
            if ok
            else f"unresolved, but {shuf_resolved_draws} shuffled draw(s) resolved: "
            f"the gate would call a resonance without coherence"
        )
    check("the shuffled-drive control cannot reproduce the verdict", ok, detail)

    # 5. negative control: the injected resonance flips the verdict (anti-vacuity).
    # a fully synthetic two-frequency sweep is built from the ring record's own
    # time grid and off-tail noise: a strong coherent tone at the ring
    # frequency plus a noise-only record at twice that frequency. the tone's
    # amplitude and phase are known a priori, so this control is independent
    # of the committed data's verdict: an always-unresolved gate would fail
    # here, and the recovered amplitude/phase prove the machinery reads a real
    # resonance correctly rather than merely withholding.
    ring_f = min(freqs, key=lambda f: abs(f - 1189.6))
    rows_ref, mod_ref = mods[ring_f]
    syn_recs, f_ring, f_other = synthetic_sweep(
        rows_ref, mod_ref, INJECT_AMP, INJECT_PHASE_DEG, SHUFFLE_SEED
    )
    s = sweep_post.assemble(syn_recs)
    inj_amp = syn_recs[0]["lockin"]["amplitude_kg_s"]
    inj_phase = syn_recs[0]["lockin"]["phase_vs_drive_deg"]
    # the injected tone y += amp*cos(wt - psi) fits as A=amp*cos(psi),
    # B=amp*sin(psi), and the receipt's convention adds 90 degrees.
    expect_phase = INJECT_PHASE_DEG + 90.0
    amp_ok = abs(inj_amp - INJECT_AMP) <= INJECT_AMP_TOL * INJECT_AMP
    phase_ok = abs(((inj_phase - expect_phase + 180) % 360) - 180) <= INJECT_PHASE_TOL
    check(
        "the injected-resonance control flips the verdict to resolved",
        s["verdict"]["resolved"] and amp_ok and phase_ok,
        f"a synthetic {INJECT_AMP} kg/s tone at {f_ring:g} Hz (phase "
        f"{INJECT_PHASE_DEG:g} deg) over the chamber's own noise and drift: the verdict "
        f"flips to resolved={s['verdict']['resolved']}, amplitude recovered "
        f"{inj_amp:.4f} kg/s (within {INJECT_AMP_TOL:.0%}), phase {inj_phase:.1f} deg "
        f"(expected {expect_phase:.1f} within {INJECT_PHASE_TOL:g} deg) -- the "
        f"machinery sees and measures a real resonance when one is there",
    )

    # 6. negative control: off-resonance fits stay at the chamber's own level.
    # the fundamental is fitted at the harmonics and subharmonics of every
    # swept drive frequency, away from each record's own drive tone. a fit
    # that fabricates peaks anywhere (a leaky or ill-conditioned fit) would
    # show amplitude there; the chamber's real response does not. the
    # tolerance is generous (4x the noise floor) because a real chamber's
    # broadband is not perfectly flat, but a fabricated peak would clear it.
    worst_off = 0.0
    worst_off_desc = ""
    for r in per_freq:
        f = r["frequency_hz"]
        rows, mod = mods[f]
        floor = r["off_tail"]["ripple_pct_of_mean"] / 100.0 * r["lockin"]["mean_mdot_kg_s"]
        for off_f in (f / 2.0, f * 2.0, f * 3.0):
            amp = fit_at(rows, mod, off_f)
            if amp is None:
                continue
            ratio = amp / floor if floor > 0 else float("inf")
            if ratio > worst_off:
                worst_off = ratio
                worst_off_desc = f"{off_f:g} Hz on the {f:g} Hz record"
    check(
        "the off-resonance control stays at the chamber's own broadband level",
        worst_off <= HARM_TOL,
        f"the fundamental fitted at harmonics/subharmonics away from every "
        f"drive tone ({worst_off_desc} is the worst) reaches {worst_off:.2f}x "
        f"the off-tail noise floor (tolerance {HARM_TOL:g}x): no peak is "
        f"fabricated anywhere",
    )

    # 7. the Crocco fit round-trip: certify the fit before any n-tau claim.
    n_true, tau_true = 2.5, 3.0e-4
    test_freqs = [1000.0, 1200.0, 1400.0, 1600.0, 2400.0]
    gains, phases = [], []
    for tf in test_freqs:
        w = 2.0 * math.pi * tf
        re_ = n_true * (1.0 - math.cos(w * tau_true))
        im_ = n_true * math.sin(w * tau_true)
        gains.append(math.hypot(re_, im_))
        phases.append(math.degrees(math.atan2(im_, re_) + math.pi / 2.0))
    fit = sweep_post.fit_n_tau(test_freqs, gains, phases)
    rt_ok = (
        fit.get("n") is not None
        and abs(fit["n"] - n_true) <= 0.01 * n_true
        and abs(fit["tau_s"] - tau_true) <= 0.01 * tau_true
    )
    check(
        "the Crocco n-tau fit round-trips a synthetic pair exactly",
        rt_ok,
        f"n={n_true}, tau={tau_true*1e6:.0f} us fed through the transfer "
        f"function come back n={fit.get('n'):.4f}, tau={fit.get('tau_s', 0)*1e6:.2f} us "
        f"(within 1%); the fit the resolved branch would use is certified",
    )


def main():
    failures = []

    def check(name, ok, detail):
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}")
        if not ok:
            failures.append(name)

    run_checks(check)
    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())