#!/usr/bin/env python3
"""
Per-scenario views of a run_mc.py campaign: each scenario is read with the metrics that answer ITS
question, broken down by the input it varies (pointing error is not the right yardstick for a reboot).

    python3 tools/mc/views.py mc_kick.csv            # markdown to stdout
    python3 tools/mc/views.py mc_kick.csv --p95-limit 15

overnight.py puts these into SUMMARY.md. report_mc.py stays the generic report (percentiles of every
metric, sensitivities, worst runs). Standard library only.
"""
import argparse
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_mc import beta_deg  # noqa: E402  (same directory)

ORBIT_S = 5700.0


# ---------------- helpers ----------------
def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def fin(x):
    return math.isfinite(x)


def pct(xs, q):
    xs = sorted(x for x in xs if fin(x))
    if not xs:
        return float("nan")
    k = (len(xs) - 1) * q
    lo, hi = math.floor(k), math.ceil(k)
    return xs[lo] if lo == hi else xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def norm3(r, key):
    v = [f(r.get(f"{key}_{j}")) for j in range(3)]
    return math.sqrt(sum(x * x for x in v)) if all(fin(x) for x in v) else float("nan")


def frac(rs, pred):
    if not rs:
        return "-"
    k = sum(1 for r in rs if pred(r))
    return f"{k}/{len(rs)} ({100 * k / len(rs):.0f}%)"


def num(x, nd=0):
    return "-" if not fin(x) else f"{x:.{nd}f}"


def p50_90(rs, key, nd=0, fn=None):
    xs = [fn(r) if fn else f(r.get(key)) for r in rs]
    return f"{num(pct(xs, .5), nd)} / {num(pct(xs, .9), nd)}"


def p50_10(rs, key):
    xs = [100 * f(r.get(key)) for r in rs]
    return f"{num(pct(xs, .5), 1)} / {num(pct(xs, .1), 1)}"


def hit(r):       # the fault actually happened in this run (it is armed on pointing)
    return fin(f(r.get("event_t_s")))


def recovered(r):
    return fin(f(r.get("recover_s")))


# ---------------- metrics: name -> fn(rows, limit) -> cell text ----------------
M = {
    "runs": lambda rs, L: str(len(rs)),
    "hand-off <= 3 orbits": lambda rs, L: frac(rs, lambda r: f(r["handoff_s"]) <= 3 * ORBIT_S),
    "never handed off": lambda rs, L: frac(rs, lambda r: not fin(f(r["handoff_s"]))),
    "hand-off P50/P90 (s)": lambda rs, L: p50_90(rs, "handoff_s"),
    "acquire P50/P90 (s)": lambda rs, L: p50_90(rs, "acquire_s"),
    "settled p95 <= limit": lambda rs, L: frac(rs, lambda r: f(r["nadir_p95"]) <= L),
    "nadir p95 P50/P90 (deg)": lambda rs, L: p50_90(rs, "nadir_p95", 1),
    # all settled time (includes any B-dot drop) vs only while pointing
    "nadir RMS P50/P90 (deg)": lambda rs, L: p50_90(rs, "nadir_rms", 1),
    "nadir RMS pointing P50/P90 (deg)": lambda rs, L: p50_90(rs, "nadir_rms_pt", 1),
    "nadir p95 pointing P50/P90 (deg)": lambda rs, L: p50_90(rs, "nadir_p95_pt", 1),
    "estimate RMS P50/P90 (deg)": lambda rs, L: p50_90(rs, "est_rms", 2),
    "runs with resets": lambda rs, L: frac(rs, lambda r: f(r["resets"]) > 0),
    "drops per run": lambda rs, L: num(sum(f(r.get("n_drops")) for r in rs if fin(f(r.get("n_drops")))) / max(len(rs), 1), 2),
    # fault events
    "fault happened": lambda rs, L: frac(rs, hit),
    "dropped to B-dot": lambda rs, L: frac([r for r in rs if hit(r) and r.get("mode_at_event") == "1"],
                                           lambda r: fin(f(r.get("detect_s")))),
    "detect P50/P90 (s)": lambda rs, L: p50_90([r for r in rs if hit(r)], "detect_s", 1),
    "recovered": lambda rs, L: frac([r for r in rs if hit(r)], recovered),
    "recover P50/P90 (s)": lambda rs, L: p50_90([r for r in rs if hit(r)], "recover_s"),
    # eclipse hand-offs
    "hand-off to eclipse P10/P50 (s)": lambda rs, L: (
        f"{num(pct([f(r.get('handoff_ecl_margin_s')) for r in rs], .1))} / "
        f"{num(pct([f(r.get('handoff_ecl_margin_s')) for r in rs], .5))}"),
    "re-hand-off to eclipse P10/P50 (s)": lambda rs, L: (
        f"{num(pct([f(r.get('rehandoff_ecl_margin_min_s')) for r in rs], .1))} / "
        f"{num(pct([f(r.get('rehandoff_ecl_margin_min_s')) for r in rs], .5))}"),
    "re-hand-off on target": lambda rs, L: frac(
        [r for r in rs if fin(f(r.get("retumble_before_eclipse_s")))],
        lambda r: f(r.get("rehandoff_ecl_margin_min_s")) <= f(r.get("retumble_before_eclipse_s")) + 60),
    "no re-hand-off": lambda rs, L: frac(rs, lambda r: f(r.get("rehandoff_none")) > 0),
    "re-acquire failed": lambda rs, L: frac(rs, lambda r: f(r.get("reacquire_fail")) > 0),
    "re-acquire max P50/P90 (s)": lambda rs, L: p50_90(rs, "reacquire_max_s"),
    "drops after re-hand-off": lambda rs, L: frac(rs, lambda r: f(r.get("drops_after_rehandoff")) > 0),
    # sensors / ground
    "rejected bad dt / run": lambda rs, L: num(sum(f(r.get("rej_bad_dt", 0)) for r in rs) / max(len(rs), 1), 1),
    "mag norm rejects / run": lambda rs, L: num(sum(f(r.get("rej_mag_norm", 0)) for r in rs) / max(len(rs), 1), 1),
    "magcal error P50/P90 (uT)": lambda rs, L: p50_90(rs, None, 3, magcal_err),
    # Availability (SUMMARY3): share of the settled time pointing with nadir error under the limit L (--p95-limit,
    # 15 deg) and how the rest is spread; also at 30 deg (antenna tilt margin). P50 / P10: the typical run and the
    # worst 10% (low is bad, so the 10th percentile, not the 90th).
    "avail P50/P10 (%)": lambda rs, L: p50_10(rs, f"avail{int(L)}"),
    "avail sun / ecl P50 (%)": lambda rs, L: (num(100 * pct([f(r.get(f"avail{int(L)}_sun")) for r in rs], .5), 1) + " / "
                                               + num(100 * pct([f(r.get(f"avail{int(L)}_ecl")) for r in rs], .5), 1)),
    "longest outage P50/P90 (s)": lambda rs, L: p50_90(rs, f"out{int(L)}_max_s"),
    "outages per h P50/P90": lambda rs, L: p50_90(rs, f"out{int(L)}_per_h", 2),
    "avail <30 P50/P10 (%)": lambda rs, L: p50_10(rs, "avail30"),
    "orbit lost at end": lambda rs, L: frac(rs, lambda r: r.get("orbit_fail_reason") not in (None, "", "0")),
    "bias re-converged": lambda rs, L: frac([r for r in rs if hit(r)], lambda r: fin(f(r.get("bias_reconv_s")))),
    "bias reconv P50/P90 (s)": lambda rs, L: p50_90([r for r in rs if hit(r)], "bias_reconv_s"),
    "bias settle P50/P90 (s)": lambda rs, L: p50_90(rs, "bias_settle_s"),
    "bias err end P50/P90 (mrad/s)": lambda rs, L: p50_90(rs, "bias_err_end_mrad", 2),
    "bias err max after P50/P90 (mrad/s)": lambda rs, L: p50_90([r for r in rs if hit(r)], "bias_err_max_after_mrad", 2),
    "max position error P50/P99 (km)": lambda rs, L: (
        f"{num(pct([f(r.get('pos_err_max_km')) for r in rs], .5), 1)} / "
        f"{num(pct([f(r.get('pos_err_max_km')) for r in rs], .99), 1)}"),
    "TLE rejected": lambda rs, L: frac(rs, lambda r: f(r.get("tle_rejected")) > 0),
    # B-dot monitors (body.c). Spin-up: latched telemetry flag, B-dot rate kept rising (reversed coil); should be
    # 0 in every healthy run. mag vs gyro: B-dot cycles where a magnetometer that hardly moved was rejected
    # because the gyro said the field should be turning (frozen magnetometer); should be 0 in healthy runs.
    "spin-up flagged": lambda rs, L: frac(rs, lambda r: f(r.get("rej_bdot_spinup")) > 0),
    "spin-up flag time P50/P90 (s)": lambda rs, L: p50_90(rs, "bdot_spinup_t_s"),
    "mag vs gyro flagged": lambda rs, L: frac(rs, lambda r: f(r.get("rej_mag_gyro_mismatch")) > 0),
    "mag vs gyro rejects / run": lambda rs, L: num(sum(f(r.get("rej_mag_gyro_mismatch", 0)) for r in rs) / max(len(rs), 1), 1),
    "last reject codes": lambda rs, L: codes(rs),
}

POINTING = ["runs", "hand-off <= 3 orbits", "never handed off", "hand-off P50/P90 (s)", "acquire P50/P90 (s)",
            "settled p95 <= limit", "nadir RMS P50/P90 (deg)", "nadir RMS pointing P50/P90 (deg)",
            "nadir p95 P50/P90 (deg)", "nadir p95 pointing P50/P90 (deg)", "avail P50/P10 (%)", "avail sun / ecl P50 (%)",
            "longest outage P50/P90 (s)", "outages per h P50/P90", "avail <30 P50/P10 (%)",
            "estimate RMS P50/P90 (deg)", "runs with resets"]
FAULT = ["runs", "fault happened", "dropped to B-dot", "detect P50/P90 (s)", "recovered", "recover P50/P90 (s)",
         "runs with resets", "drops per run"]


def magcal_err(r):
    """|magcal estimate - true hard iron| (uT); true = mag_bias + any hard-iron step"""
    est = [f(x) for x in str(r.get("magcal_uT", "")).split(",")]
    if len(est) != 3 or r.get("magcal_ready") != "1":
        return float("nan")
    tru = []
    for j in range(3):
        b = f(r.get(f"mag_bias_{j}"))
        s = f(r.get(f"mag_bias_step_{j}"))
        tru.append(1e6 * ((b if fin(b) else 0.0) + (s if fin(s) else 0.0)))
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(est, tru)))


def codes(rs):
    c = {}
    for r in rs:
        if f(r.get("tle_rejected")) > 0:
            c[r.get("tle_last_reject", "?")] = c.get(r.get("tle_last_reject", "?"), 0) + 1
    return ", ".join(f"{k}: {v}" for k, v in sorted(c.items())) or "none"


# ---------------- grouping keys ----------------
def bins(fn, edges, fmt="{:g}-{:g}"):
    """Key function putting fn(r) into [edges[i], edges[i+1]) labelled bins"""
    def key(r):
        x = fn(r)
        if not fin(x):
            return None
        for lo, hi in zip(edges, edges[1:]):
            if lo <= x < hi:
                return fmt.format(lo, hi)
        return f">= {edges[-1]:g}" if x >= edges[-1] else f"< {edges[0]:g}"
    key.order = [fmt.format(lo, hi) for lo, hi in zip(edges, edges[1:])] + [f">= {edges[-1]:g}"]
    return key


def by_col(col):
    def key(r):
        return r.get(col) or None
    return key


def coil_label(r):
    g = [f(r.get(f"coil_gain_{j}")) for j in range(3)]
    if not all(fin(x) for x in g):
        return None
    for j, x in enumerate(g):
        if x != 1.0:
            kind = "reversed" if x < 0 else "open"
            when = "while pointing" if fin(f(r.get("arm_after_point_s"))) else "from launch"
            return f"{'XYZ'[j]} {kind}, {when}"
    return "healthy"


def map_label(r):
    m, g = r.get("map_bad_mag", ""), r.get("map_bad_gyro", "")
    wm, wg = m not in ("", "1,2,-3"), g not in ("", "-2,-1,-3")
    return {(True, False): "magnetometer map wrong", (False, True): "gyro map wrong",
            (True, True): "both maps wrong"}.get((wm, wg))


def coil_cfg_label(r):
    """The coil configuration uplinked at coil_cfg_t0, as text (bits: 0-2 enabled, 3-5 reversed)"""
    b = f(r.get("coil_cfg"))
    if not fin(b):
        return None
    b = int(b)
    parts = [f"{'XYZ'[j]} {'off' if not (b >> j) & 1 else 'reversed'}" for j in range(3)
             if not (b >> j) & 1 or (b >> (3 + j)) & 1]
    return ", ".join(parts) or "as built"


def override_label(r):
    k = f(r.get("override_kind"))
    return {1: "B-dot only", 2: "coils off"}.get(int(k)) if fin(k) else None


def clock_label(r):
    d = f(r.get("clock_jump_days"))
    if fin(d):
        s = abs(d) * 86400.0
        if s < 60.0:
            return "a jump < 1 min (not caught)"
        if s < 900.0:
            return "b jump 1-15 min (not caught)"
        if -2.0 < d < 50.0:
            return "c jump 15 min+, inside the -2/+50 day window (not caught)"
        return "d jump outside the -2/+50 day window (caught)"
    if fin(f(r.get("time_invalid_t0"))):
        return "e time marked invalid"
    return None


TLE_KINDS = {"1": "1 no metadata", "2": "2 NaN elements", "3": "3 e >= 1", "4": "4 epoch 200 d off",
             "5": "5 valid-looking, 5-60 s timing error", "6": "6 uplink dropped"}


def popcount(r, col):
    x = f(r.get(col))
    return float(bin(int(x)).count("1")) if fin(x) else float("nan")


def first_type(r):
    return r.get("fault_types") or None


def each_type(rows):
    """Rows duplicated per fault type in a combined run (a run with kick+reboot counts in both groups)"""
    out = []
    for r in rows:
        for t in (r.get("fault_types") or "").split("+"):
            if t:
                rr = dict(r)
                rr["_type"] = t
                out.append(rr)
    return out


# ---------------- views: scenario -> (question, headline metrics, [(breakdown title, key, metrics)]) ----------------
def V(question, headline, breakdowns=()):
    return {"question": question, "headline": headline, "breakdowns": list(breakdowns)}


def beta_abs(r):
    """|sun angle above the orbit plane| at the start of the run (deg); small = long eclipses"""
    i, raan, d = f(r.get("inc_deg")), f(r.get("raan_deg")), f(r.get("epoch_offset_days"))
    if not (fin(i) and fin(raan) and fin(d)):
        return float("nan")
    return abs(beta_deg(i, raan, 2461406.5 + d))   # plant epoch 2027-01-01 00:00 UTC, as in run_mc / plant_sim


# The orbit is ISS-like (inclination 51.6 +-0.5 deg), so inclination no longer separates runs. The sun angle to the
# orbit plane does (eclipse length, and so how long pointing runs on the magnetometer alone).
BETA_BINS = bins(beta_abs, [0, 15, 30, 45, 60, 76])
VIEWS = {
    "nominal": V("Normal performance across the drawn uncertainty: the reference for everything else.",
                 POINTING + ["spin-up flagged", "mag vs gyro flagged"], [
        ("by sun angle to the orbit plane |beta| (deg, 0 = longest eclipses)", BETA_BINS, ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "avail P50/P10 (%)",
                                             "longest outage P50/P90 (s)", "acquire P50/P90 (s)"]),
        ("by residual dipole |m_res| (A m^2)", bins(lambda r: norm3(r, "m_res"), [0, 0.005, 0.01, 0.015, 0.02]),
         ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "avail P50/P10 (%)", "longest outage P50/P90 (s)"]),
        ("by tip-off |w0| (deg/s)", bins(lambda r: norm3(r, "w0_vec"), [0, 10, 20, 30]),
         ["runs", "hand-off P50/P90 (s)", "never handed off"]),
        ("by gyro bias |b| (mrad/s)", bins(lambda r: 1e3 * norm3(r, "gyro_bias0"), [0, 2, 4, 6, 8, 12]),
         ["runs", "hand-off P50/P90 (s)", "never handed off", "acquire P50/P90 (s)"]),
    ]),
    "low_inc": V("Does it still hand off and point when the field barely changes direction (inclination 0-25 deg)?",
                 POINTING, [("by inclination (deg)", bins(lambda r: f(r.get("inc_deg")), [0, 5, 10, 15, 20, 25]),
                             ["runs", "hand-off P50/P90 (s)", "settled p95 <= limit", "nadir p95 P50/P90 (deg)",
                              "acquire P50/P90 (s)"])]),
    "long_eclipse": V("Longest eclipses (sun in the orbit plane): does the estimate hold up in shadow?",
                      POINTING + ["drops per run"]),
    "high_tipoff": V("Detumble from 30-60 deg/s: how long, and does it ever fail to hand off?",
                     ["runs", "hand-off <= 3 orbits", "never handed off", "hand-off P50/P90 (s)", "runs with resets"],
                     [("by tip-off |w0| (deg/s)", bins(lambda r: norm3(r, "w0_vec"), [30, 40, 50, 60]),
                       ["runs", "hand-off P50/P90 (s)", "never handed off"])]),
    "coupling_high": V("How much coil -> magnetometer coupling breaks it (2-10 uT/A, beyond the assumed 0-2)?", POINTING, [
        ("by coupling (uT/A)", bins(lambda r: f(r.get("coupling")), [2, 4, 6, 8, 10]),
         ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "estimate RMS P50/P90 (deg)", "runs with resets",
          "mag norm rejects / run", "magcal error P50/P90 (uT)"])]),
    "eclipse_handoff": V("First hand-off 15-300 s before shadow: does it converge in time, or fall apart going in?",
                         ["runs", "hand-off to eclipse P10/P50 (s)", "acquire P50/P90 (s)", "runs with resets",
                          "drops per run", "settled p95 <= limit", "estimate RMS P50/P90 (deg)"], [
        ("by hand-off margin to the eclipse (s)", bins(lambda r: f(r.get("handoff_ecl_margin_s")), [0, 60, 120, 300, 1000]),
         ["runs", "acquire P50/P90 (s)", "runs with resets", "drops per run", "estimate RMS P50/P90 (deg)"])]),
    "retumble_eclipse": V("Ground detumble command, then a re-hand-off 10-300 s before shadow (twice per run).",
                          ["runs", "re-hand-off on target", "re-hand-off to eclipse P10/P50 (s)", "no re-hand-off",
                           "re-acquire failed", "re-acquire max P50/P90 (s)", "drops after re-hand-off", "runs with resets"], [
        ("by gyro bias |b| (mrad/s)", bins(lambda r: 1e3 * norm3(r, "gyro_bias0"), [0, 2, 4, 6, 8, 12]),
         ["runs", "re-hand-off on target", "re-acquire max P50/P90 (s)"])]),
    "handoff_bias": V("Gyro bias 0-20 mrad/s against the raw-gyro hand-off gate: where does bias start to block hand-off?",
                      ["runs", "hand-off <= 3 orbits", "never handed off", "hand-off P50/P90 (s)", "runs with resets"], [
        ("by gyro bias |b| (mrad/s)", bins(lambda r: 1e3 * norm3(r, "gyro_bias0"), [0, 4, 8, 12, 16, 20]),
         ["runs", "hand-off P50/P90 (s)", "never handed off", "acquire P50/P90 (s)", "runs with resets"])]),
    "sensor_faults": V("One sensor fault while pointing: is it caught, and does it recover?",
                       FAULT + ["mag vs gyro flagged"], [
        ("by fault", first_type, FAULT[1:] + ["estimate RMS P50/P90 (deg)", "mag vs gyro rejects / run"])]),
    "kick": V("Tumble kick while pointing: small kicks ride through, big ones are caught and recover.", FAULT, [
        ("by kick |dw| (rad/s)", bins(lambda r: norm3(r, "kick_dw"), [0, 0.1, 0.2, 0.3, 0.4, 0.6]), FAULT[1:])]),
    "reboot": V("Warm restart while pointing: recovery time, mostly waiting for the TLE to be re-sent.", FAULT, [
        ("by TLE re-send delay (s)", bins(lambda r: f(r.get("reboot_uplink_delay_s")), [0, 1800, 3600, 7200, 7300]),
         ["fault happened", "recovered", "recover P50/P90 (s)"])]),
    "map_uplink": V("Wrong sensor map uplinked while pointing (fixed 0.5 h-2 orbits later): drop, then recover after the fix?",
                    FAULT, [("by which map", map_label, FAULT[1:])]),
    "coil_fault": V("One coil reversed or open: can it still detumble, hand off and point? A coil that makes B-dot spin "
                    "the satellite UP should raise the spin-up flag (ground then fixes the polarity).",
                    POINTING + ["recovered", "spin-up flagged", "spin-up flag time P50/P90 (s)"], [
        ("by coil fault", coil_label, ["runs", "never handed off", "spin-up flagged", "spin-up flag time P50/P90 (s)",
                                        "hand-off P50/P90 (s)", "settled p95 <= limit",
                                        "nadir p95 P50/P90 (deg)", "runs with resets", "recovered"])]),
    "coil_config_fix": V("A coil is reversed or open; the ground uplinks the matching coil config (SET_ADCS_CONFIG). "
                         "Does pointing come back, and after a reboot does the config come back from MRAM?",
                         FAULT + ["settled p95 <= limit", "nadir p95 P50/P90 (deg)"], [
        ("by coil fault", coil_label, FAULT[1:]),
        ("by reboot after the fix", lambda r: "reboot" if fin(f(r.get("reboot_t"))) else "no reboot",
         ["runs", "recovered", "recover P50/P90 (s)", "settled p95 <= limit", "nadir p95 P50/P90 (deg)"])]),
    "coil_config_reset": V("A WRONG coil config is uplinked while pointing, then reset to as-built: how bad is the "
                           "mistake, and does pointing come back after the reset?", FAULT, [
        ("by wrong config", coil_cfg_label, FAULT[1:]),
        ("by time until the reset (s)", bins(lambda r: f(r.get("coil_cfg_t1")) - f(r.get("coil_cfg_t0")),
                                             [0, 3600, 7200, 12000]), ["fault happened", "recovered", "recover P50/P90 (s)"])]),
    "adcs_override": V("Ground override while pointing (ADCS_OVERRIDE): it must end by itself, and pointing must come "
                       "back afterwards.", FAULT, [
        ("by override", override_label, FAULT[1:]),
        ("by length (min)", bins(lambda r: f(r.get("override_min")), [0, 15, 30, 60, 91]),
         ["fault happened", "recovered", "recover P50/P90 (s)"])]),
    "dt_faults": V("Flight-software timing faults: jitter, missed ticks, garbage dt, wrong timer rate.",
                   FAULT + ["rejected bad dt / run", "settled p95 <= limit"], [
        ("by timer scale error", bins(lambda r: abs(f(r.get("dt_scale")) - 1.0), [0, 1e-9, 0.02, 0.05]),
         ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "runs with resets", "recovered"])]),
    "detumble_cmd": V("Ground detumble-only command while pointing: leaves pointing on command and re-hands off.", FAULT, [
        ("by command length (s)", bins(lambda r: f(r.get("detumble_only_t1")) - f(r.get("detumble_only_t0")),
                                       [0, 120, 600, 1800]), ["fault happened", "recovered", "recover P50/P90 (s)"])]),
    "pd_degraded": V("1-6 photodiodes dead from launch: sun-vector coverage for hand-off and pointing.", POINTING, [
        ("by dead diodes", bins(lambda r: popcount(r, "pd_dead_mask"), [1, 2, 3, 4, 5, 6, 7], "{:g}"),
         ["runs", "hand-off P50/P90 (s)", "never handed off", "settled p95 <= limit", "estimate RMS P50/P90 (deg)"])]),
    "mag_bias_step": V("Hard iron jumps up to 3 uT/axis while pointing: does magcal re-converge, and what does it cost?",
                       FAULT + ["magcal error P50/P90 (uT)", "mag norm rejects / run"], [
        ("by step size (uT)", bins(lambda r: 1e6 * norm3(r, "mag_bias_step"), [0, 1, 2, 3, 6]),
         ["runs", "magcal error P50/P90 (uT)", "dropped to B-dot", "recovered", "nadir p95 P50/P90 (deg)"])]),
    "clock": V("Clock faults: invalid time and jumps outside the -2/+50 day window must drop to B-dot and recover; "
               "jumps inside it are NOT caught, so watch their position and pointing error.", FAULT, [
        ("by clock fault", clock_label, ["runs", "fault happened", "dropped to B-dot",
                                          "recovered", "recover P50/P90 (s)", "nadir p95 P50/P90 (deg)",
                                          "max position error P50/P99 (km)"])]),
    "gyro_bias_step": V("Gyro bias jumps 0-10 mrad/s while pointing: does the filter re-estimate it, how fast, "
                        "and does it drop to B-dot?", FAULT + ["bias re-converged", "bias reconv P50/P90 (s)"], [
        ("by step size (mrad/s)", bins(lambda r: 1e3 * norm3(r, "gyro_bias_step"), [0, 2, 4, 6, 8, 10]),
         ["runs", "dropped to B-dot", "bias re-converged", "bias reconv P50/P90 (s)",
          "bias err max after P50/P90 (mrad/s)", "nadir p95 P50/P90 (deg)", "runs with resets"])]),
    "tle_faults": V("One bad TLE uplink: kinds 1-4 must be rejected with the right reason; 5 is accepted (cost?); "
                    "6 is dropped (old TLE keeps working).", ["runs", "TLE rejected", "last reject codes",
                                                               "max position error P50/P99 (km)", "runs with resets",
                                                               "settled p95 <= limit"], [
        ("by bad-TLE kind", lambda r: TLE_KINDS.get(r.get("tle_bad_kind")),
         ["runs", "TLE rejected", "last reject codes", "max position error P50/P99 (km)", "settled p95 <= limit"])]),
    "stale_tle": V("TLE 0-60 days old, never refreshed, with drag: how big does the position error get, and where "
                   "should the 50-day window sit?",
                   ["runs", "max position error P50/P99 (km)", "settled p95 <= limit", "nadir p95 P50/P90 (deg)",
                    "orbit lost at end"], [
        ("by TLE age at start (days)", bins(lambda r: f(r.get("tle_age_days")), [0, 7, 14, 21, 30, 40, 49, 51, 60]),
         ["runs", "max position error P50/P99 (km)", "settled p95 <= limit", "nadir p95 P50/P90 (deg)",
          "orbit lost at end"])]),
    "combined": V("2-3 faults plus 1-3 worst-case noise settings: realistic bad days. Which combinations hurt?", FAULT, [
        ("by fault type (a run counts once for each of its faults)", "_each_type", FAULT[1:]),
        ("by number of worst-case noise settings", lambda r: str(len((r.get("worst_noise") or "").split("+")))
         if r.get("worst_noise") not in (None, "", "none") else "0", ["runs", "recovered", "settled p95 <= limit"])]),
    "gain_mistune": V("Gains off by up to 4x (never tuned on hardware): how sensitive is pointing to kp / kd, and "
                      "detumbling to the B-dot gain?", POINTING, [
        ("by pointing kp scale", bins(lambda r: f(r.get("kp_scale")), [0.25, 0.5, 0.8, 1.25, 2, 4.01]),
         ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "acquire P50/P90 (s)", "runs with resets"]),
        ("by pointing kd scale", bins(lambda r: f(r.get("kd_scale")), [0.25, 0.5, 0.8, 1.25, 2, 4.01]),
         ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "acquire P50/P90 (s)", "runs with resets"]),
        ("by kd/kp balance (kd_scale / kp_scale)", bins(lambda r: f(r.get("kd_scale")) / f(r.get("kp_scale")),
                                                        [0, 0.25, 0.5, 0.8, 1.25, 2, 4, 16.1]),
         ["runs", "settled p95 <= limit", "nadir p95 P50/P90 (deg)", "runs with resets"]),
        ("by B-dot gain scale", bins(lambda r: f(r.get("bdot_scale")), [0.25, 0.5, 0.8, 1.25, 2, 4.01]),
         ["runs", "hand-off <= 3 orbits", "never handed off", "hand-off P50/P90 (s)"])]),
    "worst_full": V("Every worst case at once: a pessimistic reference, not a requirement.", POINTING),
}


def table(rows, metrics, limit):
    head = "| " + " | ".join(metrics) + " |\n|" + "---|" * len(metrics) + "\n"
    return head + "| " + " | ".join(M[m](rows, limit) for m in metrics) + " |\n"


def breakdown(rows, title, key, metrics, limit):
    if key == "_each_type":
        rows, key = each_type(rows), (lambda r: r["_type"])
    groups = {}
    for r in rows:
        k = key(r)
        if k is not None:
            groups.setdefault(k, []).append(r)
    if not groups:
        return ""
    order = getattr(key, "order", None) or sorted(groups)
    cols = [m for m in metrics if m != "runs"]
    out = f"\n*{title}*\n\n| group | runs | " + " | ".join(cols) + " |\n|" + "---|" * (len(cols) + 2) + "\n"
    for k in order:
        if k in groups:
            g = groups[k]
            out += f"| {k} | {len(g)} | " + " | ".join(M[m](g, limit) for m in cols) + " |\n"
    return out


def render(path, limit=15.0, scenario=None):
    rows = list(csv.DictReader(open(path)))
    ok = [r for r in rows if r.get("returncode") == "0" and r.get("nadir_rms", "") != ""]
    sc = scenario or (rows[0].get("scenario") if rows else None) or "nominal"
    v = VIEWS.get(sc, VIEWS["nominal"])
    out = f"### {sc}\n\n{v['question']}\n\n"
    if len(ok) < len(rows):
        out += f"({len(rows) - len(ok)} of {len(rows)} runs failed to run: see the CSV's error column)\n\n"
    if not ok:
        return out
    out += table(ok, v["headline"], limit)
    for title, key, metrics in v["breakdowns"]:
        out += breakdown(ok, title, key, metrics, limit)
    return out + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--p95-limit", type=float, default=15.0)
    ap.add_argument("--scenario", default=None, help="override the scenario named in the CSV")
    a = ap.parse_args()
    print(render(a.csv, a.p95_limit, a.scenario))


if __name__ == "__main__":
    main()
