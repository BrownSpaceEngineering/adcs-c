#!/usr/bin/env python3
"""
Overnight ADCS verification: everything in one go, sized to fit the time you give it.

    python3 tools/overnight.py                 # ~8 h, all cores
    python3 tools/overnight.py --hours 6 --jobs 8
    python3 tools/overnight.py --quick         # 5-minute dry run of the whole pipeline
    python3 tools/overnight.py --only nominal,combined --hours 2

Steps (each writes into overnight_results/<date_time>/):
  1. env.txt            git branch / commit / uncommitted files, machine, settings
  2. build              cmake Release build of adcs-test, adcs-plant-sim, adcs-fsw-mock
  3. unit_tests.txt     build/adcs-test (the pass/fail unit checks)
  4. reference/         two fixed closed-loop runs (default, and worst case w0 = 10 deg/s) with time histories
  5. devboard.txt       adcs-fsw-mock: host replica of the PVDXos PLANT_SIM dev-board build (adcs_task.c
                        TLE / UTC glue) - normal, no UTC at boot, dead gyro at boot, both, and a long run
  6. mc/<scenario>.csv  Monte Carlo per scenario (tools/mc/run_mc.py --scenario), most important first.
                        Run counts are scaled from a timing calibration so the whole night fits in --hours;
                        if the night runs long, later scenarios shrink or are skipped (listed in SUMMARY.md).
  7. reports/<scenario>.txt   tools/mc/report_mc.py for each campaign (every metric, sensitivities, worst runs)
  8. SUMMARY.md         one overview table over all scenarios, then a section per scenario with the metrics
                        that answer ITS question, broken down by what it varies (tools/mc/views.py), plus the
                        steps above and how to re-run a bad case

Standard library only. On macOS it keeps the machine awake (caffeinate) while it runs; leave the
laptop plugged in. Results are reproducible: same --seed and run index -> same run.
"""
import argparse
import csv
import datetime
import math
import os
import platform
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
BUILD = os.path.join(REPO, "build")
SIM = os.path.join(BUILD, "adcs-plant-sim")  # --sim fsw switches this to adcs-plant-sim-fsw (the real PVDXos ADCS task)
SIMS = {"body": "adcs-plant-sim", "fsw": "adcs-plant-sim-fsw"}
MOCK = os.path.join(BUILD, "adcs-fsw-mock")
UNIT = os.path.join(BUILD, "adcs-test")
RUN_MC = os.path.join(HERE, "mc", "run_mc.py")
REPORT_MC = os.path.join(HERE, "mc", "report_mc.py")
sys.path.insert(0, os.path.join(HERE, "mc"))
from run_mc import SCENARIOS  # noqa: E402
import views  # noqa: E402

# Priority order and base run counts (scaled by the time budget). Most important first, so a short
# night still covers them; the pessimistic all-worst reference goes last.
PLAN = [
    ("nominal", 600),
    ("combined", 800),
    ("eclipse_handoff", 300),
    ("retumble_eclipse", 200),
    # low_inc (0-25 deg) dropped: the orbit is ISS-like (51.6 deg). Still runnable on its own:
    #   python3 tools/mc/run_mc.py --scenario low_inc ...
    ("long_eclipse", 300),
    ("handoff_bias", 300),
    ("sensor_faults", 300),
    ("kick", 200),
    ("reboot", 150),
    ("map_uplink", 150),
    ("coil_fault", 200),
    ("coil_config_fix", 150),
    ("coil_config_reset", 150),
    ("adcs_override", 150),
    ("high_tipoff", 150),
    ("dt_faults", 200),
    ("detumble_cmd", 150),
    ("pd_degraded", 200),
    ("mag_bias_step", 150),
    ("clock", 250),
    ("gyro_bias_step", 200),
    ("gain_mistune", 400),
    ("tle_faults", 200),
    ("stale_tle", 150),
    ("coupling_high", 200),
    ("worst_full", 100),
]
MIN_RUNS = 20          # below this a campaign says little; skip instead
MAX_SCALE = 3.0        # don't grow any campaign past 3x its base count
REPORT_RESERVE_S = 900  # time kept back at the end for reports


class Log:
    def __init__(self, path):
        self.f = open(path, "a", buffering=1)

    def __call__(self, msg):
        line = f"[{datetime.datetime.now().strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        self.f.write(line + "\n")


def run(cmd, out_path=None, cwd=REPO, timeout=None):
    """Run a command; write stdout+stderr to out_path. Returns (returncode, output)."""
    try:
        res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
        out, rc = res.stdout + res.stderr, res.returncode
    except subprocess.TimeoutExpired as e:
        out = (e.stdout or "") if isinstance(e.stdout, str) else ""
        out, rc = out + "\nTIMEOUT", -9
    if out_path:
        with open(out_path, "w") as f:
            f.write(out)
    return rc, out


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def pct(xs, q):
    xs = sorted(x for x in xs if math.isfinite(x))  # inf = no eclipse after it
    if not xs:
        return float("nan")
    k = (len(xs) - 1) * q
    f, c = math.floor(k), math.ceil(k)
    return xs[f] if f == c else xs[f] + (xs[c] - xs[f]) * (k - f)


def fmt(x, nd=1):
    return "-" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{nd}f}"


def share(k, n):
    return "-" if n == 0 else f"{k}/{n} ({100 * k / n:.0f}%)"


# ---------------- steps ----------------
def step_env(out, a, log):
    lines = [f"started: {datetime.datetime.now().isoformat(timespec='seconds')}",
             f"machine: {platform.platform()} ({os.cpu_count()} cores), python {platform.python_version()}",
             f"settings: hours={a.hours} jobs={a.jobs} seed={a.seed} quick={a.quick} only={a.only or 'all'} sim={a.sim} ({os.path.basename(SIM)})"]
    if a.sim == "fsw":  # which PVDXos code the harness compiled (CMake cache PVDXOS_DIR)
        rc, o = run(["cmake", "-L", "-N", BUILD])
        pv = next((l.split("=", 1)[1] for l in o.splitlines() if l.startswith("PVDXOS_DIR")), "?")
        rc, c = run(["git", "-C", pv, "log", "-1", "--oneline"])
        rc, b = run(["git", "-C", pv, "branch", "--show-current"])
        lines.append(f"pvdxos: {pv} branch {b.strip()} commit {c.strip()}")
    for label, cmd in [("branch", ["git", "branch", "--show-current"]), ("commit", ["git", "log", "-1", "--oneline"]),
                       ("uncommitted", ["git", "status", "--porcelain"])]:
        rc, o = run(cmd)
        o = o.strip()
        if label == "uncommitted":
            o = f"{len(o.splitlines())} file(s)" + ("" if not o else "\n    " + o.replace("\n", "\n    "))
        lines.append(f"{label}: {o}")
    text = "\n".join(lines) + "\n"
    open(os.path.join(out, "env.txt"), "w").write(text)
    log("environment recorded (env.txt)")
    return text


def step_build(out, log):
    rc, o = run(["cmake", "-S", REPO, "-B", BUILD, "-DCMAKE_BUILD_TYPE=Release"], os.path.join(out, "build_configure.txt"))
    if rc == 0:
        rc, o = run(["cmake", "--build", BUILD, "-j", str(os.cpu_count() or 4), "--target", "adcs-test",
                     "adcs-plant-sim", "adcs-fsw-mock"] + (["adcs-plant-sim-fsw"] if SIM.endswith("-fsw") else []),
                    os.path.join(out, "build.txt"))
    warns = sorted({l.split(REPO + "/")[-1] for l in o.splitlines() if ": warning:" in l})
    log(f"build: {'OK' if rc == 0 else 'FAILED'}" + (f", {len(warns)} warning(s)" if warns else ""))
    return rc == 0, warns


def step_unit(out, log):
    rc, o = run([UNIT], os.path.join(out, "unit_tests.txt"), timeout=3600)
    summ = next((l for l in o.splitlines() if " checks, " in l), "no summary line (crashed?)")
    fails = [l for l in o.splitlines() if l.startswith("[FAIL]")]
    log(f"unit tests: {summ}")
    return summ, fails


def step_reference(out, log, quick):
    d = os.path.join(out, "reference")
    os.makedirs(d, exist_ok=True)
    orbits = "0.3" if quick else "6"
    cases = [("default", [f"orbits={orbits}"]),
             ("worst_w10", [f"orbits={orbits}", "worst=1", "seed=1", "w0=10"])]
    lines = []
    for name, args in cases:
        rc, o = run([SIM] + args + [f"csv={os.path.join(d, name + '.csv')}"], os.path.join(d, name + ".txt"), timeout=3600)
        s = {}
        for l in o.splitlines():
            if l.startswith("SUMMARY"):
                for tok in l.split()[1:]:
                    k, _, v = tok.partition("=")
                    s[k] = v
        lines.append(f"| {name} | {' '.join(args)} | {s.get('handoff_s', '?')} | {s.get('acquire_s', '?')} | "
                     f"{s.get('nadir_rms', '?')} | {s.get('nadir_p95', '?')} | {s.get('resets', '?')} | "
                     f"{s.get('pos_err_max_km', '?')} |")
        log(f"reference {name}: handoff {s.get('handoff_s')} s, nadir rms {s.get('nadir_rms')} deg, resets {s.get('resets')}")
    return lines


def step_devboard(out, log, quick):
    T = "2000" if quick else "20000"
    cases = [("normal", [T, "0", "0"]), ("no UTC for 3000 s", [T, "3000", "0"]),
             ("gyro dead for 2000 s", [T, "0", "2000"]), ("no UTC 3000 s + gyro dead 2000 s", [T, "3000", "2000"]),
             ("long (60000 s)", ["4000" if quick else "60000", "0", "0"])]
    lines, text = [], []
    for name, args in cases:
        rc, o = run([MOCK] + args + ["none"], timeout=7200)
        res = next((l for l in o.splitlines() if l.startswith("handoff_s=")), o.strip()[-200:])
        text.append(f"## {name}: adcs-fsw-mock {' '.join(args)} none\n{o}\n")
        lines.append(f"| {name} | `{res}` |")
        log(f"dev-board replica, {name}: {res}")
    open(os.path.join(out, "devboard.txt"), "w").write("\n".join(text))
    return lines


def calibrate(log):
    t = time.time()
    run([SIM, "orbits=1", "csv=none", "quiet=1"], timeout=600)
    s = max(0.5, time.time() - t)
    log(f"calibration: 1 orbit = {s:.1f} s on one core")
    return s


def plan_counts(plan, s_per_orbit, jobs, budget_s):
    eff = 0.6 * jobs          # parallel efficiency: efficiency cores, long-pole runs, thermal throttling
    need = sum(n * SCENARIOS[sc][0] * s_per_orbit for sc, n in plan) / eff
    scale = min(MAX_SCALE, budget_s / need) if need > 0 else 1.0
    return [(sc, max(1, int(round(n * scale)))) for sc, n in plan], scale, eff


def step_mc(out, a, log, s_per_orbit, deadline):
    d = os.path.join(out, "mc")
    os.makedirs(d, exist_ok=True)
    plan = [(sc, n) for sc, n in PLAN if not a.only or sc in a.only]
    if a.quick:
        counts, eff = [(sc, 3) for sc, _ in plan], 0.6 * a.jobs
        log("quick mode: 3 runs per scenario at 0.2 orbits")
    else:
        budget = deadline - time.time() - REPORT_RESERVE_S
        counts, scale, eff = plan_counts(plan, s_per_orbit, a.jobs, budget)
        log(f"Monte Carlo plan: {sum(n for _, n in counts)} runs over {len(counts)} scenarios "
            f"(base counts x {scale:.2f} to fit {budget / 3600:.1f} h)")
    done, skipped = [], []
    for idx, (sc, n) in enumerate(counts):
        orbits = 0.2 if a.quick else SCENARIOS[sc][0]
        if not a.quick:
            # re-size with the parallel speed measured so far: shrink this and every later campaign evenly
            # if the night is running long (never grow past the plan)
            left = deadline - time.time() - REPORT_RESERVE_S
            need = sum(m * SCENARIOS[s][0] * s_per_orbit for s, m in counts[idx:]) / eff
            if need > left:
                n = int(n * max(0.0, left) / need)
            if n < MIN_RUNS:
                skipped.append(sc)
                log(f"  {sc}: skipped (out of time)")
                continue
        path = os.path.join(d, f"{sc}.csv")
        t = time.time()
        rc, _ = run([sys.executable, RUN_MC, "--scenario", sc, "--n", str(n), "--jobs", str(a.jobs),
                     "--seed", str(a.seed), "--orbits", str(orbits), "--sim", SIM, "--out", path],
                    os.path.join(d, f"{sc}.log"))
        wall = time.time() - t
        if not a.quick and wall > 30 and n >= MIN_RUNS:
            measured = n * orbits * s_per_orbit / wall
            eff = 0.5 * eff + 0.5 * measured
        log(f"  {sc}: {n} runs x {orbits:g} orbits in {wall / 60:.1f} min (speed ~{eff:.1f} cores)"
            + ("" if rc == 0 else f"  (run_mc exit {rc}, see mc/{sc}.log)"))
        if os.path.exists(path):
            done.append(sc)
    return done, skipped


def scenario_row(sc, path, p95_limit, handoff_orbits):
    rows = list(csv.DictReader(open(path)))
    ok = [r for r in rows if r.get("returncode") == "0" and r.get("nadir_rms", "") != ""]
    n = len(ok)
    orbit_s = 5800.0
    hand = sum(1 for r in ok if fnum(r["handoff_s"]) <= handoff_orbits * orbit_s)
    never = sum(1 for r in ok if math.isnan(fnum(r["handoff_s"])))
    p95ok = sum(1 for r in ok if fnum(r["nadir_p95"]) <= p95_limit)
    reset = sum(1 for r in ok if fnum(r["resets"]) > 0)
    faulted = [r for r in ok if not math.isnan(fnum(r.get("event_t_s")))]
    rec = [r for r in faulted if not math.isnan(fnum(r.get("recover_s")))]
    recov = share(len(rec), len(faulted)) if faulted else "-"
    rec_p90 = pct([fnum(r.get("recover_s")) for r in rec], 0.9) if rec else float("nan")
    if sc == "retumble_eclipse":
        marg = pct([fnum(r.get("rehandoff_ecl_margin_min_s")) for r in ok], 0.5)
    else:
        marg = pct([fnum(r.get("handoff_ecl_margin_s")) for r in ok], 0.5)
    lim = int(p95_limit)
    avail = [100 * fnum(r.get(f"avail{lim}")) for r in ok]
    out = [fnum(r.get(f"out{lim}_max_s")) for r in ok]
    return (f"| {sc} | {len(rows)} | {len(rows) - n} | {share(hand, n)} | {never} | {share(p95ok, n)} | "
            f"{fmt(pct(avail, 0.5), 1)} / {fmt(pct(avail, 0.1), 1)} | {fmt(pct(out, 0.5), 0)} / {fmt(pct(out, 0.9), 0)} | "
            f"{share(reset, n)} | {fmt(pct([fnum(r['nadir_rms']) for r in ok], 0.5), 2)} | "
            f"{fmt(pct([fnum(r.get('nadir_rms_pt')) for r in ok], 0.5), 2)} | "
            f"{fmt(pct([fnum(r['nadir_p95']) for r in ok], 0.9), 1)} | {recov} | {fmt(rec_p90, 0)} | "
            f"{fmt(marg, 0)} | {fmt(pct([fnum(r.get('pos_err_max_km')) for r in ok], 0.99), 2)} |")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hours", type=float, default=8.0, help="total time budget (default 8)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--seed", type=int, default=2026, help="Monte Carlo campaign seed")
    ap.add_argument("--quick", action="store_true", help="tiny dry run of every step (~5 min)")
    ap.add_argument("--only", default="", help="comma-separated scenarios (default: all)")
    ap.add_argument("--out", default=None, help="results folder (default overnight_results/<date_time>)")
    ap.add_argument("--p95-limit", type=float, default=15.0, help="settled nadir requirement (deg): p95 and availability")
    ap.add_argument("--handoff-limit-orbits", type=float, default=3.0)
    ap.add_argument("--sim", choices=sorted(SIMS), default="body",
                    help="closed loop to run: body = plant + body() (default); fsw = plant + the real PVDXos ADCS task "
                         "(adcs_task.c, utc.c, uplink_parse.c from CMake PVDXOS_DIR)")
    a = ap.parse_args()
    a.only = [s for s in a.only.split(",") if s]
    bad = [s for s in a.only if s not in SCENARIOS]
    if bad:
        sys.exit(f"unknown scenario(s): {', '.join(bad)}. Known: {', '.join(SCENARIOS)}")
    global SIM
    SIM = os.path.join(BUILD, SIMS[a.sim])

    t0 = time.time()
    deadline = t0 + (0.15 if a.quick else a.hours) * 3600
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M")
    out = a.out or os.path.join(REPO, "overnight_results", stamp + ("_fsw" if a.sim == "fsw" else "") + ("_quick" if a.quick else ""))
    os.makedirs(out, exist_ok=True)
    log = Log(os.path.join(out, "run.log"))
    log(f"results -> {out}")
    log(f"closed loop: {SIMS[a.sim]}" + (" (real PVDXos ADCS task)" if a.sim == "fsw" else " (body() only)"))
    if sys.platform == "darwin" and shutil.which("caffeinate"):
        subprocess.Popen(["caffeinate", "-i", "-w", str(os.getpid())])   # no idle sleep while we run
        log("caffeinate: the Mac will stay awake until this finishes (keep it plugged in)")

    env = step_env(out, a, log)
    ok, warns = step_build(out, log)
    if not ok:
        log("build failed: see build.txt. Stopping.")
        open(os.path.join(out, "SUMMARY.md"), "w").write(f"# Overnight run: BUILD FAILED\n\nSee build.txt.\n\n```\n{env}```\n")
        return 1
    unit_summ, unit_fails = step_unit(out, log)
    ref_lines = step_reference(out, log, a.quick)
    dev_lines = step_devboard(out, log, a.quick)
    s_orbit = calibrate(log)
    done, skipped = step_mc(out, a, log, s_orbit, deadline)

    rep = os.path.join(out, "reports")
    os.makedirs(rep, exist_ok=True)
    table, details = [], []
    for sc in done:
        path = os.path.join(out, "mc", f"{sc}.csv")
        run([sys.executable, REPORT_MC, path, "--p95-limit", str(a.p95_limit), "--handoff-limit-orbits",
             str(a.handoff_limit_orbits)], os.path.join(rep, f"{sc}.txt"))
        try:
            table.append(scenario_row(sc, path, a.p95_limit, a.handoff_limit_orbits))
        except Exception as e:  # a broken CSV should not lose the rest of the summary
            table.append(f"| {sc} | (could not summarize: {e}) |")
        try:
            d = views.render(path, a.p95_limit)
            open(os.path.join(rep, f"{sc}_view.md"), "w").write(d)
            details.append(d)
        except Exception as e:
            details.append(f"### {sc}\n\n(view failed: {e})\n")
    log("reports written")

    hours = (time.time() - t0) / 3600
    md = [f"# Overnight ADCS run ({stamp}{', QUICK dry run' if a.quick else ''})", "",
          f"Finished in {hours:.1f} h. Everything below is in this folder; per-scenario details in `reports/`.", "",
          "```", env.rstrip(), "```", "",
          "## Build and unit tests", "",
          f"- Build: OK" + (f", {len(warns)} warning(s): " + "; ".join(warns) if warns else ", no warnings"),
          f"- Unit tests (`unit_tests.txt`): **{unit_summ}**"]
    md += [f"  - {l}" for l in unit_fails[:30]]
    md += ["", "## Reference runs (`reference/`, time histories in the CSVs)", "",
           "| case | args | hand-off (s) | acquire (s) | nadir RMS (deg) | nadir p95 (deg) | resets | max pos err (km) |",
           "|---|---|---|---|---|---|---|---|"] + ref_lines
    md += ["", "## Dev-board replica (`devboard.txt`)", "",
           "`adcs-fsw-mock` is the host copy of the PVDXos `PLANT_SIM` firmware build (adcs_mock.c plant config +",
           "adcs_task.c TLE / UTC handling). The real dev board must be run by hand; these should match it.", "",
           "| case | result |", "|---|---|"] + dev_lines
    md += ["", "## Monte Carlo scenarios", "",
           f"Requirements used: hand-off within {a.handoff_limit_orbits:g} orbits; settled nadir p95 <= {a.p95_limit:g} deg "
           "(settled = from one orbit after the first hand-off to the end, so it INCLUDES any fault: for fault "
           "scenarios read the recovery columns instead).", "",
           f"- **recovered**: after the fault started, pointing again with nadir < {a.p95_limit:g} deg for 600 s (plant_sim point_lim, default 15).",
           "- **ecl margin**: median time from the (re-)hand-off to the next eclipse entry "
           "(eclipse_handoff / retumble_eclipse aim for 10-300 s).",
           "- **pos err**: P99 over runs of the worst position error vs truth (km).",
           f"- **avail**: share of the settled time pointing with nadir < {a.p95_limit:g} deg, typical run / worst 10% "
           "(P50 / P10). **longest out**: longest stretch NOT available, typical / worst 10% (P50 / P90). Together they "
           "say whether the bad time is short spikes or long losses, which p95 alone can't.", "",
           "| scenario | runs | errors | hand-off in time | never | settled p95 ok | avail P50/P10 (%) | longest out P50/P90 (s) | "
           "had resets | P50 nadir RMS | P50 nadir RMS pointing | P90 nadir p95 | recovered | P90 recover (s) | P50 ecl margin (s) | P99 pos err (km) |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"] + table
    if skipped:
        md += ["", f"Skipped (out of time): {', '.join(skipped)}. Run them with `--only {','.join(skipped)}`."]
    md += ["", "## Scenario details", "",
           "Each scenario read with the metrics for its own question (tools/mc/views.py). Fault scenarios: "
           f"**recovered** = pointing again (< {a.p95_limit:g} deg for 600 s) after the fault; **dropped to B-dot** counts runs "
           "that were pointing when it hit.", ""] + details
    md += ["", "## Scenario descriptions", ""] + [f"- **{k}** ({v[0]:g} orbits): {v[1]}" for k, v in SCENARIOS.items()]
    md += ["", "## Re-running one bad case", "",
           "Each report ends with its worst runs. To reproduce run R of scenario S exactly, with a time history:", "",
           "```", f"python3 tools/mc/run_mc.py --scenario S --seed {a.seed} --start R --n 1 --out one.csv csv=runR.csv",
           "```", ""]
    open(os.path.join(out, "SUMMARY.md"), "w").write("\n".join(md))
    log(f"done in {hours:.1f} h: {os.path.join(out, 'SUMMARY.md')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
