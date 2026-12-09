#!/usr/bin/env python3
"""Monte Carlo on the dev board: each run is built into the PVDXos PLANT_SIM firmware, flashed, and scored on the board.

For run i of a scenario this takes EXACTLY the plant settings tools/mc/run_mc.py gives the laptop sims (same draws,
same key=value string, parsed on the board by the same adcs-c plant_args.c), so the board result can be put next to
the laptop full-task result for the same run (--compare). Per run:
  1. write <PVDXos>/src/tasks/adcs/adcs_mock_args.h (#define MOCK_ARGS "...")      generated, removed afterwards
  2. make dev PLANT_SIM=1 MOCK_DEFS=-DMOCK_ARGS_FILE                                   in the PVDXos checkout
  3. JLinkExe -CommanderScript flash.jlink                                            flash and start
  4. read RTT (channel 1) until the board logs "MOCK_DONE key=value ..." (adcs_mock.c), or a timeout / fatal
  5. one CSV row: board_* metrics (+ laptop_* from build/adcs-plant-sim-fsw with --compare), raw log in --logs

    python3 tools/pvdxos/board_run.py --n 3 --compare                    # 3 nominal runs, board vs laptop
    python3 tools/pvdxos/board_run.py --scenario sensor_faults --start 10 --n 5
    python3 tools/pvdxos/board_run.py --n 1 --dry-run                    # build only, no board needed
    python3 tools/pvdxos/board_run.py --parse-log logs/run0.log          # re-score a saved log

Needs: the board on a J-Link, JLinkExe, arm-none-eabi-gcc, and `pip install pylink-square`. Don't run tools/rtt.sh
at the same time (one J-Link connection at a time).

On the board, the plant steps once per ADCS loop (1 ms yield, not real time), so a run takes as long as
(ticks x step time): check step_ms_max and the first few minutes of the log before queueing a long campaign.

NOT modelled on the board (runs that need them are skipped, status "unsupported"): reboots, sensor-map / coil-config
/ override uplinks (they go through the laptop full-task sim's real uplink path instead), clock jumps, flight-software
timing faults, eclipse-timed starts and retumbles, and gain overrides (host builds only). Event metrics (detect /
recover times) aren't computed on the board: compare pointing scores, hand-off and step times.
"""
import argparse
import csv
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tools", "mc"))
import run_mc  # noqa: E402

CHIP = "ATSAMD51P20A"
RTT_CHANNEL = 1
ARGS_HEADER = os.path.join("src", "tasks", "adcs", "adcs_mock_args.h")
MOCK_C = os.path.join("src", "tasks", "adcs", "adcs_mock.c")
DONE_KEYS = ["seed", "orbits", "armed", "handoff_s", "avail15", "nadir_rms_pt", "nadir_p95_pt", "nadir_max_pt",
             "pos_err_max_km", "resets", "n_settled", "uplinks", "step_ms_max"]
LAPTOP_KEYS = ["handoff_s", "avail15", "nadir_rms_pt", "nadir_p95_pt", "nadir_max_pt", "pos_err_max_km", "resets"]
# keys whose events the board mock can't reproduce (see the docstring); a run with any of them is skipped
UNSUPPORTED = {"reboot_t": "reboot", "map_bad_t0": "sensor-map uplink", "coil_cfg_t0": "coil-config uplink",
               "override_t": "override uplink", "clock_jump_t0": "clock jump", "dt_fault_t0": "timing fault",
               "dt_jitter": "timing fault", "dt_miss_p": "timing fault", "dt_bad_p": "timing fault",
               "dt_scale": "timing fault", "start_before_eclipse_s": "eclipse-timed start",
               "retumble_mode": "retumble", "kp_scale": "gain override", "kd_scale": "gain override",
               "bdot_scale": "gain override"}
FATAL_RE = re.compile(r"\bfatal\b|FATAL|HardFault|stack overflow|watchdog", re.IGNORECASE)


def run_args(scenario, i, seed, orbits):
    """The key=value list run_mc gives the laptop for this run (minus csv / quiet), and the unsupported keys in it"""
    p = run_mc.draw(i, seed)
    p.update(run_mc.apply_scenario(scenario, i, seed, p))
    args = [a for a in run_mc.to_args(p, i + 1, orbits) if not a.startswith(("csv=", "quiet="))]
    # a key set to its "off" value (inf time, 0, dt_scale=1) doesn't count
    bad = sorted({UNSUPPORTED[k] for k, v in (a.split("=", 1) for a in args) if k in UNSUPPORTED
                  and not (v in ("inf", "nan") or (k in ("dt_scale",) and float(v) == 1.0)
                           or (k not in ("dt_scale",) and _is_zero(v)))})
    return args, bad


def _is_zero(v):
    try:
        return float(v) == 0.0
    except ValueError:
        return False


def parse_done(text):
    """The last complete MOCK_DONE line in a board log as a dict, or None"""
    best = None
    for line in text.splitlines():
        k = line.find("MOCK_DONE")
        if k < 0:
            continue
        kv = dict(x.split("=", 1) for x in line[k:].split()[1:] if "=" in x)
        if all(key in kv for key in DONE_KEYS):  # RTT drops parts of lines when its buffer is full: need them all
            best = kv
    return best


def sh(cmd, cwd, log, timeout):
    with open(log, "a") as f:
        f.write(f"\n$ {' '.join(cmd)}\n")
        f.flush()
        r = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
    return r.returncode


def build(pvdxos, args, log):
    hdr = os.path.join(pvdxos, ARGS_HEADER)
    text = " ".join(args).replace("\\", "\\\\").replace('"', '\\"')
    with open(hdr, "w") as f:
        f.write("/* GENERATED by adcs-c tools/pvdxos/board_run.py for one Monte Carlo run: do not commit */\n")
        f.write(f'#define MOCK_ARGS "{text}"\n')
    os.utime(os.path.join(pvdxos, MOCK_C))  # make doesn't track -D flags or this header: force the rebuild
    return sh(["make", "dev", "PLANT_SIM=1", "MOCK_DEFS=-DMOCK_ARGS_FILE"], pvdxos, log, 1800) == 0


def flash(pvdxos, log):
    rc = sh(["JLinkExe", "-CommanderScript", "flash.jlink"], pvdxos, log, 300)
    out = open(log).read().split("$ JLinkExe")[-1]  # JLinkExe often exits 0 even when it failed: read its output
    return rc == 0 and not re.search(r"Cannot connect|Could not|Failed to|\*\*\*\*\*\* Error", out)


def capture(log, timeout_s, quiet):
    """Reads RTT until a complete MOCK_DONE line, a fatal error, or the timeout. Returns (status, done dict)"""
    try:
        import pylink
    except ImportError:
        sys.exit("missing python module: pip install pylink-square")
    jl = pylink.JLink()
    jl.open()
    jl.connect(chip_name=CHIP)
    jl.rtt_start()
    t0 = time.time()
    buf, last_print = "", 0.0
    try:
        with open(log, "a") as f:
            f.write("\n--- RTT ---\n")
            while time.time() - t0 < timeout_s:
                data = jl.rtt_read(RTT_CHANNEL, 4096)
                if not data:
                    time.sleep(0.05)
                    continue
                text = bytes(data).decode("ascii", errors="replace")
                f.write(text)
                f.flush()
                buf = (buf + text)[-20000:]
                done = parse_done(buf)
                if done:
                    return "ok", done
                m = FATAL_RE.search(text)
                if m:
                    return f"board error: {text[max(0, m.start() - 80):m.end() + 80].strip()!r}", None
                if not quiet and time.time() - last_print > 30:
                    last = [l for l in buf.splitlines() if "adcs mock: t " in l]
                    if last:
                        print("   ", last[-1].strip()[:150])
                    last_print = time.time()
        return f"timeout after {timeout_s / 60:.0f} min", None
    finally:
        try:
            jl.rtt_stop()
        except Exception:
            pass
        jl.close()


def laptop(args):
    sim = os.path.join(REPO, "build", "adcs-plant-sim-fsw")
    if not os.path.exists(sim):
        return {"laptop_status": "no build/adcs-plant-sim-fsw"}
    r = subprocess.run([sim] + args + ["csv=none", "quiet=1"], capture_output=True, text=True, timeout=7200)
    kv = {}
    for line in r.stdout.splitlines():
        if line.startswith("SUMMARY"):
            kv.update(x.split("=", 1) for x in line.split()[1:] if "=" in x)
    out = {f"laptop_{k}": kv.get(k, "") for k in LAPTOP_KEYS}
    out["laptop_status"] = "ok" if kv else f"failed rc={r.returncode}"
    return out


def pvdxos_dir(given):
    if given:
        return given
    cache = os.path.join(REPO, "build", "CMakeCache.txt")
    if os.path.exists(cache):
        for line in open(cache):
            if line.startswith("PVDXOS_DIR:") and line.strip().split("=", 1)[1]:
                return line.strip().split("=", 1)[1]
    sys.exit("give --pvdxos /path/to/PVDXosV2 (or configure adcs-c with -DPVDXOS_DIR=...)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenario", default="nominal", choices=sorted(run_mc.SCENARIOS) + ["nominal"])
    ap.add_argument("--n", type=int, default=1)
    ap.add_argument("--start", type=int, default=0, help="first run index")
    ap.add_argument("--seed", type=int, default=2026, help="campaign seed (as run_mc / overnight)")
    ap.add_argument("--orbits", type=float, default=None, help="default: the scenario's")
    ap.add_argument("--pvdxos", default=None, help="PVDXosV2 checkout (default: CMake PVDXOS_DIR)")
    ap.add_argument("--out", default="board_runs.csv")
    ap.add_argument("--logs", default="board_logs", help="folder for each run's build / flash / RTT log")
    ap.add_argument("--timeout-min", type=float, default=240.0, help="per run")
    ap.add_argument("--compare", action="store_true", help="also run the laptop full-task sim on the same run")
    ap.add_argument("--dry-run", action="store_true", help="build each run's firmware only (no board needed)")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--parse-log", default=None, help="print the MOCK_DONE result of a saved log and exit")
    a = ap.parse_args()

    if a.parse_log:
        print(parse_done(open(a.parse_log, errors="replace").read()))
        return 0
    pv = pvdxos_dir(a.pvdxos)
    orbits = a.orbits if a.orbits is not None else run_mc.SCENARIOS.get(a.scenario, (6,))[0]
    os.makedirs(a.logs, exist_ok=True)
    cols = (["run", "scenario", "status", "minutes"] + [f"board_{k}" for k in DONE_KEYS] +
            ([f"laptop_{k}" for k in LAPTOP_KEYS] + ["laptop_status"] if a.compare else []) + ["args"])
    new = not os.path.exists(a.out)
    try:
        with open(a.out, "a", newline="") as fo:
            w = csv.DictWriter(fo, fieldnames=cols)
            if new:
                w.writeheader()
            for i in range(a.start, a.start + a.n):
                args, bad = run_args(a.scenario, i, a.seed, orbits)
                row = {"run": i, "scenario": a.scenario, "args": " ".join(args)}
                log = os.path.join(a.logs, f"{a.scenario}_run{i}.log")
                open(log, "w").write(f"run {i} scenario {a.scenario} seed {a.seed}\nargs: {' '.join(args)}\n")
                t0 = time.time()
                print(f"run {i}: ", end="", flush=True)
                if bad:
                    row["status"] = "unsupported: " + ", ".join(bad)
                elif not build(pv, args, log):
                    row["status"] = "build failed"
                elif a.dry_run:
                    row["status"] = "built (dry run)"
                elif not flash(pv, log):
                    row["status"] = "flash failed"
                else:
                    status, done = capture(log, a.timeout_min * 60, a.quiet)
                    row["status"] = status
                    for k in DONE_KEYS:
                        row[f"board_{k}"] = (done or {}).get(k, "")
                if a.compare and not bad:
                    row.update(laptop(args))
                row["minutes"] = f"{(time.time() - t0) / 60:.1f}"
                print(row["status"], (f"| board p95 {row.get('board_nadir_p95_pt')} avail15 {row.get('board_avail15')}"
                                      if row.get("board_avail15") else ""),
                      (f"| laptop p95 {row.get('laptop_nadir_p95_pt')} avail15 {row.get('laptop_avail15')}"
                       if a.compare and row.get("laptop_avail15") else ""), f"| log {log}")
                w.writerow(row)
                fo.flush()
    finally:
        hdr = os.path.join(pv, ARGS_HEADER)
        if os.path.exists(hdr):
            os.remove(hdr)  # never leave the generated header in the PVDXos checkout
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
