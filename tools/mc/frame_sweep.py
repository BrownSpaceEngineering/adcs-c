#!/usr/bin/env python3
"""
Hardware frame / wiring sweep: every way the magnetometer, gyro or magnetorquers can be mounted or wired
differently from what flight software assumes, FROM LAUNCH and never corrected, at several tip-off rates.

    python3 tools/mc/frame_sweep.py --sims build/adcs-plant-sim build-plain/adcs-plant-sim --out sweep.csv
    python3 tools/mc/frame_sweep.py --report sweep.csv

Cases (plant keys hw_mag_map / hw_gyro_map / hw_coil_map, coil_gain, *_dead):
  mag_map   all 47 wrong signed permutations of the magnetometer axes (rotations AND reflections)
  gyro_map  all 47 wrong signed permutations of the gyro axes
  coil_map  all 47 wrong signed permutations of the coil wiring (swaps, reversals, both)
  coil_open each non-empty set of open coils (7)
  dead      magnetometer dead, gyro dead (whole run)
  nominal   as built
Each case runs at every --rates tip-off magnitude (deg/s) with --seeds parameter draws from run_mc.draw
(inertia, orbit, noise, tip-off direction, attitude).

The error is labelled by what it does to a vector (trace and determinant of the signed permutation, the
same in sensor and body axes): rot90 / rot120 / rot180 (det +1) and mirror (one axis flipped) / inversion
(all flipped) / rotmirror (det -1, the rest). For B-dot the coil and magnetometer errors act the same way:
the power is -k (w x B)^T E (w x B), so an error E that is negative along w x B pumps energy in.
"""
import argparse
import csv
import itertools
import math
import os
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_mc  # noqa: E402

IDENT = (1, 2, 3)


def signed_perms():
    for perm in itertools.permutations((1, 2, 3)):
        for signs in itertools.product((1, -1), repeat=3):
            yield tuple(p * s for p, s in zip(perm, signs))


def label(c):
    tr = sum((1 if x > 0 else -1) for i, x in enumerate(c) if abs(x) == i + 1)
    det = run_mc.perm_det(list(c))
    if det > 0:
        return {3: "ident", 1: "rot90", -1: "rot180", 0: "rot120"}[tr]
    return {1: "mirror", -3: "inversion", -1: "rotmirror", 0: "rotmirror"}[tr]


def cases():
    out = [("nominal", "ident", "1,2,3", {})]
    for c in signed_perms():
        if c == IDENT:
            continue
        code = ",".join(str(x) for x in c)
        out.append(("mag_map", label(c), code, {"hw_mag_map": code}))
        out.append(("gyro_map", label(c), code, {"hw_gyro_map": code}))
        out.append(("coil_map", label(c), code, {"hw_coil_map": code}))
    for mask in range(1, 8):
        g = ",".join("0" if mask & (1 << j) else "1" for j in range(3))
        out.append(("coil_open", f"{bin(mask).count('1')}open", g, {"coil_fault_t": "0", "coil_gain": g}))
    out.append(("dead", "mag_dead", "-", {"mag_dead_t0": "0", "mag_dead_t1": "1e9"}))
    out.append(("dead", "gyro_dead", "-", {"gyro_dead_t0": "0", "gyro_dead_t1": "1e9"}))
    return out


def run(sim, case, rate, seed_i, orbits, base_seed):
    fam, lab, code, keys = case
    p = run_mc.draw(seed_i, base_seed)
    n = math.sqrt(sum(x * x for x in p["w0_vec"])) or 1.0
    p["w0_vec"] = [x / n * rate for x in p["w0_vec"]]
    args = [sim] + run_mc.to_args(p, seed_i + 1, orbits) + [f"{k}={v}" for k, v in keys.items()]
    res = subprocess.run(args, capture_output=True, text=True, timeout=600)
    s = {}
    for line in res.stdout.splitlines():
        if line.startswith("SUMMARY"):
            for tok in line.split()[1:]:
                k, _, v = tok.partition("=")
                s[k] = v
    row = {"sim": os.path.basename(os.path.dirname(sim)), "family": fam, "label": lab, "code": code, "rate": rate,
           "seed_i": seed_i, "rc": res.returncode}
    for k in ("handoff_s", "point_frac_settled", "avail15", "nadir_p95_pt", "resets", "n_drops", "w_max_degps",
              "w_end_degps", "bdot_gyro_cycles", "bdot_frame_disagree", "rej_bdot_spinup", "bdot_spinup_t_s",
              "rej_mag_gyro_mismatch", "rej_gated"):
        row[k] = s.get(k, "")
    row["outcome"] = outcome(row)
    return row


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def outcome(r):
    """POINT: holds nadir < 15 deg half the settled time. CALM: detumbled (< 3 deg/s at the end) but not pointing.
    SPINUP: ends faster than it started. SLOW: still slowing down. STUCK: none of these."""
    w0, we = float(r["rate"]), f(r["w_end_degps"])
    if f(r["avail15"]) >= 0.5:
        return "POINT"
    if we < 3.0:
        return "CALM"
    if we > max(1.2 * w0, w0 + 3.0):
        return "SPINUP"
    if we < 0.8 * w0:
        return "SLOW"
    return "STUCK"


OUTCOMES = ("POINT", "CALM", "SLOW", "STUCK", "SPINUP")


def report(rows):
    sims = sorted({r["sim"] for r in rows})
    rates = sorted({int(float(r["rate"])) for r in rows})
    groups = defaultdict(lambda: defaultdict(int))
    for r in rows:
        groups[(r["family"], r["label"], r["sim"], int(float(r["rate"])))][r["outcome"]] += 1
    keys = sorted({(r["family"], r["label"]) for r in rows})
    print("Outcome counts per case group: POINT / CALM / SLOW / STUCK / SPINUP")
    hdr = f"{'family':10s} {'error':10s} {'sim':12s}" + "".join(f"{f'{w} deg/s':>20s}" for w in rates)
    print(hdr)
    for fam, lab in keys:
        for sim in sims:
            cells = []
            for w in rates:
                g = groups[(fam, lab, sim, w)]
                cells.append("/".join(f"{g[o]:d}" for o in OUTCOMES))
            print(f"{fam:10s} {lab:10s} {sim:12s}" + "".join(f"{c:>20s}" for c in cells))
    # per-code detail for the cases that differ between sims or spin up
    print("\nCases that SPIN UP in any sim (code: outcomes per rate, sim by sim):")
    by_code = defaultdict(list)
    for r in rows:
        by_code[(r["family"], r["label"], r["code"])].append(r)
    for (fam, _, code), rs in sorted(by_code.items()):
        if not any(r["outcome"] == "SPINUP" for r in rs):
            continue
        parts = []
        for sim in sims:
            seq = []
            for w in rates:
                o = [r["outcome"][0:2] for r in rs if r["sim"] == sim and int(float(r["rate"])) == w]
                seq.append("".join(sorted(o)))
            parts.append(f"{sim}: " + " ".join(seq))
        print(f"  {fam:9s} {code:9s} {rs[0]['label']:10s} " + " | ".join(parts))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sims", nargs="+", default=[run_mc.DEFAULT_SIM])
    ap.add_argument("--rates", type=float, nargs="+", default=[10, 30, 60, 150])
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--orbits", type=float, default=8)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--only", default="", help="comma list of families to run")
    ap.add_argument("--out", default="frame_sweep.csv")
    ap.add_argument("--report", default="", help="only print the report for an existing CSV")
    a = ap.parse_args()
    if a.report:
        report(list(csv.DictReader(open(a.report))))
        return
    cs = [c for c in cases() if not a.only or c[0] in a.only.split(",")]
    jobs = [(sim, c, w, i) for sim in a.sims for c in cs for w in a.rates for i in range(a.seeds)]
    print(f"{len(jobs)} runs ({len(cs)} cases x {len(a.rates)} rates x {a.seeds} seeds x {len(a.sims)} sims)", flush=True)
    rows = []
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(run, s, c, w, i, a.orbits, a.seed) for s, c, w, i in jobs]
        for k, fu in enumerate(as_completed(futs), 1):
            rows.append(fu.result())
            if k % max(1, len(jobs) // 10) == 0:
                print(f"  {k}/{len(jobs)}", flush=True)
    keys = list(rows[0].keys())
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}")
    report(rows)


if __name__ == "__main__":
    main()
