#!/usr/bin/env python3
"""
Polarity test tables -> sensor frame maps, in the encoding of include/sensor_frames.h.

    python3 tools/polarity/frame_from_tables.py --mag mag.csv --gyro gyro.csv
    python3 tools/polarity/frame_from_tables.py --selftest

Runs offline, standard library only. Nothing is sent anywhere.

INPUT (CSV, header row, column names are case-insensitive; extra columns are ignored)

  Magnetometer table: the averaged raw reading in the chip's own axes (any unit, uT expected)
      orientation,u8,u9,u10
      +X up,-47,5,18
      +X down,46,-4,-17
      ...
  Gyro table: either the big axis and its sign ...
      orientation,big_axis,sign
      +X up,y,-1
  ... or the whole raw reading
      orientation,gx,gy,gz
      +X up,0.4,-61.2,1.1

  orientation = "+X up", "+X down", "-Y up" (= "+Y down"), ... : which BODY axis points up (away from
  Earth). Gyro rows: the satellite is spun RIGHT-HANDED about the up direction, as in the test plan.
  Any subset of the 6 rows works; all 6 give the most checks.

OUTPUT

  Per device: the map as sensor_frames.h codes, body[i] = sign * sensor[|code|-1] (e.g. the as-built
  magnetometer {1, 2, -3} means body = [U8, U9, -U10]), the matching C initializer, whether it equals
  the as-built map, how decisive the answer is, and warnings when the data disagree with itself.

METHOD

  Magnetometer: the Earth's field points DOWN here (about -47 uT along whatever axis is up). For a
  candidate map P, the reading turned into the body frame, P m, must have a large NEGATIVE component
  along the up axis in every row. Score = -sum over rows of (P m) . up, over all 48 signed
  permutations; the best one wins. An up/down pair of rows cancels any constant offset (hard iron),
  because the score only depends on their difference.
  Gyro: spinning right-handed about up means w_body points ALONG up. Score = sum of (P g) . up (g made
  unit length, so a faster spin doesn't count more), over the 24 rotations (a single gyro chip can't
  be mirrored; a mirror that fits better is reported as a test mistake).
"""
import argparse
import csv
import itertools
import math
import random
import re
import sys

AXES = "xyz"
# As built (src/sensor_frames.c): codes are +-(sensor axis + 1) per body axis
AS_BUILT = {"mag": (1, 2, -3), "gyro": (-2, -1, -3)}
SENSOR_NAMES = {"mag": ("U8", "U9", "U10"), "gyro": ("gyro x", "gyro y", "gyro z")}
FIELD_DOWN_UT = 47.0  # vertical field magnitude in Providence, for the plausibility check only


# ---------------------------------------------------------------- maps

def all_maps():
    """Every signed permutation as codes (c0, c1, c2): body[i] = sign(ci) * sensor[|ci| - 1]."""
    for perm in itertools.permutations((1, 2, 3)):
        for signs in itertools.product((1, -1), repeat=3):
            yield tuple(p * s for p, s in zip(perm, signs))


def det(codes):
    """+1 rotation, -1 reflection."""
    perm = [abs(c) - 1 for c in codes]
    inversions = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
    sign = -1 if inversions % 2 else 1
    for c in codes:
        sign *= 1 if c > 0 else -1
    return sign


def to_body(codes, v):
    return [(1 if c > 0 else -1) * v[abs(c) - 1] for c in codes]


def to_sensor(codes, b):
    out = [0.0, 0.0, 0.0]
    for i, c in enumerate(codes):
        out[abs(c) - 1] = (1 if c > 0 else -1) * b[i]
    return out


def describe(codes, dev):
    names = SENSOR_NAMES[dev]
    return "body = [" + ", ".join(("-" if c < 0 else "") + names[abs(c) - 1] for c in codes) + "]"


def c_initializer(codes):
    axis = ", ".join(f"{abs(c) - 1}" for c in codes)
    sign = ", ".join("1.0f" if c > 0 else "-1.0f" for c in codes)
    return f"{{ .axis = {{{axis}}}, .sign = {{{sign}}} }}"


# ---------------------------------------------------------------- input

def parse_orientation(text):
    """'+X up' -> body unit vector pointing up, e.g. [1, 0, 0]."""
    m = re.fullmatch(r"\s*([+-]?)\s*([xyz])\s*[- _]*\s*(up|down)\s*", text.strip().lower())
    if not m:
        raise ValueError(f"can't read orientation {text!r} (expected like '+X up' or '+Z down')")
    s = -1 if m.group(1) == "-" else 1
    if m.group(3) == "down":
        s = -s
    up = [0.0, 0.0, 0.0]
    up[AXES.index(m.group(2))] = float(s)
    return up


def read_rows(path):
    with open(path, newline="") as fh:
        rows = [{(k or "").strip().lower(): (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh)]
    return [r for r in rows if r.get("orientation")]


def num(r, *names):
    for n in names:
        if r.get(n, "") != "":
            return float(r[n])
    raise ValueError(f"row {r.get('orientation')!r}: missing one of {names}")


def read_mag(path):
    out = []
    for r in read_rows(path):
        out.append((r["orientation"], parse_orientation(r["orientation"]),
                    [num(r, "u8", "x"), num(r, "u9", "y"), num(r, "u10", "z")]))
    return out


def read_gyro(path):
    out = []
    for r in read_rows(path):
        up = parse_orientation(r["orientation"])
        if r.get("gx", "") != "":
            g = [num(r, "gx"), num(r, "gy"), num(r, "gz")]
        else:
            a = r.get("big_axis", "").lower().replace("g_", "").replace("g", "").strip()
            a = {"1": "x", "2": "y", "3": "z"}.get(a, a)
            if a not in AXES:
                raise ValueError(f"row {r['orientation']!r}: big_axis {r.get('big_axis')!r} isn't x, y or z")
            s = r.get("sign", "").replace(" ", "")
            if s in ("+", "+1", "1", "1.0", "+1.0"):
                sv = 1.0
            elif s in ("-", "-1", "-1.0"):
                sv = -1.0
            else:
                raise ValueError(f"row {r['orientation']!r}: sign {s!r} isn't +1 or -1")
            g = [0.0, 0.0, 0.0]
            g[AXES.index(a)] = sv
        out.append((r["orientation"], up, g))
    return out


# ---------------------------------------------------------------- solving

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(v):
    n = math.sqrt(dot(v, v))
    return [x / n for x in v] if n > 0 else v


def solve(dev, rows):
    """Score every candidate map; returns (ranked list of (score, codes), notes)."""
    if dev == "mag":
        # field down: body component along up should be large and negative
        score = lambda c: -sum(dot(to_body(c, m), up) for _, up, m in rows)
        cands = list(all_maps())
    else:
        score = lambda c: sum(dot(to_body(c, unit(g)), up) for _, up, g in rows)
        cands = list(all_maps())
    ranked = sorted(((score(c), c) for c in cands), key=lambda t: -t[0])
    return ranked


def report(dev, rows):
    print(f"\n=== {'Magnetometer' if dev == 'mag' else 'Gyro'} ({len(rows)} rows) ===")
    warnings = []
    ups = {tuple(up) for _, up, _ in rows}
    covered = {i for up in ups for i in range(3) if up[i] != 0}
    for i in range(3):
        if i not in covered:
            warnings.append(f"no row with body {AXES[i].upper()} up or down: that axis is a GUESS "
                            "(filled in by elimination at best)")
    ranked = solve(dev, rows)
    if dev == "gyro" and det(ranked[0][1]) < 0 and ranked[0][0] > ranked[1][0] + 1e-9:
        # A single chip can't be mirrored: one axis pair was spun the wrong way (or mislabelled). Each rotation one
        # sign flip away from the mirror is a candidate; the one that flips a body axis names the rows to redo.
        mirror = ranked[0][1]
        print(f"  RESULT: INCONCLUSIVE. The rows fit a MIRRORED map {{{', '.join(str(c) for c in mirror)}}} "
              f"({describe(mirror, dev)}),")
        print("          which a single gyro chip can't be: one up/down pair was most likely spun the wrong way.")
        for i in range(3):
            cand = tuple(-c if j == i else c for j, c in enumerate(mirror))
            tag = "  <- as built" if cand == AS_BUILT[dev] else ""
            print(f"          if the body {AXES[i].upper()} rows are the wrong ones: {{{', '.join(str(c) for c in cand)}}}{tag}")
        print("  -> re-spin the rows of the axis marked 'as built' first (if any), then run this again")
        return mirror, ["mirrored gyro fit"]
    if dev == "gyro":
        ranked = [t for t in ranked if det(t[1]) > 0]
    best_s, best = ranked[0]
    second_s, second = ranked[1]
    ties = [c for s, c in ranked if abs(s - best_s) < 1e-9]
    norm = max(abs(best_s), 1e-12)

    # per-row checks with the chosen map
    for name, up, v in rows:
        b = to_body(best, v if dev == "mag" else unit(v))
        k = next(i for i in range(3) if up[i] != 0)
        along = b[k] * up[k]
        if dev == "mag":
            if along >= 0:
                warnings.append(f"row {name!r}: field along the up axis is {along:+.1f}, should be about "
                                f"-{FIELD_DOWN_UT:.0f} (points down)")
            elif max(abs(x) for x in b) > abs(b[k]) + 1e-9:
                warnings.append(f"row {name!r}: a horizontal axis reads more than the vertical one. Nearby "
                                "steel, a tilted table, or a wrong row label?")
        else:
            if along < 0.7:
                warnings.append(f"row {name!r}: only {along:+.2f} of the spin is along the up axis with this "
                                "map (wobbly spin, wrong direction, or mislabelled row)")

    if dev == "mag":
        verts = [dot(to_body(best, m), up) for _, up, m in rows]
        mags = [math.sqrt(dot(m, m)) for _, _, m in rows]
        print(f"  vertical field with this map: mean {sum(verts) / len(verts):+.1f} "
              f"(expect about -{FIELD_DOWN_UT:.0f} uT; min {min(verts):+.1f}, max {max(verts):+.1f})")
        print(f"  |B| per row: {', '.join(f'{x:.1f}' for x in mags)} (should all be about the same, ~50 uT)")
        if max(mags) > 1.25 * min(mags):
            warnings.append("|B| varies by more than 25% between rows: something magnetic nearby, or a bad row")
        # hard-iron offset from up/down pairs
        for i in range(3):
            pu = [m for _, up, m in rows if up[i] > 0]
            pd = [m for _, up, m in rows if up[i] < 0]
            if pu and pd:
                off = [(a + b) / 2 for a, b in zip(pu[0], pd[0])]
                print(f"  offset from the {AXES[i].upper()} up/down pair (sensor axes): "
                      f"[{', '.join(f'{x:+.1f}' for x in off)}]")

    print(f"  RESULT: codes {{{', '.join(str(c) for c in best)}}}   {describe(best, dev)}")
    print(f"  C:      {c_initializer(best)}")
    print(f"  margin over the runner-up {second}: {100 * (best_s - second_s) / norm:.0f}% of the best score")
    if len(ties) > 1:
        warnings.append(f"{len(ties)} maps fit equally well ({', '.join(str(t) for t in ties)}): add the missing "
                        "rows, the data can't tell them apart")
    same = tuple(best) == AS_BUILT[dev]
    print(f"  as built {AS_BUILT[dev]}: {'MATCHES' if same else 'DIFFERENT'}")
    if not same:
        print(f"  -> if this holds up on a re-test: change {dev.upper()}_AS_BUILT in src/sensor_frames.c to "
              f"{c_initializer(best)}")
        print(f"     (or, after launch, uplink SET_ADCS_CONFIG {dev}_map = {', '.join(str(c) for c in best)})")
    for w in warnings:
        print(f"  WARNING: {w}")
    return best, warnings


# ---------------------------------------------------------------- self-test

def fake_rows(dev, codes, rng, noise):
    """The 6 test-plan rows for hardware with map `codes`, with a random heading and offsets."""
    rows = []
    offset = [rng.uniform(-15, 15) for _ in range(3)]
    for k in range(3):
        for s, word in ((1, "up"), (-1, "down")):
            up = [0.0, 0.0, 0.0]
            up[k] = float(s)
            if dev == "mag":
                # body field: -47 along up, ~20 uT horizontal in a random direction perpendicular to up
                h = [rng.gauss(0, 1) for _ in range(3)]
                h = [x - dot(h, up) * u for x, u in zip(h, up)]
                h = [20 * x for x in unit(h)]
                b = [hx - FIELD_DOWN_UT * u for hx, u in zip(h, up)]
                m = [x + o + rng.gauss(0, noise) for x, o in zip(to_sensor(codes, b), offset)]
            else:
                w = [60 * u + rng.gauss(0, 12) for u in up]  # wobbly hand spin, ~60 deg/s
                m = to_sensor(codes, w)
            rows.append((f"+{AXES[k].upper()} {word}", up, m))
    return rows


def selftest():
    rng = random.Random(1)
    fails = 0
    import contextlib
    import io
    for dev in ("mag", "gyro"):
        maps = [c for c in all_maps() if dev == "mag" or det(c) > 0]
        for codes in maps:
            for trial in range(20):
                rows = fake_rows(dev, codes, rng, noise=2.0)
                with contextlib.redirect_stdout(io.StringIO()):
                    best, _ = report(dev, rows)
                if tuple(best) != codes:
                    fails += 1
                    print(f"FAIL {dev} true {codes} got {best}")
        print(f"{dev}: {len(maps)} maps x 20 trials checked")
    # the test plan's own Expected columns must give the as-built maps
    plan_mag = [("+X up", [-47, 0, 0]), ("+X down", [47, 0, 0]), ("+Y up", [0, -47, 0]),
                ("+Y down", [0, 47, 0]), ("+Z up", [0, 0, 47]), ("+Z down", [0, 0, -47])]
    plan_gyro = [("+X up", [0, -1, 0]), ("+X down", [0, 1, 0]), ("+Y up", [-1, 0, 0]),
                 ("+Y down", [1, 0, 0]), ("+Z up", [0, 0, -1]), ("+Z down", [0, 0, 1])]
    with contextlib.redirect_stdout(io.StringIO()):
        bm, _ = report("mag", [(n, parse_orientation(n), v) for n, v in plan_mag])
        bg, _ = report("gyro", [(n, parse_orientation(n), v) for n, v in plan_gyro])
    for dev, got in (("mag", bm), ("gyro", bg)):
        ok = tuple(got) == AS_BUILT[dev]
        fails += not ok
        print(f"test plan Expected column -> {dev} {got}: {'matches as built' if ok else 'DOES NOT match as built'}")
    print("SELFTEST " + ("PASSED" if fails == 0 else f"FAILED ({fails})"))
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mag", help="magnetometer table CSV")
    ap.add_argument("--gyro", help="gyro table CSV")
    ap.add_argument("--selftest", action="store_true", help="check the solver on made-up data for every map")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.mag or a.gyro):
        ap.error("give --mag and/or --gyro (or --selftest)")
    any_warn = False
    if a.mag:
        _, w = report("mag", read_mag(a.mag))
        any_warn |= bool(w)
    if a.gyro:
        _, w = report("gyro", read_gyro(a.gyro))
        any_warn |= bool(w)
    if any_warn:
        print("\nThere are warnings: redo the rows they name before trusting the result.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
