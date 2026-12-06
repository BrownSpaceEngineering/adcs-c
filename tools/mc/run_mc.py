#!/usr/bin/env python3
"""
Monte Carlo driver for the host closed loop (build/adcs-plant-sim: plant.c truth + body()).

Each run draws every uncertain truth parameter from the ranges in PARAMS below, runs the sim
for --orbits orbits, and records the inputs plus the sim's SUMMARY line in one CSV row.

    python3 tools/mc/run_mc.py --n 1000 --jobs 10 --out mc_runs.csv
    python3 tools/mc/report_mc.py mc_runs.csv
    python3 tools/mc/run_mc.py --scenario combined --n 300 --out mc_combined.csv
    python3 tools/mc/run_mc.py --list-scenarios

A scenario (--scenario NAME, see SCENARIOS) keeps the nominal draws above and then changes some of
them or adds a randomly drawn fault, with its own default --orbits. The default, "nominal", is exactly
the campaign without scenarios.

Reproducible: run i always uses the parameters drawn from (--seed, i), and sim seed = i + 1.
Standard library only.

THE RANGES BELOW ARE ASSUMPTIONS. Each one says where it comes from; replace them with measured /
spec values (and say so in the comment) before quoting results.
"""
import argparse
import csv
import math
import os
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DEFAULT_SIM = os.path.join(REPO, "build", "adcs-plant-sim")

# Nominal inertia (kg m^2): Simulink Spacecraft Dynamics block (symmetric part) == plant.c J_SC
GYRO_BIAS_SIGMA = 6.981e-3 / 3.0   # rad/s per axis, SCH16T-K01 offset (3-sigma 0.4 deg/s)

J_NOM = [[0.029730, 24.4275e-6, 3672.061e-6],
         [24.4275e-6, 36414.034e-6, -285.496e-6],
         [3672.061e-6, -285.496e-6, 12429.899e-6]]


# ---------------- small linear algebra (no numpy) ----------------
def jacobi_eig(A, sweeps=50):
    """Eigen-decomposition of a symmetric 3x3: returns (eigenvalues, V) with A = V diag(w) V^T."""
    a = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(sweeps):
        off = sum(a[i][j] ** 2 for i in range(3) for j in range(3) if i != j)
        if off < 1e-30:
            break
        for p in range(3):
            for q in range(p + 1, 3):
                if abs(a[p][q]) < 1e-300:
                    continue
                th = 0.5 * math.atan2(2 * a[p][q], a[q][q] - a[p][p])
                c, s = math.cos(th), math.sin(th)
                for k in range(3):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(3):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(3):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p], V[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    return [a[i][i] for i in range(3)], V


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def transpose(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]


def axis_angle(axis, ang):
    x, y, z = axis
    c, s, C = math.cos(ang), math.sin(ang), 1 - math.cos(ang)
    return [[c + x * x * C, x * y * C - z * s, x * z * C + y * s],
            [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
            [z * x * C - y * s, z * y * C + x * s, c + z * z * C]]


def unit_vector(rng):
    z = rng.uniform(-1, 1)
    t = rng.uniform(0, 2 * math.pi)
    r = math.sqrt(1 - z * z)
    return [r * math.cos(t), r * math.sin(t), z]


def random_quaternion(rng):
    """Uniform on SO(3) (Shoemake), scalar first"""
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    a, b = math.sqrt(1 - u1), math.sqrt(u1)
    return [b * math.cos(2 * math.pi * u3), a * math.sin(2 * math.pi * u2),
            a * math.cos(2 * math.pi * u2), b * math.sin(2 * math.pi * u3)]


# ---------------- parameter draws ----------------
def draw_inertia(rng):
    """Principal moments each scaled U(0.8, 1.2) and principal axes rotated by up to 10 deg about a
    random axis. ASSUMPTION: +-20% / 10 deg covers CAD-vs-flight (harness, deployables, battery).
    Re-drawn until the triangle inequality holds (physically realizable)."""
    w, V = jacobi_eig(J_NOM)
    while True:
        ws = [wi * rng.uniform(0.8, 1.2) for wi in w]
        if all(ws[i] + ws[j] > ws[k] for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0))):
            break
    R = axis_angle(unit_vector(rng), math.radians(rng.uniform(0, 10)))
    VR = matmul(R, V)
    D = [[ws[i] if i == j else 0.0 for j in range(3)] for i in range(3)]
    J = matmul(matmul(VR, D), transpose(VR))
    return J


def u(rng, lo, hi):
    return rng.uniform(lo, hi)


def draw(i, base_seed):
    """All parameters for run i. Returns (args for adcs-plant-sim, dict of drawn values for the CSV)."""
    rng = random.Random(base_seed * 1_000_003 + i)
    p = {}
    J = draw_inertia(rng)
    p["J"] = [J[0][0], J[1][1], J[2][2], J[0][1], J[0][2], J[1][2]]

    # orbit. ASSUMPTION: ISS deployment, so the ISS inclination 51.6 deg; +-0.5 deg is a small allowance (the
    # ISS itself holds 51.64 deg, ISS-deployed CubeSats keep it), not a measured spread. Replace with the launch
    # provider's value once known. (Low inclination is no longer a case we plan for; the low_inc scenario is
    # kept but not in the overnight plan.)
    # ASSUMPTION: altitude unknown (rideshare not fixed), so a broad 380-650 km, wide enough to include an ISS
    # deployment (~400-420 km). Lower = more drag = TLEs age faster.
    p["alt_km"] = u(rng, 380, 650)
    p["inc_deg"] = u(rng, 51.1, 52.1)
    p["raan_deg"] = u(rng, 0, 360)
    p["argp_deg"] = u(rng, 0, 360)
    p["ma_deg"] = u(rng, 0, 360)
    p["epoch_offset_days"] = u(rng, 0, 365)   # sun direction / eclipse season

    # deployment. ASSUMPTION: tip-off up to 30 deg/s, any direction, any attitude.
    w0 = u(rng, 0, 30)
    p["w0_vec"] = [w0 * c for c in unit_vector(rng)]
    p["q0"] = random_quaternion(rng)

    # sensors: each parameter independently between the nominal and worst-case values of the
    # Simulink "Sensors (noise)" block (plant.c plant_error_model).
    p["sigma_mag"] = u(rng, 30e-9, 50e-9)
    p["mag_bias"] = [u(rng, -500e-9, 500e-9) for _ in range(3)]          # residual hard iron
    # SCH16T-K01 sheet: turn-on offset 3-sigma 0.4 deg/s = 6.981e-3 rad/s per axis (Gaussian). Uncalibrated:
    # if the flight unit's offset is measured on the ground, replace this with the residual after that.
    p["gyro_bias0"] = [rng.gauss(0.0, GYRO_BIAS_SIGMA) for _ in range(3)]
    gscale = u(rng, 1.0, 3.0)
    p["sigma_gyro"] = [3.2e-5 * gscale, 3.2e-5 * gscale, 4.8e-5 * gscale]  # LPF1 13 Hz nominal .. 3x
    p["sigma_rrw"] = u(rng, 1.4e-7, 5e-7)
    p["sigma_pd"] = u(rng, 0.01, 0.02)
    p["pd_spread"] = u(rng, 0.0, 0.05)
    p["albedo"] = u(rng, 0.0, 0.4)

    # actuators (ADCS_Actuators block nominal .. worst)
    p["sf_err"] = [u(rng, -0.2, 0.2) for _ in range(3)]
    p["m_res"] = [u(rng, -15e-3, 15e-3) for _ in range(3)]
    p["sigma_D"] = u(rng, 1e-3, 5.5e-3)
    p["coupling"] = u(rng, 0.0, 2.0)          # uT/A coil -> magnetometer. ASSUMPTION: hardware said "small"

    # ground segment
    p["uplink_days"] = u(rng, 1.0, 3.0)
    p["sigma_at"] = u(rng, 0.07, 0.27)
    return p


# ---------------- scenarios ----------------
# Worst-case values of the error model (Simulink "Sensors (noise)" / "ADCS_Actuators" worst case, the top
# of the ranges in draw()). The "combined" scenario sets only a FEW of these per run, on purpose: every
# worst case at once (worst=1) is a separate, deliberately pessimistic reference, not a requirement case.
def _worst_signs(rng, mag):
    return [mag * rng.choice((-1.0, 1.0)) for _ in range(3)]


WORST_NOISE = {
    "sigma_mag": lambda rng: 50e-9,
    "mag_bias": lambda rng: _worst_signs(rng, 500e-9),
    "gyro_bias0": lambda rng: _worst_signs(rng, 3.0 * GYRO_BIAS_SIGMA),   # datasheet 3-sigma on every axis
    "sigma_gyro": lambda rng: [3.2e-5 * 3, 3.2e-5 * 3, 4.8e-5 * 3],
    "sigma_rrw": lambda rng: 5e-7,
    "sigma_pd": lambda rng: 0.02,
    "pd_spread": lambda rng: 0.05,
    "albedo": lambda rng: 0.4,
    "sf_err": lambda rng: _worst_signs(rng, 0.2),
    "m_res": lambda rng: _worst_signs(rng, 15e-3),
    "sigma_D": lambda rng: 5.5e-3,
    "coupling": lambda rng: 2.0,
    "sigma_at": lambda rng: 0.27,
}

MAG_AS_BUILT = [1, 2, -3]     # sensor_frames.h uplink codes
GYRO_AS_BUILT = [-2, -1, -3]
ORBIT_S = 5800.0              # rough LEO period, only for picking fault times


def signed_perm(rng):
    axes = [1, 2, 3]
    rng.shuffle(axes)
    return [a * rng.choice((-1, 1)) for a in axes]


def perm_det(c):
    a = [abs(x) - 1 for x in c]
    inv = sum(1 for i in range(3) for j in range(i + 1, 3) if a[i] > a[j])
    d = -1 if inv % 2 else 1
    for x in c:
        d *= 1 if x > 0 else -1
    return d


def wrong_map(rng, as_built, need_rotation):
    while True:
        c = signed_perm(rng)
        if c != as_built and (not need_rotation or perm_det(c) > 0):
            return c


def sun_dir(jd):
    """Low-precision sun direction (ECI, unit), Astronomical Almanac. Good to ~0.01 deg."""
    n = jd - 2451545.0
    L = math.radians((280.460 + 0.9856474 * n) % 360)
    g = math.radians((357.528 + 0.9856003 * n) % 360)
    lam = L + math.radians(1.915) * math.sin(g) + math.radians(0.020) * math.sin(2 * g)
    eps = math.radians(23.439 - 4e-7 * n)
    return [math.cos(lam), math.cos(eps) * math.sin(lam), math.sin(eps) * math.sin(lam)]


def beta_deg(inc_deg, raan_deg, jd):
    """Sun angle above the orbit plane. |beta| ~ 0: longest eclipses."""
    i, O = math.radians(inc_deg), math.radians(raan_deg)
    h = [math.sin(i) * math.sin(O), -math.sin(i) * math.cos(O), math.cos(i)]
    s = sun_dir(jd)
    return math.degrees(math.asin(max(-1.0, min(1.0, sum(a * b for a, b in zip(h, s))))))


def unit_scaled(rng, mag):
    return [mag * c for c in unit_vector(rng)]


# ---- single faults: each returns {sim key: value}. Times are relative to t = 0, or to the arming time
# when the scenario sets arm_after_point_s (the sim holds every fault back until the satellite has been
# pointing that long). Open-ended faults use a far end time (1e9 s).
def f_kick(rng, t0):
    return {"kick_t": t0, "kick_dw": unit_scaled(rng, u(rng, 0.05, 0.6))}   # rad/s; > ~0.3 forces a reset


def f_mag_dead(rng, t0):
    return {"mag_dead_t0": t0, "mag_dead_t1": t0 + u(rng, 5, 900)}


def f_mag_stuck(rng, t0):
    return {"mag_stuck_t0": t0, "mag_stuck_t1": t0 + u(rng, 10, 1800), "stuck_noisy": rng.randint(0, 1)}


def f_gyro_dead(rng, t0):
    return {"gyro_dead_t0": t0, "gyro_dead_t1": t0 + u(rng, 1, 600)}


def f_gyro_stuck(rng, t0):
    return {"gyro_stuck_t0": t0, "gyro_stuck_t1": t0 + u(rng, 5, 1800), "stuck_noisy": rng.randint(0, 1)}


def pd_mask(rng, lo, hi):
    ks = rng.sample(range(18), rng.randint(lo, hi))
    return sum(1 << k for k in ks)


def f_pd_dead(rng, t0):
    return {"pd_dead_mask": pd_mask(rng, 1, 4), "pd_dead_t0": t0, "pd_dead_t1": 1e9, "pd_dead_zero": rng.randint(0, 1)}


def f_pd_stuck(rng, t0):
    return {"pd_stuck_mask": pd_mask(rng, 1, 3), "pd_stuck_t0": t0, "pd_stuck_t1": t0 + u(rng, 600, 2 * ORBIT_S)}


def f_pd_rail(rng, t0):
    return {"pd_rail_mask": pd_mask(rng, 1, 2), "pd_rail_t0": t0, "pd_rail_t1": t0 + u(rng, 600, 2 * ORBIT_S),
            "pd_rail_val": u(rng, 1.8, 3.3)}


def f_coil(rng, t0):
    g = [1.0, 1.0, 1.0]
    g[rng.randrange(3)] = rng.choice((-1.0, 0.0))     # one reversed or open coil
    return {"coil_fault_t": t0, "coil_gain": g}


def f_mag_bias_step(rng, t0):
    return {"mag_bias_step_t": t0, "mag_bias_step": [u(rng, -3e-6, 3e-6) for _ in range(3)]}   # new hard iron


def f_gyro_bias_step(rng, t0):
    # sudden gyro bias jump (thermal / radiation), random direction, 0-10 mrad/s (0-0.57 deg/s): up to ~1.5x the
    # datasheet 3-sigma turn-on offset (6.98 mrad/s per axis)
    return {"gyro_bias_step_t": t0, "gyro_bias_step": unit_scaled(rng, u(rng, 0.0, 10e-3))}


def f_spikes(rng, t0):
    return {"spike_t0": t0, "spike_t1": t0 + u(rng, 600, 2 * ORBIT_S),
            "mag_spike_p": u(rng, 1e-3, 1e-2), "gyro_spike_p": u(rng, 1e-3, 1e-2)}


def f_reboot(rng, t0):
    return {"reboot_t": t0, "reboot_uplink_delay_s": u(rng, 300, 7200)}


def f_map(rng, t0):
    which = rng.choice(("mag", "gyro", "both"))
    mag = wrong_map(rng, MAG_AS_BUILT, False) if which in ("mag", "both") else MAG_AS_BUILT
    gyro = wrong_map(rng, GYRO_AS_BUILT, True) if which in ("gyro", "both") else GYRO_AS_BUILT
    return {"map_bad_t0": t0, "map_bad_t1": t0 + u(rng, 1800, 2 * ORBIT_S), "map_bad_mag": mag, "map_bad_gyro": gyro}


def coil_bits(gain):
    """TEL_ADCS_COIL_* bits (0-2 enabled, 3-5 reversed) for a per-axis gain: 1 healthy, -1 reversed, 0 open"""
    b = 0
    for j, g in enumerate(gain):
        b |= (1 << j) if g != 0 else 0
        b |= (1 << (3 + j)) if g < 0 else 0
    return b


def f_coil_config_fix(rng, t0):
    """A real coil fault, then the ground uplinks the matching coil configuration (SET_ADCS_CONFIG) 0.5 h-2 orbits
    later. 30% of runs then reboot, so the configuration has to come back from MRAM."""
    f = f_coil(rng, t0)
    f["coil_cfg_t0"] = t0 + u(rng, 1800, 2 * ORBIT_S)
    f["coil_cfg"] = coil_bits(f["coil_gain"])
    if rng.random() < 0.3:
        f["reboot_t"] = f["coil_cfg_t0"] + u(rng, 600, ORBIT_S)
        f["reboot_uplink_delay_s"] = u(rng, 300, 3600)
    return f


def f_coil_config_reset(rng, t0):
    """Healthy coils, but the ground uplinks a WRONG coil configuration (one axis reversed or switched off by mistake),
    then resets to the as-built one (all +1, on) 0.5 h-2 orbits later."""
    g = [1.0, 1.0, 1.0]
    g[rng.randrange(3)] = rng.choice((-1.0, 0.0))
    return {"coil_cfg_t0": t0, "coil_cfg": coil_bits(g), "coil_cfg_t1": t0 + u(rng, 1800, 2 * ORBIT_S)}


def f_override(rng, t0):
    """A timed ground override (ADCS_OVERRIDE): B-dot only or coils off, for 5-90 min; flight software ends it"""
    return {"override_t": t0, "override_kind": rng.choice((1, 2)), "override_min": round(u(rng, 5, 90))}


def f_detumble_cmd(rng, t0):
    return {"detumble_only_t0": t0, "detumble_only_t1": t0 + u(rng, 30, 1800)}


def f_dt(rng, t0):
    return {"dt_fault_t0": t0, "dt_fault_t1": t0 + u(rng, 600, 2 * ORBIT_S), "dt_jitter": u(rng, 0, 0.3),
            "dt_miss_p": u(rng, 0, 0.05), "dt_bad_p": u(rng, 0, 0.01),
            "dt_scale": rng.choice((1.0, u(rng, 0.95, 1.05)))}


def f_clock(rng, t0):
    # The clock is off by clock_jump_days from t0 to t1. body() has no jump check: only jumps outside the
    # -2/+50 day TLE window are caught. 40% small jumps 1 s-15 min, 30% big jumps 15 min-400 days, 30% time
    # marked invalid.
    r = rng.random()
    sign = rng.choice((-1, 1))
    t1 = t0 + u(rng, 60, 3600)
    if r < 0.4:
        return {"clock_jump_t0": t0, "clock_jump_t1": t1,
                "clock_jump_days": sign * math.exp(u(rng, math.log(1.0), math.log(900.0))) / 86400.0}
    if r < 0.7:
        return {"clock_jump_t0": t0, "clock_jump_t1": t1,
                "clock_jump_days": sign * math.exp(u(rng, math.log(900.0 / 86400.0), math.log(400)))}
    return {"time_invalid_t0": t0, "time_invalid_t1": t1}


SENSOR_FAULTS = [f_mag_dead, f_mag_stuck, f_gyro_dead, f_gyro_stuck, f_pd_dead, f_pd_stuck, f_pd_rail, f_spikes]
ALL_FAULTS = SENSOR_FAULTS + [f_kick, f_coil, f_mag_bias_step, f_gyro_bias_step, f_reboot, f_map, f_detumble_cmd,
                              f_dt, f_clock]


def merge_faults(rng, gens, t0_fn):
    """Several faults in one run. Fault types that share a sim key (stuck_noisy) keep the first one's value."""
    f = {}
    for g in gens:
        for k, v in g(rng, t0_fn()).items():
            f.setdefault(k, v)
    return f


def arm_time(rng):
    """When faults start, as arm_after_point_s: in acquisition (just after the first hand-off) or settled."""
    return u(rng, 30, 600) if rng.random() < 0.3 else u(rng, 1.0, 2.0) * ORBIT_S


# Each scenario: (default orbits, description, fn(rng, p) -> extra sim keys). fn may change p (the
# nominal draws) in place. Everything it changes or adds is recorded in the run's CSV row.
def sc_nominal(rng, p):
    return {}


def sc_low_inc(rng, p):
    p["inc_deg"] = u(rng, 0, 25)          # near-equatorial: B barely changes direction, one axis poorly controllable
    return {}


def sc_long_eclipse(rng, p):
    jd = 2461406.5 + p["epoch_offset_days"]   # 2027-01-01, as plant_sim.c
    for _ in range(2000):                   # pick the orbit plane so the sun is nearly in it (|beta| < 5 deg)
        raan = u(rng, 0, 360)
        if abs(beta_deg(p["inc_deg"], raan, jd)) < 5.0:
            p["raan_deg"] = raan
            break
    return {}


def sc_high_tipoff(rng, p):
    w0 = u(rng, 30, 60)
    p["w0_vec"] = unit_scaled(rng, w0)
    return {}


def sc_eclipse_handoff(rng, p):
    # first hand-off lands just before shadow: start shortly before an eclipse, already slow enough to pass the
    # hand-off checks right away (gyro gate DETUMBLING_GYRO_THRESHOLD = 1.5 deg/s on the raw gyro, so the true
    # rate plus the drawn bias must stay under it; the dB/dt check also has to pass). Bias: the default
    # (datasheet) draw. If hand-off still comes late, handoff_ecl_margin_s shows it.
    p["w0_vec"] = unit_scaled(rng, u(rng, 0.0, 0.5))
    return {"start_before_eclipse_s": u(rng, 15, 300)}


def sc_retumble_eclipse(rng, p):
    # pointing -> ground detumble-only command (B-dot) -> re-hand-off shortly before shadow, twice per run.
    # Mode 1 only: a tumble kick (mode 2) needs an unpredictable B-dot time before the re-hand-off, so it
    # can't be aimed at the eclipse entry (kicks have their own scenario).
    return {"retumble_mode": 1, "retumble_before_eclipse_s": u(rng, 10, 300), "retumble_count": 2,
            "retumble_len_s": u(rng, 10, 60)}


def armed(gen):
    def fn(rng, p):
        f = gen(rng, u(rng, 0, 600))
        f["arm_after_point_s"] = arm_time(rng)
        return f
    return fn


def sc_sensor_faults(rng, p):
    g = rng.choice(SENSOR_FAULTS)
    f = g(rng, u(rng, 0, 600))
    f["arm_after_point_s"] = arm_time(rng)
    f["fault_types"] = g.__name__[2:]
    return f


def sc_coil_fault(rng, p):
    f = f_coil(rng, 0.0)
    if rng.random() < 0.5:                  # half from launch (detumble with the fault), half while pointing
        f["arm_after_point_s"] = arm_time(rng)
    return f


def sc_pd_degraded(rng, p):
    return {"pd_dead_mask": pd_mask(rng, 1, 6), "pd_dead_zero": rng.randint(0, 1)}   # from launch


def sc_tle_faults(rng, p):
    p["uplink_days"] = u(rng, 0.08, 0.15)   # an uplink every 2-3.6 h, so a bad one lands inside the run
    return {"tle_bad_t": u(rng, 1000, 12000), "tle_bad_kind": rng.randint(1, 6), "tle_bad_at_s": u(rng, 5, 60),
            "drag_bc": u(rng, 0.005, 0.02), "rho_scale": u(rng, 0.5, 3.0)}


def sc_stale_tle(rng, p):
    p["uplink_days"] = 30.0                 # no refresh during the run
    # 0-60 days: both sides of the 50-day TLE window (BODY_CLOCK_MAX_AFTER_EPOCH_DAYS)
    return {"tle_age_days": u(rng, 0, 60), "drag_bc": u(rng, 0.005, 0.02), "rho_scale": u(rng, 0.5, 3.0)}


def sc_coupling_high(rng, p):
    p["coupling"] = u(rng, 2.0, 10.0)       # beyond the assumed range: where does it break?
    return {}


def sc_handoff_bias(rng, p):
    # gyro turn-on bias magnitude swept 0-20 mrad/s (random direction). The detumble -> pointing gate checks the
    # RAW gyro against DETUMBLING_GYRO_THRESHOLD (26 mrad/s = 1.5 deg/s): the datasheet 3-sigma reaches ~12 mrad/s
    # in magnitude, and the rest of the range shows how much margin is left before bias blocks hand-off.
    p["gyro_bias0"] = unit_scaled(rng, u(rng, 0.0, 20e-3))
    return {}


def sc_gain_mistune(rng, p):
    # The gains were picked in simulation, never tuned on hardware: each one off by up to 4x either way
    # (log-uniform 1/4-4, independent, so the kd/kp balance changes too). Host build only (ADCS_GAIN_OVERRIDE).
    lo, hi = math.log(0.25), math.log(4.0)
    return {"kp_scale": math.exp(u(rng, lo, hi)), "kd_scale": math.exp(u(rng, lo, hi)),
            "bdot_scale": math.exp(u(rng, lo, hi))}


def sc_worst_full(rng, p):
    # every worst case at once (reference only): drop the nominal noise draws so worst=1's values apply
    for k in list(WORST_NOISE) + ["uplink_days"]:
        p.pop(k, None)
    return {"worst": 1}


def sc_combined(rng, p):
    # 2-3 faults at once, plus 1-3 of the worst-case noise settings (the rest stay drawn as nominal)
    for k in rng.sample(sorted(WORST_NOISE), rng.randint(1, 3)):
        p[k] = WORST_NOISE[k](rng)
    gens = rng.sample(ALL_FAULTS, rng.randint(2, 3))
    f = merge_faults(rng, gens, lambda: u(rng, 0, 900))
    f["arm_after_point_s"] = arm_time(rng)
    f["fault_types"] = "+".join(g.__name__[2:] for g in gens)
    return f


SCENARIOS = {
    "nominal": (6, "nominal draws only", sc_nominal),
    "low_inc": (6, "inclination 0-25 deg (weak field-direction change: poor torque authority)", sc_low_inc),
    "long_eclipse": (6, "orbit plane chosen with |beta| < 5 deg (longest eclipses)", sc_long_eclipse),
    "high_tipoff": (12, "tip-off 30-60 deg/s", sc_high_tipoff),
    "eclipse_handoff": (2, "first hand-off 15-300 s before an eclipse entry (tip-off < 0.5 deg/s)", sc_eclipse_handoff),
    "retumble_eclipse": (8, "twice: ground detumble-only, re-hand-off 10-300 s before shadow", sc_retumble_eclipse),
    "kick": (6, "tumble kick 0.05-0.6 rad/s while pointing", armed(f_kick)),
    "reboot": (8, "warm restart (body_reset) while pointing, TLE re-sent 5 min-2 h later", armed(f_reboot)),
    "map_uplink": (8, "wrong sensor map uplinked while pointing, fixed 0.5-3 h later", armed(f_map)),
    "coil_fault": (6, "one coil reversed or open, from launch or while pointing", sc_coil_fault),
    "coil_config_fix": (8, "one coil reversed or open, ground uplinks the matching coil config 0.5 h-2 orbits later "
                           "(30%: then a reboot, config restored from MRAM)", armed(f_coil_config_fix)),
    "coil_config_reset": (8, "wrong coil config uplinked while pointing, reset to as-built 0.5 h-2 orbits later",
                          armed(f_coil_config_reset)),
    "adcs_override": (6, "ground override while pointing: B-dot only or coils off for 5-90 min", armed(f_override)),
    "detumble_cmd": (6, "ground detumble-only command for 30 s-30 min while pointing", armed(f_detumble_cmd)),
    "dt_faults": (6, "tick jitter / missed ticks / bad dt / wrong timer rate", armed(f_dt)),
    "sensor_faults": (6, "one sensor fault (dead / stuck / spikes / railed diodes)", sc_sensor_faults),
    "pd_degraded": (6, "1-6 photodiodes dead from launch", sc_pd_degraded),
    "mag_bias_step": (8, "hard iron jumps by up to 3 uT per axis while pointing", armed(f_mag_bias_step)),
    "clock": (6, "clock jump 1 s-400 days for 1-60 min, or time marked invalid", armed(f_clock)),
    "gyro_bias_step": (8, "gyro bias jumps by 0-10 mrad/s while pointing", armed(f_gyro_bias_step)),
    "tle_faults": (6, "one bad TLE uplink (kinds 1-6), with drag", sc_tle_faults),
    "stale_tle": (16, "TLE 0-60 days old at start, never refreshed, with drag (~1 day run)", sc_stale_tle),
    "coupling_high": (6, "coil -> magnetometer coupling 2-10 uT/A", sc_coupling_high),
    "handoff_bias": (6, "gyro bias magnitude 0-20 mrad/s vs the 26 mrad/s (1.5 deg/s) hand-off gate", sc_handoff_bias),
    "gain_mistune": (6, "pointing PD kp, kd and B-dot gain each x1/4-x4 (untuned on hardware)", sc_gain_mistune),
    "combined": (8, "2-3 faults + 1-3 worst-case noise settings", sc_combined),
    "worst_full": (6, "every worst case at once (pessimistic reference)", sc_worst_full),
}


def apply_scenario(name, i, base_seed, p):
    """Changes p in place for scenario `name`; returns the extra sim keys (and text labels)."""
    if name == "nominal":
        return {}
    rng = random.Random(f"{base_seed}:{name}:{i}")   # own stream: the nominal draws stay identical
    before = {k: (list(v) if isinstance(v, list) else v) for k, v in p.items()}
    f = SCENARIOS[name][2](rng, p)
    if name == "combined":
        f["worst_noise"] = "+".join(k for k in sorted(WORST_NOISE) if p.get(k) != before.get(k)) or "none"
    return f


def to_args(p, sim_seed, orbits):
    args = [f"orbits={orbits}", f"seed={sim_seed}", "csv=none", "quiet=1", f"worst={int(p.get('worst', 0))}"]
    for k, v in p.items():
        if k in TEXT_KEYS or k == "worst":
            continue
        if isinstance(v, list):
            args.append(f"{k}=" + ",".join(f"{x:.9g}" for x in v))
        else:
            args.append(f"{k}={v:.9g}")
    return args


TEXT_KEYS = {"fault_types", "worst_noise"}   # labels for the CSV, not sim options


def flatten(p):
    out = {}
    for k, v in p.items():
        if isinstance(v, list) and k not in ("map_bad_mag", "map_bad_gyro"):
            for j, x in enumerate(v):
                out[f"{k}_{j}"] = x
        elif isinstance(v, list):
            out[k] = ",".join(str(x) for x in v)
        else:
            out[k] = v
    return out


def run_one(sim, i, base_seed, orbits, extra, scenario="nominal"):
    p = draw(i, base_seed)
    f = apply_scenario(scenario, i, base_seed, p)
    p.update(f)
    args = [sim] + to_args(p, i + 1, orbits) + extra
    try:
        res = subprocess.run(args, capture_output=True, text=True, timeout=120 + 60 * orbits)
    except subprocess.TimeoutExpired:
        row = {"run": i, "sim_seed": i + 1, "scenario": scenario, "returncode": -9, "error": "timeout"}
        row.update(flatten(p))
        return row
    summary = {}
    for line in res.stdout.splitlines():
        if line.startswith("SUMMARY"):
            for tok in line.split()[1:]:
                k, _, v = tok.partition("=")
                summary[k] = v
    row = {"run": i, "sim_seed": i + 1, "scenario": scenario, "returncode": res.returncode}
    row.update(flatten(p))
    row.update(summary)
    if res.returncode != 0 or not summary:
        row["error"] = (res.stderr or "no SUMMARY").strip().replace("\n", " ")[:200]
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--start", type=int, default=0, help="first run index (to extend a campaign)")
    ap.add_argument("--seed", type=int, default=2026, help="campaign seed (parameter draws)")
    ap.add_argument("--orbits", type=float, default=None, help="default: the scenario's (nominal: 6)")
    ap.add_argument("--scenario", default="nominal", choices=sorted(SCENARIOS))
    ap.add_argument("--list-scenarios", action="store_true")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--sim", default=DEFAULT_SIM)
    ap.add_argument("--out", default="mc_runs.csv")
    ap.add_argument("extra", nargs="*", help="extra key=value passed to every run (e.g. a fault)")
    a = ap.parse_args()
    if a.list_scenarios:
        for k, (orb, desc, _) in SCENARIOS.items():
            print(f"  {k:18s} {orb:3g} orbits  {desc}")
        return
    if a.orbits is None:
        a.orbits = SCENARIOS[a.scenario][0]
    if not os.path.exists(a.sim):
        sys.exit(f"sim not found: {a.sim} (build it: cmake --build build)")

    rows = []
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(run_one, a.sim, i, a.seed, a.orbits, a.extra, a.scenario) for i in range(a.start, a.start + a.n)]
        for k, f in enumerate(as_completed(futs), 1):
            rows.append(f.result())
            if k % max(1, a.n // 20) == 0 or k == a.n:
                print(f"  {k}/{a.n} runs done", flush=True)
    rows.sort(key=lambda r: r["run"])
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} runs to {a.out}")


if __name__ == "__main__":
    main()
