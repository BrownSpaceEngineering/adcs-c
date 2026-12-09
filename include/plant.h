#ifndef PLANT_H
#define PLANT_H
/*
 * Truth plant for PIL / host closed-loop testing of body() (NOT flight code).
 *
 * C port of the Simulink C-ADCS harness (asbCubeSat/Vehicle Model/C ADCS):
 *   - orbit:      J2 two-body integrated in double, initialised from the given TLE with the flight
 *                 SGP4; ground "uplinks" refit SGP4 mean elements to the truth state
 *                 (port of the "Orbit + Time (ground TLE)" block, fit = tle_fit.c)
 *   - sensors:    port of the "Sensors (noise)" block (magnetometer, gyro, 18 photodiodes,
 *                 eclipse, albedo, NaN dropouts)
 *   - actuators:  port of the "ADCS_Actuators" block (coil currents -> dipole with errors)
 *   - dynamics:   rigid body, Spacecraft Dynamics inertia, gravity gradient, RK4
 *   - field/sun:  the same WMM / sun models the flight code uses
 *
 * One control tick (PLANT_DT = 0.1 s):
 *     plant_sense(&p, &in);                  // sensors at the current truth state
 *     if (in.has_posn_update) body_set_tle_metadata(in.bstar, in.tle_epoch_jd);
 *     body(in.last_magnetometer, in.magnetometer, in.gyro, in.photodiodes,
 *          in.has_posn_update ? in.posn_update : NULLPTR,
 *          in.unix_time, in.jd_scalar, in.jd_frac, in.dt, currents);
 *     plant_step(&p, currents);              // apply currents, integrate to the next tick
 * plant_call_body() does the middle two lines for a host run. In PIL, send `in` to the target
 * and the 3 currents back.
 *
 * Frames / units match body.h: magnetometer in sensor axes [U8, U9, U10] in TESLA, gyro in gyro
 * chip axes in rad/s (both mapped from body truth via sensor_frames.h), photodiodes raw,
 * posn_update = TLE mean [n (rev/day), e, i, RAAN, argp, M] with angles in radians.
 * Quaternions are Hamilton scalar-first, ACTIVE body->ECI (same as the filter estimate).
 */
#include <stdbool.h>
#include <stdint.h>
#include "include/photodiode_determination.h"

#define PLANT_DT 0.1 /* s, FSW tick (body() rate) */

/* Sensor / actuator / ground error model (Simulink "Sensors (noise)" + "ADCS_Actuators") */
typedef struct {
    double sigma_mag, mag_bias[3];                    /* T */
    double gyro_bias0[3], sigma_rrw, sigma_gyro[3];   /* rad/s, rad/s/sqrt(s), rad/s per sample */
    double sigma_pd, pd_spread, albedo;               /* raw, +- fraction, reflectance */
    double sf_err[3], m_res[3], sigma_D;              /* coil scale-factor error, residual dipole A m^2, noise */
    double uplink_period_s, sigma_at_s;               /* TLE uplink period, along-track timing error (s) */
} plant_errors_t;

/* Fault injection (all off by default) */
typedef struct {
    double spike_t0, spike_t1;        /* s, window for random spikes */
    double mag_spike_p, gyro_spike_p; /* probability per tick of a spike on one axis */
    double mag_bias_step_t;           /* s, from this time on add mag_bias_step (T); Inf = off */
    double mag_bias_step[3];
    double gyro_bias_step_t;          /* s, at this time the gyro bias jumps by gyro_bias_step (rad/s, body); Inf = off */
    double gyro_bias_step[3];
    double coil_fault_t;              /* s, from this time on multiply coil currents by coil_gain */
    double coil_gain[3];              /* 1 = healthy, 0 = open coil, -1 = reversed polarity */
    /* Hardware built / wired differently from what flight software assumes, for the WHOLE run (signed axis
     * codes like sensor_frames.h: entry i = +-(1-based source axis); {1,2,3} = as expected):
     *   hw_mag_map / hw_gyro_map: sensor axis i reports +-(true sensor axis |c_i|) (mounting / driver error)
     *   hw_coil_map: physical coil i is driven by +-(commanded current of axis |c_i|) (swapped / reversed wires) */
    int8_t hw_mag_map[3], hw_gyro_map[3], hw_coil_map[3];
    double gyro_dead_t0, gyro_dead_t1; /* s, gyro outputs NaN in [t0, t1) (dead part / driver) */
    double clock_jump_t0, clock_jump_t1; /* s, flight clock off by clock_jump_days in [t0, t1) */
    double clock_jump_days;
    double time_invalid_t0, time_invalid_t1; /* s, flight software reports time_valid = false in [t0, t1) */
    double detumble_only_t0, detumble_only_t1; /* s, ground commands detumble-only mode in [t0, t1) */

    /* Dead / stuck sensors. "Stuck" repeats the sample taken at t0 for the whole window. With stuck_noisy
     * the frozen value also gets +-1 LSB of fresh noise (a frozen part behind a live ADC), which the
     * bit-identical repeat check in body() cannot see. */
    double mag_dead_t0, mag_dead_t1;     /* s, magnetometer outputs NaN in [t0, t1) */
    double mag_stuck_t0, mag_stuck_t1;   /* s, magnetometer frozen in [t0, t1) */
    double gyro_stuck_t0, gyro_stuck_t1; /* s, gyro frozen in [t0, t1) */
    int stuck_noisy;
    /* Photodiodes, by bit mask over the 18 diodes (bit k = PHOTODIODES[k]) */
    double pd_dead_t0, pd_dead_t1;       /* s, masked diodes dead in [t0, t1) */
    uint32_t pd_dead_mask;
    int pd_dead_zero;                    /* 0: dead diodes read NaN, 1: they read 0 (open / dark) */
    double pd_stuck_t0, pd_stuck_t1;     /* s, masked diodes frozen in [t0, t1) */
    uint32_t pd_stuck_mask;
    double pd_rail_t0, pd_rail_t1;       /* s, masked diodes read pd_rail_val in [t0, t1) (railed / offset) */
    uint32_t pd_rail_mask;
    double pd_rail_val;

    /* Flight-software events (the host step function acts on them; on PIL the target must) */
    double reboot_t;                     /* s, body_reset() at this time (warm restart); Inf = off */
    double reboot_uplink_delay_s;        /* s after the reboot until the ground re-sends a TLE */
    double map_bad_t0, map_bad_t1;       /* s, ground uplinks the WRONG sensor maps at t0, the as-built ones at t1 */
    int8_t map_bad_mag[3], map_bad_gyro[3]; /* uplink codes (sensor_frames.h) for the wrong maps */
    double coil_cfg_t0, coil_cfg_t1;     /* s, ground uplinks coil config coil_cfg at t0, as-built (all +1, on) at t1 */
    int coil_cfg;                        /*   TEL_ADCS_COIL_* bits: 0-2 enabled x/y/z, 3-5 reversed x/y/z */
    double override_t;                   /* s, ground ADCS_OVERRIDE at this time: */
    int override_kind;                   /*   1 B-dot only, 2 magnetorquers off */
    double override_min;                 /*   minutes it lasts (flight software ends it itself) */
    double dt_fault_t0, dt_fault_t1;     /* s, timing faults in [t0, t1): */
    double dt_jitter;                    /*   true tick length PLANT_DT * (1 + dt_jitter * U(-1, 1)) */
    double dt_miss_p;                    /*   probability body() is not called this tick (coils hold) */
    double dt_bad_p;                     /*   probability body() is told dt = 0 / NaN / negative */
    double dt_scale;                     /*   body() is told dt * dt_scale (wrong timer rate); 1 = right */

    /* Ground segment: the first uplink at or after tle_bad_t is bad, as tle_bad_kind:
     *   1 no metadata, 2 NaN elements, 3 e >= 1, 4 epoch 200 days off, 5 wrong orbit
     *   (OD timing error tle_bad_at_s, valid-looking), 6 dropped (nothing sent that period) */
    double tle_bad_t;
    int tle_bad_kind;
    double tle_bad_at_s;
} plant_faults_t;

typedef struct {
    /* Initial orbit: TLE mean elements in body() posn_update order, B* and epoch (UTC JD) */
    float tle_mean[6];
    float bstar;
    double tle_epoch_jd;
    double start_jd;                /* UTC JD at t = 0; may be after the TLE epoch */

    /* Initial truth attitude / rate */
    double q0_body_to_eci[4];       /* normalised internally */
    double w0_body_rad_s[3];        /* body rate w.r.t. ECI, body axes */

    int worst_case;                 /* 0 nominal, 1 worst case (adcs_worst_case in Simulink) */
    uint64_t seed;                  /* RNG seed (runs are reproducible) */
    bool nan_dropouts;              /* sensor NaN fault injection (Simulink default: on) */
    bool gravity_gradient;          /* Spacecraft Dynamics useGravGrad (Simulink: on) */

    /* Coil -> magnetometer coupling (T per A): the magnetometer reads B + K * I, where I are the coil
     * currents applied since the previous tick (body() reads sensors before it commands). Zero by
     * default; hardware tests show it is small, so set it from the measured value. */
    double mag_coil_coupling[3][3];

    /* Tumble kick (ADCS_Actuators): adds J * kick_dw / kick_len torque for kick_len s */
    bool kick_on;
    double kick_t_s, kick_len_s, kick_dw[3];

    /* Truth parameters (plant_default_config: Simulink values; Monte Carlo overrides these).
     * err follows worst_case only through plant_error_model(): set it after changing worst_case. */
    double J[3][3];                 /* kg m^2, body axes */
    plant_errors_t err;
    plant_faults_t faults;

    /* Atmospheric drag on the truth orbit (exponential atmosphere). Off (0) by default. The ground TLE
     * is still fitted with B* = 0, so with drag on, an aging TLE drifts along-track like a real one
     * whose B* is wrong (conservative). */
    double drag_bc;                 /* Cd * A / m, m^2/kg (3U: ~0.005 .. 0.02) */
    double rho_scale;               /* density multiplier (solar activity), 1 = table */
    /* Age of the first TLE (days): it is fitted to the truth orbit this long BEFORE t = 0, so a run
     * can start with a stale TLE instead of simulating the days in between. 0 = fresh. */
    double tle_age_days;
} plant_config_t;

/* Exactly the arguments body() takes for one tick (plus the TLE metadata call). */
typedef struct {
    float last_magnetometer[3];     /* T, [U8,U9,U10] (previous tick's sample; NaN during dropouts) */
    float magnetometer[3];          /* T, [U8,U9,U10] */
    float gyro[3];                  /* rad/s, gyro chip axes */
    float photodiodes[NUM_DIODES];  /* raw, PHOTODIODES order */
    bool has_posn_update;           /* true on an uplink tick: pass posn_update, else NULLPTR */
    bool time_valid;                /* whether flight software trusts its clock (body()'s time_valid) */
    bool detumble_only;             /* ground-commanded mode (body_set_detumble_only) */
    float posn_update[6];
    float bstar;                    /* call body_set_tle_metadata(bstar, tle_epoch_jd) first */
    double tle_epoch_jd;
    int unix_time;
    int jd_scalar;
    float jd_frac;
    float dt;
    /* Flight-software events (plant_call_body / plant_run handle them on the host) */
    bool skip_fsw;                  /* missed tick: don't call body(), hold the previous coil currents */
    bool reboot;                    /* body_reset() before this tick's call */
    bool no_metadata;               /* bad uplink: elements sent without body_set_tle_metadata */
    int map_event;                  /* 0 none, 1 uplink map_mag / map_gyro, 2 uplink the as-built maps */
    int8_t map_mag[3], map_gyro[3];
    int coil_event;                 /* 0 none, 1 uplink coil config coil_cfg, 2 uplink the as-built coils */
    int coil_cfg;                   /* TEL_ADCS_COIL_* bits (coil_event 1) */
    int override_kind;              /* 0 none, else an ADCS_OVERRIDE this tick: 1 B-dot only, 2 coils off */
    int override_min;               /* its length in minutes */
} plant_body_inputs_t;

/* Truth, for logging / scoring */
typedef struct {
    double t_s;                     /* s since start */
    double jd;                      /* UTC */
    double r_eci_m[3], v_eci_mps[3];
    double q_body_to_eci[4];
    double w_body_rad_s[3];
    double b_eci_T[3];
    double sun_eci[3];
    bool sunlit;
    double torque_body_Nm[3];       /* last applied (magnetorquer + gravity gradient + kick) */
    double gyro_bias_rad_s[3];      /* true gyro bias */
    double tle_fit_resid_m;         /* residual of the last uplinked TLE fit at its epoch */
} plant_truth_t;

typedef struct {
    plant_config_t cfg;
    double t;                       /* s since start */
    double r[3], v[3];              /* m, m/s, GCRF */
    double q[4], w[3];              /* body->ECI, rad/s */
    double torque[3];
    double Jinv[3][3];
    double coil_I[3];               /* A, currents applied over the current tick (for the coupling) */
    /* sensor state */
    double gyro_bias[3];
    float prev_mag[3];
    bool have_prev_mag;
    int out_mag, out_gyro, out_pd[NUM_DIODES];
    double pd_gain[NUM_DIODES];
    /* uplink state */
    double next_uplink_jd;
    int n_uplinks;
    double tle_fit_resid_m;
    /* timing */
    double dt_tick;                 /* true length of the current tick (s) */
    double dt_since_call;           /* true time since body() was last called (s) */
    /* fault state */
    float stuck_mag[3], stuck_gyro[3], stuck_pd[NUM_DIODES]; /* frozen values (body frame / raw) */
    bool have_stuck_mag, have_stuck_gyro, have_stuck_pd;
    bool reboot_done, tle_bad_done, gyro_step_done;
    int map_state;                  /* 0 as-built, 1 wrong maps uplinked, 2 restored */
    int coil_cfg_state;             /* 0 as-built, 1 coil_cfg uplinked, 2 as-built uplinked */
    bool override_done;
    /* RNG */
    uint64_t rng[4];
    bool have_spare_normal;
    double spare_normal;
} plant_t;

/* Fills cfg with the Simulink defaults (nominal, dropouts on, GG on, kick off, rest at identity) */
void plant_default_config(plant_config_t* cfg);
/* The Simulink nominal (0) / worst-case (1) error model */
void plant_error_model(int worst_case, plant_errors_t* e);
/* Returns 0 on success, -1 if the TLE can't be initialised / propagated to start_jd */
int plant_init(plant_t* p, const plant_config_t* cfg);
/* Sample the sensors / clock / uplink at the current truth state -> body() inputs */
void plant_sense(plant_t* p, plant_body_inputs_t* in);
/* Apply coil currents (A) for one tick and integrate the truth state forward PLANT_DT */
void plant_step(plant_t* p, const float* currents);
void plant_get_truth(const plant_t* p, plant_truth_t* truth);
/* Add t (s) to every fault time (kick too): arms a fault set that was written relative to t = 0 */
void plant_shift_fault_times(plant_config_t* cfg, double t);
/* Truth eclipse entry times (s since start, sunlit -> shadow) in [0, t_end), found from the orbit alone
 * (independent of attitude). Returns how many were written (at most max). */
int plant_eclipse_entries(const plant_config_t* cfg, double t_end, double* out, int max);
/* Host convenience: metadata + body() call for one tick (also acts on reboot / map / metadata events) */
void plant_call_body(const plant_body_inputs_t* in, float* currents);

/*
 * One flight-software step: take this tick's body() inputs, write the 3 coil currents (A).
 * Return 0 on success, nonzero to abort the run (e.g. a PIL link timeout).
 *   host:  fsw_step = plant_fsw_step_host (calls body() directly)
 *   PIL:   your function that sends `in` to the target and reads the currents back
 */
typedef int (*plant_fsw_step_fn)(const plant_body_inputs_t* in, float* currents, void* ctx);
/* Called after every tick with the truth state and the currents that were applied (may be NULL) */
typedef void (*plant_tick_fn)(long tick, const plant_body_inputs_t* in, const float* currents,
                              const plant_truth_t* truth, void* ctx);

/* plant_fsw_step_fn wrapper around plant_call_body (ctx unused) */
int plant_fsw_step_host(const plant_body_inputs_t* in, float* currents, void* ctx);

/*
 * Closed loop: plant_init, then n_ticks x (plant_sense -> fsw_step -> plant_step -> on_tick).
 * Does NOT call body_reset(); do that first for a host run (on PIL, reset the target).
 * Returns the number of ticks completed, or -1 if plant_init failed.
 */
long plant_run(plant_t* p, const plant_config_t* cfg, long n_ticks, plant_fsw_step_fn fsw_step,
               void* fsw_ctx, plant_tick_fn on_tick, void* tick_ctx);
#endif
