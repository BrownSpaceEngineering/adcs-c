#ifndef BODY
#define BODY
#include "include/photodiode_determination.h"
#include <stdbool.h>
#include <stdint.h>

#ifndef NULLPTR
#define NULLPTR 0x0
#endif

extern float PVD_ECEF[3];
extern const float DETUMBLING_MAG_THRESHOLD;
extern const float DETUMBLING_GYRO_THRESHOLD;
extern const float BDOT_GAIN;
#ifdef ADCS_GAIN_OVERRIDE
extern float bdot_gain_used; // host Monte Carlo only: the B-dot gain body() uses (default BDOT_GAIN)
#endif
extern const float* Imax;
extern const float INIT_P[6 * 6];
extern const float Q_RATE[6 * 6];
extern const float R_IN_SUN[6 * 6];
extern const float R_IN_SHADOW[3 * 3];

/* Update on tick 100; allow the magnetorquers to settle on ticks 95-100. */
#define BODY_MEASUREMENT_UPDATE_PERIOD_TICKS 100u
#define BODY_MAGNETORQUER_QUIET_START_TICK 95u
#if BODY_MAGNETORQUER_QUIET_START_TICK < 1u \
    || BODY_MAGNETORQUER_QUIET_START_TICK > BODY_MEASUREMENT_UPDATE_PERIOD_TICKS
#error "Magnetorquer quiet start must be within the measurement cycle"
#endif
/* Consecutive bad magnetometer ticks tolerated while pointing before the filter is reset.
 * Shorter runs are treated as glitches: the filter coasts on the gyro and skips the update. */
#define BODY_MAG_FAULT_RESET_TICKS (3u * BODY_MEASUREMENT_UPDATE_PERIOD_TICKS)
/* Consecutive non-finite gyro ticks tolerated while pointing before the filter is reset.
 * Shorter gaps are bridged: the next good tick propagates over the whole gap. */
#define BODY_GYRO_FAULT_RESET_TICKS 100u
/* ---- Sensor sanity checks (body.c: gyro_sample_ok, mag_stuck, sanitize_photodiodes) ---- */
/* Bit-identical consecutive repeats that mark a sensor as stuck. With RM3100 noise ~ 1 LSB, all 3
 * axes repeating once is ~1/70, so 10 in a row never happens to a live sensor. */
#define BODY_SENSOR_STUCK_TICKS 10u
/* Largest believable one-tick gyro change (rad/s). The coils give < 2e-4 rad/s per tick; noise is
 * ~1e-4 rad/s. A bigger step is a spike unless it persists for BODY_GYRO_STEP_ACCEPT_TICKS. */
#define BODY_GYRO_MAX_STEP_RAD_S 0.02f
/* Plus the torque-free change of a fast tumble: Euler's equations give |dw/dt| <= |w|^2 (each
 * (J_j - J_k) / J_i is at most 1 in size), so |w|^2 * dt is added to the allowed step. Negligible
 * while pointing (|w| < 0.3 rad/s: < 0.009 rad/s), but at 150 deg/s an asymmetric tumble really changes
 * the body rate by ~0.2 rad/s per tick, and without it the gyro would be thrown away as spikes. */
#define BODY_GYRO_STEP_ACCEPT_TICKS 10u
/* |B| measured vs |B| WMM: reject the sample if they differ by more than this fraction of |B| WMM
 * (field-model error and calibrated biases are < ~5%; a railed axis is 800 uT). */
#define BODY_MAG_NORM_TOL_FRAC 0.25f
/* Photodiodes: readings above this fraction of MAX_READING are railed (sun + albedo stays below
 * ~1.2x). Light can't be negative: readings below -BODY_PD_NEG_TOL are a fault (small negatives are
 * noise / ADC offset around 0). Only diodes above MIN_READING get the stuck check (dark diodes
 * legitimately repeat 0). */
#define BODY_PD_MAX_PLAUSIBLE_FRAC 1.25f
#define BODY_PD_NEG_TOL 0.05f
/* UKF innovation gate: a measured vector with nu' S^-1 nu above this is left out of the update
 * (chi-square, 3 dof, p = 0.001: ~1 false rejection per 1000 good vectors). After this many gated
 * updates in a row, one update runs ungated so a drifted filter can't lock itself out. */
#ifndef BODY_INNOVATION_GATE
#define BODY_INNOVATION_GATE 16.27f
#endif
#define BODY_GATE_MAX_STREAK 5u

/* On-orbit magnetometer hard-iron calibration (attitude-independent: |B_meas - b| = |B_WMM|),
 * recursive least squares on coil-quiet samples, at most one per BODY_MAGCAL_MIN_TICKS. The
 * estimate is subtracted from the measurement once every axis' std is below BODY_MAGCAL_READY_UT. */
#define BODY_MAGCAL_MIN_TICKS 100u
#define BODY_MAGCAL_FORGET 0.998f       /* per sample: ~500 samples (~1.4 h) memory, tracks bias steps */
#define BODY_MAGCAL_P0_UT2 25.0f        /* prior variance per axis (5 uT std) */
#define BODY_MAGCAL_R_UT4 256.0f        /* |B|^2 noise: (2 |B| sigma_model)^2, |B| ~ 40 uT, ~200 nT model error */
#ifndef BODY_MAGCAL_READY_UT
#define BODY_MAGCAL_READY_UT 0.3f
#endif
#define BODY_MAGCAL_MAX_UT 10.0f        /* larger estimates are rejected (not a hard-iron residual) */
/* Current hard-iron estimate (T, body); returns true once it is being applied */
bool body_get_mag_bias(float* bias_T);

/* ---- Magnetorquer configuration ----
 * Per-axis polarity (+1 / -1) and enable, applied to every coil command. Set from the ground
 * (e.g. a wiring error found after launch, or a dead coil). With an axis disabled, the pointing
 * dipole is re-solved on the remaining coils. NOTE: body_reset() restores +1 / all enabled, so flight
 * software must re-apply a stored configuration after every reset.
 * A call that really changes the configuration clears the B-dot spin-up flag (rejects.bdot_spinup)
 * and restarts its tracking, so the ground sees whether the fix worked (if the flag comes back, the
 * polarity is still wrong). Re-applying the current configuration (e.g. after a reset) changes nothing. */
void body_set_coil_config(const float* sign, const bool* enabled);
void body_get_coil_config(float* sign, bool* enabled);

/* ---- Sensor -> body maps ----
 * Replace the magnetometer and/or gyro axis maps from the ground (a sensor found mounted or wired the
 * wrong way after launch). Codes are int8[3], one per body axis: +-1 / +-2 / +-3 = +- sensor x / y / z
 * (see sensor_frames.h); NULL leaves that sensor's map alone. Both are validated before either changes:
 * returns false, changing nothing, unless each names every sensor axis once and the gyro map is a
 * proper rotation (det +1). A real change drops the attitude estimate back to detumbling (not counted
 * in body_get_filter_resets()), and a magnetometer change also restarts the hard-iron calibration.
 * Re-applying the current maps changes nothing. NOTE: body_reset() restores the as-built maps, so
 * flight software must re-apply stored maps after every reset, as for the coil configuration. */
bool body_set_sensor_maps(const int8_t* mag_codes, const int8_t* gyro_codes);
void body_get_sensor_maps(int8_t* mag_codes, int8_t* gyro_codes);

/* Orbit / TLE status codes (tle_last_reject, orbit_fail_reason) */
#define BODY_ORBIT_OK 0u
#define BODY_ORBIT_NO_METADATA 1u    /* uplink: elements without fresh body_set_tle_metadata */
#define BODY_ORBIT_BAD_ELEMENTS 2u   /* uplink: non-finite, n <= 0, or e outside [0, 1) */
#define BODY_ORBIT_BAD_TIME 3u       /* non-finite current JD or time since epoch (defensive) */
#define BODY_ORBIT_DEGENERATE 4u     /* SGP4 returned a non-finite / zero position or velocity */
#define BODY_ORBIT_NO_TLE 5u         /* orbit: no TLE has ever been adopted (normal before 1st uplink) */
#define BODY_ORBIT_TIME_INVALID 6u   /* orbit: the caller passed time_valid = false (no orbit, B-dot only) */
#define BODY_ORBIT_TIME_EPOCH_MISMATCH 7u /* the time is implausibly far from the TLE epoch: the clock (or the
                                           * uplinked epoch) is wrong. See BODY_CLOCK_MAX_*_EPOCH_DAYS */
#define BODY_ORBIT_SGP4_BASE 10u     /* 10 + SGP4 error: 11 e out of range, 12 n <= 0, 14 p < 0,
                                      * 16 decayed (r < 1 Earth radius), 17 period >= 225 min */

/* Clock plausibility: the time passed to body() must be within this window around the TLE epoch, or the
 * orbit (and with it the WMM field and sun vector) is treated as unusable. A clock that reset to a default
 * date, or a wrong uplinked time, lands far outside it. The TLE side allows a TLE left un-refreshed for weeks to keep
 * pointing (SGP4 error grows ~ km/day, well under a degree for a few weeks), but no longer than that: 50 days. */
#define BODY_CLOCK_MAX_BEFORE_EPOCH_DAYS 2.0
#define BODY_CLOCK_MAX_AFTER_EPOCH_DAYS 50.0

/* Sensor-check telemetry. Fields are running totals of samples rejected since body_reset() (they
 * only go up; the ground differences consecutive packets), except the *_streak fields, which count
 * consecutive bad ticks right now and return to 0 on the next good sample. */
typedef struct {
    unsigned int gyro_stuck, gyro_spike, mag_stuck, mag_norm, mag_nan, innovation_gated, null_ptr, bad_dt;
    uint32_t pd_rejected[NUM_DIODES];       /* per diode: NaN in, stuck, railed, or negative */
    uint32_t pd_rejects_streak[NUM_DIODES]; /* streak: consecutive rejected ticks, per diode */
    /* TLE uplinks (posn_update != NULLPTR): adopted, or rejected. A rejected uplink is ignored, the
     * previous TLE stays in use, and its metadata is used up: a retry needs body_set_tle_metadata
     * AND the elements again. tle_last_reject: BODY_ORBIT_* code of the most recent rejection.
     * TLE age is epoch_jd from body_get_tle. */
    unsigned int tle_accepted, tle_rejected;
    unsigned int tle_last_reject;
    /* Orbit state (not uplinks): consecutive ticks with no usable orbit (0 = orbit OK now) and why
     * (BODY_ORBIT_* code; 0 while OK). No orbit = no pointing; detumbling (B-dot) continues. */
    unsigned int orbit_fail_streak;
    unsigned int orbit_fail_reason;

    /* NOT a total: consecutive ticks the gyro has been unusable right now (any reason). 0 = healthy;
     * counts in every mode; returns to 0 on the next good sample. Pointing resets to detumble at
     * BODY_GYRO_FAULT_RESET_TICKS. */
    unsigned int gyro_fail_streak;

    /* B-dot clean samples where the gyro says the field direction should be turning fast but the
     * magnetometer barely moved (frozen magnetometer, see BODY_MAGGYRO_*). Counted on every B-dot
     * sample where the magnetometer was treated as invalid for this reason. */
    unsigned int mag_gyro_mismatch;

    /* B-dot spin-up detector (see BODY_SPINUP_*). bdot_spinup: LATCHED 0/1, set once the body rate
     * has risen through BODY_SPINUP_WINDOWS windows in a row while B-dot was driving the coils (a
     * reversed coil pumps energy in instead of out). Cleared only by body_reset() or a real change of
     * the coil configuration (body_set_coil_config). Control is NOT changed: the ground decides.
     * bdot_spinup_rising: NOT a total, the current run of consecutive rising windows (0 when the
     * rate is falling or steady; shows "almost latched" before the flag goes up). */
    unsigned int bdot_spinup;
    unsigned int bdot_spinup_rising;

    /* Gyro-form B-dot (see BODY_BDOT_GYRO_*). bdot_gyro_cycles: B-dot cycles whose dipole came from
     * the gyro form. bdot_frame_disagree: cycles above the gyro-form rate where the gyro-propagated
     * field direction disagreed with the magnetometer (mag / gyro frames inconsistent, or a sensor
     * fault), so the plain finite-difference B-dot was used instead. */
    unsigned int bdot_gyro_cycles;
    unsigned int bdot_frame_disagree;
} body_sensor_rejects_t;
void body_get_sensor_rejects(body_sensor_rejects_t* out);

/* Detumbling B-dot cycle. The coils corrupt the magnetometer while they are driven, so (like the
 * pointing cycle) only one sample per cycle is used: the coils are commanded off for the
 * BODY_BDOT_QUIET_TICKS ticks before the sample tick (the last tick of the cycle), and dB/dt is the
 * difference of consecutive clean samples (one cycle apart). The new dipole is commanded on the
 * sample tick and held until the next quiet period. Duty cycle = 1 - QUIET/PERIOD.
 * One cycle (1 s) between samples aliases only above 180 deg/s and cuts dB/dt noise 10x vs 0.1 s. */
#define BODY_BDOT_PERIOD_TICKS 10u
#define BODY_BDOT_QUIET_TICKS 2u
#if BODY_BDOT_QUIET_TICKS < 1u || BODY_BDOT_QUIET_TICKS >= BODY_BDOT_PERIOD_TICKS
#error "B-dot quiet ticks must be at least 1 and shorter than the B-dot cycle"
#endif
/* Detumble -> pointing hand-off. Both |gyro| and the low-passed |dB/dt| must stay under their
 * thresholds (with the sun visible) for this many consecutive ticks; any tick that fails resets
 * the count. The hand-off itself happens on a B-dot sample tick (clean magnetometer for QUEST). */
#define BODY_READY_TO_POINT_TICKS 50u
/* First-order low-pass on the clean-sample dB/dt used by the hand-off check (alpha per B-dot
 * cycle; 0.5 per 1 s cycle is a ~1.4 s time constant). */
#define BODY_DBDT_FILTER_ALPHA 0.5f

/* ---- Magnetometer vs gyro consistency, B-dot sample ticks only (body.c: mag_gyro_check) ----
 * In the body frame dB/dt = -omega x B + (orbital change, ~ 2 w_orb |B| ~ 7e-8 T/s, tiny), so over
 * one B-dot cycle the field direction should turn at |omega x B_hat| rad/s. A frozen magnetometer
 * whose last bit still flickers passes the bit-identical stuck check, but its direction hardly
 * moves. Only judged when the gyro-predicted turn rate is above BODY_MAGGYRO_MIN_RATE_RAD_S:
 * the raw gyro includes the turn-on bias (up to ~7 mrad/s per axis, ~12 mrad/s in magnitude), so
 * the prediction can be off by that much; 0.05 rad/s (2.9 deg/s) is 4x that, and 2x the hand-off
 * gate, so it never judges a satellite that is close to handing off. A healthy magnetometer then
 * reads at least ~(0.05 - 0.012) / 0.05 = 75% of the prediction (minus <1% for the chord over 1 s
 * below 60 deg/s); a frozen one with +-1 LSB (13 nT) flicker reads ~2e-3 rad/s, i.e. < 5% of it.
 * BODY_MAGGYRO_FROZEN_FRAC = 25% sits between the two. BODY_MAGGYRO_MISMATCH_CYCLES in a row
 * (3 s) are needed before the magnetometer is treated as invalid (no B-dot dipole, no hand-off, no
 * hard-iron update); any consistent or un-judgeable cycle starts the count over. */
#define BODY_MAGGYRO_MIN_RATE_RAD_S 0.05f
#define BODY_MAGGYRO_FROZEN_FRAC 0.25f
#define BODY_MAGGYRO_MISMATCH_CYCLES 3u

/* ---- B-dot spin-up detector (body.c: spinup_track) ----
 * A coil wired with the wrong polarity can make B-dot pump energy IN: the rate keeps rising and the
 * satellite never hands off. While detumbling, |gyro| is averaged over windows of
 * BODY_SPINUP_WINDOW_CYCLES B-dot cycles (only cycles where B-dot computed a dipole and the gyro was
 * valid; a window with fewer than half of those is thrown away and the comparison starts over).
 * Each window's mean is compared with the previous window's: a rise of more than
 * BODY_SPINUP_MIN_RISE_RAD_S counts as rising, anything else restarts the count. BODY_SPINUP_WINDOWS
 * rising windows in a row latch rejects.bdot_spinup.
 *   Why these numbers: host sim with the X coil reversed spins up by ~2.5-3 deg/s per 10 min (from
 * 3 to 60 deg/s), 4-5x the 0.6 deg/s rise needed. Healthy B-dot only removes energy, and the rate
 * falls; what can still raise the MEAN |gyro| is the bias: |omega + b| changes as omega turns in
 * the body, by at most 2|b| ~ 1.4 deg/s (3-sigma bias on every axis). Three rises in a row need
 * > 1.8 deg/s in total, more than that. Detection time: ~40 min of B-dot (1 baseline + 3 windows). */
#define BODY_SPINUP_WINDOW_CYCLES 600u     /* 10 min of 1 s B-dot cycles */
#define BODY_SPINUP_MIN_RISE_RAD_S 0.0105f /* 0.6 deg/s per window */
#define BODY_SPINUP_WINDOWS 3u

/* ---- Gyro-form B-dot at high rate (body.c, B-dot sample tick) ----
 * Finite-difference B-dot uses dB/dt from the two last clean samples, i.e. the field as it was at
 * their midpoint (half a cycle before the sample), and the dipole is then held for the drive part of
 * the cycle. By the time the coils act, the field has turned by phi = |w| * lag, with the lag from
 * 0.5 s to 1.3 s here, and the power w . tau = -k |w x B|^2 cos(phi) changes sign at phi = 90 deg:
 * above ~100 deg/s B-dot pumps energy IN (host sweep: 90 deg/s detumbles, 120 deg/s diverges).
 *   The gyro form is the same law, m = -k dB/dt = k (w x B), but with w from the gyro, so the field
 * can be carried forward to the middle of the drive window first (rotate the clean sample by -w * lead,
 * lead = half the drive time). That removes the lag: the residual phase is +-|w| * lead (0.4 s), so it
 * keeps removing energy up to the gyro range (328 deg/s).
 *   It is used only above BODY_BDOT_GYRO_ENTER_RAD_S (back to plain B-dot below EXIT): at low rate
 * the gyro bias (up to ~0.7 deg/s) is a large part of w, and plain B-dot needs no gyro at all.
 *   It also needs the magnetometer and gyro frames to agree: every tick the last clean field direction
 * is carried forward by the gyro, and on the next clean sample it must match the magnetometer within
 * BODY_BDOT_GYRO_AGREE_RAD. Healthy frames: < ~3 deg (bias x 1 s, noise). A wrong mag or gyro map:
 * the field turns about a different axis than the gyro says, tens of degrees per cycle at these
 * rates. If they disagree, plain B-dot is used (rejects.bdot_frame_disagree counts it).
 * Build with -DBODY_BDOT_GYRO_FORM=0 for plain B-dot only. */
#ifndef BODY_BDOT_GYRO_FORM
#define BODY_BDOT_GYRO_FORM 1
#endif
#define BODY_BDOT_GYRO_ENTER_RAD_S 0.785f /* 45 deg/s */
#define BODY_BDOT_GYRO_EXIT_RAD_S 0.524f  /* 30 deg/s */
#define BODY_BDOT_GYRO_AGREE_RAD 0.349f   /* 20 deg per 1 s cycle */

/**
 * One ADCS step.
 *
 * Units / conventions:
 *   magnetometer: SENSOR axes [U8, U9, U10], TESLA (same units as the WMM model)
 *   gyro:         SENSOR (gyro chip) axes, rad/s
 *                 Both are mapped to the body frame internally; see sensor_frames.h.
 *   photodiodes:  NUM_DIODES raw readings in PHOTODIODES order
 *   posn_update:  TLE mean [n (rev/day), e, i, RAAN, argp, M (rad)] or NULLPTR to reuse the last TLE
 *                 Call body_set_tle_metadata() first; a new TLE without metadata is rejected.
 *   unix_time / jd_scalar + jd_frac: the same instant, UTC
 *   time_valid:   false if the caller's clock isn't trusted (never set since boot, restored after an outage of
 *                 unknown length, ...). body() then computes no orbit: it keeps detumbling with B-dot (which needs
 *                 only the magnetometer), doesn't hand off to pointing, falls back to B-dot after
 *                 ORBIT_MAX_FAIL_TICK ticks if it was pointing, and leaves a pending TLE untouched (not
 *                 counted as rejected) until the time is valid. orbit_fail_reason = BODY_ORBIT_TIME_INVALID.
 *   output_currents: magnetorquer currents (A), body X/Y/Z = C2/C1/Air; always written when non-NULL
 *                    Zero-moment commands also pass through the current converter.
 */
void body(const float* last_magnetometer_measurements, // 1x3, [U8, U9, U10]
          const float* magnetometer_measurements,      // 1x3, [U8, U9, U10]
          const float* gyro_measurements,              // 1x3, gyro axes, rad/s
          const float* photodiode_measurements,        // 1xNUM_DIODES, raw readings
          const float* posn_update,                    // 1x6, may be NULLPTR
          int unix_time,                               // unix time
          int jd_scalar,
          float jd_frac,
          bool time_valid,                             // false: clock not trusted, no orbit (B-dot only)
          float dt,                                    // time since last update
          float* output_currents);                     // 1x3

// Clears all filter / mode state (power-on state)
void body_reset(void);
bool body_is_pointing(void);
/* Detumble-only mode (ground command): body() keeps running B-dot and never hands off to pointing; if it was
 * pointing, it drops back to B-dot on the next step. All of the usual checks and telemetry keep running.
 * body_reset() turns it off; the caller re-applies its mode after a reset. */
void body_set_detumble_only(bool on);
bool body_is_detumble_only(void);
// Current body->ECI estimate; returns false if the attitude hasn't been initialized
bool body_get_attitude(float* q_body_to_eci);
void body_get_gyro_bias(float* bias);
// Diagonal of the attitude filter's error covariance: attitude error variances (rad^2, global/ECI error
// rotation vector), then gyro bias variances ((rad/s)^2). All zero, and returns false, while the attitude
// hasn't been initialized (detumbling, or after a filter reset)
bool body_get_covariance_diag(float* diag6);
/* Number of times the attitude estimate was dropped and body() went back to detumbling because something
 * went WRONG: orbit lost for ORBIT_MAX_FAIL_TICK ticks, persistent magnetometer fault, persistent gyro
 * fault, filter divergence / bad output, rate above the pointing limit, degenerate model field.
 * NOT counted (deliberate, ground-commanded drops): the detumble-only command (body_set_detumble_only)
 * and a sensor-map change (body_set_sensor_maps). */
int body_get_filter_resets(void);
/* True once the B-dot spin-up detector has latched (same as rejects.bdot_spinup; see BODY_SPINUP_*) */
bool body_bdot_spinup_detected(void);
/* Apply B* and UTC epoch to the next non-NULL posn_update; consumed once. */
bool body_set_tle_metadata(float bstar, double epoch_jd);
// The TLE body() last committed (mean elements in posn_update order); returns false if there isn't one yet
bool body_get_tle(float* tle_mean_out, float* bstar, double* epoch_jd);
// ECI position (m) from the last successful propagation; returns false if there hasn't been one yet
bool body_get_position(float* r_eci_m);
#endif
