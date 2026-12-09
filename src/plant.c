/* Truth plant for PIL / host closed-loop testing of body(). NOT flight code. See include/plant.h. */
#include "include/plant.h"
#include "include/body.h"
#include "include/magnetosphere.h"
#include "include/photodiode_determination.h"
#include "include/sensor_frames.h"
#include "include/sgp4_init.h"
#include "include/sgp4_propagate.h"
#include "include/sunvec.h"
#include "include/tle_fit.h"
#include <math.h>
#include <string.h>

/* ---------------- constants ---------------- */
#define MU_E 3.986004418e14  /* m^3/s^2 */
#define R_E 6378137.0        /* m (eclipse / albedo geometry, as in the Simulink sensor block) */
#define J2_E 1.08262668e-3
#define JD_UNIX_EPOCH 2440587.5

/* Spacecraft Dynamics inertia (kg m^2), symmetric part of the block value */
static const double J_SC[3][3] = {{0.029730, 24.4275e-6, 3672.061e-6},
                                  {24.4275e-6, 36414.034e-6, -285.496e-6},
                                  {3672.061e-6, -285.496e-6, 12429.899e-6}};
/* Coil gains body() assumes (moments2currents.c), A m^2 per A */
static const double K_COIL[3] = {2.6, 2.6, 1.02};
#define PD_MAX 1.7 /* MAX_READING in photodiode_determination.c */
/* Sensor quantization / range (what the flight drivers deliver) */
#define GYRO_LSB_RAD_S (M_PI / 180.0 / 1600.0) /* SCH16T SENSITIVITY_RATE1 = 1600 LSB/dps (20-bit) */
#define GYRO_RANGE_RAD_S (524288.0 * GYRO_LSB_RAD_S) /* +-2^19 LSB = +-328 dps */
#define MAG_LSB_T (1e-6 / 75.0)                /* RM3100 at 200 cycle counts: 75 LSB/uT */
#define MAG_RANGE_T 800e-6

/* ---------------- error models (Simulink "Sensors (noise)" / "ADCS_Actuators") ---------------- */
typedef plant_errors_t err_model_t;

void plant_error_model(int worst_case, plant_errors_t* e) {
    if (worst_case == 0) {
        *e = (err_model_t){.sigma_mag = 30e-9,
                           .mag_bias = {0, 0, 0},
                           .gyro_bias0 = {0.002, -0.001, 0.0015},
                           .sigma_rrw = 1.4e-7,
                           .sigma_gyro = {3.2e-5, 3.2e-5, 4.8e-5}, /* SCH16T Rate_XYZ1, LPF1 13 Hz (~20 Hz ENBW), sampled at 10 Hz */
                           .sigma_pd = 0.01,
                           .pd_spread = 0.0,
                           .albedo = 0.0,
                           .sf_err = {0.08, -0.06, 0.10},
                           .m_res = {4e-3, -3e-3, 5e-3},
                           .sigma_D = 1e-3,
                           .uplink_period_s = 86400.0,
                           .sigma_at_s = 0.07};
    } else {
        *e = (err_model_t){.sigma_mag = 50e-9,
                           .mag_bias = {350e-9, -300e-9, 450e-9},
                           .gyro_bias0 = {0.005, -0.0025, 0.00375},
                           .sigma_rrw = 5e-7,
                           .sigma_gyro = {9.6e-5, 9.6e-5, 1.44e-4}, /* 3x nominal */
                           .sigma_pd = 0.02,
                           .pd_spread = 0.05,
                           .albedo = 0.4,
                           .sf_err = {0.20, -0.20, 0.20},
                           .m_res = {15e-3, -12e-3, 15e-3},
                           .sigma_D = 0.0055,
                           .uplink_period_s = 3.0 * 86400.0,
                           .sigma_at_s = 0.27};
    }
}

/* NaN dropouts, per tick: {p_glitch, p_long, long_min, long_max} (ticks) */
static const double MAG_NAN[4] = {1e-3, 2e-5, 10, 50};
static const double GYRO_NAN[4] = {5e-4, 1e-5, 10, 30};
static const double PD_NAN[4] = {2e-4, 2e-6, 10, 60};

/* ---------------- RNG: xoshiro256** + Box-Muller (reproducible, no libc rand) ---------------- */
static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static uint64_t rng_next(plant_t* p) {
    uint64_t* s = p->rng;
    uint64_t result = rotl(s[1] * 5, 7) * 9;
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
}

static void rng_seed(plant_t* p, uint64_t seed) {
    for (int i = 0; i < 4; i++) { /* splitmix64 */
        uint64_t z = (seed += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        p->rng[i] = z ^ (z >> 31);
    }
    p->have_spare_normal = false;
}

static double rand_u(plant_t* p) { return (double)(rng_next(p) >> 11) * 0x1.0p-53; } /* [0,1) */

static double randn(plant_t* p) {
    if (p->have_spare_normal) {
        p->have_spare_normal = false;
        return p->spare_normal;
    }
    double u1 = rand_u(p), u2 = rand_u(p);
    if (u1 < 1e-300) u1 = 1e-300;
    double r = sqrt(-2.0 * log(u1));
    p->spare_normal = r * sin(2.0 * M_PI * u2);
    p->have_spare_normal = true;
    return r * cos(2.0 * M_PI * u2);
}

/* ---------------- small vector / quaternion helpers (double) ---------------- */
static double dot(const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static double norm3(const double* a) { return sqrt(dot(a, a)); }
static void crossd(const double* a, const double* b, double* c) {
    double t[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    memcpy(c, t, sizeof(t));
}
static void matvec(const double M[3][3], const double* x, double* y) {
    for (int i = 0; i < 3; i++) y[i] = M[i][0] * x[0] + M[i][1] * x[1] + M[i][2] * x[2];
}
/* R(q) for active body->ECI q: v_eci = R v_body */
static void quat_to_R(const double* q, double R[3][3]) {
    double w = q[0], x = q[1], y = q[2], z = q[3];
    R[0][0] = w * w + x * x - y * y - z * z;
    R[0][1] = 2 * (x * y - w * z);
    R[0][2] = 2 * (x * z + w * y);
    R[1][0] = 2 * (x * y + w * z);
    R[1][1] = w * w - x * x + y * y - z * z;
    R[1][2] = 2 * (y * z - w * x);
    R[2][0] = 2 * (x * z - w * y);
    R[2][1] = 2 * (y * z + w * x);
    R[2][2] = w * w - x * x - y * y + z * z;
}
static void eci_to_body(const double* q, const double* v_eci, double* v_body) {
    double R[3][3];
    quat_to_R(q, R);
    for (int i = 0; i < 3; i++) v_body[i] = R[0][i] * v_eci[0] + R[1][i] * v_eci[1] + R[2][i] * v_eci[2];
}
static void normalize_q(double* q) {
    double n = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    for (int i = 0; i < 4; i++) q[i] /= n;
}

/* ---------------- environment ---------------- */
static double jd_now(const plant_t* p) { return p->cfg.start_jd + p->t / 86400.0; }

static void field_eci(const plant_t* p, const double* r, double* b) {
    double jd = jd_now(p);
    double jd_int = floor(jd);
    float rf[3] = {(float)r[0], (float)r[1], (float)r[2]}, bf[3];
    wmm_eci_embedded_v2(rf, (int32_t)jd_int, (float)(jd - jd_int), bf);
    for (int i = 0; i < 3; i++) b[i] = bf[i];
}

static int unix_time_of(double jd) { return (int)lround((jd - JD_UNIX_EPOCH) * 86400.0); }

static void sun_eci(const plant_t* p, double* s) {
    float sf[3];
    sun_vec(unix_time_of(jd_now(p)), sf);
    for (int i = 0; i < 3; i++) s[i] = sf[i];
    double n = norm3(s);
    for (int i = 0; i < 3; i++) s[i] /= n;
}

/* Same cone test as SunInView / the Simulink sensor block */
static bool sunlit(const double* r, const double* s) {
    double rn = norm3(r);
    double c = -dot(r, s) / rn;
    c = c > 1 ? 1 : (c < -1 ? -1 : c);
    double rho = asin(fmin(1.0, R_E / rn));
    return acos(c) > rho;
}

static double drag_k(const plant_config_t* c) { return 0.5 * c->drag_bc * c->rho_scale; }
static bool in_window(double t, double t0, double t1) { return t >= t0 && t < t1; }

/* ---------------- dynamics ---------------- */
static void orbit_accel(const double* r, double* a) {
    double rn = norm3(r), rn2 = rn * rn;
    double k = -MU_E / (rn2 * rn);
    double f = 1.5 * J2_E * (R_E * R_E) / rn2;
    double z2 = r[2] * r[2] / rn2;
    a[0] = k * r[0] * (1.0 + f * (1.0 - 5.0 * z2));
    a[1] = k * r[1] * (1.0 + f * (1.0 - 5.0 * z2));
    a[2] = k * r[2] * (1.0 + f * (3.0 - 5.0 * z2));
}

/* Exponential atmosphere (Vallado, Fundamentals of Astrodynamics, table 8-4): kg/m^3 at h_km */
static double atm_density(double h_km) {
    static const double H0[] = {300, 350, 400, 450, 500, 600, 700, 800, 900, 1000};
    static const double RHO0[] = {2.418e-11, 9.518e-12, 3.725e-12, 1.585e-12, 6.967e-13,
                                  1.454e-13, 3.614e-14, 1.170e-14, 5.245e-15, 3.019e-15};
    static const double HS[] = {53.628, 53.298, 58.515, 60.828, 63.822, 71.835, 88.667, 124.64, 181.05, 268.00};
    int i = 0;
    while (i < 9 && h_km >= H0[i + 1]) i++;
    return RHO0[i] * exp(-(h_km - H0[i]) / HS[i]);
}

#define OMEGA_E 7.2921159e-5 /* rad/s */
/* Gravity (J2) + drag. kd = 0.5 * Cd A / m * density scale (0 = no drag) */
static void orbit_accel_v(const double* r, const double* v, double kd, double* a) {
    orbit_accel(r, a);
    if (kd > 0.0) {
        double vr[3] = {v[0] + OMEGA_E * r[1], v[1] - OMEGA_E * r[0], v[2]}; /* relative to the rotating air */
        double vn = norm3(vr);
        double rho = atm_density((norm3(r) - R_E) / 1000.0);
        for (int i = 0; i < 3; i++) a[i] -= kd * rho * vn * vr[i];
    }
}

/* RK4 on the orbit, one step of h (h < 0 integrates backwards) */
static void orbit_rk4(double* r, double* v, double h, double kd) {
    double k1r[3], k1v[3], k2r[3], k2v[3], k3r[3], k3v[3], k4r[3], k4v[3], rt[3], vt[3];
    memcpy(k1r, v, sizeof(k1r));
    orbit_accel_v(r, v, kd, k1v);
    for (int i = 0; i < 3; i++) { rt[i] = r[i] + 0.5 * h * k1r[i]; vt[i] = v[i] + 0.5 * h * k1v[i]; }
    memcpy(k2r, vt, sizeof(k2r));
    orbit_accel_v(rt, vt, kd, k2v);
    for (int i = 0; i < 3; i++) { rt[i] = r[i] + 0.5 * h * k2r[i]; vt[i] = v[i] + 0.5 * h * k2v[i]; }
    memcpy(k3r, vt, sizeof(k3r));
    orbit_accel_v(rt, vt, kd, k3v);
    for (int i = 0; i < 3; i++) { rt[i] = r[i] + h * k3r[i]; vt[i] = v[i] + h * k3v[i]; }
    memcpy(k4r, vt, sizeof(k4r));
    orbit_accel_v(rt, vt, kd, k4v);
    for (int i = 0; i < 3; i++) {
        r[i] += h / 6.0 * (k1r[i] + 2 * k2r[i] + 2 * k3r[i] + k4r[i]);
        v[i] += h / 6.0 * (k1v[i] + 2 * k2v[i] + 2 * k3v[i] + k4v[i]);
    }
}

/* J^-1 by adjugate: inv[i][j] = cofactor[j][i] / det */
static void inertia_inverse(const double J[3][3], double inv[3][3]) {
    double cof[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            int i1 = (i + 1) % 3, i2 = (i + 2) % 3, j1 = (j + 1) % 3, j2 = (j + 2) % 3;
            cof[i][j] = J[i1][j1] * J[i2][j2] - J[i1][j2] * J[i2][j1];
        }
    }
    double det = J[0][0] * cof[0][0] + J[0][1] * cof[0][1] + J[0][2] * cof[0][2];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) inv[i][j] = cof[j][i] / det;
}

/* Attitude derivative. ext = magnetorquer (+ kick) torque, held over the step;
 * gravity gradient is re-evaluated from the attitude at each stage. */
static void att_deriv(const plant_t* p, const double* q, const double* w, const double* ext,
                      const double* r_hat_eci, double n2, bool gg, double* dq, double* dw) {
    dq[0] = -0.5 * (q[1] * w[0] + q[2] * w[1] + q[3] * w[2]);
    dq[1] = 0.5 * (q[0] * w[0] + q[2] * w[2] - q[3] * w[1]);
    dq[2] = 0.5 * (q[0] * w[1] + q[3] * w[0] - q[1] * w[2]);
    dq[3] = 0.5 * (q[0] * w[2] + q[1] * w[1] - q[2] * w[0]);
    double T[3] = {ext[0], ext[1], ext[2]};
    if (gg) {
        double rb[3], Jr[3], tg[3];
        eci_to_body(q, r_hat_eci, rb);
        matvec(p->cfg.J, rb, Jr);
        crossd(rb, Jr, tg);
        for (int i = 0; i < 3; i++) T[i] += 3.0 * n2 * tg[i];
    }
    double Jw[3], wJw[3], rhs[3];
    matvec(p->cfg.J, w, Jw);
    crossd(w, Jw, wJw);
    for (int i = 0; i < 3; i++) rhs[i] = T[i] - wJw[i];
    matvec(p->Jinv, rhs, dw);
}

/* ---------------- sensors ---------------- */
/* n = ticks left in the current outage; returns whether this tick's sample is bad */
static bool outage(plant_t* p, int* n, const double* cfg) {
    if (*n == 0) {
        double r = rand_u(p);
        if (r < cfg[1]) {
            *n = (int)cfg[2] + (int)floor(rand_u(p) * (cfg[3] - cfg[2] + 1.0));
        } else if (r < cfg[1] + cfg[0]) {
            *n = 1;
        }
    }
    bool bad = *n > 0;
    if (bad) (*n)--;
    return bad;
}

/* Ground uplink: latch truth, slide it along its orbit by an OD timing error, fit SGP4 mean elements */
/* dt_override: finite = use this OD timing error instead of drawing one (a bad, valid-looking TLE) */
static int do_uplink(plant_t* p, const err_model_t* e, plant_body_inputs_t* in, double dt_override) {
    double dt_err = e->sigma_at_s * randn(p);
    if (p->n_uplinks == 0 && p->cfg.worst_case == 0) dt_err = 0.0; /* nominal: first TLE exact */
    if (isfinite(dt_override)) dt_err = dt_override;
    double a[3], r0[3], v0[3], rs[3], vs[3];
    double jd = jd_now(p);
    memcpy(rs, p->r, sizeof(rs));
    memcpy(vs, p->v, sizeof(vs));
    /* Stale first TLE: fit the truth orbit as it was tle_age_days ago (integrated back, drag included) */
    if (p->n_uplinks == 0 && p->cfg.tle_age_days > 0.0) {
        double back = p->cfg.tle_age_days * 86400.0;
        const double h = 30.0;
        long n = (long)ceil(back / h);
        for (long k = 0; k < n; k++) orbit_rk4(rs, vs, -back / (double)n, drag_k(&p->cfg));
        jd -= p->cfg.tle_age_days;
    }
    orbit_accel(rs, a);
    for (int i = 0; i < 3; i++) {
        r0[i] = rs[i] + vs[i] * dt_err + 0.5 * a[i] * dt_err * dt_err;
        v0[i] = vs[i] + a[i] * dt_err;
    }
    float tle[6];
    float bstar = 0.0f; /* drag off in the plant */
    double resid = adcs_tle_fit(r0, v0, jd, bstar, tle);
    if (!(resid >= 0.0)) return -1;
    memcpy(in->posn_update, tle, sizeof(tle));
    in->bstar = bstar;
    in->tle_epoch_jd = jd;
    in->has_posn_update = true;
    p->tle_fit_resid_m = resid;
    p->n_uplinks++;
    p->next_uplink_jd = jd_now(p) + e->uplink_period_s / 86400.0; /* next one a full period from now */
    return 0;
}

/* ---------------- public API ---------------- */
/* out[i] = sign(c_i) * v[|c_i| - 1] (hw_*_map); a bad code leaves the vector unchanged */
static void hw_remap_f(float* v, const int8_t* c) {
    float t[3];
    for (int i = 0; i < 3; i++) {
        int a = c[i] < 0 ? -c[i] : c[i];
        if (a < 1 || a > 3) return;
        t[i] = c[i] < 0 ? -v[a - 1] : v[a - 1];
    }
    memcpy(v, t, sizeof(t));
}

void plant_default_config(plant_config_t* cfg) {
    memset(cfg, 0, sizeof(*cfg));
    cfg->q0_body_to_eci[0] = 1.0;
    memcpy(cfg->J, J_SC, sizeof(cfg->J));
    plant_error_model(0, &cfg->err);
    cfg->faults.spike_t0 = cfg->faults.spike_t1 = INFINITY;
    cfg->faults.mag_bias_step_t = INFINITY;
    cfg->faults.gyro_bias_step_t = INFINITY;
    cfg->faults.coil_fault_t = INFINITY;
    cfg->faults.gyro_dead_t0 = cfg->faults.gyro_dead_t1 = INFINITY;
    cfg->faults.clock_jump_t0 = cfg->faults.clock_jump_t1 = INFINITY;
    cfg->faults.time_invalid_t0 = cfg->faults.time_invalid_t1 = INFINITY;
    cfg->faults.detumble_only_t0 = cfg->faults.detumble_only_t1 = INFINITY;
    for (int i = 0; i < 3; i++) {
        cfg->faults.coil_gain[i] = 1.0;
        cfg->faults.hw_mag_map[i] = cfg->faults.hw_gyro_map[i] = cfg->faults.hw_coil_map[i] = (int8_t)(i + 1);
    }
    plant_faults_t* f = &cfg->faults;
    f->mag_dead_t0 = f->mag_dead_t1 = INFINITY;
    f->mag_stuck_t0 = f->mag_stuck_t1 = INFINITY;
    f->gyro_stuck_t0 = f->gyro_stuck_t1 = INFINITY;
    f->pd_dead_t0 = f->pd_dead_t1 = INFINITY;
    f->pd_stuck_t0 = f->pd_stuck_t1 = INFINITY;
    f->pd_rail_t0 = f->pd_rail_t1 = INFINITY;
    f->pd_rail_val = 3.0;
    f->reboot_t = INFINITY;
    f->map_bad_t0 = f->map_bad_t1 = INFINITY;
    /* default wrong maps: magnetometer x flipped, gyro as built */
    const int8_t mag_bad[3] = {-1, 2, -3}, gyro_built[3] = {-2, -1, -3};
    memcpy(f->map_bad_mag, mag_bad, sizeof(mag_bad));
    memcpy(f->map_bad_gyro, gyro_built, sizeof(gyro_built));
    f->coil_cfg_t0 = f->coil_cfg_t1 = INFINITY;
    f->coil_cfg = 0x07; /* as built */
    f->override_t = INFINITY;
    f->override_kind = 1;
    f->override_min = 30.0;
    f->dt_fault_t0 = f->dt_fault_t1 = INFINITY;
    f->dt_scale = 1.0;
    f->tle_bad_t = INFINITY;
    f->tle_bad_at_s = NAN;
    cfg->rho_scale = 1.0;
    cfg->seed = 1;
    cfg->nan_dropouts = true;
    cfg->gravity_gradient = true;
    cfg->kick_on = false;
    cfg->kick_t_s = 20000.0;
    cfg->kick_len_s = 1.0;
    cfg->kick_dw[0] = 0.20;
    cfg->kick_dw[1] = -0.15;
    cfg->kick_dw[2] = 0.15;
}

int plant_init(plant_t* p, const plant_config_t* cfg) {
    memset(p, 0, sizeof(*p));
    p->cfg = *cfg;
    rng_seed(p, cfg->seed);
    err_model_t e = cfg->err;
    inertia_inverse(cfg->J, p->Jinv);

    /* Truth orbit at t = 0 from the TLE (flight SGP4, then integrated in double from here on) */
    sgp4_sat_t sat;
    sgp4_init(cfg->tle_mean, cfg->bstar, cfg->tle_epoch_jd, &sat);
    if (sat.initErr != 0) return -1;
    float rg[3], vg[3], osc[7], mean[6], rt[3], vt[3];
    float dt0 = (float)((cfg->start_jd - cfg->tle_epoch_jd) * 86400.0);
    if (sgp4_propagate(&sat, dt0, rg, vg, osc, mean, rt, vt) != 0) return -1;
    for (int i = 0; i < 3; i++) {
        p->r[i] = rg[i] * 1000.0;
        p->v[i] = vg[i] * 1000.0;
    }

    memcpy(p->q, cfg->q0_body_to_eci, sizeof(p->q));
    normalize_q(p->q);
    memcpy(p->w, cfg->w0_body_rad_s, sizeof(p->w));
    memcpy(p->gyro_bias, e.gyro_bias0, sizeof(p->gyro_bias));
    for (int i = 0; i < NUM_DIODES; i++) p->pd_gain[i] = 1.0 + e.pd_spread * (2.0 * rand_u(p) - 1.0);
    p->next_uplink_jd = cfg->start_jd; /* uplink on the first tick */
    p->dt_tick = PLANT_DT;
    p->dt_since_call = PLANT_DT;
    return 0;
}

void plant_shift_fault_times(plant_config_t* cfg, double t) {
    plant_faults_t* f = &cfg->faults;
    double* ts[] = {&f->spike_t0, &f->spike_t1, &f->mag_bias_step_t, &f->gyro_bias_step_t, &f->coil_fault_t, &f->gyro_dead_t0,
                    &f->gyro_dead_t1, &f->clock_jump_t0, &f->clock_jump_t1, &f->time_invalid_t0, &f->time_invalid_t1,
                    &f->detumble_only_t0, &f->detumble_only_t1, &f->mag_dead_t0, &f->mag_dead_t1, &f->mag_stuck_t0,
                    &f->mag_stuck_t1, &f->gyro_stuck_t0, &f->gyro_stuck_t1, &f->pd_dead_t0, &f->pd_dead_t1,
                    &f->pd_stuck_t0, &f->pd_stuck_t1, &f->pd_rail_t0, &f->pd_rail_t1, &f->reboot_t, &f->map_bad_t0,
                    &f->map_bad_t1, &f->dt_fault_t0, &f->dt_fault_t1, &f->tle_bad_t, &cfg->kick_t_s,
                    &f->coil_cfg_t0, &f->coil_cfg_t1, &f->override_t};
    for (size_t i = 0; i < sizeof(ts) / sizeof(ts[0]); i++) *ts[i] += t; /* Inf stays Inf (off) */
}

int plant_eclipse_entries(const plant_config_t* cfg, double t_end, double* out, int max) {
    static plant_t q; /* large; not reentrant (host tool only) */
    if (plant_init(&q, cfg) != 0) return 0;
    double s[3];
    sun_eci(&q, s);
    bool lit = sunlit(q.r, s);
    int n = 0;
    const double h = 1.0;
    while (q.t < t_end && n < max) {
        orbit_rk4(q.r, q.v, h, drag_k(cfg));
        q.t += h;
        sun_eci(&q, s);
        bool now_lit = sunlit(q.r, s);
        if (lit && !now_lit) out[n++] = q.t;
        lit = now_lit;
    }
    return n;
}

void plant_sense(plant_t* p, plant_body_inputs_t* in) {
    const err_model_t e = p->cfg.err;
    memset(in, 0, sizeof(*in));

    /* ---- clock (Orbit + Time block); a clock fault offsets what the flight code is told ---- */
    double jd = jd_now(p);
    if (p->t >= p->cfg.faults.clock_jump_t0 && p->t < p->cfg.faults.clock_jump_t1) jd += p->cfg.faults.clock_jump_days;
    double jd_int = floor(jd);
    in->jd_scalar = (int)jd_int;
    in->jd_frac = (float)(jd - jd_int);
    in->unix_time = unix_time_of(jd);
    /* timing: true tick length, what body() is told, missed / garbage ticks */
    const plant_faults_t* F = &p->cfg.faults;
    bool dt_win = in_window(p->t, F->dt_fault_t0, F->dt_fault_t1);
    p->dt_tick = PLANT_DT;
    if (dt_win && F->dt_jitter > 0.0) p->dt_tick = PLANT_DT * (1.0 + F->dt_jitter * (2.0 * rand_u(p) - 1.0));
    in->dt = (float)(p->dt_since_call * (dt_win ? F->dt_scale : 1.0));
    if (dt_win && F->dt_miss_p > 0.0 && rand_u(p) < F->dt_miss_p) {
        in->skip_fsw = true; /* body() not called: the time keeps accumulating for the next call */
    } else {
        p->dt_since_call = 0.0;
        if (dt_win && F->dt_bad_p > 0.0 && rand_u(p) < F->dt_bad_p) {
            int kind = (int)(rand_u(p) * 3.0);
            in->dt = kind == 0 ? 0.0f : (kind == 1 ? NAN : -in->dt);
        }
    }
    /* warm restart; the ground re-sends a TLE after reboot_uplink_delay_s */
    if (!p->reboot_done && p->t >= F->reboot_t) {
        in->reboot = true;
        p->reboot_done = true;
        p->next_uplink_jd = jd_now(p) + F->reboot_uplink_delay_s / 86400.0;
    }
    /* sensor-map uplinks: wrong maps at map_bad_t0, the as-built ones at map_bad_t1 */
    if (p->map_state == 0 && p->t >= F->map_bad_t0) {
        in->map_event = 1;
        memcpy(in->map_mag, F->map_bad_mag, sizeof(in->map_mag));
        memcpy(in->map_gyro, F->map_bad_gyro, sizeof(in->map_gyro));
        p->map_state = 1;
    } else if (p->map_state == 1 && p->t >= F->map_bad_t1) {
        in->map_event = 2;
        p->map_state = 2;
    }
    /* coil-config uplinks: coil_cfg at coil_cfg_t0, the as-built configuration at coil_cfg_t1 */
    if (p->coil_cfg_state == 0 && p->t >= F->coil_cfg_t0) {
        in->coil_event = 1;
        in->coil_cfg = F->coil_cfg;
        p->coil_cfg_state = 1;
    } else if (p->coil_cfg_state == 1 && p->t >= F->coil_cfg_t1) {
        in->coil_event = 2;
        in->coil_cfg = 0x07;
        p->coil_cfg_state = 2;
    }
    if (!p->override_done && p->t >= F->override_t) {
        in->override_kind = F->override_kind;
        in->override_min = (int)lround(F->override_min);
        p->override_done = true;
    }
    in->time_valid = !(p->t >= p->cfg.faults.time_invalid_t0 && p->t < p->cfg.faults.time_invalid_t1);
    in->detumble_only = p->t >= p->cfg.faults.detumble_only_t0 && p->t < p->cfg.faults.detumble_only_t1;
    /* clock_jump_days = nan: the flight clock reads garbage (NaN fraction of day) in the window */
    if (p->t >= p->cfg.faults.clock_jump_t0 && p->t < p->cfg.faults.clock_jump_t1 && isnan(p->cfg.faults.clock_jump_days)) {
        in->jd_scalar = (int)floor(jd_now(p));
        in->jd_frac = NAN;
        in->unix_time = unix_time_of(jd_now(p));
    }

    /* ---- TLE uplink (the first one at / after tle_bad_t is bad, as tle_bad_kind) ---- */
    if (p->n_uplinks == 0 || jd >= p->next_uplink_jd) {
        int bad = 0;
        if (!p->tle_bad_done && p->t >= F->tle_bad_t) {
            bad = F->tle_bad_kind;
            p->tle_bad_done = true;
        }
        if (bad == 6) {
            p->next_uplink_jd = jd_now(p) + e.uplink_period_s / 86400.0; /* dropped: nothing this period */
        } else if (do_uplink(p, &e, in, bad == 5 ? F->tle_bad_at_s : NAN) != 0) {
            in->has_posn_update = false;
        } else if (bad == 1) {
            in->no_metadata = true;
        } else if (bad == 2) {
            in->posn_update[2] = NAN;
        } else if (bad == 3) {
            in->posn_update[1] = 1.5f;
        } else if (bad == 4) {
            in->tle_epoch_jd += 200.0;
        }
    }

    /* ---- magnetometer: body frame, T, bias + white noise ---- */
    double b_eci[3], b_body[3];
    field_eci(p, p->r, b_eci);
    eci_to_body(p->q, b_eci, b_body);
    double mag[3];
    for (int i = 0; i < 3; i++) mag[i] = b_body[i] + e.mag_bias[i] + e.sigma_mag * randn(p);
    if (p->t >= F->mag_bias_step_t) {
        for (int i = 0; i < 3; i++) mag[i] += F->mag_bias_step[i];
    }
    bool spike_window = p->t >= F->spike_t0 && p->t < F->spike_t1;
    if (spike_window && F->mag_spike_p > 0.0 && rand_u(p) < F->mag_spike_p) {
        /* one axis, log-uniform 10 sigma .. range, random sign (finite: nothing flags it) */
        int a = (int)(rand_u(p) * 3.0) % 3;
        double lo = log(10.0 * e.sigma_mag), hi = log(MAG_RANGE_T);
        mag[a] += (rand_u(p) < 0.5 ? -1.0 : 1.0) * exp(lo + rand_u(p) * (hi - lo));
    }
    /* field of our own coils at the magnetometer (currents commanded on the previous tick) */
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) mag[i] += p->cfg.mag_coil_coupling[i][j] * p->coil_I[j];
    }

    /* ---- gyro: bias random walk + white noise (+ a one-time bias step: thermal / radiation) ---- */
    if (!p->gyro_step_done && p->t >= F->gyro_bias_step_t) {
        for (int i = 0; i < 3; i++) p->gyro_bias[i] += F->gyro_bias_step[i];
        p->gyro_step_done = true;
    }
    double gyro[3];
    for (int i = 0; i < 3; i++) {
        p->gyro_bias[i] += e.sigma_rrw * sqrt(PLANT_DT) * randn(p);
        gyro[i] = p->w[i] + p->gyro_bias[i] + e.sigma_gyro[i] * randn(p);
    }
    if (spike_window && F->gyro_spike_p > 0.0 && rand_u(p) < F->gyro_spike_p) {
        int a = (int)(rand_u(p) * 3.0) % 3;
        double lo = log(10.0 * e.sigma_gyro[a]), hi = log(GYRO_RANGE_RAD_S);
        gyro[a] += (rand_u(p) < 0.5 ? -1.0 : 1.0) * exp(lo + rand_u(p) * (hi - lo));
    }

    /* ---- photodiodes: cosine law, eclipse, albedo, gain spread, noise ---- */
    double s[3], s_body[3], r_hat[3], nadir_body[3];
    sun_eci(p, s);
    eci_to_body(p->q, s, s_body);
    double rn = norm3(p->r);
    for (int i = 0; i < 3; i++) r_hat[i] = p->r[i] / rn;
    double m_rhat[3] = {-r_hat[0], -r_hat[1], -r_hat[2]};
    eci_to_body(p->q, m_rhat, nadir_body);
    double lit = sunlit(p->r, s) ? 1.0 : 0.0;
    double alb_scale = e.albedo * (R_E / rn) * (R_E / rn) * fmax(0.0, dot(s, r_hat));
    double pd[NUM_DIODES];
    for (int k = 0; k < NUM_DIODES; k++) {
        double nk[3] = {PHOTODIODES[k][0], PHOTODIODES[k][1], PHOTODIODES[k][2]};
        double direct = fmax(0.0, dot(nk, s_body)) * lit;
        double alb = alb_scale * fmax(0.0, dot(nk, nadir_body));
        pd[k] = PD_MAX * p->pd_gain[k] * (direct + alb) + e.sigma_pd * randn(p);
        if (pd[k] < 0.0) pd[k] = 0.0;
    }

    /* ---- NaN dropouts ---- */
    bool mag_bad = false, gyro_bad = false, pd_bad[NUM_DIODES] = {false};
    if (p->cfg.nan_dropouts) {
        mag_bad = outage(p, &p->out_mag, MAG_NAN);
        gyro_bad = outage(p, &p->out_gyro, GYRO_NAN);
        for (int k = 0; k < NUM_DIODES; k++) pd_bad[k] = outage(p, &p->out_pd[k], PD_NAN);
    }
    if (p->t >= p->cfg.faults.gyro_dead_t0 && p->t < p->cfg.faults.gyro_dead_t1) gyro_bad = true;
    if (in_window(p->t, F->mag_dead_t0, F->mag_dead_t1)) mag_bad = true;
    float mag_body_f[3], gyro_body_f[3], mag_live[3], gyro_live[3];
    for (int i = 0; i < 3; i++) {
        double mq = fmin(fmax(round(mag[i] / MAG_LSB_T) * MAG_LSB_T, -MAG_RANGE_T), MAG_RANGE_T);
        double gq = fmin(fmax(round(gyro[i] / GYRO_LSB_RAD_S) * GYRO_LSB_RAD_S, -GYRO_RANGE_RAD_S), GYRO_RANGE_RAD_S);
        mag_live[i] = (float)mq;
        gyro_live[i] = (float)gq;
        mag_body_f[i] = mag_bad ? NAN : (float)mq;
        gyro_body_f[i] = gyro_bad ? NAN : (float)gq;
    }
    /* frozen sensors: repeat the sample from the start of the window (optionally +-1 LSB of noise) */
    if (in_window(p->t, F->mag_stuck_t0, F->mag_stuck_t1)) {
        if (!p->have_stuck_mag) memcpy(p->stuck_mag, mag_live, sizeof(p->stuck_mag));
        p->have_stuck_mag = true;
        for (int i = 0; i < 3; i++) {
            mag_body_f[i] = p->stuck_mag[i];
            if (F->stuck_noisy) mag_body_f[i] += (float)((double)((int)(rand_u(p) * 3.0) - 1) * MAG_LSB_T);
        }
    } else {
        p->have_stuck_mag = false;
    }
    if (in_window(p->t, F->gyro_stuck_t0, F->gyro_stuck_t1)) {
        if (!p->have_stuck_gyro) memcpy(p->stuck_gyro, gyro_live, sizeof(p->stuck_gyro));
        p->have_stuck_gyro = true;
        for (int i = 0; i < 3; i++) {
            gyro_body_f[i] = p->stuck_gyro[i];
            if (F->stuck_noisy) gyro_body_f[i] += (float)((double)((int)(rand_u(p) * 3.0) - 1) * GYRO_LSB_RAD_S);
        }
    } else {
        p->have_stuck_gyro = false;
    }
    /* body() takes raw sensor axes, so report what the hardware would: [U8, U9, U10] and gyro chip axes */
    mag_body_to_sensor(mag_body_f, in->magnetometer);
    gyro_body_to_sensor(gyro_body_f, in->gyro);
    hw_remap_f(in->magnetometer, F->hw_mag_map); /* mounted / wired differently from sensor_frames.h */
    hw_remap_f(in->gyro, F->hw_gyro_map);
    for (int k = 0; k < NUM_DIODES; k++) in->photodiodes[k] = pd_bad[k] ? NAN : (float)pd[k];
    /* photodiode faults by mask: railed / offset, frozen, dead (in that order, dead wins) */
    bool pd_rail = in_window(p->t, F->pd_rail_t0, F->pd_rail_t1);
    bool pd_stuck = in_window(p->t, F->pd_stuck_t0, F->pd_stuck_t1);
    bool pd_dead = in_window(p->t, F->pd_dead_t0, F->pd_dead_t1);
    if (pd_stuck && !p->have_stuck_pd) {
        for (int k = 0; k < NUM_DIODES; k++) p->stuck_pd[k] = (float)pd[k];
    }
    p->have_stuck_pd = pd_stuck;
    for (int k = 0; k < NUM_DIODES; k++) {
        uint32_t bit = 1u << k;
        if (pd_rail && (F->pd_rail_mask & bit)) in->photodiodes[k] = (float)F->pd_rail_val;
        if (pd_stuck && (F->pd_stuck_mask & bit)) {
            in->photodiodes[k] = p->stuck_pd[k];
            if (F->stuck_noisy) in->photodiodes[k] += (float)(0.002 * ((int)(rand_u(p) * 3.0) - 1));
        }
        if (pd_dead && (F->pd_dead_mask & bit)) in->photodiodes[k] = F->pd_dead_zero ? 0.0f : NAN;
    }

    /* last_mag = previous tick's sample (carries a dropped NaN forward, like the flight buffer) */
    if (!p->have_prev_mag) {
        memcpy(p->prev_mag, in->magnetometer, sizeof(p->prev_mag));
        p->have_prev_mag = true;
    }
    memcpy(in->last_magnetometer, p->prev_mag, sizeof(p->prev_mag));
    memcpy(p->prev_mag, in->magnetometer, sizeof(p->prev_mag));
}

void plant_step(plant_t* p, const float* currents) {
    const err_model_t e = p->cfg.err;

    /* ---- actuators: currents -> dipole (scale factor, residual dipole, noise) -> torque ---- */
    double b_eci[3], b_body[3], dip[3], tq[3];
    field_eci(p, p->r, b_eci);
    eci_to_body(p->q, b_eci, b_body);
    float cmd[3];
    for (int i = 0; i < 3; i++) cmd[i] = (currents != NULL && isfinite(currents[i])) ? currents[i] : 0.0f;
    hw_remap_f(cmd, p->cfg.faults.hw_coil_map); /* wiring: which commanded axis drives which coil */
    for (int i = 0; i < 3; i++) {
        double I = cmd[i];
        if (p->t >= p->cfg.faults.coil_fault_t) I *= p->cfg.faults.coil_gain[i]; /* open / reversed coil */
        p->coil_I[i] = I;
        dip[i] = (1.0 + e.sf_err[i]) * K_COIL[i] * I + e.m_res[i] + e.sigma_D * randn(p);
    }
    crossd(dip, b_body, tq);
    if (p->cfg.kick_on && p->t >= p->cfg.kick_t_s && p->t < p->cfg.kick_t_s + p->cfg.kick_len_s) {
        double Jdw[3];
        matvec(p->cfg.J, p->cfg.kick_dw, Jdw);
        for (int i = 0; i < 3; i++) tq[i] += Jdw[i] / p->cfg.kick_len_s;
    }

    /* ---- attitude RK4 (torque held over the tick), 2 substeps ---- */
    double rn = norm3(p->r);
    double r_hat[3] = {p->r[0] / rn, p->r[1] / rn, p->r[2] / rn};
    double n2 = MU_E / (rn * rn * rn);
    const int nsub = 2;
    double h = p->dt_tick / nsub;
    for (int s = 0; s < nsub; s++) {
        double k1q[4], k1w[3], k2q[4], k2w[3], k3q[4], k3w[3], k4q[4], k4w[3], qt[4], wt[3];
        att_deriv(p, p->q, p->w, tq, r_hat, n2, p->cfg.gravity_gradient, k1q, k1w);
        for (int i = 0; i < 4; i++) qt[i] = p->q[i] + 0.5 * h * k1q[i];
        for (int i = 0; i < 3; i++) wt[i] = p->w[i] + 0.5 * h * k1w[i];
        att_deriv(p, qt, wt, tq, r_hat, n2, p->cfg.gravity_gradient, k2q, k2w);
        for (int i = 0; i < 4; i++) qt[i] = p->q[i] + 0.5 * h * k2q[i];
        for (int i = 0; i < 3; i++) wt[i] = p->w[i] + 0.5 * h * k2w[i];
        att_deriv(p, qt, wt, tq, r_hat, n2, p->cfg.gravity_gradient, k3q, k3w);
        for (int i = 0; i < 4; i++) qt[i] = p->q[i] + h * k3q[i];
        for (int i = 0; i < 3; i++) wt[i] = p->w[i] + h * k3w[i];
        att_deriv(p, qt, wt, tq, r_hat, n2, p->cfg.gravity_gradient, k4q, k4w);
        for (int i = 0; i < 4; i++) p->q[i] += h / 6.0 * (k1q[i] + 2 * k2q[i] + 2 * k3q[i] + k4q[i]);
        for (int i = 0; i < 3; i++) p->w[i] += h / 6.0 * (k1w[i] + 2 * k2w[i] + 2 * k3w[i] + k4w[i]);
        normalize_q(p->q);
    }

    /* record the total applied torque (incl. gravity gradient at the start of the tick) */
    if (p->cfg.gravity_gradient) {
        double rb[3], Jr[3], tg[3];
        eci_to_body(p->q, r_hat, rb);
        matvec(p->cfg.J, rb, Jr);
        crossd(rb, Jr, tg);
        for (int i = 0; i < 3; i++) tq[i] += 3.0 * n2 * tg[i];
    }
    memcpy(p->torque, tq, sizeof(tq));

    /* ---- orbit ---- */
    orbit_rk4(p->r, p->v, p->dt_tick, drag_k(&p->cfg));
    p->t += p->dt_tick;
    p->dt_since_call += p->dt_tick;
}

void plant_get_truth(const plant_t* p, plant_truth_t* truth) {
    memset(truth, 0, sizeof(*truth));
    truth->t_s = p->t;
    truth->jd = jd_now(p);
    memcpy(truth->r_eci_m, p->r, sizeof(p->r));
    memcpy(truth->v_eci_mps, p->v, sizeof(p->v));
    memcpy(truth->q_body_to_eci, p->q, sizeof(p->q));
    memcpy(truth->w_body_rad_s, p->w, sizeof(p->w));
    field_eci(p, p->r, truth->b_eci_T);
    sun_eci(p, truth->sun_eci);
    truth->sunlit = sunlit(p->r, truth->sun_eci);
    memcpy(truth->torque_body_Nm, p->torque, sizeof(p->torque));
    memcpy(truth->gyro_bias_rad_s, p->gyro_bias, sizeof(p->gyro_bias));
    truth->tle_fit_resid_m = p->tle_fit_resid_m;
}

/* Coil configuration from TEL_ADCS_COIL_* bits (bits 0-2 enabled, 3-5 reversed), as PVDXos set_coil_config_bits() */
static void set_coil_bits(int bits) {
    float sign[3];
    bool on[3];
    for (int i = 0; i < 3; i++) {
        on[i] = (bits >> i) & 1;
        sign[i] = ((bits >> (3 + i)) & 1) ? -1.0f : 1.0f;
    }
    body_set_coil_config(sign, on);
}

void plant_call_body(const plant_body_inputs_t* in, float* currents) {
    /* Like the flight software (PVDXos adcs_task.c): an uplinked TLE stays pending, and is handed to body()
     * every step, until body() has accepted or rejected it (its counters change). While time_valid is false
     * body() leaves it untouched, so it is adopted once the clock is trusted again. */
    static float pending[6];
    static bool pending_valid = false;
    /* Ground configuration, as adcs_task.c keeps it: maps and coils survive a reboot (MRAM) and are set again
     * after body_reset(); an override is RAM only (a reboot ends it) and times itself out */
    static bool have_cfg = false;
    static int8_t cfg_mag[3], cfg_gyro[3];
    static int cfg_coils = 0x07;
    static int override_kind = 0;
    static double override_left_s = 0.0;
    if (in->reboot) {
        body_reset(); /* warm restart: RAM state gone, including anything uplinked but not yet adopted */
        pending_valid = false;
        override_kind = 0;
        if (have_cfg) {
            body_set_sensor_maps(cfg_mag, cfg_gyro);
            set_coil_bits(cfg_coils);
        }
    }
    if (in->map_event != 0 || in->coil_event != 0) {
        if (in->map_event == 1) {
            body_set_sensor_maps(in->map_mag, in->map_gyro);
        } else if (in->map_event == 2) {
            int8_t m[3], g[3];
            sensor_map_to_codes(&MAG_SENSOR_TO_BODY, m);
            sensor_map_to_codes(&GYRO_SENSOR_TO_BODY, g);
            body_set_sensor_maps(m, g);
        }
        if (in->coil_event != 0) set_coil_bits(in->coil_cfg);
        body_get_sensor_maps(cfg_mag, cfg_gyro);
        float sign[3];
        bool on[3];
        body_get_coil_config(sign, on);
        cfg_coils = 0;
        for (int i = 0; i < 3; i++) cfg_coils |= (on[i] ? 1 << i : 0) | (sign[i] < 0.0f ? 1 << (3 + i) : 0);
        have_cfg = true;
    }
    if (in->override_kind != 0) {
        override_kind = in->override_kind;
        override_left_s = 60.0 * in->override_min;
    }
    if (in->has_posn_update) {
        if (!in->no_metadata) body_set_tle_metadata(in->bstar, in->tle_epoch_jd);
        memcpy(pending, in->posn_update, sizeof(pending));
        pending_valid = true;
    }
    if (override_kind != 0 && override_left_s <= 0.0) override_kind = 0;
    const bool detumble = in->detumble_only || override_kind == 1;
    if (detumble != body_is_detumble_only()) body_set_detumble_only(detumble);
    body_sensor_rejects_t before, after;
    body_get_sensor_rejects(&before);
    body(in->last_magnetometer, in->magnetometer, in->gyro, in->photodiodes, pending_valid ? pending : NULLPTR,
         in->unix_time, in->jd_scalar, in->jd_frac, in->time_valid, in->dt, currents);
    body_get_sensor_rejects(&after);
    if (after.tle_accepted != before.tle_accepted || after.tle_rejected != before.tle_rejected) pending_valid = false;
    if (override_kind == 2) currents[0] = currents[1] = currents[2] = 0.0f; /* coils off, body() still runs */
    if (override_kind != 0) override_left_s -= PLANT_DT;                   /* the OS tick: real time, not dt */
}

int plant_fsw_step_host(const plant_body_inputs_t* in, float* currents, void* ctx) {
    (void)ctx;
    plant_call_body(in, currents);
    return 0;
}

long plant_run(plant_t* p, const plant_config_t* cfg, long n_ticks, plant_fsw_step_fn fsw_step,
               void* fsw_ctx, plant_tick_fn on_tick, void* tick_ctx) {
    if (plant_init(p, cfg) != 0) return -1;
    if (fsw_step == NULL) fsw_step = plant_fsw_step_host;
    float held[3] = {0.0f, 0.0f, 0.0f};
    for (long k = 0; k < n_ticks; k++) {
        plant_body_inputs_t in;
        float currents[3] = {0.0f, 0.0f, 0.0f};
        plant_sense(p, &in);                              /* 1. truth -> sensors / clock / TLE */
        if (in.skip_fsw) {
            memcpy(currents, held, sizeof(held));         /*    missed tick: the coil drivers hold */
        } else {
            if (fsw_step(&in, currents, fsw_ctx) != 0) return k; /* 2. flight software -> currents */
            memcpy(held, currents, sizeof(held));
        }
        plant_step(p, currents);                          /* 3. currents -> torque -> next state */
        if (on_tick != NULL) {
            plant_truth_t truth;
            plant_get_truth(p, &truth);
            on_tick(k, &in, currents, &truth, tick_ctx);
        }
    }
    return n_ticks;
}
