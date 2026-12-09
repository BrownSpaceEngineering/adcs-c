/* Plant set-up from key=value arguments: the ONE place that turns a Monte Carlo run's settings into a
 * plant_config_t, shared by the host sims (tools/plant_sim.c) and the PVDXos PLANT_SIM board build
 * (adcs_mock.c), so a run index gives the same plant on the laptop and on the board. See plant_args.h. */
#include "include/plant_args.h"
#include "include/newpointing.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define DEG (M_PI / 180.0)
#define MU_KM 398600.8

#ifdef ADCS_GAIN_OVERRIDE
#include "include/body.h"
#endif

/* Copies at most n characters of src into key (size 64), NUL-terminated. Not via stdio: on the board, newlib's
 * formatted output would need file-system syscalls the firmware doesn't have. */
static void copy_key(char* key, const char* src, size_t n) {
    if (n > 63) n = 63;
    memcpy(key, src, n);
    key[n] = '\0';
}

static int parse_vec(const char* s, double* out, int n) {
    char* end;
    for (int i = 0; i < n; i++) {
        out[i] = strtod(s, &end);
        if (end == s) return -1;
        s = end;
        if (i < n - 1) {
            if (*s != ',') return -1;
            s++;
        }
    }
    return 0;
}

static int parse_codes(const char* s, int8_t* out) {
    double v[3];
    if (parse_vec(s, v, 3)) return -1;
    for (int i = 0; i < 3; i++) out[i] = (int8_t)lround(v[i]);
    return 0;
}

static const char* RUN_KEYS[] = {"orbits",   "worst",   "seed",  "w0",       "csv",    "coupling", "quiet",
                                 "gg",       "nan",     "alt_km", "ecc",     "inc_deg", "raan_deg", "argp_deg",
                                 "ma_deg",   "epoch_offset_days", "w0_vec", "q0", "J", "arm_after_point_s",
                                 "start_before_eclipse_s", "retumble_mode", "retumble_before_eclipse_s",
                                 "retumble_len_s", "retumble_after_s", "retumble_count", NULL};

static bool is_run_key(const char* key) {
    for (int i = 0; RUN_KEYS[i] != NULL; i++) {
        if (!strcmp(key, RUN_KEYS[i])) return true;
    }
    return false;
}

/* Pass 1: run / orbit / initial-condition keys */
static int apply_run_kv(const char* key, const char* val, plant_run_opts_t* o) {
    if (!strcmp(key, "orbits")) o->orbits = atof(val);
    else if (!strcmp(key, "worst")) o->worst = atoi(val);
    else if (!strcmp(key, "seed")) o->seed = strtoull(val, NULL, 10);
    else if (!strcmp(key, "w0")) o->w0 = atof(val);
    else if (!strcmp(key, "csv")) o->csv = val;
    else if (!strcmp(key, "coupling")) o->coupling = atof(val);
    else if (!strcmp(key, "quiet")) o->quiet = atoi(val);
    else if (!strcmp(key, "point_lim")) o->point_lim = atof(val);
    else if (!strcmp(key, "gg")) o->gg = atoi(val);
    else if (!strcmp(key, "nan")) o->nan = atoi(val);
    else if (!strcmp(key, "alt_km")) o->alt_km = atof(val);
    else if (!strcmp(key, "ecc")) o->ecc = atof(val);
    else if (!strcmp(key, "inc_deg")) o->inc = atof(val);
    else if (!strcmp(key, "raan_deg")) o->raan = atof(val);
    else if (!strcmp(key, "argp_deg")) o->argp = atof(val);
    else if (!strcmp(key, "ma_deg")) o->ma = atof(val);
    else if (!strcmp(key, "epoch_offset_days")) o->epoch_offset_days = atof(val);
    else if (!strcmp(key, "w0_vec")) { if (parse_vec(val, o->w0_vec, 3)) return -1; o->have_w0_vec = true; }
    else if (!strcmp(key, "q0")) { if (parse_vec(val, o->q0, 4)) return -1; o->have_q0 = true; }
    else if (!strcmp(key, "J")) { if (parse_vec(val, o->J6, 6)) return -1; o->have_J = true; }
    else if (!strcmp(key, "arm_after_point_s")) o->arm_after_point_s = atof(val);
    else if (!strcmp(key, "start_before_eclipse_s")) o->start_before_eclipse_s = atof(val);
    else if (!strcmp(key, "retumble_mode")) o->rt_mode = atoi(val);
    else if (!strcmp(key, "retumble_before_eclipse_s")) o->rt_before = atof(val);
    else if (!strcmp(key, "retumble_len_s")) o->rt_len = atof(val);
    else if (!strcmp(key, "retumble_after_s")) o->rt_after = atof(val);
    else if (!strcmp(key, "retumble_count")) o->rt_count = atoi(val);
    return 0;
}

/* Pass 2 (after the worst-case error model is loaded): error-model / fault overrides */
static int apply_truth_kv(const char* key, const char* val, plant_config_t* cfg) {
    plant_errors_t* e = &cfg->err;
    plant_faults_t* f = &cfg->faults;
    double* v3 = NULL;
    if (!strcmp(key, "sigma_mag")) e->sigma_mag = atof(val);
    else if (!strcmp(key, "mag_bias")) v3 = e->mag_bias;
    else if (!strcmp(key, "gyro_bias0")) v3 = e->gyro_bias0;
    else if (!strcmp(key, "sigma_rrw")) e->sigma_rrw = atof(val);
    else if (!strcmp(key, "sigma_gyro")) v3 = e->sigma_gyro;
    else if (!strcmp(key, "sigma_pd")) e->sigma_pd = atof(val);
    else if (!strcmp(key, "pd_spread")) e->pd_spread = atof(val);
    else if (!strcmp(key, "albedo")) e->albedo = atof(val);
    else if (!strcmp(key, "sf_err")) v3 = e->sf_err;
    else if (!strcmp(key, "m_res")) v3 = e->m_res;
    else if (!strcmp(key, "sigma_D")) e->sigma_D = atof(val);
    else if (!strcmp(key, "uplink_days")) e->uplink_period_s = atof(val) * 86400.0;
    else if (!strcmp(key, "sigma_at")) e->sigma_at_s = atof(val);
    else if (!strcmp(key, "spike_t0")) f->spike_t0 = atof(val);
    else if (!strcmp(key, "spike_t1")) f->spike_t1 = atof(val);
    else if (!strcmp(key, "mag_spike_p")) f->mag_spike_p = atof(val);
    else if (!strcmp(key, "gyro_spike_p")) f->gyro_spike_p = atof(val);
    else if (!strcmp(key, "mag_bias_step_t")) f->mag_bias_step_t = atof(val);
    else if (!strcmp(key, "mag_bias_step")) v3 = f->mag_bias_step;
    else if (!strcmp(key, "gyro_bias_step_t")) f->gyro_bias_step_t = atof(val);
#ifdef ADCS_GAIN_OVERRIDE
    /* controller gain multipliers (mistuned gains; ADCS_GAIN_OVERRIDE host build only) */
    else if (!strcmp(key, "kp_scale")) new_pd_kp_used = NEW_PD_KP * (float)atof(val);
    else if (!strcmp(key, "kd_scale")) new_pd_kd_used = NEW_PD_KD * (float)atof(val);
    else if (!strcmp(key, "bdot_scale")) bdot_gain_used = BDOT_GAIN * (float)atof(val);
#endif
    else if (!strcmp(key, "gyro_bias_step")) v3 = f->gyro_bias_step;
    else if (!strcmp(key, "coil_fault_t")) f->coil_fault_t = atof(val);
    else if (!strcmp(key, "gyro_dead_t0")) f->gyro_dead_t0 = atof(val);
    else if (!strcmp(key, "gyro_dead_t1")) f->gyro_dead_t1 = atof(val);
    else if (!strcmp(key, "clock_jump_t0")) f->clock_jump_t0 = atof(val);
    else if (!strcmp(key, "clock_jump_t1")) f->clock_jump_t1 = atof(val);
    else if (!strcmp(key, "clock_jump_days")) f->clock_jump_days = atof(val);
    else if (!strcmp(key, "time_invalid_t0")) f->time_invalid_t0 = atof(val);
    else if (!strcmp(key, "time_invalid_t1")) f->time_invalid_t1 = atof(val);
    else if (!strcmp(key, "detumble_only_t0")) f->detumble_only_t0 = atof(val);
    else if (!strcmp(key, "detumble_only_t1")) f->detumble_only_t1 = atof(val);
    else if (!strcmp(key, "coil_gain")) v3 = f->coil_gain;
    else if (!strcmp(key, "kick_t")) { cfg->kick_on = true; cfg->kick_t_s = atof(val); }
    else if (!strcmp(key, "kick_dw")) v3 = cfg->kick_dw;
    else if (!strcmp(key, "mag_dead_t0")) f->mag_dead_t0 = atof(val);
    else if (!strcmp(key, "mag_dead_t1")) f->mag_dead_t1 = atof(val);
    else if (!strcmp(key, "mag_stuck_t0")) f->mag_stuck_t0 = atof(val);
    else if (!strcmp(key, "mag_stuck_t1")) f->mag_stuck_t1 = atof(val);
    else if (!strcmp(key, "gyro_stuck_t0")) f->gyro_stuck_t0 = atof(val);
    else if (!strcmp(key, "gyro_stuck_t1")) f->gyro_stuck_t1 = atof(val);
    else if (!strcmp(key, "stuck_noisy")) f->stuck_noisy = atoi(val);
    else if (!strcmp(key, "pd_dead_mask")) f->pd_dead_mask = (uint32_t)strtoul(val, NULL, 0);
    else if (!strcmp(key, "pd_dead_t0")) f->pd_dead_t0 = atof(val);
    else if (!strcmp(key, "pd_dead_t1")) f->pd_dead_t1 = atof(val);
    else if (!strcmp(key, "pd_dead_zero")) f->pd_dead_zero = atoi(val);
    else if (!strcmp(key, "pd_stuck_mask")) f->pd_stuck_mask = (uint32_t)strtoul(val, NULL, 0);
    else if (!strcmp(key, "pd_stuck_t0")) f->pd_stuck_t0 = atof(val);
    else if (!strcmp(key, "pd_stuck_t1")) f->pd_stuck_t1 = atof(val);
    else if (!strcmp(key, "pd_rail_mask")) f->pd_rail_mask = (uint32_t)strtoul(val, NULL, 0);
    else if (!strcmp(key, "pd_rail_t0")) f->pd_rail_t0 = atof(val);
    else if (!strcmp(key, "pd_rail_t1")) f->pd_rail_t1 = atof(val);
    else if (!strcmp(key, "pd_rail_val")) f->pd_rail_val = atof(val);
    else if (!strcmp(key, "reboot_t")) f->reboot_t = atof(val);
    else if (!strcmp(key, "reboot_uplink_delay_s")) f->reboot_uplink_delay_s = atof(val);
    else if (!strcmp(key, "map_bad_t0")) f->map_bad_t0 = atof(val);
    else if (!strcmp(key, "map_bad_t1")) f->map_bad_t1 = atof(val);
    else if (!strcmp(key, "map_bad_mag")) { if (parse_codes(val, f->map_bad_mag)) return -1; }
    else if (!strcmp(key, "map_bad_gyro")) { if (parse_codes(val, f->map_bad_gyro)) return -1; }
    else if (!strcmp(key, "hw_mag_map")) { if (parse_codes(val, f->hw_mag_map)) return -1; }
    else if (!strcmp(key, "hw_gyro_map")) { if (parse_codes(val, f->hw_gyro_map)) return -1; }
    else if (!strcmp(key, "hw_coil_map")) { if (parse_codes(val, f->hw_coil_map)) return -1; }
    else if (!strcmp(key, "coil_cfg_t0")) f->coil_cfg_t0 = atof(val);
    else if (!strcmp(key, "coil_cfg_t1")) f->coil_cfg_t1 = atof(val);
    else if (!strcmp(key, "coil_cfg")) f->coil_cfg = atoi(val);
    else if (!strcmp(key, "override_t")) f->override_t = atof(val);
    else if (!strcmp(key, "override_kind")) f->override_kind = atoi(val);
    else if (!strcmp(key, "override_min")) f->override_min = atof(val);
    else if (!strcmp(key, "dt_fault_t0")) f->dt_fault_t0 = atof(val);
    else if (!strcmp(key, "dt_fault_t1")) f->dt_fault_t1 = atof(val);
    else if (!strcmp(key, "dt_jitter")) f->dt_jitter = atof(val);
    else if (!strcmp(key, "dt_miss_p")) f->dt_miss_p = atof(val);
    else if (!strcmp(key, "dt_bad_p")) f->dt_bad_p = atof(val);
    else if (!strcmp(key, "dt_scale")) f->dt_scale = atof(val);
    else if (!strcmp(key, "tle_bad_t")) f->tle_bad_t = atof(val);
    else if (!strcmp(key, "tle_bad_kind")) f->tle_bad_kind = atoi(val);
    else if (!strcmp(key, "tle_bad_at_s")) f->tle_bad_at_s = atof(val);
    else if (!strcmp(key, "drag_bc")) cfg->drag_bc = atof(val);
    else if (!strcmp(key, "rho_scale")) cfg->rho_scale = atof(val);
    else if (!strcmp(key, "tle_age_days")) cfg->tle_age_days = atof(val);
    else if (!is_run_key(key) && strcmp(key, "point_lim") != 0) {
        return -1; /* unknown option */
    }
    if (v3 != NULL && parse_vec(val, v3, 3)) return -1;
    return 0;
}

int plant_args_parse(int argc, const char* const* argv, plant_config_t* cfg, plant_run_opts_t* o, const char** bad_key) {
    const plant_run_opts_t defaults = {.orbits = 3.0, .seed = 1ULL, .csv = "plant_sim.csv", .gg = 1, .nan = 1,
                                       .alt_km = 7021.0 - 6378.137, .ecc = 1e-5, .inc = 60.0, .raan = 137.0,
                                       .argp = 349.1886, .ma = 0.0, .point_lim = 15.0};
    *o = defaults;
    plant_default_config(cfg);
    /* pass 1: positional + run/orbit/initial keys */
    const char* positional[6] = {"orbits", "worst", "seed", "w0", "csv", "coupling"};
    int npos = 0;
    for (int a = 0; a < argc; a++) {
        char key[64];
        const char* eq = strchr(argv[a], '=');
        const char* val;
        if (eq == NULL) {
            if (npos >= 6) {
                if (bad_key != NULL) *bad_key = "(too many positional arguments)";
                return -1;
            }
            copy_key(key, positional[npos], strlen(positional[npos]));
            npos++;
            val = argv[a];
        } else {
            copy_key(key, argv[a], (size_t)(eq - argv[a]));
            val = eq + 1;
        }
        if (apply_run_kv(key, val, o)) {
            if (bad_key != NULL) *bad_key = argv[a];
            return -1;
        }
    }
    /* error model for worst, then pass 2: error-model / fault overrides */
    cfg->worst_case = o->worst;
    plant_error_model(o->worst, &cfg->err);
    for (int a = 0; a < argc; a++) {
        const char* eq = strchr(argv[a], '=');
        if (eq == NULL) continue;
        char key[64];
        copy_key(key, argv[a], (size_t)(eq - argv[a]));
        if (apply_truth_kv(key, eq + 1, cfg)) {
            if (bad_key != NULL) *bad_key = argv[a];
            return -1;
        }
    }

    /* orbit as SGP4 mean elements (near-circular, so osculating ~ mean to start) */
    double a_km = 6378.137 + o->alt_km;
    cfg->tle_mean[0] = (float)(sqrt(MU_KM / (a_km * a_km * a_km)) * 86400.0 / (2.0 * M_PI));
    cfg->tle_mean[1] = (float)o->ecc;
    cfg->tle_mean[2] = (float)(o->inc * DEG);
    cfg->tle_mean[3] = (float)(o->raan * DEG);
    cfg->tle_mean[4] = (float)(o->argp * DEG);
    cfg->tle_mean[5] = (float)(o->ma * DEG);
    cfg->bstar = 0.0f;
    /* 2027-01-01 00:00 UTC + offset: after launch (PVDXos utc_set() rejects times before 2026-01-01) and inside the
     * WMM2025 validity (2025-2030) */
    cfg->tle_epoch_jd = 2461406.5 + o->epoch_offset_days;
    cfg->start_jd = cfg->tle_epoch_jd;
    double q0[4] = {0.7071, 0.0, 0.7071, 0.0};
    if (o->have_q0) memcpy(q0, o->q0, sizeof(q0));
    memcpy(cfg->q0_body_to_eci, q0, sizeof(q0));
    for (int i = 0; i < 3; i++) {
        cfg->w0_body_rad_s[i] = o->have_w0_vec ? o->w0_vec[i] * DEG : o->w0 * DEG * (i == 1 ? -1.0 : 1.0) / sqrt(3.0);
    }
    cfg->seed = o->seed;
    cfg->gravity_gradient = o->gg != 0;
    cfg->nan_dropouts = o->nan != 0;
    if (o->have_J) {
        const double* j = o->J6;
        double J[3][3] = {{j[0], j[3], j[4]}, {j[3], j[1], j[5]}, {j[4], j[5], j[2]}};
        memcpy(cfg->J, J, sizeof(J));
    }
    /* coupling: mostly along the coil axis, with some cross-talk (geometry-dependent) */
    const double shape[3][3] = {{1.0, 0.3, -0.2}, {0.2, 1.0, 0.3}, {-0.3, 0.2, 1.0}};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) cfg->mag_coil_coupling[i][j] = o->coupling * 1e-6 * shape[i][j];

    /* a photodiode mask / timing fault without a start time applies from t = 0 */
    plant_faults_t* F = &cfg->faults;
    if (F->pd_dead_mask && isinf(F->pd_dead_t0)) F->pd_dead_t0 = 0.0;
    if (F->pd_stuck_mask && isinf(F->pd_stuck_t0)) F->pd_stuck_t0 = 0.0;
    if (F->pd_rail_mask && isinf(F->pd_rail_t0)) F->pd_rail_t0 = 0.0;
    bool dt_any = F->dt_jitter > 0.0 || F->dt_miss_p > 0.0 || F->dt_bad_p > 0.0 || fabs(F->dt_scale - 1.0) > 1e-12;
    if (dt_any && isinf(F->dt_fault_t0)) F->dt_fault_t0 = 0.0;

    return 0;
}

double plant_args_orbit_period_s(const plant_run_opts_t* o) {
    const double a_km = 6378.137 + o->alt_km;
    return 2.0 * M_PI * sqrt(a_km * a_km * a_km / MU_KM);
}

int plant_args_split(char* s, const char** argv, int max) {
    int n = 0;
    while (*s != '\0' && n < max) {
        while (*s == ' ' || *s == '\t' || *s == '\n') *s++ = '\0';
        if (*s == '\0') break;
        argv[n++] = s;
        while (*s != '\0' && *s != ' ' && *s != '\t' && *s != '\n') s++;
    }
    return n;
}
