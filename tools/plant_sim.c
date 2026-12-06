/*
 * Host closed loop: plant.c truth + sensors -> body() -> coil currents -> plant.c.
 * This is the PIL loop with the target replaced by a direct body() call.
 *
 *   ./build/adcs-plant-sim [orbits=3] [worst_case=0] [seed=1] [w0_degps=0] [csv=plant_sim.csv]
 *                          [coil_coupling_uT_per_A=0] [key=value ...]
 *
 * The first (up to 6) arguments may be positional, as above. Everything can also be given as
 * key=value (vectors as x,y,z), which is what the Monte Carlo driver (tools/mc/) uses:
 *   run:      orbits, worst, seed, csv (path, or "none"), quiet (1 = no per-orbit table)
 *   orbit:    alt_km, ecc, inc_deg, raan_deg, argp_deg, ma_deg, epoch_offset_days (sun geometry)
 *   initial:  w0 (deg/s along [1,-1,1]/sqrt3) or w0_vec=x,y,z (deg/s), q0=w,x,y,z (body->ECI)
 *   truth:    J=Jxx,Jyy,Jzz,Jxy,Jxz,Jyz (kg m^2), gg (0/1), nan (0/1), coupling (uT/A)
 *   errors:   sigma_mag, mag_bias, gyro_bias0, sigma_rrw, sigma_gyro, sigma_pd, pd_spread, albedo,
 *             sf_err, m_res, sigma_D, uplink_days, sigma_at   (worst=... first, then overrides)
 *   faults:   spike_t0, spike_t1, mag_spike_p, gyro_spike_p, mag_bias_step_t, mag_bias_step,
 *             gyro_bias_step_t, gyro_bias_step=a,b,c (rad/s, body: one-time gyro bias jump),
 *             kp_scale, kd_scale, bdot_scale (multiply the pointing PD / B-dot gains),
 *             coil_fault_t, coil_gain, kick_t, kick_dw (rad/s), gyro_dead_t0, gyro_dead_t1 (NaN gyro),
 *             clock_jump_t0, clock_jump_t1, clock_jump_days (flight clock offset),
 *             time_invalid_t0, time_invalid_t1 (flight software reports time_valid = false),
 *             detumble_only_t0, detumble_only_t1 (ground commands detumble-only mode),
 *             mag_dead_t0/t1, mag_stuck_t0/t1, gyro_stuck_t0/t1, stuck_noisy (0/1),
 *             pd_dead_mask (bit k = PHOTODIODES[k], e.g. 0x3 or 3), pd_dead_t0/t1, pd_dead_zero (0 NaN / 1 reads 0),
 *             pd_stuck_mask, pd_stuck_t0/t1, pd_rail_mask, pd_rail_t0/t1, pd_rail_val
 *             (a mask without t0 starts at t = 0), reboot_t, reboot_uplink_delay_s,
 *             map_bad_t0, map_bad_t1, map_bad_mag=a,b,c, map_bad_gyro=a,b,c (uplink codes),
 *             coil_cfg_t0, coil_cfg_t1, coil_cfg (ground coil-config uplink at t0 as TEL_ADCS_COIL_* bits, as-built
 *             at t1), override_t, override_kind (1 B-dot only, 2 coils off), override_min (ground ADCS_OVERRIDE),
 *             dt_fault_t0/t1, dt_jitter, dt_miss_p, dt_bad_p, dt_scale (any of the last four without
 *             dt_fault_t0 apply from t = 0), tle_bad_t, tle_bad_kind (1..6, see plant.h), tle_bad_at_s
 *   orbit+:   drag_bc (Cd A / m, m^2/kg), rho_scale, tle_age_days (first TLE fitted this long before t = 0)
 *   timing:   arm_after_point_s=T: every fault / kick time above is RELATIVE to the moment the satellite
 *             has been pointing for T s (the faults stay off until then), so a fault can be put in
 *             acquisition or settled pointing without knowing the hand-off time in advance.
 *             start_before_eclipse_s=X: start the run X s before an eclipse entry (pair with a small w0
 *             so the first hand-off lands just before shadow).
 *             retumble_mode=1|2, retumble_before_eclipse_s=X, retumble_after_s (pointing this long
 *             first, default 1 orbit), retumble_len_s (default 20), retumble_count (default 1):
 *             force a re-hand-off just before an eclipse. 1 = ground detumble-only command for
 *             retumble_len_s, ending X + 5 s before the entry (the re-hand-off follows ~5 s later);
 *             2 = kick_dw tumble kick X s before the entry.
 * Output: per-orbit table (unless quiet), the reject counters, and one line
 *   SUMMARY key=value ...   (see print_summary) for scripts.
 *
 * Default initial conditions follow the Simulink model (asbCubeSat): 2025-01-01 00:00 UTC,
 * a = 7021 km, e = 1e-5, i = 60 deg, RAAN = 137 deg, argp = 349.1886 deg, M = 0,
 * attitude [.7071 0 .7071 0].
 */
#include "include/body.h"
#include "include/newpointing.h"
#include "include/plant.h"
#ifdef PLANT_FSW_TASK
#include "tools/pvdxos/host/fsw_task_host.h" /* adcs-plant-sim-fsw: the real PVDXos ADCS task instead of body() alone */
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEG (M_PI / 180.0)
#define MU_KM 398600.8

static double angle_between(const double* a, const double* b) {
    double c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2])
               / (sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]) * sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]));
    return acos(c > 1 ? 1 : (c < -1 ? -1 : c));
}

/* Pointing requirement (deg): "acquired" / "recovered" = pointing with nadir error under this for 600 s.
 * Set with point_lim=; 15 deg is the antenna requirement (2026-12-04). */
static float g_point_lim = 15.0f;

/* ---------------- per-tick logging / scoring (plant_run's on_tick) ---------------- */
typedef struct {
    FILE* csv;
    bool quiet;
    double t_orbit;
    long n_ticks;
    double orbit_sum, orbit_max;
    long orbit_n, uplinks, pointing_ticks;
    int orbit_idx;
    /* 1 Hz history for the summary */
    long n_hist;
    float *nadir, *est, *rate, *bias_err; /* bias_err: |estimated - true gyro bias|, mrad/s */
    unsigned char* pointing;
    unsigned char* sunlit;           /* truth: in sunlight (1 Hz) */
    double t_handoff;
    double t_spinup;                /* first time body_bdot_spinup_detected() was true (NaN: never) */
    /* fault arming (arm_after_point_s), events, transitions */
    plant_t* plant;
    plant_config_t deferred;        /* the fault set, relative to the arming time */
    double arm_after, pt_streak, last_t, arm_t, event_t;
    bool armed, event_seen;
    int mode_at_event;
#define MAX_EDGES 256
    int n_up, n_down;
    double up_t[MAX_EDGES], down_t[MAX_EDGES];
    bool prev_pt;
    /* eclipse entries (truth) */
    double* ecl;
    int n_ecl;
    /* eclipse-timed retumbles */
    int rt_mode, rt_count, rt_done;
    double rt_before, rt_len, rt_after;
    bool rt_sched;
    double rt_win0, rt_win1, rt_kick_t;
#define MAX_RT 16
    double rt_t[MAX_RT];
    double pd_max, pos_err_max_km;
    /* position error: body()'s last position (stale ones skipped) vs truth at the sensing time */
    float last_rp[3];
    bool have_last_rp;
    double pos_err_ss;
    long pos_err_n;
} logger_t;

/* Earliest start of any configured fault (Inf if none) */
static double earliest_fault(const plant_config_t* c) {
    const plant_faults_t* f = &c->faults;
    double ts[] = {f->spike_t0, f->mag_bias_step_t, f->gyro_bias_step_t, f->coil_fault_t, f->gyro_dead_t0, f->clock_jump_t0,
                   f->time_invalid_t0, f->detumble_only_t0, f->mag_dead_t0, f->mag_stuck_t0, f->gyro_stuck_t0,
                   f->pd_dead_t0, f->pd_stuck_t0, f->pd_rail_t0, f->reboot_t, f->map_bad_t0, f->dt_fault_t0,
                   f->tle_bad_t, c->kick_on ? c->kick_t_s : INFINITY, f->coil_cfg_t0, f->override_t};
    double m = INFINITY;
    for (size_t i = 0; i < sizeof(ts) / sizeof(ts[0]); i++) m = fmin(m, ts[i]);
    return m;
}

/* First eclipse entry strictly after t (Inf if none in the precomputed list) */
static double next_entry(const logger_t* L, double t) {
    for (int i = 0; i < L->n_ecl; i++) {
        if (L->ecl[i] > t) return L->ecl[i];
    }
    return INFINITY;
}

/* Arm the deferred faults now (shifted by t) */
static void arm_faults(logger_t* L, double t) {
    plant_config_t c = L->deferred;
    plant_shift_fault_times(&c, t);
    plant_config_t* live = &L->plant->cfg;
    live->faults = c.faults;
    live->kick_on = c.kick_on;
    live->kick_t_s = c.kick_t_s;
    live->kick_len_s = c.kick_len_s;
    memcpy(live->kick_dw, c.kick_dw, sizeof(live->kick_dw));
    if (L->rt_sched) { /* keep a retumble that is already scheduled */
        if (L->rt_mode == 1) {
            live->faults.detumble_only_t0 = L->rt_win0;
            live->faults.detumble_only_t1 = L->rt_win1;
        } else {
            live->kick_on = true;
            live->kick_t_s = L->rt_kick_t;
        }
    }
    L->armed = true;
    L->arm_t = t;
    L->event_t = earliest_fault(live);
}

/* Fault arming, eclipse-timed retumbles, mode transitions; runs after every tick */
static void track_events(logger_t* L, const plant_body_inputs_t* in, const plant_truth_t* tr, bool pt) {
    double t = tr->t_s;
    double dt = t - L->last_t;
    L->last_t = t;
    L->pt_streak = pt ? L->pt_streak + dt : 0.0;
    if (pt != L->prev_pt) {
        if (pt && L->n_up < MAX_EDGES) L->up_t[L->n_up++] = t;
        if (!pt && L->n_down < MAX_EDGES) L->down_t[L->n_down++] = t;
        L->prev_pt = pt;
    }
    if (L->arm_after > 0.0 && !L->armed && L->pt_streak >= L->arm_after) arm_faults(L, t);
    if (!L->event_seen && t >= L->event_t) {
        L->event_seen = true;
        L->mode_at_event = pt ? 1 : 0;
    }
    /* retumble scheduling */
    if (L->rt_mode != 0 && L->rt_done < L->rt_count && L->rt_done < MAX_RT) {
        plant_config_t* live = &L->plant->cfg;
        if (!L->rt_sched && L->pt_streak >= L->rt_after) {
            double lead = L->rt_mode == 1 ? L->rt_before + 5.0 + L->rt_len : L->rt_before;
            double te = next_entry(L, t + lead + 1.0);
            if (isfinite(te)) {
                if (L->rt_mode == 1) {
                    L->rt_win0 = te - L->rt_before - 5.0 - L->rt_len;
                    L->rt_win1 = te - L->rt_before - 5.0;
                    live->faults.detumble_only_t0 = L->rt_win0;
                    live->faults.detumble_only_t1 = L->rt_win1;
                    L->rt_t[L->rt_done] = L->rt_win0;
                } else {
                    L->rt_kick_t = te - L->rt_before;
                    live->kick_on = true;
                    live->kick_t_s = L->rt_kick_t;
                    L->rt_win1 = L->rt_kick_t + live->kick_len_s;
                    L->rt_t[L->rt_done] = L->rt_kick_t;
                }
                L->rt_sched = true;
            }
        } else if (L->rt_sched && t > L->rt_win1) {
            L->rt_sched = false;
            L->rt_done++;
            L->pt_streak = 0.0;
        }
    }
    /* largest healthy photodiode reading (outside a rail fault) */
    const plant_faults_t* f = &L->plant->cfg.faults;
    bool railed = t >= f->pd_rail_t0 && t < f->pd_rail_t1;
    if (!railed) {
        for (int k = 0; k < NUM_DIODES; k++) {
            if (isfinite(in->photodiodes[k]) && in->photodiodes[k] > L->pd_max) L->pd_max = in->photodiodes[k];
        }
    }
}

static void log_tick(long k, const plant_body_inputs_t* in, const float* I, const plant_truth_t* tr, void* ctx) {
    logger_t* L = (logger_t*)ctx;
    if (in->has_posn_update) L->uplinks++;
    /* truth nadir error: body +z vs -r */
    const double* q = tr->q_body_to_eci;
    double zb[3] = {2 * (q[1] * q[3] + q[0] * q[2]), 2 * (q[2] * q[3] - q[0] * q[1]),
                    q[0] * q[0] - q[1] * q[1] - q[2] * q[2] + q[3] * q[3]};
    double nadir[3] = {-tr->r_eci_m[0], -tr->r_eci_m[1], -tr->r_eci_m[2]};
    double nadir_err = angle_between(zb, nadir) / DEG;
    float qe[4];
    double est_err = NAN;
    if (body_get_attitude(qe)) {
        double d = fabs(qe[0] * q[0] + qe[1] * q[1] + qe[2] * q[2] + qe[3] * q[3])
                   / sqrt(qe[0] * qe[0] + qe[1] * qe[1] + qe[2] * qe[2] + qe[3] * qe[3]);
        est_err = 2.0 * acos(d > 1 ? 1 : d) / DEG;
    }
    float rp[3];
    double pos_err = NAN;
    if (body_get_position(rp)) {
        /* A position bit-identical to last tick's is stale: body() returned before its orbit update (e.g. a
         * gyro dropout while pointing), so it says nothing about the orbit model. Skip it. */
        bool stale = L->have_last_rp && memcmp(rp, L->last_rp, sizeof(rp)) == 0;
        memcpy(L->last_rp, rp, sizeof(rp));
        L->have_last_rp = true;
        if (!stale) {
            /* body() propagated to the sensing time; this truth is one (true) tick later, so step it back */
            double h = L->plant != NULL ? L->plant->dt_tick : PLANT_DT;
            double dr[3];
            for (int i = 0; i < 3; i++) dr[i] = rp[i] - (tr->r_eci_m[i] - tr->v_eci_mps[i] * h);
            pos_err = sqrt(dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]) / 1000.0;
            if (pos_err > L->pos_err_max_km) L->pos_err_max_km = pos_err;
            L->pos_err_ss += pos_err * pos_err;
            L->pos_err_n++;
        }
    }
    const double* w = tr->w_body_rad_s;
    double wn = sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]) / DEG;
    bool pt = body_is_pointing();
    if (pt && isnan(L->t_handoff)) L->t_handoff = tr->t_s;
    if (isnan(L->t_spinup) && body_bdot_spinup_detected()) L->t_spinup = tr->t_s;
    track_events(L, in, tr, pt);
    if (pt) {
        L->pointing_ticks++;
        L->orbit_sum += nadir_err;
        L->orbit_max = fmax(L->orbit_max, nadir_err);
        L->orbit_n++;
    }
    if (k % 10 == 0 && L->n_hist < L->n_ticks / 10 + 1) {
        long j = L->n_hist++;
        L->nadir[j] = (float)nadir_err;
        L->est[j] = (float)est_err;
        L->rate[j] = (float)wn;
        float be[3];
        body_get_gyro_bias(be);
        double d0 = be[0] - tr->gyro_bias_rad_s[0], d1 = be[1] - tr->gyro_bias_rad_s[1], d2 = be[2] - tr->gyro_bias_rad_s[2];
        L->bias_err[j] = (float)(1e3 * sqrt(d0 * d0 + d1 * d1 + d2 * d2));
        L->pointing[j] = pt;
        L->sunlit[j] = tr->sunlit;
    }
    if (L->csv && k % 100 == 0) {
        fprintf(L->csv, "%.1f,%d,%d,%.4f,%.4f,%.5f,%.4f,%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n", tr->t_s, pt,
                body_get_filter_resets(), nadir_err, est_err, wn, pos_err, tr->sunlit, I[0], I[1], I[2], w[0] / DEG,
                w[1] / DEG, w[2] / DEG);
    }
    if (tr->t_s >= L->orbit_idx * L->t_orbit || k == L->n_ticks - 1) {
        if (!L->quiet) {
            printf("%5d | %8.1f | %15.2f / %-22.2f | %13.3f | %11.4f | %12.3f | %d\n", L->orbit_idx,
                   100.0 * (double)L->orbit_n / (L->t_orbit / PLANT_DT),
                   L->orbit_n ? L->orbit_sum / (double)L->orbit_n : NAN, L->orbit_n ? L->orbit_max : NAN, est_err, wn,
                   pos_err, body_get_filter_resets());
        }
        L->orbit_sum = L->orbit_max = 0;
        L->orbit_n = 0;
        L->orbit_idx++;
    }
}

static int cmp_float(const void* a, const void* b) {
    float x = *(const float*)a, y = *(const float*)b;
    return (x > y) - (x < y);
}

/* RMS / p95 / max of x over 1 Hz samples [i0, n), only where pointing if need_pt, finite only */
static void stats(const logger_t* L, const float* x, long i0, bool need_pt, double* rms, double* p95, double* mx) {
    float* buf = malloc(sizeof(float) * (size_t)(L->n_hist + 1));
    long m = 0;
    double ss = 0.0;
    for (long j = i0; j < L->n_hist; j++) {
        if ((need_pt && !L->pointing[j]) || !isfinite(x[j])) continue;
        buf[m++] = x[j];
        ss += (double)x[j] * x[j];
    }
    if (m == 0) {
        *rms = *p95 = *mx = NAN;
    } else {
        qsort(buf, (size_t)m, sizeof(float), cmp_float);
        *rms = sqrt(ss / (double)m);
        *p95 = buf[(long)floor(0.95 * (double)(m - 1))];
        *mx = buf[m - 1];
    }
    free(buf);
}


/* Photodiode rejects: total over all diodes, and the per-diode list "n0,n1,...,n17" (no spaces) */
static unsigned long pd_rejects_total(const body_sensor_rejects_t* rj) {
    unsigned long n = 0;
    for (int k = 0; k < NUM_DIODES; k++) n += rj->pd_rejected[k];
    return n;
}
static void pd_rejects_list(const body_sensor_rejects_t* rj, char* buf, size_t len) {
    size_t used = 0;
    buf[0] = '\0';
    for (int k = 0; k < NUM_DIODES && used < len; k++) {
        int w = snprintf(buf + used, len - used, k ? ",%u" : "%u", (unsigned)rj->pd_rejected[k]);
        if (w < 0) break;
        used += (size_t)w;
    }
}

/* Pointing availability over the settled window [i0, n): a 1 Hz sample is "good" if pointing with nadir error under
 * lim. avail = good fraction (overall, sunlit, eclipse); out_max_s = longest run of bad samples; n_out = number of
 * separate bad stretches (outages). p95 alone hides HOW the bad 5% is spread (one long loss vs. short spikes). */
static void availability(const logger_t* L, long i0, float lim, double* avail, double* avail_sun, double* avail_ecl,
                         double* out_max_s, int* n_out) {
    long n = 0, g = 0, ns = 0, gs = 0, ne = 0, ge = 0, run = 0, run_max = 0;
    int outs = 0;
    for (long j = i0; j < L->n_hist; j++) {
        bool good = L->pointing[j] && L->nadir[j] < lim;
        n++;
        g += good;
        if (L->sunlit[j]) {
            ns++;
            gs += good;
        } else {
            ne++;
            ge += good;
        }
        if (good) {
            run = 0;
        } else {
            if (run == 0) outs++;
            run++;
            if (run > run_max) run_max = run;
        }
    }
    *avail = n ? (double)g / (double)n : NAN;
    *avail_sun = ns ? (double)gs / (double)ns : NAN;
    *avail_ecl = ne ? (double)ge / (double)ne : NAN;
    *out_max_s = n ? (double)run_max : NAN;
    *n_out = outs;
}

static void print_summary(const logger_t* L, const plant_t* p, double t_settle) {
    /* settled window: from handoff + t_settle to the end (1 Hz samples, index = seconds) */
    long i_set = isnan(L->t_handoff) ? L->n_hist : (long)(L->t_handoff + t_settle);
    if (i_set > L->n_hist) i_set = L->n_hist;
    double nad_rms, nad_p95, nad_max, est_rms, est_p95, est_max, w_rms, w_p95, w_max;
    stats(L, L->nadir, i_set, false, &nad_rms, &nad_p95, &nad_max);
    stats(L, L->est, i_set, true, &est_rms, &est_p95, &est_max);
    stats(L, L->rate, i_set, false, &w_rms, &w_p95, &w_max);
    {
        /* availability at several limits: 10 / 15 (requirement) / 20 / 30 deg (antenna tilt margin) */
        static const int lims[] = {10, 15, 20, 30};
        double hours = (double)(L->n_hist - i_set) / 3600.0;
        printf("SUMMARY3");
        for (size_t k = 0; k < sizeof(lims) / sizeof(lims[0]); k++) {
            double a, as, ae, om;
            int no;
            availability(L, i_set, (float)lims[k], &a, &as, &ae, &om, &no);
            printf(" avail%d=%.4f avail%d_sun=%.4f avail%d_ecl=%.4f out%d_max_s=%.0f out%d_per_h=%.2f", lims[k], a, lims[k],
                   as, lims[k], ae, lims[k], om, lims[k], hours > 0 ? (double)no / hours : NAN);
        }
        /* nadir error only while pointing (nadir_rms / nadir_p95 above count all settled time, B-dot drops too) */
        double pr, pp, pm;
        stats(L, L->nadir, i_set, true, &pr, &pp, &pm);
        printf(" nadir_rms_pt=%.3f nadir_p95_pt=%.3f nadir_max_pt=%.2f\n", pr, pp, pm);
    }
    long n_pt = 0, n_set = 0;
    for (long j = i_set; j < L->n_hist; j++) {
        n_pt += L->pointing[j];
        n_set++;
    }
    /* acquisition: time from the first handoff until pointing holds with nadir < g_point_lim for 600 s */
    double t_acq = NAN;
    if (!isnan(L->t_handoff)) {
        long run = 0;
        for (long j = (long)L->t_handoff; j < L->n_hist; j++) {
            run = (L->pointing[j] && L->nadir[j] < g_point_lim) ? run + 1 : 0;
            if (run >= 600) {
                t_acq = (double)(j - 599) - L->t_handoff;
                break;
            }
        }
    }
    body_sensor_rejects_t rj;
    body_get_sensor_rejects(&rj);
    char pd_list[NUM_DIODES * 11 + 1];
    pd_rejects_list(&rj, pd_list, sizeof(pd_list));
    float mb[3];
    bool mb_ok = body_get_mag_bias(mb);
    printf("SUMMARY magcal_ready=%d magcal_uT=%.3f,%.3f,%.3f ", mb_ok, mb[0] * 1e6f, mb[1] * 1e6f, mb[2] * 1e6f);
    float csign[3];
    bool cen[3];
    body_get_coil_config(csign, cen);
    printf("coil_sign=%.0f,%.0f,%.0f coil_on=%d,%d,%d ", csign[0], csign[1], csign[2], cen[0], cen[1], cen[2]);
    printf("handoff_s=%.1f acquire_s=%.1f point_frac=%.4f point_frac_settled=%.4f nadir_rms=%.3f "
           "nadir_p95=%.3f nadir_max=%.2f est_rms=%.3f est_p95=%.3f rate_rms_degps=%.4f resets=%d uplinks=%ld "
           "tle_resid_m=%.2f rej_gyro_stuck=%u rej_gyro_spike=%u rej_mag_stuck=%u rej_mag_norm=%u rej_mag_nan=%u rej_pd=%lu "
           "rej_pd_diodes=%s rej_gated=%u tle_accepted=%u tle_rejected=%u tle_last_reject=%u orbit_fail_streak=%u orbit_fail_reason=%u "
           "rej_mag_gyro_mismatch=%u rej_bdot_spinup=%u bdot_spinup_rising=%u bdot_spinup_t_s=%.0f\n",
           L->t_handoff, t_acq, (double)L->pointing_ticks / (double)L->n_ticks,
           n_set ? (double)n_pt / (double)n_set : NAN, nad_rms, nad_p95, nad_max, est_rms, est_p95, w_rms,
           body_get_filter_resets(), L->uplinks, p->tle_fit_resid_m, rj.gyro_stuck, rj.gyro_spike, rj.mag_stuck,
           rj.mag_norm, rj.mag_nan, pd_rejects_total(&rj), pd_list, rj.innovation_gated, rj.tle_accepted, rj.tle_rejected, rj.tle_last_reject, rj.orbit_fail_streak,
           rj.orbit_fail_reason, rj.mag_gyro_mismatch, rj.bdot_spinup, rj.bdot_spinup_rising, L->t_spinup);
}

/* First 1 Hz index >= i0 that starts 600 s of pointing with nadir < g_point_lim; -1 if none */
static long stable_from(const logger_t* L, long i0) {
    long run = 0;
    if (i0 < 0) i0 = 0;
    for (long j = i0; j < L->n_hist; j++) {
        run = (L->pointing[j] && L->nadir[j] < g_point_lim) ? run + 1 : 0;
        if (run >= 600) return j - 599;
    }
    return -1;
}

/* First 1 Hz index >= i0 that starts BIAS_OK_RUN_S of pointing with the gyro bias estimate within BIAS_OK_MRAD of
 * the truth; -1 if none */
#define BIAS_OK_MRAD 1.0
#define BIAS_OK_RUN_S 300
static long bias_ok_from(const logger_t* L, long i0) {
    long run = 0;
    if (i0 < 0) i0 = 0;
    for (long j = i0; j < L->n_hist; j++) {
        run = (L->pointing[j] && L->bias_err[j] < BIAS_OK_MRAD) ? run + 1 : 0;
        if (run >= BIAS_OK_RUN_S) return j - (BIAS_OK_RUN_S - 1);
    }
    return -1;
}

/* Event / transition / eclipse metrics (appended to the SUMMARY line) */
static void print_event_summary(const logger_t* L) {
    /* the fault event */
    double detect = NAN, recover = NAN;
    if (isfinite(L->event_t) && L->event_seen) {
        if (L->mode_at_event == 1) {
            for (int i = 0; i < L->n_down; i++) {
                if (L->down_t[i] >= L->event_t) {
                    detect = L->down_t[i] - L->event_t;
                    break;
                }
            }
        }
        long j = stable_from(L, (long)L->event_t);
        if (j >= 0) recover = (double)j - L->event_t;
    }
    /* gyro bias estimate: time to settle after the first hand-off, to re-converge after the event, error over
     * the last orbit (RMS while pointing), and the largest error after the event (while pointing) */
    double bias_settle = NAN, bias_reconv = NAN, bias_end = NAN, bias_max_after = NAN, dummy_a, dummy_b;
    if (!isnan(L->t_handoff)) {
        long j = bias_ok_from(L, (long)L->t_handoff);
        if (j >= 0) bias_settle = (double)j - L->t_handoff;
    }
    if (isfinite(L->event_t) && L->event_seen) {
        long j = bias_ok_from(L, (long)L->event_t);
        if (j >= 0) bias_reconv = fmax(0.0, (double)j - L->event_t);
        stats(L, L->bias_err, (long)L->event_t, true, &dummy_a, &dummy_b, &bias_max_after);
    }
    stats(L, L->bias_err, L->n_hist > 5700 ? L->n_hist - 5700 : 0, true, &bias_end, &dummy_a, &dummy_b);
    /* first hand-off vs the next eclipse entry */
    double margin0 = NAN;
    if (L->n_up > 0) margin0 = next_entry(L, L->up_t[0]) - L->up_t[0];
    /* retumbles: re-hand-off after each, its margin to shadow, time to re-acquire, drops before the next */
    double rh_margin_min = NAN, reacq_max = NAN;
    int reacq_fail = 0, rh_drops = 0, rh_none = 0;
    for (int r = 0; r < L->rt_done; r++) {
        double t_next = r + 1 < L->rt_done ? L->rt_t[r + 1] : INFINITY;
        double rh = NAN;
        for (int i = 0; i < L->n_up; i++) {
            if (L->up_t[i] > L->rt_t[r] && L->up_t[i] < t_next) {
                rh = L->up_t[i];
                break;
            }
        }
        if (isnan(rh)) {
            rh_none++;
            continue;
        }
        double m = next_entry(L, rh) - rh;
        rh_margin_min = isnan(rh_margin_min) ? m : fmin(rh_margin_min, m);
        long j = stable_from(L, (long)rh);
        if (j < 0 || (double)j >= t_next) reacq_fail++;
        else reacq_max = isnan(reacq_max) ? (double)j - rh : fmax(reacq_max, (double)j - rh);
        for (int i = 0; i < L->n_down; i++) {
            if (L->down_t[i] > rh && L->down_t[i] < t_next - 1.0) rh_drops++;
        }
    }
    printf("SUMMARY2 n_handoffs=%d n_drops=%d handoff_ecl_margin_s=%.1f arm_t_s=%.1f event_t_s=%.1f mode_at_event=%d "
           "detect_s=%.1f recover_s=%.1f retumbles=%d rehandoff_none=%d rehandoff_ecl_margin_min_s=%.1f "
           "reacquire_max_s=%.1f reacquire_fail=%d drops_after_rehandoff=%d pd_max=%.4f pos_err_max_km=%.3f "
           "pos_err_rms_km=%.3f bias_settle_s=%.1f bias_reconv_s=%.1f bias_err_end_mrad=%.3f bias_err_max_after_mrad=%.3f\n",
           L->n_up, L->n_down, margin0, L->arm_t, isfinite(L->event_t) ? L->event_t : NAN, L->mode_at_event, detect,
           recover, L->rt_done, rh_none, rh_margin_min, reacq_max, reacq_fail, rh_drops, L->pd_max, L->pos_err_max_km,
           L->pos_err_n ? sqrt(L->pos_err_ss / (double)L->pos_err_n) : NAN, bias_settle, bias_reconv, bias_end,
           bias_max_after);
}

/* ---------------- argument parsing ---------------- */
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

typedef struct {
    double orbits, w0, coupling, alt_km, ecc, inc, raan, argp, ma, epoch_offset_days;
    int worst, quiet, gg, nan;
    unsigned long long seed;
    const char* csv;
    bool have_w0_vec, have_q0, have_J;
    double w0_vec[3], q0[4], J6[6];
    double arm_after_point_s, start_before_eclipse_s, rt_before, rt_len, rt_after;
    int rt_mode, rt_count;
} opts_t;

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
static int apply_run_kv(const char* key, const char* val, opts_t* o) {
    if (!strcmp(key, "orbits")) o->orbits = atof(val);
    else if (!strcmp(key, "worst")) o->worst = atoi(val);
    else if (!strcmp(key, "seed")) o->seed = strtoull(val, NULL, 10);
    else if (!strcmp(key, "w0")) o->w0 = atof(val);
    else if (!strcmp(key, "csv")) o->csv = val;
    else if (!strcmp(key, "coupling")) o->coupling = atof(val);
    else if (!strcmp(key, "quiet")) o->quiet = atoi(val);
    else if (!strcmp(key, "point_lim")) g_point_lim = (float)atof(val);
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
    /* controller gain multipliers (mistuned gains; ADCS_GAIN_OVERRIDE build only) */
    else if (!strcmp(key, "kp_scale")) new_pd_kp_used = NEW_PD_KP * (float)atof(val);
    else if (!strcmp(key, "kd_scale")) new_pd_kd_used = NEW_PD_KD * (float)atof(val);
    else if (!strcmp(key, "bdot_scale")) bdot_gain_used = BDOT_GAIN * (float)atof(val);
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
    else if (!is_run_key(key)) {
        fprintf(stderr, "unknown option %s\n", key);
        return -1;
    }
    if (v3 != NULL && parse_vec(val, v3, 3)) return -1;
    return 0;
}

int main(int argc, char** argv) {
    opts_t o = {.orbits = 3.0, .seed = 1ULL, .csv = "plant_sim.csv", .gg = 1, .nan = 1, .alt_km = 7021.0 - 6378.137,
                .ecc = 1e-5, .inc = 60.0, .raan = 137.0, .argp = 349.1886, .ma = 0.0};
    plant_config_t cfg;
    plant_default_config(&cfg);
    /* pass 1: positional + run/orbit/initial keys */
    const char* positional[6] = {"orbits", "worst", "seed", "w0", "csv", "coupling"};
    int npos = 0;
    for (int a = 1; a < argc; a++) {
        char key[64];
        const char* eq = strchr(argv[a], '=');
        const char* val;
        if (eq == NULL) {
            if (npos >= 6) {
                fprintf(stderr, "too many positional arguments\n");
                return 2;
            }
            snprintf(key, sizeof(key), "%s", positional[npos++]);
            val = argv[a];
        } else {
            snprintf(key, sizeof(key), "%.*s", (int)(eq - argv[a]), argv[a]);
            val = eq + 1;
        }
        if (apply_run_kv(key, val, &o)) {
            fprintf(stderr, "bad value for %s\n", key);
            return 2;
        }
    }
    /* error model for worst, then pass 2: error-model / fault overrides */
    cfg.worst_case = o.worst;
    plant_error_model(o.worst, &cfg.err);
    for (int a = 1; a < argc; a++) {
        const char* eq = strchr(argv[a], '=');
        if (eq == NULL) continue;
        char key[64];
        snprintf(key, sizeof(key), "%.*s", (int)(eq - argv[a]), argv[a]);
        if (apply_truth_kv(key, eq + 1, &cfg)) {
            fprintf(stderr, "bad value for %s\n", key);
            return 2;
        }
    }

    /* orbit as SGP4 mean elements (near-circular, so osculating ~ mean to start) */
    double a_km = 6378.137 + o.alt_km;
    cfg.tle_mean[0] = (float)(sqrt(MU_KM / (a_km * a_km * a_km)) * 86400.0 / (2.0 * M_PI));
    cfg.tle_mean[1] = (float)o.ecc;
    cfg.tle_mean[2] = (float)(o.inc * DEG);
    cfg.tle_mean[3] = (float)(o.raan * DEG);
    cfg.tle_mean[4] = (float)(o.argp * DEG);
    cfg.tle_mean[5] = (float)(o.ma * DEG);
    cfg.bstar = 0.0f;
    /* 2027-01-01 00:00 UTC + offset: after launch (PVDXos utc_set() rejects times before 2026-01-01) and inside the
     * WMM2025 validity (2025-2030) */
    cfg.tle_epoch_jd = 2461406.5 + o.epoch_offset_days;
    cfg.start_jd = cfg.tle_epoch_jd;
    double q0[4] = {0.7071, 0.0, 0.7071, 0.0};
    if (o.have_q0) memcpy(q0, o.q0, sizeof(q0));
    memcpy(cfg.q0_body_to_eci, q0, sizeof(q0));
    for (int i = 0; i < 3; i++) {
        cfg.w0_body_rad_s[i] = o.have_w0_vec ? o.w0_vec[i] * DEG : o.w0 * DEG * (i == 1 ? -1.0 : 1.0) / sqrt(3.0);
    }
    cfg.seed = o.seed;
    cfg.gravity_gradient = o.gg != 0;
    cfg.nan_dropouts = o.nan != 0;
    if (o.have_J) {
        const double* j = o.J6;
        double J[3][3] = {{j[0], j[3], j[4]}, {j[3], j[1], j[5]}, {j[4], j[5], j[2]}};
        memcpy(cfg.J, J, sizeof(J));
    }
    /* coupling: mostly along the coil axis, with some cross-talk (geometry-dependent) */
    const double shape[3][3] = {{1.0, 0.3, -0.2}, {0.2, 1.0, 0.3}, {-0.3, 0.2, 1.0}};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) cfg.mag_coil_coupling[i][j] = o.coupling * 1e-6 * shape[i][j];

    /* a photodiode mask / timing fault without a start time applies from t = 0 */
    plant_faults_t* F = &cfg.faults;
    if (F->pd_dead_mask && isinf(F->pd_dead_t0)) F->pd_dead_t0 = 0.0;
    if (F->pd_stuck_mask && isinf(F->pd_stuck_t0)) F->pd_stuck_t0 = 0.0;
    if (F->pd_rail_mask && isinf(F->pd_rail_t0)) F->pd_rail_t0 = 0.0;
    bool dt_any = F->dt_jitter > 0.0 || F->dt_miss_p > 0.0 || F->dt_bad_p > 0.0 || fabs(F->dt_scale - 1.0) > 1e-12;
    if (dt_any && isinf(F->dt_fault_t0)) F->dt_fault_t0 = 0.0;

    const double t_orbit = 2.0 * M_PI * sqrt(a_km * a_km * a_km / MU_KM);
    /* start X s before an eclipse entry */
    if (o.start_before_eclipse_s > 0.0) {
        double te[64];
        int n = plant_eclipse_entries(&cfg, 3.0 * t_orbit + o.start_before_eclipse_s, te, 64);
        int i = 0;
        while (i < n && te[i] < o.start_before_eclipse_s) i++;
        if (i == n) {
            fprintf(stderr, "no eclipse found (full-sun orbit?), starting at the TLE epoch\n");
        } else {
            cfg.start_jd += (te[i] - o.start_before_eclipse_s) / 86400.0;
        }
    }
    static logger_t L; /* large (holds a plant_config_t copy) */
    memset(&L, 0, sizeof(L));
    L.quiet = o.quiet != 0;
    L.t_orbit = t_orbit;
    L.n_ticks = (long)(o.orbits * t_orbit / PLANT_DT);
    L.orbit_idx = 1;
    L.t_handoff = NAN;
    L.t_spinup = NAN;
    size_t nh = (size_t)(L.n_ticks / 10 + 2);
    L.nadir = malloc(nh * sizeof(float));
    L.est = malloc(nh * sizeof(float));
    L.bias_err = malloc(nh * sizeof(float));
    L.rate = malloc(nh * sizeof(float));
    L.pointing = malloc(nh);
    L.sunlit = malloc(nh);
    /* truth eclipse entries over the run (+ an orbit, for margins near the end) */
    double t_run = o.orbits * t_orbit;
    L.ecl = malloc(sizeof(double) * 512);
    L.n_ecl = plant_eclipse_entries(&cfg, t_run + t_orbit, L.ecl, 512);
    L.plant = NULL; /* set below */
    L.event_t = INFINITY;
    L.arm_t = NAN;
    L.mode_at_event = -1;
    L.pd_max = 0.0;
    L.rt_mode = o.rt_mode;
    L.rt_before = o.rt_before;
    L.rt_len = o.rt_len > 0.0 ? o.rt_len : 20.0;
    L.rt_after = o.rt_after > 0.0 ? o.rt_after : t_orbit;
    L.rt_count = o.rt_count > 0 ? o.rt_count : 1;
    if (o.rt_mode == 2) cfg.kick_on = false; /* the retumble owns the kick */
    /* faults relative to pointing: hold them back (all off) until armed */
    L.arm_after = o.arm_after_point_s;
    if (L.arm_after > 0.0) {
        L.deferred = cfg;
        plant_config_t off;
        plant_default_config(&off);
        cfg.faults = off.faults;
        cfg.kick_on = false;
    } else {
        L.event_t = earliest_fault(&cfg);
    }
    if (strcmp(o.csv, "none") != 0) {
        L.csv = fopen(o.csv, "w");
        if (L.csv) {
            fprintf(L.csv, "t_s,pointing,filter_resets,nadir_err_deg,est_err_deg,w_degps,pos_err_km,sunlit,I_x,I_y,I_z,wx_degps,wy_degps,wz_degps\n");
        }
    }
    if (!L.quiet) {
        printf("orbit | pointing%% | nadir err mean/max (deg, while pointing) | est err (deg) | |w| (deg/s) | "
               "pos err (km) | resets\n");
    }

    /* The closed loop: plant -> body() -> plant, every 0.1 s.
     * For PIL, replace plant_fsw_step_host with a function that talks to the target. */
    body_reset();
    static plant_t plant;
    L.plant = &plant;
#ifdef PLANT_FSW_TASK
    long done = plant_run(&plant, &cfg, L.n_ticks, fsw_task_step, &plant, log_tick, &L);
#else
    long done = plant_run(&plant, &cfg, L.n_ticks, plant_fsw_step_host, NULL, log_tick, &L);
#endif
    if (L.csv) fclose(L.csv);
    if (done < 0) {
        fprintf(stderr, "plant_init failed (bad TLE?)\n");
        return 1;
    }
    if (!L.quiet) {
        printf("uplinks: %ld, last TLE fit residual %.3f m, pointing %.1f%% of the run, csv: %s\n", L.uplinks,
               plant.tle_fit_resid_m, 100.0 * (double)L.pointing_ticks / (double)L.n_ticks, o.csv);
        body_sensor_rejects_t rj;
        body_get_sensor_rejects(&rj);
        char pd_list[NUM_DIODES * 11 + 1];
        pd_rejects_list(&rj, pd_list, sizeof(pd_list));
        printf("sensor rejects: gyro stuck %u, gyro spike %u, mag stuck %u, mag |B| %u, mag NaN %u, photodiode %lu "
               "(per diode %s), innovation gated %u, TLE accepted %u / rejected %u, mag vs gyro %u, B-dot spin-up %u\n",
               rj.gyro_stuck, rj.gyro_spike, rj.mag_stuck, rj.mag_norm, rj.mag_nan, pd_rejects_total(&rj), pd_list,
               rj.innovation_gated, rj.tle_accepted, rj.tle_rejected, rj.mag_gyro_mismatch, rj.bdot_spinup);
    }
    print_summary(&L, &plant, t_orbit); /* settled = one orbit after the hand-off */
    print_event_summary(&L);
#ifdef PLANT_FSW_TASK
    fsw_task_print_summary(stdout);
#endif
    free(L.nadir);
    free(L.est);
    free(L.bias_err);
    free(L.rate);
    free(L.pointing);
    free(L.sunlit);
    free(L.ecl);
    return done == L.n_ticks ? 0 : 1;
}
