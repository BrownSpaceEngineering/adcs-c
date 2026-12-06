/*
 * Host harness: runs the REAL PVDXos ADCS task (adcs_task.c), clock (utc.c) and uplink parser (uplink_parse.c) from a
 * PVDXosV2 checkout against plant.c, so the Monte Carlo tests the flight software path, not just body():
 *   - every step follows adcs_main.c's flight loop (not its PLANT_SIM branch): drain the command queue
 *     (exec_command_adcs), read the sensors through the real adcs_read_* functions, adcs_compute_currents(),
 *     adcs_drive_magnetorquers(), adcs_publish_telemetry(), adcs_update_state_inputs(), adcs_save_state()
 *   - time comes from the real utc.c on top of a stand-in RTC (whole seconds since boot, like the real one), so body()
 *     sees exactly the time flight would: integer seconds, and time_valid only after the ground has set the clock
 *   - the ground: on each plant uplink (a contact) the UHF task's timestamp command (ADCS_SET_UTC, true time) and a
 *     real uplink packet with ADCS_UPDATE_PARAMS, parsed by the real uplink_packet_parse(), handed to ADCS the way
 *     uplink_commands.c does (the TLE stays in a reference-counted buffer). Ground detumble-only / do-point commands
 *     go through a real SET_ADCS_OP_MODE uplink packet the same way.
 *   - a reboot clears RAM (adcs_task.c / utc.c statics, body_reset(), the RTC count) but keeps "MRAM" (saved UTC and
 *     TLE), then runs adcs_restore_state() like adcs_main.c does at boot
 * Stand-ins (no hardware): sensor drivers return the plant's readings in driver units (uT, deg/s, 12-bit ADC codes),
 * the magnetorquer driver stores the duty (clamped to +-1 like mtq_set()), and the plant gets duty * full-duty current
 * (coil temperature = reference, so no resistance correction). Not modelled: low-power idle, MRAM refusing writes,
 * the task manager / state machine, the coils' 10 ms settle (the magnetometer is read with the coils off, as in
 * flight, so the plant's coil->magnetometer coupling is set to 0), and sensor-map uplinks (no wire format exists:
 * those plant events call body_set_sensor_maps() directly).
 */
#include "fsw_task_host.h"

#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#include "checks/device_checks.h"
#include "drivers/gyro/gyro_driver.h"
#include "drivers/magnetometer/magnetometer_driver.h"
#include "drivers/magnetorquer/magnetorquer_driver.h"
#include "drivers/photodiode/photodiode_driver.h"
#include "drivers/rtc/rtc_driver.h"
#include "globals.h"
#include "include/body.h"
#include "include/sensor_frames.h"
#include "tasks/adcs/adcs_persist.h"
#include "tasks/adcs/adcs_task.h"
#include "tasks/cfdp/uplink_commands.h"
#include "tasks/cfdp/uplink_parse.h"
#include "tasks/task_manager/state_machine.h"
#include "telemetry/telemetry.h"
#include "utc.h"

/* from fsw_adcs_task_host.c / fsw_utc_host.c */
void host_adcs_task_reboot(void);
bool host_adcs_time_from_ground(void);
int host_adcs_override_kind(void);
bool host_adcs_tle_pending(void);
float host_adcs_full_duty_current(int axis);
void host_utc_reboot(void);

#define JD_UNIX_EPOCH 2440587.5
#define RAD2DEG_F (180.0f / 3.14159265358979f)

/* ---------------- hardware the stand-in drivers read / write ---------------- */
static struct {
    float mag_T[3];               /* sensor axes */
    float gyro_rad_s[3];          /* sensor axes */
    float pd_V[NUM_DIODES];
    float duty[3];                /* last mtq_set_all() */
    double boot_t;                /* plant time of the last boot (the RTC counts from here) */
    double rtc_offset_s;          /* clock fault: added to the RTC count */
    bool rtc_ok;
    double t;                     /* plant time now */
} hw;

static struct {
    bool booted;
    long reboots, ground_time_cmds, tle_uplinks, tle_offer_fail, mode_cmds, utc_saves, utc_save_fail, tle_saves;
    long cfg_uplinks, cfg_rejected, cfg_saves, cfg_restores, override_cmds;
    long uplink_refs;             /* uplink buffer references held: must come back to 0 */
    long cmd_errors;
    bool last_detumble;
    float last_mag[3];
} st;

/* "MRAM": survives reboots */
static struct {
    bool has_utc, has_tle, has_config;
    uint32_t utc;
    adcs_tle_t tle;
    adcs_config_t config; /* ground-set sensor maps and coils (SET_ADCS_CONFIG) */
} mram;

/* ADCS command queue (what xQueueReceive drains in adcs_main.c) */
#define QLEN 32
static command_t queue[QLEN];
static int q_n;

static void q_push(const command_t* c) {
    if (q_n < QLEN) queue[q_n++] = *c;
}

/* ---------------- logging / RTOS ---------------- */
static int log_level = 0;
void host_log(int level, const char* fmt, ...) {
    if (level > log_level) return;
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
}
void host_fatal(const char* file, int line, const char* fmt, ...) {
    /* In flight fatal() reboots the satellite. In the Monte Carlo it is always a bug worth stopping for. */
    fprintf(stderr, "FSW FATAL %s:%d at t=%.1f s: ", file, line, hw.t);
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    exit(3);
}
UBaseType_t uxTaskGetStackHighWaterMark(TaskHandle_t task) {
    (void)task;
    return 0;
}
TickType_t xTaskGetTickCount(void) { return (TickType_t)(hw.t * 1000.0); }
void os_delay_ms(uint32_t ms) { (void)ms; }

static pvdx_task_t adcs_task_obj = {.name = "adcs", .enabled = true};
pvdx_task_t* const p_adcs_task = &adcs_task_obj;

status_t enqueue_command(command_t* p_cmd) {
    (void)p_cmd; /* only adcs_update_state_inputs() -> task manager: not modelled */
    return SUCCESS;
}
command_t get_state_input_update_command(input_update_data_t* const p_update) {
    (void)p_update;
    return (command_t){0};
}

/* ---------------- devices ---------------- */
bool check_device(device_id_t device_id) {
    (void)device_id;
    return true;
}
bool device_report_failure(device_id_t device_id) {
    (void)device_id;
    return false;
}

status_t mag_modify_interrupts(uint8_t cmm_value, uint8_t poll_value) {
    (void)cmm_value;
    (void)poll_value;
    return SUCCESS;
}
status_t magnetometer_read(mag_raw_reading_t* const raw, mag_data_t* const out) {
    if (!isfinite(hw.mag_T[0]) || !isfinite(hw.mag_T[1]) || !isfinite(hw.mag_T[2])) return ERROR_READ_FAILED;
    out->x = hw.mag_T[0] * 1e6f;
    out->y = hw.mag_T[1] * 1e6f;
    out->z = hw.mag_T[2] * 1e6f;
    if (raw != NULL) { /* RM3100 at cycle count 200: ~75 LSB/uT */
        raw->x = (int32_t)lroundf(out->x * 75.0f);
        raw->y = (int32_t)lroundf(out->y * 75.0f);
        raw->z = (int32_t)lroundf(out->z * 75.0f);
    }
    return SUCCESS;
}
status_t gyro_read(SCH1_result_t* const result) {
    memset(result, 0, sizeof(*result));
    for (int i = 0; i < 3; i++) {
        if (!isfinite(hw.gyro_rad_s[i])) return ERROR_READ_FAILED;
        result->Rate1[i] = hw.gyro_rad_s[i] * RAD2DEG_F;
    }
    return SUCCESS;
}
status_t phd_read_all(uint16_t codes[PHD_COUNT]) {
    for (int k = 0; k < PHD_COUNT; k++) {
        float v = k < NUM_DIODES ? hw.pd_V[k] : 0.0f;
        long c = isfinite(v) ? lroundf(v / PHD_VREF_V * PHD_ADC_FS) : 0; /* a dropout reads as dark */
        codes[k] = (uint16_t)(c < 0 ? 0 : (c > 4095 ? 4095 : c));
    }
    return SUCCESS;
}
void mtq_set_all(float x, float y, float z) {
    float d[3] = {x, y, z};
    for (int i = 0; i < 3; i++) hw.duty[i] = d[i] > 1.0f ? 1.0f : (d[i] < -1.0f ? -1.0f : d[i]); /* like mtq_set() */
}
void mtq_stop_all(void) { memset(hw.duty, 0, sizeof(hw.duty)); }
float mtq_get_duty(mtq_axis_t axis) { return (int)axis >= 0 && (int)axis < 3 ? hw.duty[axis] : 0.0f; }
bool fuel_gauge_get_temperature(float* const p_temp_c) {
    (void)p_temp_c;
    return false; /* no temperature: adcs_drive_magnetorquers() uses the reference temperature */
}

status_t get_rtc_values(rtc_data_t* data) {
    if (!hw.rtc_ok) return ERROR_READ_FAILED;
    double s = floor(hw.t - hw.boot_t + hw.rtc_offset_s);
    data->seconds_count = (uint32_t)(int64_t)s; /* a negative clock fault wraps, as uint32 arithmetic in utc.c does */
    data->rtc_count = 0;
    data->milliseconds_count = (uint64_t)((hw.t - hw.boot_t) * 1000.0);
    return SUCCESS;
}

/* telemetry: nothing is downlinked here */
void telemetry_update_gyro_data(const SCH1_result_t* g) { (void)g; }
void telemetry_update_magnetometer_readings(const mag_raw_reading_t* r, const mag_data_t* g) {
    (void)r;
    (void)g;
}
void telemetry_update_photodiode_data(const uint16_t d[PHD_COUNT]) { (void)d; }
void telemetry_update_magnetorquer_data(const mag_torque_input_t* m) { (void)m; }
void telemetry_update_adcs_data(const tel_adcs_data_t* a) { (void)a; }

/* MRAM */
void adcs_persist_save_tle(const adcs_tle_t* const tle) {
    mram.tle = *tle;
    mram.has_tle = true;
    st.tle_saves++;
}
bool adcs_persist_load_tle(adcs_tle_t* const tle) {
    if (!mram.has_tle) return false;
    *tle = mram.tle;
    return true;
}
bool adcs_persist_save_utc(const uint32_t unix_time) {
    mram.utc = unix_time;
    mram.has_utc = true;
    st.utc_saves++;
    return true;
}
bool adcs_persist_load_utc(uint32_t* const unix_time) {
    if (!mram.has_utc) return false;
    *unix_time = mram.utc;
    return true;
}
bool adcs_persist_save_config(const adcs_config_t* const config) {
    mram.config = *config;
    mram.has_config = true;
    st.cfg_saves++;
    return true;
}
bool adcs_persist_load_config(adcs_config_t* const config) {
    if (!mram.has_config) return false;
    *config = mram.config;
    st.cfg_restores++;
    return true;
}

/* uplink buffers: the CFDP buffer an uplinked command's data lives in (reference-counted) */
void uplink_cmd_release(const uplink_cmd_t* uplink_cmd) {
    if (uplink_cmd != NULL && uplink_cmd->header != NULL && uplink_cmd->header->ref_count > 0) {
        uplink_cmd->header->ref_count--;
        st.uplink_refs--;
    }
}

/* ---------------- the ground ---------------- */
#define NBUF 8
static uint8_t up_data[NBUF][128];
static cfdp_buff_header_t up_hdr[NBUF];
static int up_next;

static size_t put_u16(uint8_t* p, uint16_t v) {
    p[0] = (uint8_t)(v >> 8);
    p[1] = (uint8_t)v;
    return 2;
}
static size_t put_u32(uint8_t* p, uint32_t v) {
    for (int i = 0; i < 4; i++) p[i] = (uint8_t)(v >> (24 - 8 * i));
    return 4;
}
static size_t put_f32(uint8_t* p, float f) {
    uint32_t b;
    memcpy(&b, &f, 4);
    return put_u32(p, b);
}
static size_t put_f64(uint8_t* p, double d) {
    uint64_t b;
    memcpy(&b, &d, 8);
    put_u32(p, (uint32_t)(b >> 32));
    put_u32(p + 4, (uint32_t)b);
    return 8;
}

/* One uplink packet with a single command, parsed by the real uplink_packet_parse(). Returns the parsed command (its
 * data points into a held buffer) or NULL if the parser rejected the packet. */
static const uplink_parsed_cmd_t* uplink_one(uint16_t type, const uint8_t* data, uint32_t size, cfdp_buff_header_t** hdr) {
    static uplink_packet_t packet;
    int k = up_next++ % NBUF;
    uint8_t* b = up_data[k];
    size_t n = 0;
    memcpy(b, UPLINK_CALLSIGN, UPLINK_CALLSIGN_LENGTH);
    n += UPLINK_CALLSIGN_LENGTH;
    n += put_u32(b + n, 2 + 4 + size); /* message size: everything after the preamble */
    n += put_u16(b + n, 1);
    n += put_u32(b + n, (uint32_t)((hw.t > 0 ? hw.t : 0)));
    n += put_u16(b + n, type);
    n += put_u32(b + n, size);
    memcpy(b + n, data, size);
    n += size;
    up_hdr[k] = (cfdp_buff_header_t){.ref_count = 1, .buff = b};
    if (uplink_packet_parse(&packet, b, n)) return NULL;
    *hdr = &up_hdr[k];
    return &packet.cmds[0];
}

static uint32_t true_unix_time(const plant_t* p) {
    return (uint32_t)floor((p->cfg.start_jd + p->t / 86400.0 - JD_UNIX_EPOCH) * 86400.0);
}

/* Sends one command in a real uplink packet and hands it to ADCS as uplink_commands_dispatch() does: CMD_DATA_UPLINK,
 * the command holding a reference to the uplink buffer. false (counted as a command error) if the parser rejects it. */
static bool uplink_to_adcs(uint16_t type, const uint8_t* data, size_t n, operation_t op) {
    cfdp_buff_header_t* hdr = NULL;
    const uplink_parsed_cmd_t* c = uplink_one(type, data, (uint32_t)n, &hdr);
    if (c == NULL) {
        st.cmd_errors++;
        return false;
    }
    command_t cmd = {.target = p_adcs_task,
                     .data = {.uplink_cmd = (uplink_cmd_t){.header = hdr, .buff_offset = (size_t)(c->data - (const uint8_t*)hdr->buff)}},
                     .data_type = CMD_DATA_UPLINK,
                     .operation = op,
                     .result = SUCCESS};
    hdr->ref_count++;
    st.uplink_refs++;
    hdr->ref_count--; /* the dispatcher's own reference is dropped after dispatch */
    q_push(&cmd);
    return true;
}

/* A contact: the UHF task's per-packet ground time, then an uplinked TLE (ADCS_UPDATE_PARAMS) */
static void ground_contact(const plant_t* p, const plant_body_inputs_t* in) {
    command_t t = get_adcs_set_utc_command(true_unix_time(p)); /* uhf_radio_task.c: every ground packet */
    q_push(&t);
    st.ground_time_cmds++;

    uint8_t d[UPLINK_ADCS_PARAMETERS_SIZE];
    size_t n = 0;
    const float DEG = 180.0f / 3.14159265358979f;
    n += put_f64(d + n, in->no_metadata ? NAN : in->tle_epoch_jd); /* a "no metadata" fault: unusable epoch */
    n += put_f32(d + n, in->posn_update[2] * DEG);                 /* inclination */
    n += put_f32(d + n, in->posn_update[3] * DEG);                 /* RAAN */
    n += put_f32(d + n, in->posn_update[1]);                       /* eccentricity */
    n += put_f32(d + n, in->posn_update[4] * DEG);                 /* argument of perigee */
    n += put_f32(d + n, in->posn_update[5] * DEG);                 /* mean anomaly */
    n += put_f32(d + n, in->posn_update[0]);                       /* mean motion, rev/day */
    n += put_f32(d + n, in->bstar);
    if (uplink_to_adcs(ADCS_UPDATE_PARAMS, d, n, OPERATION_ADCS_UPDATE_PARAMS)) st.tle_uplinks++;
}

/* A sensor-map / coil-config change (SET_ADCS_CONFIG): wrong or as-built maps, and / or a coil configuration */
static void ground_config(const plant_body_inputs_t* in) {
    uint8_t d[UPLINK_ADCS_CONFIG_SIZE] = {0};
    if (in->map_event == 1) {
        memcpy(d + 1, in->map_mag, 3);
        memcpy(d + 4, in->map_gyro, 3);
    } else if (in->map_event == 2) {
        sensor_map_to_codes(&MAG_SENSOR_TO_BODY, (int8_t*)(d + 1));
        sensor_map_to_codes(&GYRO_SENSOR_TO_BODY, (int8_t*)(d + 4));
    }
    d[0] = (uint8_t)((in->map_event ? UPLINK_ADCS_CONFIG_MAG_MAP | UPLINK_ADCS_CONFIG_GYRO_MAP : 0u) |
                     (in->coil_event ? UPLINK_ADCS_CONFIG_COIL : 0u));
    d[7] = (uint8_t)in->coil_cfg;
    if (uplink_to_adcs(SET_ADCS_CONFIG, d, sizeof(d), OPERATION_ADCS_SET_CONFIG)) st.cfg_uplinks++;
}

/* A timed override (ADCS_OVERRIDE) */
static void ground_override(const plant_body_inputs_t* in) {
    uint8_t d[UPLINK_ADCS_OVERRIDE_SIZE];
    d[0] = (uint8_t)in->override_kind;
    put_u16(d + 1, (uint16_t)in->override_min);
    if (uplink_to_adcs(ADCS_OVERRIDE, d, sizeof(d), OPERATION_ADCS_OVERRIDE)) st.override_cmds++;
}

static void ground_mode(bool detumble_only) {
    uint8_t d[2];
    put_u16(d, detumble_only ? TEL_ADCS_OPMODE_DETUMBLE_ONLY : TEL_ADCS_OPMODE_POINT);
    cfdp_buff_header_t* hdr = NULL;
    const uplink_parsed_cmd_t* c = uplink_one(SET_ADCS_OP_MODE, d, 2, &hdr);
    if (c == NULL) {
        st.cmd_errors++;
        return;
    }
    /* as uplink_commands_dispatch(): by value, no buffer reference */
    command_t cmd = c->args.adcs_op_mode == TEL_ADCS_OPMODE_DETUMBLE_ONLY ? get_adcs_detumble_only_command()
                                                                       : get_adcs_do_point_command();
    q_push(&cmd);
    st.mode_cmds++;
}

/* ---------------- boot / step ---------------- */
static void boot(const plant_t* p) {
    host_adcs_task_reboot();
    host_utc_reboot();
    q_n = 0;
    hw.boot_t = p->t;
    memset(hw.duty, 0, sizeof(hw.duty));
    body_reset(); /* adcs_main.c: power-on filter / mode state, then whatever orbit and time survived */
    adcs_restore_state();
    adcs_read_magnetometer(st.last_mag); /* seed last_mag so the first step sees no field change */
}

int fsw_task_step(const plant_body_inputs_t* in, float* currents, void* ctx) {
    plant_t* p = (plant_t*)ctx;
    const plant_faults_t* F = &p->cfg.faults;
    hw.t = p->t;
    memcpy(hw.mag_T, in->magnetometer, sizeof(hw.mag_T));
    memcpy(hw.gyro_rad_s, in->gyro, sizeof(hw.gyro_rad_s));
    memcpy(hw.pd_V, in->photodiodes, sizeof(hw.pd_V));
    /* clock faults act on the RTC: a jump offsets its count, "time invalid" (or a NaN jump) makes it unreadable */
    bool jump = p->t >= F->clock_jump_t0 && p->t < F->clock_jump_t1;
    hw.rtc_offset_s = jump && isfinite(F->clock_jump_days) ? F->clock_jump_days * 86400.0 : 0.0;
    hw.rtc_ok = !in->time_valid ? false : !(jump && !isfinite(F->clock_jump_days));

    if (!st.booted) {
        st.booted = true;
        memset(p->cfg.mag_coil_coupling, 0, sizeof(p->cfg.mag_coil_coupling)); /* read with the coils off (flight) */
        st.last_detumble = false;
        boot(p);
    } else if (in->reboot) {
        st.reboots++;
        boot(p);
    }

    /* the ground */
    if (in->has_posn_update) ground_contact(p, in);
    if (in->detumble_only != st.last_detumble) {
        ground_mode(in->detumble_only);
        st.last_detumble = in->detumble_only;
    }
    if (in->map_event != 0 || in->coil_event != 0) ground_config(in);
    if (in->override_kind != 0) ground_override(in);

    /* adcs_main.c flight loop */
    for (int i = 0; i < q_n; i++) {
        command_t cmd = queue[i];
        exec_command_adcs(&cmd);
        if (cmd.operation == OPERATION_ADCS_UPDATE_PARAMS && cmd.result != SUCCESS) st.tle_offer_fail++;
        else if (cmd.operation == OPERATION_ADCS_SET_CONFIG && cmd.result != SUCCESS) st.cfg_rejected++;
        else if (cmd.result != SUCCESS && cmd.result != PROCESSING) st.cmd_errors++;
    }
    q_n = 0;

    float mag[3], gyro[3], pd[NUM_DIODES], cur[3];
    mtq_stop_all();
    adcs_read_sensors(mag, gyro, pd);
    adcs_compute_currents(st.last_mag, mag, gyro, pd, in->dt, cur);
    adcs_drive_magnetorquers(cur);
    adcs_publish_telemetry();
    adcs_update_state_inputs();
    adcs_save_state();
    memcpy(st.last_mag, mag, sizeof(mag));

    for (int i = 0; i < 3; i++) currents[i] = hw.duty[i] * host_adcs_full_duty_current(i);
    return 0;
}

void fsw_task_print_summary(FILE* out) {
    fprintf(out,
            "SUMMARY4 fsw=1 fsw_reboots=%ld fsw_ground_time_cmds=%ld fsw_tle_uplinks=%ld fsw_tle_offer_fail=%ld "
            "fsw_mode_cmds=%ld fsw_cmd_errors=%ld fsw_utc_saves=%ld fsw_tle_saves=%ld fsw_uplink_refs_left=%ld "
            "fsw_time_from_ground_end=%d fsw_tle_pending_end=%d fsw_cfg_uplinks=%ld fsw_cfg_rejected=%ld fsw_cfg_saves=%ld "
            "fsw_cfg_restores=%ld fsw_override_cmds=%ld fsw_override_end=%d\n",
            st.reboots, st.ground_time_cmds, st.tle_uplinks, st.tle_offer_fail, st.mode_cmds, st.cmd_errors, st.utc_saves,
            st.tle_saves, st.uplink_refs, host_adcs_time_from_ground(), host_adcs_tle_pending(), st.cfg_uplinks,
            st.cfg_rejected, st.cfg_saves, st.cfg_restores, st.override_cmds, host_adcs_override_kind());
}
