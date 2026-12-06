/* The real PVDXos ADCS task (src/tasks/adcs/adcs_task.c), compiled for the host. Included here so a simulated reboot
 * can clear its RAM state the way a real one does. PVDXOS_ADCS_TASK_C is the path to adcs_task.c (set by CMake).
 * KEEP IN SYNC: host_adcs_task_reboot() must reset every file-scope static in adcs_task.c to its initial value
 * (checked against branch adcs-integration, 2026-12-06). Function-scope statics (adcs_update_state_inputs' sent_*)
 * can't be reset from here; they only affect state-machine inputs, which the harness doesn't model. */
#include PVDXOS_ADCS_TASK_C

void host_adcs_task_reboot(void) {
    adcs_mode = ADCS_MODE_DO_POINT;
    sensor_fault = false;
    in_sunlight = false;
    sunlight_disagree_steps = 0;
    last_utc_save_time = 0;
    last_utc_save_attempt = 0;
    time_from_ground = false;
    ground_time_saved = false;
    memset(&pending_tle, 0, sizeof(pending_tle));
    tle_pending = false;
    memset(&telemetry_snapshot, 0, sizeof(telemetry_snapshot));
    config_save_pending = false;
    config_save_attempt_ticks = 0;
    override_kind = UPLINK_ADCS_OVERRIDE_CANCEL;
    override_start_ticks = 0;
    override_length_ticks = 0;
}

bool host_adcs_time_from_ground(void) { return time_from_ground; }
bool host_adcs_tle_pending(void) { return tle_pending; }
bool host_adcs_detumble_mode(void) { return adcs_mode == ADCS_MODE_DETUMBLE_ONLY; }
float host_adcs_full_duty_current(int axis) { return MTQ_FULL_DUTY_CURRENT_A[axis]; }
int host_adcs_override_kind(void) { return override_kind; }
