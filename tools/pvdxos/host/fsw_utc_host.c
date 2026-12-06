/* The real PVDXos clock (src/misc/utc/utc.c), compiled for the host. Included here so a simulated reboot can clear its
 * RAM state the way a real one does. PVDXOS_UTC_C is the path to utc.c (set by CMake). */
#include PVDXOS_UTC_C

void host_utc_reboot(void) {
    utc_valid = false;
    utc_at_rtc_zero = 0;
}
