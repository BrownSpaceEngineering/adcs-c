/* Host harness that runs the REAL PVDXos ADCS task code (adcs_task.c, utc.c, uplink_parse.c from a PVDXosV2 checkout)
 * against plant.c, instead of calling body() directly. Built into adcs-plant-sim-fsw (CMake option PVDXOS_DIR). */
#ifndef FSW_TASK_HOST_H
#define FSW_TASK_HOST_H
#include <stdio.h>

#include "include/plant.h"

/* plant_fsw_step_fn for plant_run(); ctx is the plant_t* (the harness reads truth time and fault windows from it) */
int fsw_task_step(const plant_body_inputs_t* in, float* currents, void* ctx);
/* One "SUMMARY4 ..." line with flight-software counters (parsed by run_mc.py like the other SUMMARY lines) */
void fsw_task_print_summary(FILE* out);

#endif
