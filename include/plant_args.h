/* Plant set-up from key=value arguments (NOT flight code): the one place that turns a Monte Carlo run's settings
 * (tools/mc/run_mc.py) into a plant_config_t. Used by tools/plant_sim.c (host sims) and by the PVDXos PLANT_SIM board
 * build (adcs_mock.c), so run i gives the same plant on the laptop and on the board. Keys: see tools/plant_sim.c. */
#ifndef PLANT_ARGS_H
#define PLANT_ARGS_H
#include <stdbool.h>
#include "include/plant.h"

typedef struct {
    double orbits, w0, coupling, alt_km, ecc, inc, raan, argp, ma, epoch_offset_days;
    int worst, quiet, gg, nan;
    unsigned long long seed;
    const char* csv;
    bool have_w0_vec, have_q0, have_J;
    double w0_vec[3], q0[4], J6[6];
    double arm_after_point_s, start_before_eclipse_s, rt_before, rt_len, rt_after;
    int rt_mode, rt_count;
    double point_lim; /* deg, the pointing requirement for the availability scores */
} plant_run_opts_t;

/* Fills cfg (from plant_default_config()) and o from argv[0..argc) ("key=value", or up to 6 positional values:
 * orbits worst seed w0 csv coupling). Returns 0, or -1 with *bad_key (if not NULL) pointing at the bad argument.
 * Eclipse-timed starts, retumbles and fault arming (start_before_eclipse_s, retumble_*, arm_after_point_s) are only
 * stored in o: the caller applies them. Gain keys (kp_scale, kd_scale, bdot_scale) need ADCS_GAIN_OVERRIDE. */
int plant_args_parse(int argc, const char* const* argv, plant_config_t* cfg, plant_run_opts_t* o, const char** bad_key);

/* Orbit period (s) of the run's initial orbit */
double plant_args_orbit_period_s(const plant_run_opts_t* o);

/* Splits a space-separated string in place into argv (at most max entries); returns the count */
int plant_args_split(char* s, const char** argv, int max);

#endif
