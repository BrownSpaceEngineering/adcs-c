#include "include/moments2currents.h"
#include "arm_math.h"
#include <stddef.h>
#include <math.h>

/**
 * \fn moment2current3axis
 * \brief Converts desired moment into currents for 3 orthogonal magnetorquers. X and Y are solid rods, and Z is air-core
 *
 * Inputs:
 *  \param[in] m       : 3-element array, magnetic moment [mx, my, mz] [A·m2]
 *  \param[in] Imax    : OPTIONAL 3-element array of current limits [A]: Imax == NULL, use hardware defaults; Imax[i] < 0, no limit on that axis
 *  \param[out] I_out   : 3-element output array for coil currents [Ix, Iy, Iz] [A]
 */
/* Linear torquer gains k = m / I [A·m2 per A] (bench-measured by the hardware team)
 *   solid core: 2.6, air core: 1.02
 */
static const float32_t k[3] = {2.6f, 2.6f, 1.02f};   // X,Y Solid, Z Air
static const float32_t Imax_default[3] = {0.156f, 0.156f, 0.104f};   // A, bench-measured by the hardware team

/**
 * \fn moment_scale_to_limits
 * \brief Scales the whole dipole by one factor so no axis needs more than its current limit (|m_i| <= k_i Imax_i).
 *
 * Unlike clamping each axis on its own, this keeps the dipole direction (and so the torque direction, m x B);
 * the dipole is only made weaker. A dipole already within the limits is unchanged. Same Imax convention as
 * moment2current3axis: NULL = hardware defaults, Imax[i] < 0 = no limit on that axis.
 *
 *  \param[in,out] m    : 3-element magnetic moment [A·m2]
 *  \param[in] Imax     : OPTIONAL 3-element array of current limits [A]
 */
void moment_scale_to_limits(float32_t *m, const float32_t *Imax) {
    const float32_t *lim = (Imax != NULL) ? Imax : Imax_default;
    float32_t s = 1.0f;
    for (int i = 0; i < 3; i++) {
        if (lim[i] < 0.0f) {
            continue;
        }
        float32_t cap = k[i] * lim[i];
        float32_t a = fabsf(m[i]);
        if (a * s > cap) {
            s = cap / a;
        }
    }
    for (int i = 0; i < 3; i++) {
        m[i] *= s;
    }
}

void moment2current3axis(const float32_t *m, const float32_t *Imax, float32_t *I_out) {
    
    /* Convert moments to currents: I = m / k */
    for (int i = 0; i < 3; i++) {
        I_out[i] = m[i] / k[i];
    }

    /* Imax == NULL, use hardware defaults; Imax[i] < 0, no limit on that axis */
    const float32_t *lim = (Imax != NULL) ? Imax : Imax_default;

    /* Saturation clamp */
    for (int i = 0; i < 3; i++) {
        if (lim[i] < 0.0f) {
            continue;
        }
        else if (I_out[i] >  lim[i]) {
            I_out[i] =  lim[i];
        }
        else if (I_out[i] < -lim[i]) {
            I_out[i] = -lim[i];
        }
    }
}
