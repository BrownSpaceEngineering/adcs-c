#ifndef MOMENTS2CURRENTS
#define MOMENTS2CURRENTS
#include "arm_math.h"
// I = m / k per axis, clamped to +-Imax[i]. Imax == NULL uses hardware defaults; negative Imax[i] means "no limit".
// Scales m by one factor so |m_i| <= k_i * Imax[i] on every axis (keeps the direction). Same Imax convention.
void moment_scale_to_limits(float32_t* m, const float32_t* Imax);
void moment2current3axis(const float32_t* m, const float32_t* Imax, float32_t* I_out);
#endif
