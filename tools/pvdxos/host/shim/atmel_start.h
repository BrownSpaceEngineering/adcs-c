/* Host stand-in for Atmel START: no HAL on the host. Only the register types PVDXos headers name in prototypes. */
#ifndef HOST_ATMEL_START_H
#define HOST_ATMEL_START_H
#include <stdbool.h>
#include <stdint.h>
typedef uint32_t hri_wdt_syncbusy_reg_t;
typedef uint8_t hri_wdt_ewctrl_reg_t;
typedef uint8_t hri_wdt_config_reg_t;
typedef uint8_t hri_wdt_clear_reg_t;
typedef struct { int unused; } Wdt;
#endif
