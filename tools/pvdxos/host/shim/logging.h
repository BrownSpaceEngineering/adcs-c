/* Host stand-in for PVDXos logging.h: printf, and fatal() ends the run (in flight it reboots the satellite) */
#ifndef LOGGING_H
#define LOGGING_H
#include "globals.h"
void host_log(int level, const char* fmt, ...);
void host_fatal(const char* file, int line, const char* fmt, ...);
#define fatal(msg, ...) host_fatal(__FILE__, __LINE__, msg, ##__VA_ARGS__)
#define warning(msg, ...) host_log(1, msg, ##__VA_ARGS__)
#define event(msg, ...) host_log(2, msg, ##__VA_ARGS__)
#define info(msg, ...) host_log(2, msg, ##__VA_ARGS__)
#define debug(msg, ...) ((void)0)
#define test_log(msg, ...) ((void)0)
#endif
