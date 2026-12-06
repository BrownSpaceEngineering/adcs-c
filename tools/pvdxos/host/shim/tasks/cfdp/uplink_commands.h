/* Host stand-in for PVDXos uplink_commands.h: the real one pulls in the whole radio / CFDP stack. Only the CFDP
 * buffer (where an uplinked command's data lives) and uplink_cmd_release() are needed by the ADCS task. */
#ifndef UPLINK_COMMANDS_H
#define UPLINK_COMMANDS_H
#include <stdbool.h>
#include <stddef.h>
#include "globals.h"
#include "tasks/cfdp/uplink_parse.h"
struct cfdp_buff_header {
    size_t ref_count;
    bool is_large;
    void* buff;
};
void uplink_cmd_release(const uplink_cmd_t* uplink_cmd);
#endif
