/* Native harness for the very same ARM firmware, using its DDR-only path.
 * stdin = little-endian word count then model and launch words. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#endif
static uint32_t mock_regs[16], out[65536], nout, out_cap=65536, records, nsp, nval;
static uint64_t events, drain_ticks;
#define REG mock_regs
static uint64_t ticks(void) { return 0; }
static void fail(uint32_t code,uint32_t pos) { fprintf(stderr, "error %u at %u\n",code,pos); exit(1); }
#include "ssab_ddr.h"
int main(void) {
#ifdef _WIN32
    _setmode(_fileno(stdin),_O_BINARY);
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    u32 buf[49152], size;
    while (fread(&size,4,1,stdin)==1) {
        if (size>49152 || fread(buf,4,size,stdin)!=size) return 2;
        if (buf[0]==RUN && buf[3]!=SOFTWARE) return 3;
        run_program(buf,size);
    }
    fwrite(&events,8,1,stdout);
    fwrite(out,4,nout,stdout);
    return nout ? 0 : 4;
}
