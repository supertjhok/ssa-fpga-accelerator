/* Native harness for the very same ARM firmware, using its DDR-only path.
 * stdin = little-endian word count then model and launch words. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#endif
static uint32_t mock_regs[1280], output_storage[65536], *out=output_storage, nout, out_cap=65536, records, nsp, nval;
static uint64_t events, drain_ticks;
#define REG mock_regs
#ifdef SSA_W7_DDR_HP
typedef uintptr_t INTPTR;
static unsigned flushed;
static INTPTR flushed_start;
static void Xil_DCacheFlushRange(INTPTR p,unsigned n) { flushed_start=p; flushed=n; }
#ifdef W7_CAPTURE_OFFSET
static void check_span(void);
#endif
static void hp_barrier(void) {}
// Emulate only the setup doorbell and an empty run. Capture the actual
// command stream below for inspection. XSim exercises the AXI reader.
static uint64_t ticks(void) {
#ifdef SSA_W7_MIG
    static uint8_t resets;
    if (REG[133]==0x52454341) {
        resets++;
        REG[133]=((uint32_t)resets<<24)|(2600<<12)|2600;
    }
#endif
#ifdef W7_CAPTURE_OFFSET
    if (REG[176]) check_span();
#endif
    if (REG[130]) {
        REG[128]=REG[130]=0;
        REG[1]=2;
    }
    return 0;
}
#else
static uint64_t ticks(void) { return 0; }
#endif
static void fail(uint32_t code,uint32_t pos) { fprintf(stderr, "error %u at %u\n",code,pos); exit(1); }
#include "ssab_ddr.h"
#ifdef W7_CAPTURE_OFFSET
// Check each doorbell against the actual flush, table offsets and immutable
// neighbor. An unpaired final descriptor has no meaningful second half.
static void check_span(void) {
    u32 start=REG[176]>>16, length=REG[176]&65535;
    u32 overflow=start>=SPILL_LINE;
    u32 first=overflow ? LOCAL_META+2*(start-SPILL_LINE) : 2*start;
    if (!length || first+2*length>m+(m&1)) fail(60,start);
    INTPTR src=overflow ? (INTPTR)spill[first-LOCAL_META] : (INTPTR)packed[first];
    if (REG[131]!=(u32)src || flushed_start!=src || flushed!=32*length) fail(61,start);
    for (u32 i=first;i<first+2*length && i<m;i++) {
        u32 *r=overflow ? spill[i-LOCAL_META] : packed[i];
        u32 coefficient=overflow ? (r[1]>>24)|(r[2]<<8) : r[3];
        if (coefficient!=channels[9*i]) fail(62,i);
    }
    fprintf(stderr,"%u %u\n",start,length);
    REG[176]=0;
}
#endif
int main(void) {
#ifdef _WIN32
    _setmode(_fileno(stdin),_O_BINARY);
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    u32 buf[49152], size;
#ifdef SSA_W7_MIG
#if defined(SSA_W7_RAPID)
    REG[0]=0x55ce0101u;
#elif defined(SSA_W7_RESTORE)
    REG[0]=0x55cd0101u;
#elif defined(SSA_W7_OFFSET)
    REG[0]=0x55cc0101u;
#elif defined(SSA_W7_THIN)
    REG[0]=0x55cb0101u;
#elif defined(SSA_W7_PARALLEL)
    REG[0]=0x55ca0101u;
#elif defined(SSA_W7_OVERLAP)
    REG[0]=0x55c90101u;
#elif defined(SSA_W7_SPARSE)
    REG[0]=0x55c80101u;
#elif defined(SSA_W7_EXT)
    REG[0]=0x55c70101u;
#elif defined(SSA_W7_GUARD)
    REG[0]=0x55c60101u;
#elif defined(SSA_W7_COMPACT)
    REG[0]=0x55c50101u;
#elif defined(SSA_W7_WINDOW)
    REG[0]=0x55c40101u;
#elif defined(SSA_W7_II2)
    REG[0]=0x55c30101u;
#elif defined(SSA_W7_BURST)
    REG[0]=0x55c20101u;
#elif defined(SSA_W7_QUAD)
    REG[0]=0x55c10101u;
#elif defined(SSA_W7_PAIR)
    REG[0]=0x55c00101u;
#elif defined(SSA_W7_PREFETCH)
    REG[0]=0x55bf0101u;
#elif defined(SSA_W7_WIDE)
    REG[0]=0x55be0101u;
#elif defined(SSA_W7_FLOW)
    REG[0]=0x55bd0101u;
#elif defined(SSA_W7_PIPE)
    REG[0]=0x55bc0101u;
#else
    REG[0]=0x55bb0101u;
#endif
    REG[134]=1;
    REG[133]=(2600<<12)|2600;
    unsigned runs=0;
#elif defined(SSA_W7_DDR_HP)
    REG[0]=0x55ba0101u;
#endif
    while (fread(&size,4,1,stdin)==1) {
        if (size<4 || size>49152 || fread(buf,4,size,stdin)!=size) return 2;
#ifdef SSA_W7_MIG
        // Inject +/-24 and +/-25 XADC counts without touching hardware.
        if (buf[0]==RUN) {
#ifdef W7_CAPTURE_RESTORE
            static const int drift[]={0,0,0,0,0,25};
#else
            static const int drift[]={0,24,25,-24,-25,0};
#endif
            REG[133]=(REG[133]&0xfffff000)|(2600+drift[runs++%6]);
        }
        run_program(buf,size);
#ifdef W7_CAPTURE_RESTORE
        if (buf[0]==RUN) {
            fwrite(&used,4,1,stdout);
            fwrite(commands,8,used,stdout);
            fwrite(out+44,4,RESTORE_FIELDS,stdout);
            fwrite(&reused_list,4,1,stdout);
            // Supply a complete synthetic endpoint and the two PL dirty
            // maps for the *next* launch. Exercise the high mask word.
            for (u32 k=0;k<slots;k++) memcpy(counts[k],channels-n,4*n);
            counts[0][0]++;
            counts[2][1]++;
            REG[28]=1;
            REG[SELECTOR_MAP+1]=1u<<31;
            REG[BOUNDS_MAP]=1;
        }
#elif defined(W7_CAPTURE)
#ifdef SSA_W7_VOLUME
#ifdef SSA_W7_ENVELOPE
#ifdef SSA_W7_RESIDENT
        if (buf[0]==ACTIVATE) fwrite(&records,4,1,stdout);
        if (buf[0]==RATES) fwrite(model,4,received,stdout);
#endif
#ifdef SSA_W7_COMPILED
        if (buf[0]==0x5747443bu) fwrite(&records,4,1,stdout);
#endif
#ifdef SSA_W7_GROUPS
        if (buf[0]==GROUPS) {
            fwrite(out,4,nout,stdout);
#ifdef W7_CAPTURE_STREAMS
            fwrite(buf+3,4,buf[2],stdout);
#endif
        }
#endif
        if (buf[0]==ENVELOPE) fwrite(out,4,nout,stdout);
#endif
        if (buf[0]==VOLUME) fwrite(out,4,nout,stdout);
#ifdef SSA_W7_THIN
        if (buf[0]==THIN) fwrite(out,4,nout,stdout);
#endif
#endif
#ifdef SSA_W7_SPARSE
        if (buf[0]==RUN && buf[3]==SOFTWARE) fwrite(&events,sizeof events,1,stdout);
#endif
        if (buf[0]==RUN || buf[0]==BATCH) fwrite(out,4,nout,stdout);
#elif defined(W7_ACTIVITY)
        // Capture the native firmware's actual cold setup and PL DDR
        // payloads for a full-size XSim run, before any synthetic replay.
        if (buf[0]==RUN
#ifdef SSA_W7_THIN
            || buf[0]==THIN
#endif
        ) {
            fwrite(&used,4,1,stdout);
            fwrite(&global[1],8,1,stdout);
            fwrite(commands,8,used,stdout);
            fwrite(packed,1,sizeof packed,stdout);
            fwrite(edge_ids,1,sizeof edge_ids,stdout);
            fwrite(spill,1,sizeof spill,stdout);
        }
#else
#ifdef SSA_W7_GUARD
        if (buf[0]==0x57474435u) fwrite(out,4,nout,stdout);
#endif
        if (buf[0]==RUN) fwrite(out,4,HEADER,stdout);
#endif
        continue;
#elif defined(SSA_W7_DDR_HP)
        run_program(buf,size);
        if (buf[0]==RUN) {
            fwrite(&flushed,4,1,stdout);
            fwrite(out+16,4,2,stdout);
            fwrite(commands,8,used,stdout);
            // Model the first page being repaired after every job.
            REG[28]=1;
        }
        continue;
#elif defined(SSA_W7_PROPOSALS)
        // Capture the descriptors generated by the actual firmware.
        // Use the software run to validate and initialize the DDR model.
        if (buf[0]==RUN && buf[3]==PROPOSALS) {
            buf[3]=SOFTWARE;
            run_program(buf,size-1);
            for (u32 j=0;j<m;j++) pack_channel(j,channels+9*j);
            fwrite(packed,16,m,stdout);
            return 0;
        }
#endif
        if (buf[0]==RUN && buf[3]!=SOFTWARE) return 3;
        run_program(buf,size);
    }
#ifdef SSA_W7_DDR_HP
    return 0;
#endif
    fwrite(&events,8,1,stdout);
    fwrite(out,4,nout,stdout);
    return nout ? 0 : 4;
}
