// v38. One physical tagged line contains two 16-byte records.
// HP0 reads complete, naturally aligned 32-byte payloads from PS DDR.
// The dependency array (lines 30720..46079) is never a patch target.
enum { SPILL_LINE=46080 };
static void write_span(const u32 (*table)[4],u32 start,u32 count,u32 region) {
    const u32 *src=table[2*start];
    Xil_DCacheFlushRange((INTPTR)src,32*count);
    hp_barrier();
    REG[131]=(u32)(uintptr_t)src;
    REG[176]=((region+start)<<16)|count;
    wait_pl(ticks());
    written_lines+=count;
}

// [first,end) is in descriptor pairs. A range can straddle LOCAL_META.
// Spill indices are local to the overflow table, not global reaction IDs.
static void publish_pairs(u32 first,u32 end) {
    write_span(packed,first,end-first,0);
    if (end>LOCAL_META/2) {
        if (first<LOCAL_META/2) first=LOCAL_META/2;
        write_span(spill,first-LOCAL_META/2,end-first,SPILL_LINE);
    }
}

static void publish_edits(void) {
    u32 first=0,end=0;
    for (u32 w=0;w<(rate_end+31)/32;w++) {
        // Merge both halves of each pair and coalesce consecutive lines
        // across bitmap words. Do not issue a transfer for an untouched gap.
        u32 bits=(edited[w] | (edited[w]>>1)) & 0x55555555u;
        while (bits) {
            u32 line=16*w+__builtin_ctz(bits)/2;
            if (line!=end) {
                if (end) publish_pairs(first,end);
                first=line;
            }
            end=line+1;
            bits&=bits-1;
        }
    }
    if (end) publish_pairs(first,end);
}
