// Each complete 64-leaf group can be restored with a fixed sequence of
// aligned HP0 bursts. Only changed groups are submitted, in adjacent runs.
// A partial tail, a new bank or edits in this group use the ordinary writer.
enum { MASS_WORDS=3*64, BANK_WORDS=6*64,
       CACHE_WORDS=MASS_WORDS*(D_M/64)+BANK_WORDS*CACHE*(LEAVES/64) };
static u64 restore_cache[CACHE_WORDS] __attribute__((aligned(128)));
static u64 streamed[BLOCKS], valid_groups[BLOCKS];
static u32 wait_pl(u64 start);

static void plan_streams(void) {
    // Before merging the PL masks, dirty_groups contains only ARM edits.
    memset(streamed,0,sizeof streamed);
    if (!warm || volume_map || memcmp(pin,last_pin,sizeof pin)) {
        memset(valid_groups,0,sizeof valid_groups);
        return;
    }
    for (u32 b=0;b<blocks;b++) {
        u32 full=page[b].size/64;
        valid_groups[b]&=~dirty_groups[b];
        streamed[b]=(full==64 ? UINT64_MAX : (1ull<<full)-1)&~dirty_groups[b];
    }
}

static u64 *store_triplet(u64 *cmd,u32 reg,u32 address,u64 value,u32 commit) {
    cmd[0]=((u64)reg<<32)|(u32)value;
    cmd[1]=((u64)(reg+1)<<32)|(value>>32);
    cmd[2]=((u64)commit<<32)|address;
    return cmd+3;
}

static void build_group(u64 *start,u32 b,u32 bank,u32 first) {
    Block p=page[b];
    u64 *q=start;
    for (u32 k=first;k<first+64;k++)
        q=store_triplet(q,20,p.first+k,masses[p.first+k],27);
    if (bank<CACHE) {
        for (u32 span=64;span>=2;span/=2) {
            u32 node=(LEAVES+first)/span;
            for (u32 k=0;k<64;k+=span,node++)
                q=store_triplet(q,16,(bank<<12)|node,sub[p.offset+2*node],6);
        }
        for (u32 k=first;k<first+64;k++)
            q=store_triplet(q,20,(bank<<12)|k,masses[p.first+k],35);
        // 63 internal nodes, 64 leaves and one triplet of padding.
        *q++=0; *q++=0; *q++=0;
    }
    Xil_DCacheFlushRange((INTPTR)start,(q-start)*sizeof(u64));
}

static void publish_groups(void) {
    u32 offset=0;
    for (u32 b=0;b<blocks;b++) {
        u64 mask=streamed[b];
        u32 bank=0;
        while (bank<CACHE && pin[bank]!=b) bank++;
        u32 stride=MASS_WORDS+(bank<CACHE ? BANK_WORDS : 0);
        // Sum of complete groups <= D_M/64, with at most CACHE hot pages.
        u32 next=offset+(page[b].size/64)*stride;
        if (next>CACHE_WORDS) fail(49,next);
        while (mask) {
            u32 first=__builtin_ctzll(mask), g=first;
            u64 *start=restore_cache+offset+first*stride;
            do {
                u64 bit=1ull<<g;
                if (valid_groups[b]&bit) reused_list=1;
                else {
                    build_group(restore_cache+offset+g*stride,b,bank,64*g);
                    valid_groups[b]|=bit;
                }
                mask^=bit;
                g++;
            } while (g<64 && ((mask>>g)&1));
            u32 words=(g-first)*stride;
            hp_barrier();
            REG[129]=(u32)(uintptr_t)start;
            REG[130]=words/16;
#ifdef W7_CAPTURE_RESTORE
            // Preserve the exact concatenated hardware command stream.
            if (used+words>COMMANDS) fail(49,used+words);
            memcpy(commands+used,start,words*sizeof(u64));
#endif
            wait_pl(ticks());
            used+=words;
        }
        offset=next;
    }
}
