/* v12. Only cache fills, cold lookups, bound repairs and final readout
 * cross GP0. Selection, time, stream state, acceptance and counts stay in PL. */
static int resident(u32 id) {
    for (u32 b=0;b<CACHE;b++) if (pin[b]==id) return 1;
    return 0;
}

static void pack_channel(u32 j,const u32 *r) {
    // Four distinct addresses, signed changes, factor selectors,
    // falling-factorial offsets and the 32-bit rate. Merge in address order.
    u32 addr[4]={0}, len=0;
    for (u32 k=1;k<=8;k++) if (r[k]!=UINT32_MAX) {
        u32 i=r[k]&65535, p=0;
        while (p<len && addr[p]<i) p++;
        if (p<len && addr[p]==i) continue;
        if (len==4) fail(32,j);
        for (u32 q=len;q>p;q--) addr[q]=addr[q-1];
        addr[p]=i;
        len++;
    }
    u64 low=0, high=0;
    for (u32 p=0;p<len;p++) low|=(u64)addr[p]<<(ADDR_BITS*p);
    for (u32 k=0;k<4;k++) {
        u32 f=r[k+1], d=r[k+5], idx=4;
        for (u32 p=0;p<len;p++) {
            if (f!=UINT32_MAX && (f&65535)==addr[p]) idx=p;
            if (d!=UINT32_MAX && (d&65535)==addr[p]) {
                if (k && (r[k+4]&65535)>=(d&65535)) fail(32,j);
                if (p<2) low|=(u64)((d>>16)&255)<<(4*ADDR_BITS+8*p);
                else high|=(u64)((d>>16)&255)<<(8*p-16);
            }
        }
        high|=(u64)idx<<(16+3*k);
#ifdef SSA_W7_EXT
        if (f!=UINT32_MAX && (f>>16)) high|=(u64)1<<(28+k);
#else
        if (f!=UINT32_MAX) high|=(u64)(f>>16)<<(28+2*k);
#endif
    }
    // High starts at bit 60, where change #2 straddles a word boundary.
    packed[j][0]=low;
#ifdef SSA_W7_EXT
    packed[j][1]=low>>32;
    packed[j][2]=high;
#else
    packed[j][1]=(low>>32) | (u32)(high<<28);
    packed[j][2]=high>>4;
#endif
#ifdef SSA_W7_THIN
#ifdef SSA_W7_ENVELOPE
    if (envelope_table) {
        u32 id=(volume_map[j/4]>>(8*(j%4)))&255;
        if (id && r[4]!=UINT32_MAX) fail(32,j);
        packed[j][2]|=id<<25;
    } else
#endif
    if (thin_length) {
        u32 id=(thin_cfg[4+j/16]>>(2*(j%16)))&3;
        if (id && r[4]!=UINT32_MAX) fail(32,j);
        packed[j][2]|=id<<25;
    }
#endif
    packed[j][3]=r[0];
}

static void load_rx(u32 reg,u32 index,u32 j) {
    for (u32 w=0;w<4;w++) emit(16+w,packed[j][w]);
    emit(20,masses[j]);
    emit(21,masses[j]>>32);
    emit(reg,index);
}

#ifdef SSA_W7_DDR_AUTO
// Prefix of the packed DDR table needing publication on the next run.
#ifdef SSA_W7_BURST
static u32 rate_end;
#endif
static u32 reusable,warm,refreshed,restored,changed[4],last_pin[CACHE];

#ifdef SSA_W7_WIDE
// Two immutable records per tagged DDR line. Masses remain in BRAM.
static u32 spill[D_M-LOCAL_META][4] __attribute__((aligned(128)));
#endif
#ifdef SSA_W7_RESTORE
#include "ssab_restore.h"
#endif
static void load_repair_tables(void) {
    restored=0;
    if (!warm) {
        for (u32 i=0;i<n;i++) write64(22,i,ptr[i]|((u64)ptr[i+1]<<18));
#ifndef SSA_W7_MIG
        for (u32 e=0;e<ptr[n];e++) emit(23,e|(edges[e]<<17));
#endif
    }
    for (u32 id=0;id<blocks;id++) {
#ifdef SSA_W7_DDR_HP
        u32 mapping=(id<<16)|page[id].first; // also resets the cold histogram
#ifdef SSA_W7_GUARD
        if (page[id].size<=64) mapping|=1u<<23;
#endif
        emit(30,mapping);
#endif
        if (warm && !(changed[id/32]&(1u<<(id%32)))) continue;
        Block p=page[id];
#ifdef SSA_W7_DDR_HP
        u32 level=p.base<64 ? 1 : p.base/64;
        for (u32 g=0;g*64<p.size;g++) {
#ifdef SSA_W7_RESTORE
            if (!((dirty_groups[id]>>g)&1)) continue;
#endif
            write64(31,(id<<6)|g,sub[p.offset+level+g]);
        }
#endif
#ifndef SSA_W7_RESTORE
        restored+=p.size;
#endif
        for (u32 k=0;k<p.size;k++) {
#ifdef SSA_W7_RESTORE
            if (!(k%64)) {
                u64 bit=1ull<<(k/64);
                if (!(dirty_groups[id]&bit)) { k+=63; continue; }
                if (streamed[id]&bit) { restored+=64; k+=63; continue; }
            }
            restored++;
#endif
            u32 j=p.first+k;
            int reload=!warm;
#ifdef SSA_W7_BURST
#ifdef SSA_W7_OFFSET
            if (rate_end) reload |= (edited[j/32]>>(j%32))&1u;
#else
#ifdef SSA_W7_INCREMENTAL
            if (continuing) reload |= (edited[j/32]>>(j%32))&1u;
            else
#endif
            reload |= j<rate_end;
#endif
#endif
            if (reload) {
                // Four 14-bit factors, 32 coefficient bits and 19 tree address bits.
                const u32 *r=channels+9*j;
                u64 f=0;
                for (u32 a=0;a<4 && r[1+a]!=UINT32_MAX;a++) {
                    u32 v=r[1+a];
#ifdef SSA_W7_EXT
                    f|=(u64)(8192|(v&4095)|(((v>>16)!=0)<<12))<<(14*a);
#else
                    f|=(u64)(8192|(v&2047)|((v>>16)<<11))<<(14*a);
#endif
                }
                u32 key=(id<<12)|k;
                u32 rec[4]={(u32)f,(u32)(f>>32)|(r[0]<<24),(r[0]>>8)|(key<<24),key>>8};
#ifdef SSA_W7_WIDE
                if (j>=LOCAL_META) memcpy(spill[j-LOCAL_META],rec,sizeof rec);
#ifndef SSA_W7_COMPACT
                else
#endif
#endif
                // v25 fills the on-chip compact table and escape bitmap
                // on every immutable record load, including rate edits.
                    for (u32 w=0;w<4;w++) emit(16+w,rec[w]);
            }
            emit(20,masses[j]);
            emit(21,masses[j]>>32);
            emit(reload ? 24 : 27,j);
        }
    }
    refreshed=0;
}

#ifndef SSA_W7_DDR_HP
// The FPGA repairs every leaf and the global selector. Only materialize a
// stale cold subtree in PS DDR when a saved residual actually needs it.
static void refresh_cold(u32 id) {
    u32 mask=1u<<(id%32);
    if (!(REG[28+id/32]&mask)) return;
    changed[id/32]|=mask;
    refreshed++;
    Block p=page[id];
    u64 *tree=sub+p.offset;
    for (u32 k=0;k<p.size;k++) {
        REG[25]=p.first+k;
        u64 v=REG[26];
        v|=(u64)REG[27]<<32;
        tree[p.base+k]=masses[p.first+k]=v;
    }
    for (u32 k=p.base-1;k;k--) tree[k]=tree[2*k]+tree[2*k+1];
    global[BLOCKS+id]=tree[1];
    REG[26]=id;
}
#endif

#endif

#ifdef SSA_W7_DDR_HP
// A repeated restore list has a variable job/seed prefix and a constant
// body. Only reuse it when every skipped page is still clean, the
// destination banks match and every stream will be reinitialized.
static u32 list_slots,list_size;
#ifndef SSA_W7_RESTORE
static u32 list_mask[4],reused_list;
#endif
static void publish_setup(u32 words) {
    // HP0 is noncoherent. Publish whole cache lines before the doorbell.
    if (!warm) Xil_DCacheFlushRange((INTPTR)packed,m*sizeof packed[0]);
#if defined(SSA_W7_BURST) && !defined(SSA_W7_OFFSET)
    else if (rate_end) Xil_DCacheFlushRange((INTPTR)packed,32*((rate_end+1)/2));
#endif
    Xil_DCacheFlushRange((INTPTR)commands,words*sizeof commands[0]);
    hp_barrier();
    REG[128]=(u32)(uintptr_t)packed;
    REG[129]=(u32)(uintptr_t)commands;
    REG[130]=used/16;
}
#endif

static u32 wait_pl(u64 start);
#ifdef SSA_W7_MIG
// Tagged, redundant 64-byte DDR lines hold 32 bytes of payload. A reset
// invalidates the PL copy, while the upload in PS DDR survives.
static uint16_t edge_ids[4*D_M] __attribute__((aligned(128)));
static u32 written_lines;
static u32 temperature_status(void) {
    u64 start=ticks();
    while (!(REG[134]&1)) if (ticks()-start>4000000000ull) fail(50,0);
    return REG[133];
}
static int drifted(u32 t) {
    int diff=(int)(t&4095)-(int)((t>>12)&4095);
    // XADC 503.975 / 4096 degrees C per code. 25 codes exceed 3 C.
    return diff>24 || diff< -24;
}
static u32 recalibrate(u32 previous) {
    if (REG[1]&1) fail(50,1);
    reusable=0;
    list_slots=0;
    REG[133]=0x52454341;
    u64 start=ticks();
    u32 current;
    do {
        if (ticks()-start>4000000000ull) fail(50,2);
        current=REG[133];
    } while (!(REG[134]&1) || (current>>24)!=(((previous>>24)+1)&255));
    if (drifted(current)) fail(50,3);
    return current;
}
static void transfer_lines(const void *source,u32 block,u32 count) {
    if (!count) return;
    hp_barrier();
    REG[131]=(u32)(uintptr_t)source;
    REG[132]=(block<<16)|count;
    wait_pl(ticks());
    written_lines+=count;
}
#endif
#ifdef SSA_W7_OFFSET
#include "ssab_offset.h"
#endif
static void load_pl(void) {
#ifdef SSA_W7_DDR_AUTO
#ifdef SSA_W7_DDR_HP
#ifdef SSA_W7_MIG
#if defined(SSA_W7_RAPID)
    if (REG[0]!=0x55ce0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_RESTORE)
    if (REG[0]!=0x55cd0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_OFFSET)
    if (REG[0]!=0x55cc0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_THIN)
    if (REG[0]!=0x55cb0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_PARALLEL)
    if (REG[0]!=0x55ca0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_OVERLAP)
    if (REG[0]!=0x55c90101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_SPARSE)
    if (REG[0]!=0x55c80101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_EXT)
    if (REG[0]!=0x55c70101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_GUARD)
    if (REG[0]!=0x55c60101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_COMPACT)
    if (REG[0]!=0x55c50101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_WINDOW)
    if (REG[0]!=0x55c40101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_II2)
    if (REG[0]!=0x55c30101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_BURST)
    if (REG[0]!=0x55c20101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_QUAD)
    if (REG[0]!=0x55c10101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_PAIR)
    if (REG[0]!=0x55c00101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_PREFETCH)
    if (REG[0]!=0x55bf0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_WIDE)
    if (REG[0]!=0x55be0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_FLOW)
    if (REG[0]!=0x55bd0101u || (REG[1]&1)) fail(39,0);
#elif defined(SSA_W7_PIPE)
    if (REG[0]!=0x55bc0101u || (REG[1]&1)) fail(39,0);
#else
    if (REG[0]!=0x55bb0101u || (REG[1]&1)) fail(39,0);
#endif
#else
    if (REG[0]!=0x55ba0101u || (REG[1]&1)) fail(39,0);
#endif
    used=0;
#else
    if (REG[0]!=0x55b90101u || (REG[1]&1)) fail(39,0);
#endif
    // Save this before init clears the PL stale bitmap.
#ifdef SSA_W7_RESTORE
    collect_groups();
#else
    if (warm) for (u32 w=0;w<4;w++) changed[w]|=REG[28+w];
#endif
#else
    if (REG[0]!=0x55b80101u || (REG[1]&1)) fail(39,0);
#endif
#ifdef SSA_W7_THIN
#ifdef SSA_W7_ENVELOPE
    // The local time origin and inverse-rate knots restart each interval.
    if (envelope_table) {
        emit(32,envelope_table[0]);
        for (u32 i=0;i<256*envelope_groups;i++) write64(33,256+i,join(envelope_table+1+2*i));
    }
#endif
    if (thin_length && !warm) {
        u32 pos=4+(m+15)/16;
        emit(32,thin_cfg[3]);
        for (u32 i=0;i<256*thin_cfg[2];i++) write64(33,256+i,join(thin_cfg+pos+2*i));
    }
#endif
    write64(1,slots|(scale<<8)|(sparse_bounds<<15),end);
    for (u32 k=0;k<slots;k++) {
        emit(18,rng[k].b);
        emit(19,rng[k].b>>32);
        write64(2,k,rng[k].a);
    }
#ifdef SSA_W7_RESTORE
    // Even equal page masks can describe different group and slot deltas.
    reused_list=0;
    restore_populations();
#else
#ifdef SSA_W7_DDR_HP
    reused_list=warm && slots==list_slots && !memcmp(pin,last_pin,sizeof pin) &&
                !memcmp(changed,list_mask,sizeof changed);
    if (reused_list) {
        u32 prefix=used;
        used=list_size;
        memset(changed,0,sizeof changed);
        publish_setup(prefix);
        wait_pl(ticks());
        return;
    }
    // A cold list contains extra immutable tables. Build the smaller
    // restore list once before allowing prefix-only host updates.
    list_slots=warm ? slots : 0;
#ifdef SSA_W7_BURST
    if (rate_end) list_slots=0;
#endif
    memcpy(list_mask,changed,sizeof changed);
#endif
    for (u32 i=0;i<n;i++) {
        write64(4,i,lo[i]|((u64)hi[i]<<24));
#ifdef SSA_W7_VOLUME
        if (continuing) {
#ifdef SSA_W7_INCREMENTAL
            // Init resets the draw pipeline but preserves the PL population RAM.
            if (warm) continue;
#endif
            for (u32 k=0;k<slots;k++) {
                emit(16,counts[k][i]);
                emit(3,(k<<ADDR_BITS)|i);
            }
            continue;
        }
#endif
        emit(16,counts[0][i]);
        for (u32 k=0;k<slots;k++) emit(3,(k<<ADDR_BITS)|i);
    }
#endif
#ifdef SSA_W7_DDR_AUTO
    load_repair_tables();
#endif
#ifdef SSA_W7_RESTORE
    restore_root();
#else
    for (u32 k=1;k<BLOCKS;k++) write64(5,k,global[2*k]);
#endif
    for (u32 b=0;b<CACHE;b++) if (pin[b]<blocks) {
        emit(9,(b<<8)|128|pin[b]);
#ifdef SSA_W7_RESTORE
        restore_bank(b);
#else
        Block p=page[pin[b]];
#ifdef SSA_W7_DDR_AUTO
        if (warm && pin[b]==last_pin[b] && !(changed[pin[b]/32]&(1u<<(pin[b]%32)))) continue;
#endif
#ifdef SSA_W7_INCREMENTAL
        if (volume_map) {
            // Only the ancestors of real leaves can be visited. Include the
            // last partial subtree at every level, even when its mass is zero.
            for (u32 level=1;level<LEAVES;level*=2) {
                u32 span=LEAVES/level, limit=level+(p.size+span-1)/span;
                for (u32 k=level;k<limit;k++) write64(6,(b<<12)|k,sub[p.offset+2*k]);
            }
        } else
#endif
        for (u32 k=1;k<LEAVES;k++) write64(6,(b<<12)|k,sub[p.offset+2*k]);
        for (u32 k=0;k<p.size;k++) load_rx(7,(b<<12)|k,p.first+k);
#endif
    }
#ifdef SSA_W7_DDR_AUTO
    memset(changed,0,sizeof changed);
#ifdef SSA_W7_RESTORE
    memset(dirty_groups,0,sizeof dirty_groups);
#endif
#ifdef SSA_W7_DDR_HP
    while (used%16) emit(0,0);
    list_size=used;
    publish_setup(used);
    wait_pl(ticks());
#ifdef SSA_W7_RESTORE
    if (warm && !volume_map) publish_groups();
#endif
#ifdef SSA_W7_MIG
#ifdef SSA_W7_BURST
    if (warm && rate_end) {
#ifdef SSA_W7_OFFSET
        publish_edits();
#else
        // v37 and earlier must start at line zero in each region.
        transfer_lines(packed,0,(rate_end+1)/2);
        if (rate_end>LOCAL_META) {
            u32 lines=(rate_end-LOCAL_META+1)/2;
            Xil_DCacheFlushRange((INTPTR)spill,32*lines);
            transfer_lines(spill,2,lines);
        }
#endif
        rate_end=0;
    }
#endif
    if (!warm) {
        u32 ne=ptr[n];
        for (u32 e=0;e<ne;e++) edge_ids[e]=(uint16_t)edges[e];
        if (ne) Xil_DCacheFlushRange((INTPTR)edge_ids,2*ne);
        transfer_lines(packed,0,(m+1)/2);
        transfer_lines(edge_ids,1,(ne+15)/16);
#ifdef SSA_W7_WIDE
        if (m>LOCAL_META) {
            u32 extra=m-LOCAL_META;
            if (extra&1) memset(spill[extra],0,sizeof spill[0]);
            Xil_DCacheFlushRange((INTPTR)spill,((extra+1)/2)*32);
            transfer_lines(spill,2,(extra+1)/2);
        }
#endif
    }
#endif
#endif
#endif
}

static u32 wait_pl(u64 start) {
    u32 state;
    do {
        state=REG[1];
#ifdef SSA_W7_EXT
        // Large, weakly resident jobs can require over a billion cold
        // proposals. Keep a bounded watchdog for each independent launch.
        if (ticks()-start>360ull*400000000) fail(40,state);
#else
        if (ticks()-start>120ull*400000000) fail(40,state);
#endif
    } while (state&1);
    if (state&4) fail(46,state);
    return state;
}

#ifndef SSA_W7_DDR_HP
static void supply_cold(u32 mask,u64 start) {
    if (!mask) fail(47,mask);
    for (u32 k=0;k<slots;k++) if (mask&(1u<<k)) {
        u32 id=(REG[65+4*k]>>16)&127;
        u64 rem=REG[66+4*k];
        rem|=(u64)REG[67+4*k]<<32;
        if (id>=blocks || resident(id)) fail(37,id);
#ifdef SSA_W7_DDR_AUTO
        refresh_cold(id);
#endif
        if (rem>=global[BLOCKS+id]) fail(37,id);
        Block p=page[id];
        u32 j=walk(sub+p.offset,p.base,&rem);
        if (j>=p.size || rem>=masses[p.first+j]) fail(38,id);
        selections[id]++;
        misses++;
        load_rx(12,k,p.first+j);
        wait_pl(start);
    }
}

#ifndef SSA_W7_DDR_AUTO
static void repair_pl(u32 state,u32 mask) {
    u32 first=(state>>4)&15, ndirty=0;
    if (!(mask&(1u<<first))) fail(47,mask);
    pauses++;
    // Preserve the deferred reference's order through a slot wrap.
    for (u32 step=0;step<slots;step++) {
        u32 k=first+step;
        if (k>=slots) k-=slots;
        if (!(mask&(1u<<k))) continue;
        u64 log=REG[64+4*k];
        log|=(u64)REG[65+4*k]<<32;
        for (u32 a=0;a<4;a++,log>>=12) if (log&2048) {
            u32 i=log&2047;
            if (i>=n) fail(47,i);
            if (!marked[i]) { dirty[ndirty++]=i; marked[i]=1; }
        }
    }
    if (!ndirty) fail(47,mask);
    for (u32 d=0;d<ndirty;d++) {
        u32 i=dirty[d], mn=MAX_COUNT, mx=0;
        marked[i]=0;
        REG[13]=i;
        for (u32 k=0;k<slots;k++) if (!(state&(1u<<(16+k)))) {
            u32 v=REG[32+k];
            if (v<mn) mn=v;
            if (v>mx) mx=v;
        }
        interval(i,mn,mx);
        write64(4,i,lo[i]|((u64)hi[i]<<24));
        scans++;
        for (u32 e=ptr[i];e<ptr[i+1];e++) { update(edges[e],1); repairs++; }
    }
}

#endif
#endif
static void simulate_pl(void) {
    proposals=pauses=scans=repairs=hits=misses=patches=0;
    u64 start=ticks();
#ifdef SSA_W7_DDR_HP
    REG[16]=global[1];
    REG[17]=global[1]>>32;
    REG[10]=0;
    u32 state=wait_pl(start);
    if ((state&10)!=2) fail(47,state);
#else
    write64(10,0,global[1]);
    for (;;) {
        u32 state=wait_pl(start);
        if (state&2) break;
        u32 masks=REG[2];
        if (state&8) {
            supply_cold(masks>>16,start);
            REG[11]=0;  // Recheck the cursor with both hot and cold exits.
        } else {
#ifdef SSA_W7_DDR_AUTO
            fail(47,state);
#else
            repair_pl(state,masks&65535);
            write64(10,0,global[1]);
#endif
        }
    }
#endif
    drain_ticks=ticks()-start;
#ifdef SSA_W7_DDR_HP
    for (u32 id=0;id<blocks;id++) {
        selections[id]=REG[256+id];
        misses+=selections[id];
    }
    if (misses!=REG[128]) fail(48,misses);
#endif
#ifdef SSA_W7_DDR_AUTO
    pauses=REG[5]; scans=REG[6]; repairs=REG[7]; patches=REG[12];
#endif
    proposals=REG[3];
    events=REG[4];
    for (u32 b=0;b<CACHE;b++) if (pin[b]<blocks) {
        selections[pin[b]]=REG[b<4 ? 8+b : 136];
        hits+=selections[pin[b]];
    }
    if (hits+misses!=proposals || events>proposals) fail(48,proposals);
    for (u32 i=0;i<n;i++) {
        REG[13]=i;
        for (u32 k=0;k<slots;k++) counts[k][i]=REG[32+k];
    }
}
