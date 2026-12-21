/* v12. Only cache fills, cold lookups, bound repairs and final readout
 * cross GP0. Selection, time, stream state, acceptance and counts stay in PL. */
static int resident(u32 id) {
    for (u32 b=0;b<CACHE;b++) if (pin[b]==id) return 1;
    return 0;
}

static void pack_channel(u32 j,const u32 *r) {
    // Four distinct 11-bit addresses, signed changes, factor selectors,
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
    for (u32 p=0;p<len;p++) low|=(u64)addr[p]<<(11*p);
    for (u32 k=0;k<4;k++) {
        u32 f=r[k+1], d=r[k+5], idx=4;
        for (u32 p=0;p<len;p++) {
            if (f!=UINT32_MAX && (f&65535)==addr[p]) idx=p;
            if (d!=UINT32_MAX && (d&65535)==addr[p]) {
                if (k && (r[k+4]&65535)>=(d&65535)) fail(32,j);
                if (p<2) low|=(u64)((d>>16)&255)<<(44+8*p);
                else high|=(u64)((d>>16)&255)<<(8*p-16);
            }
        }
        high|=(u64)idx<<(16+3*k);
        if (f!=UINT32_MAX) high|=(u64)(f>>16)<<(28+2*k);
    }
    // High starts at bit 60, where change #2 straddles a word boundary.
    packed[j][0]=low;
    packed[j][1]=(low>>32) | (u32)(high<<28);
    packed[j][2]=high>>4;
    packed[j][3]=r[0];
}

static void load_rx(u32 reg,u32 index,u32 j) {
    for (u32 w=0;w<4;w++) REG[16+w]=packed[j][w];
    REG[20]=masses[j];
    REG[21]=masses[j]>>32;
    REG[reg]=index;
}

#ifdef SSA_W7_DDR_AUTO
static u32 reusable,warm,refreshed,restored,changed[4],last_pin[CACHE];

static void load_repair_tables(void) {
    restored=0;
    if (!warm) {
        for (u32 i=0;i<n;i++) write64(22,i,ptr[i]|((u64)ptr[i+1]<<18));
        for (u32 e=0;e<ptr[n];e++) REG[23]=e|(edges[e]<<17);
    }
    for (u32 id=0;id<blocks;id++) {
        if (warm && !(changed[id/32]&(1u<<(id%32)))) continue;
        Block p=page[id];
        restored+=p.size;
        for (u32 k=0;k<p.size;k++) {
            u32 j=p.first+k;
            if (!warm) {
                // Four 14-bit factors, 32 coefficient bits and 19 tree address bits.
                const u32 *r=channels+9*j;
                u64 f=0;
                for (u32 a=0;a<4 && r[1+a]!=UINT32_MAX;a++) {
                    u32 v=r[1+a];
                    f|=(u64)(8192|(v&2047)|((v>>16)<<11))<<(14*a);
                }
                u32 key=(id<<12)|k;
                REG[16]=f;
                REG[17]=(f>>32)|(r[0]<<24);
                REG[18]=(r[0]>>8)|(key<<24);
                REG[19]=key>>8;
            }
            REG[20]=masses[j];
            REG[21]=masses[j]>>32;
            REG[warm ? 27 : 24]=j;
        }
    }
    refreshed=0;
}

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

static void load_pl(void) {
#ifdef SSA_W7_DDR_AUTO
    if (REG[0]!=0x55b90101u || (REG[1]&1)) fail(39,0);
    // Save this before init clears the PL stale bitmap.
    if (warm) for (u32 w=0;w<4;w++) changed[w]|=REG[28+w];
#else
    if (REG[0]!=0x55b80101u || (REG[1]&1)) fail(39,0);
#endif
    write64(1,slots|(scale<<8),end);
    for (u32 k=0;k<slots;k++) {
        REG[18]=rng[k].b;
        REG[19]=rng[k].b>>32;
        write64(2,k,rng[k].a);
    }
    for (u32 i=0;i<n;i++) {
        write64(4,i,lo[i]|((u64)hi[i]<<24));
        REG[16]=counts[0][i];
        for (u32 k=0;k<slots;k++) REG[3]=(k<<11)|i;
    }
#ifdef SSA_W7_DDR_AUTO
    load_repair_tables();
#endif
    for (u32 k=1;k<BLOCKS;k++) write64(5,k,global[2*k]);
    for (u32 b=0;b<CACHE;b++) if (pin[b]<blocks) {
        Block p=page[pin[b]];
        REG[9]=(b<<8)|128|pin[b];
#ifdef SSA_W7_DDR_AUTO
        if (warm && pin[b]==last_pin[b] && !(changed[pin[b]/32]&(1u<<(pin[b]%32)))) continue;
#endif
        for (u32 k=1;k<LEAVES;k++) write64(6,(b<<12)|k,sub[p.offset+2*k]);
        for (u32 k=0;k<p.size;k++) load_rx(7,(b<<12)|k,p.first+k);
    }
#ifdef SSA_W7_DDR_AUTO
    memset(changed,0,sizeof changed);
#endif
}

static u32 wait_pl(u64 start) {
    u32 state;
    do {
        state=REG[1];
        if (ticks()-start>120ull*400000000) fail(40,state);
    } while (state&1);
    if (state&4) fail(46,state);
    return state;
}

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
static void simulate_pl(void) {
    proposals=pauses=scans=repairs=hits=misses=patches=0;
    u64 start=ticks();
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
    drain_ticks=ticks()-start;
#ifdef SSA_W7_DDR_AUTO
    pauses=REG[5]; scans=REG[6]; repairs=REG[7]; patches=REG[12];
#endif
    proposals=REG[3];
    events=REG[4];
    for (u32 b=0;b<CACHE;b++) if (pin[b]<blocks) {
        selections[pin[b]]=REG[8+b];
        hits+=selections[pin[b]];
    }
    if (hits+misses!=proposals || events>proposals) fail(48,proposals);
    for (u32 i=0;i<n;i++) {
        REG[13]=i;
        for (u32 k=0;k<slots;k++) counts[k][i]=REG[32+k];
    }
}
