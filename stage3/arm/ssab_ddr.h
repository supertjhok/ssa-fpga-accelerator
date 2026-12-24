/* Coupled W7 RSSA for large models. PS DDR holds a sparse dependency
 * index, per-block sum trees, counts and descriptors. The PL stores the
 * global left sums and one chosen subtree. A miss reuses its residual.
 * This is the same deferred exact-integer process as stage1/c/lane_b.c. */
#include <string.h>
typedef uint32_t u32;
typedef uint64_t u64;
typedef int64_t s64;
#ifdef SSA_W7_WIDE
enum { D_M=61440, LOCAL_META=24576, CACHE=5 };
#elif defined(SSA_W7_PIPE)
enum { D_M=40960, CACHE=5 };
#elif defined(SSA_W7_PROPOSALS)
enum { D_M=32768, CACHE=4 };
#else
enum { D_M=32768, CACHE=1 };
#endif
#ifdef SSA_W7_EXT
enum { ADDR_BITS=12, BATCH=0x57474436 };
#else
enum { ADDR_BITS=11 };
#endif
enum { D_N=1<<ADDR_BITS, BLOCKS=128, LEAVES=4096, SLOTS=16, MAX_COUNT=0xffffff,
       COEFF=3072, MODEL_WORDS=3+BLOCKS+D_N+9*D_M+COEFF,
       RATES=0x57474434, STAGE=0x57474431, RUN=0x57474432, SOFTWARE=129, NO_PIN=128,
#ifdef SSA_W7_RESTORE
       TAG=4, HEADER=48, THERMAL=0x57474433
#elif defined(SSA_W7_PARALLEL)
       TAG=4, HEADER=44, THERMAL=0x57474433
#elif defined(SSA_W7_II2)
       TAG=4, HEADER=41, THERMAL=0x57474433
#elif defined(SSA_W7_PREFETCH)
       TAG=4, HEADER=33, THERMAL=0x57474433
#elif defined(SSA_W7_WIDE)
       TAG=4, HEADER=30, THERMAL=0x57474433
#elif defined(SSA_W7_FLOW)
       TAG=4, HEADER=27, THERMAL=0x57474433
#elif defined(SSA_W7_PIPE)
       TAG=4, HEADER=23, THERMAL=0x57474433
#elif defined(SSA_W7_MIG)
       TAG=4, HEADER=22, THERMAL=0x57474433
#elif defined(SSA_W7_DDR_HP)
       TAG=4, HEADER=18
#elif defined(SSA_W7_DDR_AUTO)
       TAG=4, HEADER=16
#else
       TAG=0, HEADER=12
#endif
};

typedef struct { u64 a,b; } Stream;
typedef struct { u32 first, size, base, offset; } Block;
#ifdef SSA_W7_RESIDENT
static u32 *model;
#else
static u32 model[MODEL_WORDS];
#endif
static u32 received, token, identity[4];
static u32 n,m,blocks,mode,slots,scale;
static inline u32 result_header(void) {
#ifdef SSA_W7_OVERLAP
    return HEADER+2*blocks;
#else
    return HEADER;
#endif
}
#ifdef SSA_W7_SPARSE
static u32 sparse_bounds;
#else
enum { sparse_bounds=0 };
#endif
#ifdef SSA_W7_PROPOSALS
enum { PROPOSALS=130 };
static u32 pin[CACHE], packed[D_M][4] __attribute__((aligned(128)));
#endif
static u64 end, global[2*BLOCKS], sub[4*D_M+2*LEAVES*CACHE], masses[D_M];
static u32 edges[4*D_M], ptr[D_N+1], cursor[D_N], counts[SLOTS][D_N], hi[D_N], lo[D_N];
static uint8_t owner[D_M], marked[D_N];
static u32 dirty[4*SLOTS], selections[BLOCKS];
static Block page[BLOCKS];
static const u32 *channels;
#ifdef SSA_W7_VOLUME
// The uploaded model remains immutable even on a longjmp from a failed window.
static u32 window_rx[9*D_M], continuing;
static const u32 *volume_map, *volume_scales;
#ifdef SSA_W7_INCREMENTAL
static u32 edited[D_M/32], reevaluated;
#ifdef SSA_W7_THIN
#ifdef SSA_W7_ENVELOPE
enum { ENVELOPE=0x57474439 };
static const u32 *envelope_table;
static u32 envelope_groups;
#endif
enum { THIN=0x57474438 };
static u32 thin_cfg[4+D_M/16+3*512], thin_length;
#endif
#endif
#include "ssab_volume.h"
#endif
static s64 coeff[2][256][3];
static Stream rng[SLOTS];
static u64 clock_at[SLOTS];
static u32 proposals, pauses, scans, repairs, hits, misses, patches;

static inline u64 join(const u32 *p) { return p[0] | ((u64)p[1]<<32); }
static inline u64 rotate(u64 a, int k) { return (a<<k) | (a>>(64-k)); }
static inline u64 draw(Stream *s) {
    u64 a=s->a, b=s->b^a;
    s->a=rotate(a,24)^b^(b<<16);
    s->b=rotate(b,37);
    return rotate(a*5,7)*9;
}
static inline u64 mulhi(u64 a,u64 b) {
    u64 a0=(u32)a, a1=a>>32, b0=(u32)b, b1=b>>32;
    u64 t=a1*b0+((a0*b0)>>32);
    return a1*b1+(t>>32)+((a0*b1+(u32)t)>>32);
}
static inline s64 poly(u32 which, u64 x, int bits) {
    const s64 *c=coeff[which][x>>(bits-8)];
    s64 t=(x>>(bits-32))&0xffffff;
    s64 mid=c[1]+((c[2]*t+0x800000)>>24);
    return (c[0]+((mid*t+0x800000)>>24)+8)>>4;
}
static inline u64 mantissa(u64 a, int *shift) {
    int k=40-__builtin_clzll(a);
    if (k<=0) return a;
    *shift+=k;
    return (a+(1ull<<(k-1)))>>k;
}
static inline u64 wait_ticks(u64 u,u64 total) {
    u=(u>>11)+1;
    if (u == (1ull<<53)) return 0;
    int z=__builtin_clzll(u)-10, e=__builtin_clzll(total);
    u64 l=(u64)z*762123384786ull-poly(0,(u<<z)-(1ull<<53),53);
    if (!l) return 0;
    u64 r=poly(1,(total<<e)-(1ull<<63),63);
    if (!r) fail(33,1);
    int shift=(int)scale-74-(63-e);
    u64 a=mantissa(l,&shift), b=mantissa(r,&shift), p=a*b;
    if (shift>=0) return shift>=64 || p>(UINT64_MAX>>shift) ? UINT64_MAX : p<<shift;
    return shift<=-64 ? 0 : (p+(1ull<<(-shift-1)))>>-shift;
}

// 24-bit mantissa times at most four 24-bit counts, round half up.
static u64 rate(u32 j,const u32 *x) {
    const u32 *r=channels+9*j;
    int shift=(int8_t)(r[0]>>24);
    u32 p[6]={r[0]&MAX_COUNT};
    if (!p[0]) return 0;
    for (u32 k=1; k<=4 && r[k]!=UINT32_MAX; k++) {
        u32 v=x[r[k]&65535], dec=r[k]>>16;
        if (v<=dec) return 0;
        u64 carry=0;
        for (u32 w=0; w<4; w++) {
            carry+=(u64)p[w]*(v-dec);
            p[w]=(u32)carry;
            carry>>=32;
        }
    }
    u64 a=join(p);
    if (shift>=0) {
        if (p[2] || p[3] || a>(UINT64_MAX>>shift)) fail(34,j);
        return a<<shift;
    }
    u32 s=-shift, b=s/32, t=s%32;
    if (s<64 && (join(p+2)>>s)) fail(34,j);
    u64 v=join(p+b)>>t;
    if (t) v|=(u64)p[b+2]<<(64-t);
    v+=(p[(s-1)/32]>>((s-1)%32))&1;
    if (!v) fail(34,j);
    return v;
}
static void interval(u32 i,u32 mn,u32 mx) {
    lo[i]=mn-mn/10;
    if (!sparse_bounds || mx>=8) mx+=(mx+9)/10;
    hi[i]=mx>MAX_COUNT ? MAX_COUNT : mx;
}
#ifdef SSA_W7_DDR_HP
// Every command is one little-endian AXI beat. At maximum size this
// covers 4*M edges, 7*M repair words, 10*4096 per pin, 23*N population
// and CSR words, plus group, stream and root setup. Keep below PROG_ADDR.
#ifdef SSA_W7_COMPACT
// Every cold record now needs seven words. Allow also 5*4096 cached
// entries, per-species state and all page, group and polynomial words.
#ifdef SSA_W7_EXT
// 7*61440 records, 10*5*4096 pins, 23*4096 population/CSR
// beats plus <= 4500 group, root, seed and alignment beats.
#ifdef SSA_W7_VOLUME
// Per-slot values at a boundary need up to 15 extra beats per species.
enum { COMMANDS=753664+15*D_N };
#else
enum { COMMANDS=753664 };
#endif
#else
enum { COMMANDS=720896 };
#endif
#else
enum { COMMANDS=655360 };
#endif
static u64 commands[COMMANDS] __attribute__((aligned(128)));
static u32 used;
static inline void emit(u32 reg,u32 value) {
    if (used>=COMMANDS) fail(49,used);
    commands[used++]=((u64)reg<<32)|value;
}
#else
static inline void emit(u32 reg,u32 value) { REG[reg]=value; }
#endif
static inline void write64(u32 reg,u32 index,u64 value) {
#ifdef SSA_W7_PROPOSALS
    emit(16,(u32)value);
    emit(17,(u32)(value>>32));
#else
    REG[2]=(u32)value;
    REG[3]=(u32)(value>>32);
#endif
    emit(reg,index);
}
static void set_mass(u32 j,u64 next,int live) {
    u64 old=masses[j];
    if (next==old) return;
    if (next>UINT64_MAX-(global[1]-old)) fail(35,j);
    masses[j]=next;
    u32 id=owner[j], local=j-page[id].first;
    u64 delta=next-old;
    u64 *tree=sub+page[id].offset;
    for (u32 k=page[id].base+local; k; k>>=1) tree[k]+=delta;
    for (u32 k=BLOCKS+id; k; k>>=1) global[k]+=delta;
    if (live && mode!=SOFTWARE) {
#ifdef SSA_W7_PROPOSALS
        REG[18]=(u32)next;
        REG[19]=(u32)(next>>32);
        write64(8,(id<<12)|local,delta);
#else
        write64(6,(id<<12)|local,delta);
#endif
        patches++;
    }
}

static void update(u32 j,int live) { set_mass(j,rate(j,hi),live); }

static inline u32 walk(const u64 *tree,u32 base,u64 *target) {
    u32 k=1;
    while (k<base) {
        k*=2;
        if (*target>=tree[k]) { *target-=tree[k]; k++; }
    }
    return k-base;
}
static u32 choose(u64 target) {
    u32 id,local;
    if (mode==SOFTWARE) id=walk(global,BLOCKS,&target);
    else {
        REG[2]=(u32)target;
        REG[7]=(u32)(target>>32);
        u32 result=REG[8];
        id=(result>>12)&127;
        if (id>=blocks || ((result>>19)!= (id==mode))) fail(36,result);
        if (id==mode) {
            hits++;
            local=result&4095;
            goto selected;
        }
        u32 a=REG[9];
        target=a|((u64)REG[10]<<32);
    }
    misses++;
    if (id>=blocks || target>=global[BLOCKS+id]) fail(37,id);
    local=walk(sub+page[id].offset,page[id].base,&target);
selected:
    if (local>=page[id].size || !masses[page[id].first+local]) fail(38,id);
    selections[id]++;
    return page[id].first+local;
}

#ifdef SSA_W7_PROPOSALS
#include "ssab_proposals.h"
#else
static int resident(u32 id) { return id==mode; }
#endif

static u32 result_words(u32 width,u32 rows) {
#ifdef SSA_W7_EXT
    return (3*width*rows+3)/4;
#else
    return width*rows;
#endif
}

#ifdef SSA_W7_INCREMENTAL
#include "ssab_incremental.h"
#endif

static void prepare(void) {
    if (received<3) fail(30,received);
    n=model[0]; m=model[1]; blocks=model[2];
    if (!n || n>D_N || !m || m>D_M || !blocks || blocks>BLOCKS ||
#ifndef SSA_W7_PROPOSALS
        (mode>=blocks && mode!=NO_PIN && mode!=SOFTWARE) ||
#endif
        received!=3+blocks+COEFF+n+9*m || out_cap<result_header()+blocks+result_words(n,slots)) fail(30,m);
#ifdef SSA_W7_PROPOSALS
    for (u32 b=0;b<CACHE;b++) if (pin[b]!=BLOCKS && pin[b]>=blocks) fail(45,b);
#endif
    u32 first=0, offset=0;
    for (u32 b=0; b<blocks; b++) {
        u32 size=model[3+b], base=(resident(b) ? LEAVES : 1);
        if (!size || size>LEAVES || first+size>m) fail(31,b);
        while (base<size) base*=2;
        page[b]=(Block){first,size,base,offset};
        memset(owner+first,b,size);
        offset+=2*base;
        first+=size;
    }
    if (first!=m || offset>4*D_M+2*LEAVES*CACHE) fail(31,first);
    memcpy(coeff,model+3+blocks,sizeof coeff);
    // Bound the signed Horner intermediates even for malformed uploads.
    for (int a=0;a<2;a++) for (int b=0;b<256;b++) for (int k=0;k<3;k++) {
        s64 limit=1ll<<(k==0 ? 45 : k==1 ? 37 : 28);
        if (coeff[a][b][k]<0-limit || coeff[a][b][k]>limit) fail(33,b);
    }
    const u32 *initial=model+3+blocks+COEFF;
    channels=initial+n;
#ifdef SSA_W7_VOLUME
    if (volume_map) {
        memcpy(window_rx,channels,9*m*sizeof(u32));
        for (u32 j=0;j<m;j++) {
            u32 id=(volume_map[j/4]>>(8*(j%4)))&255;
            if (id) window_rx[9*j]=scaled_rate(channels[9*j],volume_scales[id-1],j);
        }
        channels=window_rx;
    }
    if (continuing) {
        for (u32 i=0;i<n;i++) {
            u32 low=counts[0][i], high=low;
            for (u32 k=1;k<slots;k++) {
                u32 x=counts[k][i];
                if (x<low) low=x;
                if (x>high) high=x;
            }
            interval(i,low,high);
        }
    } else
#endif
    {
    for (u32 i=0;i<n;i++) {
        if (initial[i]>MAX_COUNT) fail(32,i);
        interval(i,initial[i],initial[i]);
    }
#ifdef SSA_W7_RESTORE
    if (!warm)
#endif
    for (u32 k=0;k<slots;k++) memcpy(counts[k],initial,4*n);
    }
    memset(clock_at,0,sizeof clock_at);
    memset(global,0,sizeof global);
    memset(sub,0,offset*sizeof(u64));
    memset(masses,0,m*sizeof(u64));
    memset(marked,0,n);
    memset(selections,0,sizeof selections);
    memset(ptr,0,(n+1)*sizeof(u32));
    for (u32 j=0;j<m;j++) {
        const u32 *r=channels+9*j;
        int shift=(int8_t)(r[0]>>24);
        if (shift < -120 || shift>63) fail(32,j);
        for (int k=1;k<=8;k++) {
            if (r[k]==UINT32_MAX) continue;
            u32 i=r[k]&65535;
            if (i>=n || (k!=1 && k!=5 && r[k-1]==UINT32_MAX)) fail(32,j);
            if (k<=4) {
                u32 dec=0;
                for (int h=1;h<k;h++) dec+=((r[h]&65535)==i);
                if (dec!=(r[k]>>16)) fail(32,j);
#ifdef SSA_W7_EXT
                if (dec && (r[k-1]&65535)!=i) fail(32,j);
#endif
                if (!dec) ptr[i+1]++;
            } else {
                int d=(int16_t)(r[k]>>16);
                if (!d || d< -128 || d>127) fail(32,j);
            }
        }
#ifdef SSA_W7_PROPOSALS
        if (mode==PROPOSALS) pack_channel(j,r);
#endif
        update(j,0);
    }
    for (u32 i=0;i<n;i++) { ptr[i+1]+=ptr[i]; cursor[i]=ptr[i]; }
    for (u32 j=0;j<m;j++) for (u32 k=1;k<=4;k++) {
        u32 f=channels[9*j+k];
        if (f<n) edges[cursor[f]++]=j;
    }
#ifdef SSA_W7_PROPOSALS
    if (mode==PROPOSALS) load_pl();
#else
    if (mode!=SOFTWARE) {
        if (REG[0]!=0x55b70101u) fail(39,0);
        REG[1]=mode<blocks ? mode|128 : 0;
        for (u32 k=1;k<BLOCKS;k++) write64(4,k,global[2*k]);
        if (mode<blocks)
            for (u32 k=1;k<LEAVES;k++) write64(5,k,sub[page[mode].offset+2*k]);
    }
#endif
}

static void simulate(void) {
    u32 live=slots, restart=slots, ndirty=0;
    proposals=pauses=scans=repairs=hits=misses=patches=0;
    u64 start=ticks();
    while (live) for (u32 k=0;k<slots;k++) {
        if (k==restart) {
            pauses++;
            for (u32 d=0;d<ndirty;d++) {
                u32 i=dirty[d], mn=MAX_COUNT, mx=0;
                marked[i]=0;
                for (u32 h=0;h<slots;h++) if (clock_at[h]<end) {
                    u32 v=counts[h][i];
                    if (v<mn) mn=v;
                    if (v>mx) mx=v;
                }
                u32 old=hi[i];
                interval(i,mn,mx);
                scans++;
                if (sparse_bounds && old==hi[i]) continue;
                for (u32 e=ptr[i];e<ptr[i+1];e++) { update(edges[e],1); repairs++; }
            }
            restart=slots;
            ndirty=0;
        }
        if (clock_at[k]==end) continue;
        Stream *s=&rng[k];
        u64 total=global[1], dt=total ? wait_ticks(draw(s),total) : UINT64_MAX;
        if (dt>=end-clock_at[k]) { clock_at[k]=end; live--; continue; }
        clock_at[k]+=dt;
        if (!(++proposals & 4095) && (ticks()-start>120ull*400000000 || !proposals)) fail(40,k);
        u32 j=choose(mulhi(draw(s),total));
        u32 *row=counts[k];
        if (mulhi(draw(s),masses[j])>=rate(j,row)) continue;
        events++;
        const u32 *r=channels+9*j;
        for (u32 a=5;a<=8 && r[a]!=UINT32_MAX;a++) {
            u32 i=r[a]&65535;
            u32 v=row[i]+(int16_t)(r[a]>>16);
            if (v>MAX_COUNT) fail(41,i);
            row[i]=v;
            if ((v<lo[i] || v>hi[i] || (sparse_bounds && !v)) && !marked[i]) {
                if (restart==slots) restart=k;
                dirty[ndirty++]=i;
                marked[i]=1;
            }
        }
    }
    drain_ticks=ticks()-start;
}

// The upload spans multiple mailbox jobs. Sequence the chunks by word
// offset and require a matching model ticket and exact length at launch.
#ifdef SSA_W7_EXT
static void run_one(const u32 *a,u32 words) {
#else
static void run_program(const u32 *a,u32 words) {
#endif
    if (nsp || nval || words<4) fail(30,words);
#ifdef SSA_W7_MIG
#ifdef SSA_W7_GUARD
    // Read-only, valid until the next HP setup. Clear unused words
    // when no snapshot is present. Do not disturb the current model.
    if (a[0]==0x57474435u) {
        if (words!=4 || a[1] || a[2] || a[3] || out_cap<8) fail(30,words);
        out[0]=REG[160];
        for (u32 i=1;i<8;i++) out[i]=out[0] ? REG[160+i] : 0;
        nout=8;
        return;
    }
#endif
    if (a[0]==THERMAL) {
        if (words!=4 || a[1]>1 || a[2] || a[3] || out_cap<2) fail(50,4);
        out[0]=temperature_status();
        out[1]=a[1] ? recalibrate(out[0]) : out[0];
        nout=2;
        return;
    }
#endif
#ifdef SSA_W7_BURST
    // [opcode, old ticket, length, old tag x4, new ticket, new tag x4,
    //  (sorted packed reaction index, encoded rate)...]. A stale base is
    // rejected before mutation. A failed update invalidates both tickets.
    if (a[0]==RATES) {
        if (words<14 || (words&1)) fail(42,words);
        if (!reusable || refreshed || a[1]!=token || a[2]!=received ||
            memcmp(identity,a+3,sizeof identity)) fail(43,words);
        for (u32 i=12;i<words;i+=2) {
            int s=(int8_t)(a[i+1]>>24);
            if (a[i]>=m || (i>12 && a[i]<=a[i-2]) || s< -120 || s>63) fail(32,i);
        }
#ifdef SSA_W7_OFFSET
        // Accumulate disjoint edits if several versions are derived
        // before the next PL launch. A cold setup discards rate_end.
        if (!rate_end) memset(edited,0,sizeof edited);
#endif
        received=reusable=list_slots=0;
        // Remove old contributions first so simultaneous changes cannot
        // overflow a partially updated root when the new sum fits.
        u32 *rx=model+3+blocks+COEFF+n;
        for (u32 i=12;i<words;i+=2) {
            rx[9*a[i]]=0;
            update(a[i],0);
        }
        for (u32 i=12;i<words;i+=2) {
            u32 j=a[i], b=owner[j];
            packed[j][3]=rx[9*j]=a[i+1];
            update(j,0);
            changed[b/32]|=1u<<(b%32);
#ifdef SSA_W7_RESTORE
            mark_group(j);
#endif
#ifdef SSA_W7_OFFSET
            edited[j/32]|=1u<<(j%32);
#endif
            if (j>=rate_end) rate_end=j+1;
        }
        token=a[7];
        memcpy(identity,a+8,sizeof identity);
        received=a[2];
        reusable=1;
        records=(words-12)/2;
        return;
    }
#endif
    if (a[0]==STAGE) {
#ifdef SSA_W7_BURST
        rate_end=0;
#endif
#ifdef SSA_W7_DDR_AUTO
        reusable=0;
#endif
        if (words<=3+TAG) fail(42,a[2]);
        if (!a[2]) { received=0; token=a[1]; memcpy(identity,a+3,4*TAG); }
        if (a[1]!=token || a[2]!=received || memcmp(identity,a+3,4*TAG) ||
            words-3-TAG>MODEL_WORDS-received) fail(42,a[2]);
        memcpy(model+received,a+3+TAG,4*(words-3-TAG));
        received+=words-3-TAG;
        records=received;
        return;
    }
    if (a[0]!=RUN || words<8+TAG || a[1]!=token || a[2]!=received || memcmp(identity,a+8,4*TAG)) fail(43,words);
    mode=a[3]; slots=a[4]; scale=a[5]; end=join(a+6);
#ifdef SSA_W7_SPARSE
    u32 policy=(scale>>7)&1;
    scale &= ~128u;
#endif
    u32 extra=0;
#ifdef SSA_W7_PROPOSALS
    if (mode!=SOFTWARE && mode!=PROPOSALS) fail(44,mode);
    extra=mode==PROPOSALS ? (CACHE+3)/4 : 0;
    if (words!=8+TAG+4*slots+extra) fail(44,slots);
#ifdef SSA_W7_PIPE
    if (extra && (a[words-1]>>8)) fail(45,4);
#endif
    for (u32 b=0;b<CACHE;b++) {
        u32 v=extra ? (a[words-extra+b/4]>>(8*(b%4)))&255 : 0;
        if (v && v<128) fail(45,b);
        pin[b]=v ? v-128 : BLOCKS;
        for (u32 i=0;i<b;i++) if (v && pin[i]==pin[b]) fail(45,b);
    }
#endif
    if (!slots || slots>SLOTS || !end || scale>117 || words!=8+TAG+4*slots+extra) fail(44,slots);
    for (u32 k=0;k<slots;k++) {
        rng[k]=(Stream){join(a+8+TAG+4*k),join(a+10+TAG+4*k)};
        if (!(rng[k].a|rng[k].b)) fail(44,k);
    }
#ifdef SSA_W7_SPARSE
    // A changed envelope invalidates the initial mass tree, immutable
    // setup prefix and PS restore list, even on an identical model ticket.
    if (sparse_bounds!=policy) {
        reusable=list_slots=0;
        sparse_bounds=policy;
    }
#endif
    u64 before=ticks();
#ifdef SSA_W7_MIG
    written_lines=0;
    u32 initial_temp=temperature_status();
    if (mode==PROPOSALS && drifted(initial_temp)) recalibrate(initial_temp);
#endif
#ifdef SSA_W7_DDR_AUTO
    // Only a completed job on the same upload can leave reusable tables.
    // Invalidate before any path that can fail via longjmp.
    warm=reusable && mode==PROPOSALS;
#ifdef SSA_W7_INCREMENTAL
    if (continuing && memcmp(pin,last_pin,sizeof pin)) warm=0;
#endif
#ifdef SSA_W7_BURST
    if (!warm) rate_end=0;
#endif
    reusable=0;
#ifdef SSA_W7_INCREMENTAL
    reevaluated=0;
    if (warm && continuing) {
        advance_bounds();
        load_pl();
    } else
#endif
    if (warm && !refreshed && !memcmp(pin,last_pin,sizeof pin)) {
        if (out_cap<result_header()+blocks+result_words(n,slots)) fail(30,m);
        memset(selections,0,sizeof selections);
#ifndef SSA_W7_RESTORE
        // Counts are read back in place. Restore the initial row for broadcast.
        memcpy(counts[0],channels-n,4*n);
#endif
        load_pl();
    } else
#endif
        prepare();
    u64 load=ticks()-before;
#ifdef SSA_W7_PROPOSALS
    if (mode==PROPOSALS) simulate_pl();
    else
#endif
        simulate();
#ifdef SSA_W7_DDR_AUTO
    if (mode==PROPOSALS) {
        memcpy(last_pin,pin,sizeof pin);
#ifdef SSA_W7_RESTORE
        last_slots=slots;
#endif
        reusable=1;
    }
#endif
#ifdef SSA_W7_MIG
    out[18]=initial_temp;
    out[19]=temperature_status();
    out[20]=mode==PROPOSALS ? REG[135] : 0;
    out[21]=written_lines;
#ifdef SSA_W7_PIPE
    out[22]=mode==PROPOSALS ? REG[137] : 0;
#ifdef SSA_W7_FLOW
    for (u32 i=0;i<4;i++) out[23+i]=mode==PROPOSALS ? REG[138+i] : 0;
#ifdef SSA_W7_WIDE
    for (u32 i=0;i<3;i++) out[27+i]=mode==PROPOSALS ? REG[142+i] : 0;
#ifdef SSA_W7_PREFETCH
    for (u32 i=0;i<3;i++) out[30+i]=mode==PROPOSALS ? REG[145+i] : 0;
#ifdef SSA_W7_II2
    for (u32 i=0;i<8;i++) out[33+i]=mode==PROPOSALS ? REG[148+i] : 0;
#endif
#endif
#endif
#endif
#endif
    if (mode==PROPOSALS && drifted(out[19])) {
        // Never publish a result outside the calibration envelope.
        reusable=0;
        fail(51,out[19]);
    }
#endif
    out[0]=proposals; out[1]=pauses; out[2]=scans; out[3]=repairs;
    out[4]=hits; out[5]=misses; out[6]=patches; out[7]=mode;
    out[8]=load; out[9]=load>>32; out[10]=n; out[11]=blocks;
#ifdef SSA_W7_DDR_AUTO
    out[12]=warm;
    out[13]=mode==PROPOSALS ? REG[13] : 0;
#ifdef SSA_W7_DDR_HP
    out[14]=mode==PROPOSALS ? REG[128] : 0;
    out[16]=mode==PROPOSALS ? used*sizeof commands[0] : 0;
    out[17]=mode==PROPOSALS ? reused_list : 0;
#else
    out[14]=mode==PROPOSALS ? refreshed : 0;
#endif
    out[15]=mode==PROPOSALS ? restored : 0;
#endif
#ifdef SSA_W7_OVERLAP
#ifdef SSA_W7_PARALLEL
    for (u32 i=0;i<3;i++) out[41+i]=mode==PROPOSALS ? REG[156+i] : 0;
#endif
#ifdef SSA_W7_RESTORE
    out[44]=mode==PROPOSALS ? pop_writes : 0;
    out[45]=mode==PROPOSALS ? bound_writes : 0;
    out[46]=mode==PROPOSALS ? node_writes : 0;
    out[47]=mode==PROPOSALS ? hot_writes : 0;
#endif
    // Only transfer active pages, with zeros for the software path.
    for (u32 b=0;b<blocks;b++) {
        out[HEADER+b]=mode==PROPOSALS ? REG[512+b] : 0;
        out[HEADER+blocks+b]=mode==PROPOSALS ? REG[640+b] : 0;
    }
#endif
    memcpy(out+result_header(),selections,blocks*4);
    nout=result_header()+blocks;
    records=slots;
#ifdef SSA_W7_EXT
    // Mask per 32 populations followed by its set values. Bound the
    // worst case by switching to dense 24-bit packing on overflow.
    u32 base=nout, limit=base+result_words(n,slots);
    out[10]|=1u<<16;
    for (u32 k=0;k<slots;k++) for (u32 i=0;i<n;i+=32) {
        if (nout==limit) goto dense;
        u32 mask=0, pos=nout++;
        for (u32 b=0;b<32 && i+b<n;b++) if (counts[k][i+b]) {
            if (nout==limit) goto dense;
            mask|=1u<<b;
            out[nout++]=counts[k][i+b];
        }
        out[pos]=mask;
    }
    return;
dense:
    out[10]=n|(2u<<16);
    nout=base;
    u64 buf=0;
    u32 bits=0;
    for (u32 k=0;k<slots;k++) for (u32 i=0;i<n;i++) {
        buf|=(u64)counts[k][i]<<bits;
        bits+=24;
        if (bits>=32) { out[nout++]=buf; buf>>=32; bits-=32; }
    }
    if (bits) out[nout++]=buf;
#else
    for (u32 k=0;k<slots;k++) { memcpy(out+nout,counts[k],4*n); nout+=n; }
#endif
}

#ifdef SSA_W7_EXT
#ifdef SSA_W7_VOLUME
#include "ssab_windows.h"
#ifdef SSA_W7_THIN
#include "ssab_thin.h"
#ifdef SSA_W7_GROUPS
#include "ssab_groups.h"
#endif
#endif
#endif
#ifdef SSA_W7_RESIDENT
#include "ssab_resident.h"
#endif
// Only complete jobs cross the mailbox. The client resumes at the first
// unreturned seed if there is insufficient room for another dense result.
static void run_program(u32 *a,u32 words) {
#ifdef SSA_W7_RESIDENT
    if (words && (a[0]==ACTIVATE || a[0]==STAGE || a[0]==RATES)) {
        resident_command(a,words);
        return;
    }
#endif
#ifdef SSA_W7_COMPILED
    // Read-only probe. Preserve the descriptor list, thinning header and
    // restore state. A real launch independently checks the same identity.
    if (words && a[0]==0x5747443bu) {
        if (words!=3+TAG || !a[2] || a[2]>MODEL_WORDS) fail(42,words);
        records=(a[1]==token && a[2]==received && !memcmp(a+3,identity,sizeof identity));
        nout=0;
        return;
    }
#endif
#ifdef SSA_W7_VOLUME
#ifdef SSA_W7_ENVELOPE
    envelope_table=NULL;
#endif
    if (volume_map) reusable=list_slots=0;
    volume_map=NULL;
    continuing=0;
#ifdef SSA_W7_THIN
#ifdef SSA_W7_GROUPS
    if (words && a[0]==GROUPS) { run_groups(a,words); return; }
#endif
    if (words && a[0]==THIN) { run_thin(a,words); return; }
    if (thin_length) thin_length=reusable=list_slots=0;
#endif
#ifdef SSA_W7_ENVELOPE
    if (words && a[0]==ENVELOPE) { run_volume(a,words); return; }
#endif
    if (words && a[0]==VOLUME) { run_volume(a,words); return; }
#endif
    if (!words || a[0]!=BATCH) { run_one(a,words); return; }
    const u32 stride=8+TAG+4*SLOTS+(CACHE+3)/4;
    if (words<2 || !a[1] || a[1]>16 || words!=2+a[1]*stride) fail(44,words);
    u32 *base=out, cap=out_cap, pos=0, done=0;
    u64 total=0, elapsed=0;
    for (u32 i=0;i<a[1];i++) {
        if (cap-pos<4 || (i && cap-pos<4+result_header()+blocks+result_words(n,SLOTS))) break;
        const u32 *cmd=a+2+i*stride;
        if (cmd[0]!=RUN || cmd[3]!=PROPOSALS || cmd[4]!=SLOTS ||
            memcmp(cmd,a+2,(8+TAG)*4)) fail(44,i);
        out=base+pos+4; out_cap=cap-pos-4;
        nout=0; events=drain_ticks=0;
        run_one(cmd,stride);
        base[pos]=nout; base[pos+1]=events;
        base[pos+2]=drain_ticks; base[pos+3]=drain_ticks>>32;
        pos+=nout+4; total+=events; elapsed+=drain_ticks;
        done+=records;
    }
    if (!done) fail(30,cap);
    out=base; out_cap=cap; nout=pos; records=done;
    events=total; drain_ticks=elapsed;
}
#endif
