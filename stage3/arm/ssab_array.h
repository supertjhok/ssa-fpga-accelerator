/* W7 v8-v10. Read one lane per mailbox reply. The PL holds every completed
 * count bank until the next model load. No input program is reused after
 * the first response, which may overlap the mailbox program area. */
enum { ARRAY_HEADER = 24, FETCH = 0x57475047 };
#ifdef SSA_W7_FIVE
enum { LANES = 5, STATUS_BITS = 6 };
#ifdef SSA_W7_AUTO
#define ARRAY_ID 0x55b60501u
#elif defined(SSA_W7_SHARED)
#define ARRAY_ID 0x55b50502u
#else
#define ARRAY_ID 0x55b50501u
#endif
#else
enum { LANES = 4, STATUS_BITS = 8 };
#define ARRAY_ID 0x55b40401u
#endif
static Service stats[LANES];
static u64 elapsed[LANES], servicing[LANES], load_ticks, run_ticks;
static u32 ticket, active, species;

static void reply(u32 index) {
    if (index >= active || out_cap < ARRAY_HEADER + SLOTS*species) fail(14,index);
    Service *s = &stats[index];
    REG = PAGE(index);
    u64 before = ticks();
    out[0] = REG[2];
    out[1] = REG[3];
    out[2] = REG[4];
    out[3] = s->pauses;
    out[4] = s->scans;
    out[5] = s->updates;
    out[6] = index;
    out[7] = first[species];
    for (u32 i=0; i<species; i++) {
        REG[9] = i;
        for (u32 k=0; k<SLOTS; k++) out[ARRAY_HEADER+k*species+i] = REG[64+k];
    }
    put64(out+8,load_ticks);
    put64(out+10,run_ticks);
    put64(out+12,ticks()-before);
    put64(out+14,s->scan_ticks);
    put64(out+16,s->repair_ticks);
    put64(out+18,elapsed[index]);
    out[20] = ticket;
    out[21] = active;
    put64(out+22,servicing[index]);
    nout = ARRAY_HEADER+SLOTS*species;
    events = out[2];
    records = SLOTS;
    drain_ticks = run_ticks;
}

static void run_program(const u32 *a, u32 words) {
    if (nsp || nval) fail(1,words);
    if (words == 3 && a[0] == FETCH) {
        if (a[1] != ticket || !active) fail(14,a[1]);
        reply(a[2]);
        return;
    }
    active = 0; // invalidate previous pages even if this model is rejected
    if (words < 6) fail(1,words);
    u32 n = a[0], m = a[1], lanes = a[5];
    u32 automatic_service = 0;
#ifdef SSA_W7_AUTO
    automatic_service = lanes & 256;
    lanes &= ~256u;
#endif
    if (!lanes || lanes>LANES || !n || n>N || !m || m>P ||
        words != 6+4*SLOTS*lanes+n+4*m || out_cap < ARRAY_HEADER+SLOTS*n ||
        a[2]>117 || !(a[3] | a[4])) fail(1,m);
    u32 busy_mask = 0;
    for (u32 l=0; l<LANES; l++) {
        if (PAGE(l)[0] != ARRAY_ID) fail(5,l);
        busy_mask |= 25u << (STATUS_BITS*l);
    }
    // A rejected job can leave another lane finishing a proposal burst.
    // Never initialize over a live lane or resume a failed job.
    u64 before = ticks();
    while (PAGE(15)[1] & busy_mask)
        if (ticks()-before > 8000000000ull) fail(5,LANES);
    const u32 *x = a+6+4*SLOTS*lanes;
    desc = x+n;
    u64 begin = ticks();
    memset(tree,0,sizeof tree);
    memset(dirty,0,sizeof dirty);
    memset(stats,0,sizeof stats);
    memset(servicing,0,sizeof servicing);
    REG = PAGE(15);
    send(2,a[2],a[3] | ((u64)a[4]<<32));
    dependencies(n,m);
    if (automatic_service) for (u32 i=0; i<n; i++) {
        REG[16] = first[i] | (first[i+1]<<15);
        REG[15] = i;
    }
    for (u32 e=0; e<first[n]; e++) REG[13] = (edges[e]<<14) | e;
    load_model(x,n,m);
    for (u32 l=0; l<lanes; l++) {
        REG = PAGE(l);
        for (u32 k=0; k<SLOTS; k++) {
            for (u32 i=0; i<4; i++) REG[16+i] = a[6+4*(l*SLOTS+k)+i];
            REG[3] = k;
        }
    }
    u32 pending = (1u<<lanes)-1;
    REG = PAGE(15);
    u64 run = ticks();
    send(1,pending | automatic_service,tree[1]);
    while (pending) {
        // The status snapshot identifies stopped lanes. Service each
        // once per pass, even if another lane immediately stops again.
        u32 status = PAGE(15)[1];
        u64 now = ticks();
        if (now-run > 8000000000ull) fail(6,pending);
        for (u32 l=0; l<lanes; l++,status>>=STATUS_BITS) {
            if (!(pending & (1u<<l)) || (status & 1)) continue;
            if (status & 4) fail(automatic_service ? 13 : 7,l);
            if (status & 2) {
                elapsed[l] = now-run;
                pending &= ~(1u<<l);
                continue;
            }
            REG = PAGE(l);
            if (automatic_service) fail(8,l);
            u64 start = ticks();
            service_pause(&stats[l],n,1,1);
            REG[14] = 0;
            servicing[l] += ticks()-start;
        }
    }
    run_ticks = ticks()-run;
    if (automatic_service) for (u32 l=0; l<lanes; l++) {
        REG = PAGE(l);
        stats[l].pauses = REG[20];
        stats[l].scans = REG[21];
        stats[l].updates = REG[22];
        // PL cycles at 200 MHz, exported as 400 MHz global timer ticks.
        stats[l].scan_ticks = 2ull*REG[23];
        stats[l].repair_ticks = 2ull*REG[24];
    }
    load_ticks = run-begin;
    species = n;
    ticket = MB[W_CMD_SEQ];
    active = lanes;
    reply(0);
}
