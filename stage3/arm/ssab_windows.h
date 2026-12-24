// One schedule is one transaction. No resumable cursor or partially updated
// base model survives failure. Return a summary of each interval followed
// by the last standard frame, including every slot's final populations.
static void run_volume(const u32 *a,u32 words) {
    if (words<5 || received<3 || !a[1] || a[1]>512 || !a[2] || a[2]>255 ||
        !a[3] || a[3]>D_M || a[3]!=model[1]) fail(44,words);
    const u32 steps=a[1], groups=a[2], prefix=4+(a[3]+3)/4;
    u32 extra=0;
#ifdef SSA_W7_ENVELOPE
    if (a[0]==ENVELOPE) {
        if (groups>3) fail(44,groups);
        envelope_groups=groups;
        extra=1+512*groups;
    }
#endif
    if (words<prefix+extra+groups+5) fail(44,words);
    const u32 *first=a+prefix+extra+groups;
    if (!first[4] || first[4]>SLOTS) fail(44,first[4]);
    const u32 stride=8+TAG+4*first[4]+(CACHE+3)/4;
#ifdef SSA_W7_RESTORE
    const u32 fields=15+RESTORE_FIELDS;
#elif defined(SSA_W7_INCREMENTAL)
    const u32 fields=15;
#else
    const u32 fields=10;
#endif
    const u32 summary=fields*steps;
    if (words!=prefix+steps*(stride+groups+extra) || out_cap<=summary) fail(44,words);
    volume_map=a+4;
    for (u32 j=0;j<a[3];j++)
        if (((volume_map[j/4]>>(8*(j%4)))&255)>groups) fail(44,j);
    u32 *base=out;
    out+=summary;
    out_cap-=summary;
    u64 total=0, elapsed=0;
    for (u32 i=0;i<steps;i++) {
        const u32 *cmd=first+i*(stride+groups+extra);
        if (cmd[0]!=RUN || cmd[3]!=PROPOSALS || memcmp(cmd,first,6*sizeof(u32))) fail(44,i);
        volume_scales=cmd-groups;
#ifdef SSA_W7_ENVELOPE
        if (extra) {
            envelope_table=volume_scales-extra;
            u32 shift=envelope_table[0];
            if (shift>35 || join(cmd+6)!=((u64)1<<(shift+28))) fail(44,i);
            for (u32 j=1;j<extra;j+=2) {
                s64 left=envelope_table[j], right=left+(int32_t)envelope_table[j+1];
                if (left<(1<<27) || right<(1<<27) || right>UINT32_MAX) fail(44,j);
            }
        }
#endif
        continuing=i!=0;
        list_slots=reusable=0;
#ifdef SSA_W7_INCREMENTAL
        // run_one invalidates this reuse hint on calibration or policy change.
        // No reuse across schedule calls or after an interrupted job.
        reusable=continuing;
#endif
        nout=0;
        events=drain_ticks=0;
        run_one(cmd,stride);
        reusable=list_slots=0;
        u32 hash=2166136261u;
        for (u32 k=0;k<slots;k++)
            for (u32 j=0;j<n;j++) hash=(hash^counts[k][j])*16777619u;
        u32 *s=base+fields*i;
        s[0]=events; s[1]=proposals; s[2]=out[8]; s[3]=out[9];
        s[4]=drain_ticks; s[5]=drain_ticks>>32; s[6]=out[18]; s[7]=out[19];
        s[8]=hash; s[9]=repairs;
#ifdef SSA_W7_INCREMENTAL
        s[10]=warm; s[11]=warm ? reevaluated : m; s[12]=restored;
        s[13]=written_lines; s[14]=used;
#ifdef SSA_W7_RESTORE
        memcpy(s+15,out+44,RESTORE_FIELDS*sizeof(u32));
#endif
#endif
        total+=events;
        elapsed+=drain_ticks;
    }
    out=base;
    out_cap+=summary;
    nout+=summary;
    events=total;
    drain_ticks=elapsed;
}
