// v35. A THIN or ENVELOPE command followed by first-stream states for
// additional independent trajectory groups. prog is a private PS copy.
// The mailbox is never used as scratch while the client is waiting.
enum { GROUPS=0x5747443a, MAX_GROUPS=256 };

// Same xoroshiro128** 2^64-step jump as ssa_model.xoroshiro.jump_vigna.
// Each interval consumes one disjoint stream per active slot.
static Stream next_stream(Stream s) {
    const u64 jump[2]={0xdf900294d8f554a5ULL,0x170865df4b3201fcULL};
    Stream r={0,0};
    for (u32 i=0;i<2;i++) {
        for (u64 bits=jump[i],k=0;k<64;bits>>=1,k++) {
            if (bits&1) { r.a^=s.a; r.b^=s.b; }
            draw(&s);
        }
    }
    return r;
}

static void run_groups(u32 *a,u32 words) {
    if (words<7 || !a[1] || a[1]>MAX_GROUPS || a[2]<4 || a[2]>words-3 ||
        words!=3+a[2]+4*(a[1]-1)) fail(44,words);
    u32 count=a[1], length=a[2], *cmd=a+3;
    if (cmd[0]!=THIN && cmd[0]!=ENVELOPE) fail(44,cmd[0]);
    const u32 *starts=cmd+length;
    for (u32 i=0;i<count-1;i++)
        if (!(join(starts+4*i)|join(starts+4*i+2))) fail(44,i);
    if (cmd[0]==ENVELOPE) thin_length=reusable=list_slots=0;
    u32 *base=out, cap=out_cap, pos=0, done=0;
    u64 total=0, elapsed=0;
    for (u32 i=0;i<count;i++) {
        // Only derive offsets after the first group passed all existing
        // command, descriptor, geometry, timing and stream checks.
        if (i) {
            u32 steps=cmd[0]==THIN ? 1 : cmd[1];
#ifdef SSA_W7_RESTORE
            u32 summary=cmd[0]==THIN ? 0 : (15+RESTORE_FIELDS)*steps;
#else
            u32 summary=cmd[0]==THIN ? 0 : 15*steps;
#endif
            u32 worst=summary+result_header()+blocks+result_words(n,slots);
            if (cap-pos<5+worst) break;
            u32 stride=8+TAG+4*slots+(CACHE+3)/4;
            u32 interval=stride+(cmd[0]==THIN ? 0 : 1+513*cmd[2]);
            u32 start=length-stride-(steps-1)*interval+8+TAG;
            Stream s={join(starts),join(starts+2)};
            starts+=4;
            for (u32 w=0;w<steps;w++) {
                u32 *state=cmd+start+w*interval;
                for (u32 k=0;k<slots;k++) {
                    state[0]=s.a; state[1]=s.a>>32;
                    state[2]=s.b; state[3]=s.b>>32;
                    state+=4;
                    if (k+1<slots || w+1<steps) s=next_stream(s);
                }
            }
        }
        if (cap-pos<=5) fail(30,cap);
        out=base+pos+5; out_cap=cap-pos-5;
        nout=records=0; events=drain_ticks=0;
        if (cmd[0]==THIN) run_thin(cmd,length);
        else run_volume(cmd,length);
        if (records!=slots || nout>out_cap) fail(30,i);
        base[pos]=nout; base[pos+1]=events; base[pos+2]=events>>32;
        base[pos+3]=drain_ticks; base[pos+4]=drain_ticks>>32;
        total+=events; elapsed+=drain_ticks; done+=records;
        pos+=nout+5;
    }
    out=base; out_cap=cap; nout=pos; records=done;
    events=total; drain_ticks=elapsed;
}
