// PS trees describe the *start* of the preceding interval. The PL stale
// bitmap records additional changes made by autonomous repair during it.
// Reprice the PS snapshot, then restore the union of both page sets.
static void advance_bounds(void) {
    static u32 pending[D_M/32];
    static uint16_t work[D_M];
    static u64 larger[D_M];
    memset(pending,0,sizeof pending);
    memset(edited,0,sizeof edited);
    memset(selections,0,sizeof selections);
    rate_end=0;
    for (u32 i=0;i<n;i++) {
        u32 low=counts[0][i], high=low, previous=hi[i];
        for (u32 k=1;k<slots;k++) {
            u32 x=counts[k][i];
            if (x<low) low=x;
            if (x>high) high=x;
        }
        interval(i,low,high);
        if (previous==hi[i]) continue;
        for (u32 e=ptr[i];e<ptr[i+1];e++) {
            u32 j=edges[e];
            pending[j/32]|=1u<<(j%32);
        }
    }
    // Always start from the immutable upload. Coefficients never compound.
    const u32 *base=model+3+blocks+COEFF+n;
    for (u32 j=0;j<m;j++) {
        u32 id=(volume_map[j/4]>>(8*(j%4)))&255;
        if (!id) continue;
        u32 c=scaled_rate(base[9*j],volume_scales[id-1],j);
        if (c==window_rx[9*j]) continue;
        window_rx[9*j]=packed[j][3]=c;
        edited[j/32]|=1u<<(j%32);
        pending[j/32]|=1u<<(j%32);
        changed[owner[j]/32]|=1u<<(owner[j]%32);
#ifdef SSA_W7_RESTORE
        mark_group(j);
#endif
        rate_end=j+1;
    }
    // Apply decreases first, avoiding an artificial transient overflow.
    u32 count=0;
    for (u32 w=0;w<(m+31)/32;w++) {
        for (u32 bits=pending[w];bits;bits&=bits-1) {
            u32 j=32*w+__builtin_ctz(bits);
            reevaluated++;
            u64 next=rate(j,hi);
            if (next==masses[j]) continue;
            changed[owner[j]/32]|=1u<<(owner[j]%32);
#ifdef SSA_W7_RESTORE
            mark_group(j);
#endif
            if (next<masses[j]) set_mass(j,next,0);
            else { work[count]=j; larger[count++]=next; }
        }
    }
    for (u32 k=0;k<count;k++) set_mass(work[k],larger[k],0);
}
