// v33. Keep a complete, validated copy of the last thinning configuration.
// Table and class assignments are independent of the model ticket. A change
// to either, or a switch to an ordinary launch, forces a cold reload.
static void run_thin(const u32 *a,u32 words) {
    if (words<5 || received<3 || a[1]!=model[1] || !a[1] || a[1]>D_M ||
        !a[2] || a[2]>3 || a[3]>36) fail(44,words);
    u32 header=4+(a[1]+15)/16, length=header+512*a[2];
    if (words<length+8 || a[length]!=RUN || a[length+3]!=PROPOSALS ||
        ((join(a+length+6)-1)>>(a[3]+27))>1) fail(44,words);
    for (u32 j=0;j<a[1];j++)
        if (((a[4+j/16]>>(2*(j%16)))&3)>a[2]) fail(44,j);
    for (u32 i=header;i<length;i+=2) {
        s64 lower=a[i], upper=lower+(int32_t)a[i+1];
        if (lower<(1<<27) || upper<(1<<27) || upper>UINT32_MAX) fail(44,i);
    }
    if (thin_length!=length || memcmp(thin_cfg,a,4*length)) {
        reusable=list_slots=0;
        memcpy(thin_cfg,a,4*length);
        thin_length=length;
    }
    run_one(a+length,words-length);
}
