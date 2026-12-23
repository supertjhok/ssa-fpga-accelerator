// Normalize the exact product of two 24-bit significands, round once.
enum { VOLUME=0x57474437 };
static u32 scaled_rate(u32 rate,u32 factor,u32 j) {
    u32 a=rate&MAX_COUNT, b=factor&MAX_COUNT;
    if (!a) return rate;
    if (a<0x800000 || b<0x800000) fail(32,j);
    u64 x=(u64)a*b;
    int drop=(x>>47) ? 24 : 23;
    u32 q=(x+((u64)1<<(drop-1)))>>drop;
    int shift=(int8_t)(rate>>24)+(int8_t)(factor>>24)+drop;
    if (q>MAX_COUNT) { q>>=1; shift++; }
    if (shift< -120 || shift>63) fail(32,j);
    return q|((u32)shift<<24);
}
