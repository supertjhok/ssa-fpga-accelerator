// v37. Packed model slots in PS DDR, outside the 0x02000000 command
// buffer and below the 0x08000000 output buffer. Only the active slot
// can have live PL tables. A slot with zero length is never a hit.
enum { ACTIVATE=0x5747443cu, BANKS=16 };
typedef struct { u32 ticket, words, tag[TAG]; u64 used_at; } ModelEntry;
static ModelEntry bank[BANKS];
static u64 generation;
static u32 active;
#if defined(W7_CAPTURE) || defined(W7_ACTIVITY)
static u32 storage[BANKS][MODEL_WORDS];
#else
#define storage ((u32 (*)[MODEL_WORDS])0x03000000u)
_Static_assert(BANKS*MODEL_WORDS*4 <= 0x05000000u,"model pool overlaps output");
#endif

static u32 find_model(u32 ticket,u32 size,const u32 *tag) {
    for (u32 i=0;i<BANKS;i++)
        if (size && bank[i].words==size && bank[i].ticket==ticket &&
            !memcmp(bank[i].tag,tag,sizeof identity)) return i;
    return BANKS;
}

static u32 victim(u32 keep) {
    u32 best=BANKS;
    for (u32 i=0;i<BANKS;i++) if (i!=keep) {
        if (!bank[i].words) return i;
        if (best==BANKS || bank[i].used_at<bank[best].used_at) best=i;
    }
    return best;
}

static void cold_model(u32 i) {
    active=i; model=storage[i];
    token=bank[i].ticket; received=bank[i].words;
    memcpy(identity,bank[i].tag,sizeof identity);
    thin_length=reusable=list_slots=rate_end=continuing=0;
    volume_map=envelope_table=NULL;
}

static void publish_model(void) {
    u32 old=find_model(token,received,identity);
    if (old<BANKS) bank[old].words=0;
    bank[active].ticket=token;
    memcpy(bank[active].tag,identity,sizeof identity);
    bank[active].used_at=++generation;
    bank[active].words=received;
}

static void resident_command(const u32 *a,u32 words) {
    if (nsp || nval || words<4) fail(30,words);
    if (a[0]==ACTIVATE) {
        if (words!=3+TAG || !a[2] || a[2]>MODEL_WORDS) fail(42,words);
        u32 i=find_model(a[1],a[2],a+3);
        records=0; nout=0;
        if (i==BANKS) return;
        records=i==active ? 1 : 2;
        if (i!=active) cold_model(i);
        bank[i].used_at=++generation;
        return;
    }
    if (a[0]==STAGE) {
        if (words<=3+TAG) fail(42,words);
        if (!a[2]) {
            u32 i=victim(BANKS);
            bank[i].words=0;
            cold_model(i);
        } else if (!model || bank[active].words) fail(42,a[2]);
        run_one(a,words);
        if (received>=3) {
            u32 x=model[0],y=model[1],b=model[2];
            if (!x || x>D_N || !y || y>D_M || !b || b>BLOCKS ||
                received>3+b+COEFF+x+9*y) fail(30,received);
            if (received==3+b+COEFF+x+9*y) publish_model();
        }
        return;
    }
    // Copy on write keeps the source available across trials, including
    // failures. Validate every edit before retiring any destination.
    if (words<14 || (words&1)) fail(42,words);
    u32 src=find_model(a[1],a[2],a+3);
    if (src==BANKS) fail(43,words);
    u32 *base=storage[src];
    for (u32 i=12;i<words;i+=2) {
        int shift=(int8_t)(a[i+1]>>24);
        if (a[i]>=base[1] || (i>12 && a[i]<=a[i-2]) || shift< -120 || shift>63)
            fail(32,i);
    }
    u32 fast=src==active && reusable && !refreshed && !volume_map;
    bank[src].used_at=++generation;
    u32 dst=victim(src);
    bank[dst].words=0;
    memcpy(storage[dst],base,4*a[2]);
    if (fast) {
        active=dst; model=storage[dst];
        channels=model+3+blocks+COEFF+n;
        // The existing two-pass updater removes old masses first and
        // marks edited blocks and the affected DDR descriptors for repair.
        run_one(a,words);
    } else {
        cold_model(dst);
        u32 *rx=model+3+model[2]+COEFF+model[0];
        for (u32 i=12;i<words;i+=2) rx[9*a[i]]=a[i+1];
        token=a[7]; received=a[2];
        memcpy(identity,a+8,sizeof identity);
        records=(words-12)/2;
    }
    publish_model();
}
