// v39. PS tables describe the next launch. The completed PL job reports
// groups touched by autonomous repairs. ARM edits may affect other groups.
enum { RESTORE_FIELDS=4, BOUNDS_MAP=768, SELECTOR_MAP=1024 };
static u64 dirty_groups[BLOCKS];
static u32 reused_list;
#include "ssab_restore_cache.h"
static u32 last_slots, pop_writes, bound_writes, node_writes, hot_writes;

static void mark_group(u32 j) {
    u32 b=owner[j];
    dirty_groups[b]|=1ull<<((j-page[b].first)/64);
}

static void collect_groups(void) {
    pop_writes=bound_writes=node_writes=hot_writes=0;
    plan_streams();
    // For a fresh setup all valid groups must be written. Slot state and
    // the PL maps can be trusted only after successful completion.
    if (!warm) {
        memset(dirty_groups,255,sizeof dirty_groups);
        return;
    }
    for (u32 w=0;w<4;w++) {
        u32 mask=REG[28+w];
        changed[w]|=mask;
        while (mask) {
            u32 b=w*32+__builtin_ctz(mask);
            mask&=mask-1;
            if (b>=blocks) fail(48,b);
            u64 groups=REG[SELECTOR_MAP+2*b];
            if (page[b].size>2048) groups|=(u64)REG[SELECTOR_MAP+2*b+1]<<32;
            // A stale page can never have an empty map. Recover conservatively.
            dirty_groups[b]|=groups ? groups : UINT64_MAX;
        }
    }
    for (u32 b=0;b<blocks;b++) streamed[b]&=dirty_groups[b];
}

static void restore_populations(void) {
    const u32 *initial=model+3+blocks+COEFF;
    u32 mask=UINT32_MAX;
    for (u32 begin=0;begin<n;begin+=32) {
        u32 stop=begin+32<n ? begin+32 : n;
        if (warm && !continuing && !(begin%1024)) mask=REG[BOUNDS_MAP+begin/1024];
        int reload=(mask>>(begin/32%32))&1u;
        for (u32 i=begin;i<stop;i++) {
            if (reload) {
                write64(4,i,lo[i]|((u64)hi[i]<<24));
                bound_writes++;
            }
            if (continuing) {
                // A warm interval starts at the exact PL endpoint.
                if (!warm) for (u32 k=0;k<slots;k++) {
                    emit(16,counts[k][i]);
                    emit(3,(k<<ADDR_BITS)|i);
                    pop_writes++;
                }
                continue;
            }
            // counts contains the full previous readback, including slot 0.
            // Disabled slots have no usable readback when a batch grows.
            u32 target=initial[i];
            int sent=0;
            for (u32 k=0;k<slots;k++) {
                if (warm && k<last_slots && counts[k][i]==target) continue;
                if (!sent) { emit(16,target); sent=1; }
                emit(3,(k<<ADDR_BITS)|i);
                pop_writes++;
            }
        }
    }
}

// Store only the left sum of each reachable node. Propagate changed
// blocks to their parents, writing exactly the affected left children.
static void restore_root(void) {
    u32 affected[8]={0};
    for (u32 w=0;w<4;w++) affected[4+w]=warm ? changed[w] : UINT32_MAX;
    for (u32 level=BLOCKS,width=blocks;level>1;level/=2,width=(width+1)/2) {
        for (u32 k=level;k<level+width;k+=2) {
            u32 pair=(affected[k/32]>>(k%32))&3;
            if (!pair) continue;
            u32 node=k/2;
            if (pair&1) { write64(5,node,global[k]); node_writes++; }
            affected[node/32]|=1u<<(node%32);
        }
    }
}

static void restore_bank(u32 bank) {
    u32 id=pin[bank], base=bank<<12;
    Block p=page[id];
    int fill=!warm || last_pin[bank]!=id;
    u64 groups=fill ? UINT64_MAX : dirty_groups[id];
    if (!groups) return;
    // Levels above a 64-leaf subtree. A right-only change cannot
    // affect the stored left sum. Avoid shifts by 64 at the root.
    for (u32 level=1;level<64;level*=2) {
        u32 span=64/level;
        u64 left=(1ull<<(span/2))-1;
        for (u32 k=0;k*span*64<p.size;k++) if ((groups>>(k*span))&left) {
            u32 node=level+k;
            write64(6,base|node,sub[p.offset+2*node]);
            node_writes++;
        }
    }
    for (u32 first=0;first<p.size;first+=64) {
        if (!((groups>>(first/64))&1)) continue;
        if ((streamed[id]>>(first/64))&1) {
            hot_writes+=64;
            node_writes+=63;
            continue;
        }
        u32 stop=first+64<p.size ? first+64 : p.size;
        for (u32 width=64;width>=2;width/=2) {
            u32 node=(LEAVES+first)/width;
            for (u32 k=first;k<stop;k+=width,node++) {
                write64(6,base|node,sub[p.offset+2*node]);
                node_writes++;
            }
        }
        for (u32 k=first;k<stop;k++) {
            u32 j=p.first+k;
            if (fill || (rate_end && ((edited[j/32]>>(j%32))&1)))
                load_rx(7,base|k,j);
            else {
                // Command 35 writes the hot mass only. The descriptor
                // survives autonomous repair and remains valid in this bank.
                emit(20,masses[j]);
                emit(21,masses[j]>>32);
                emit(35,base|k);
            }
            hot_writes++;
        }
    }
}
