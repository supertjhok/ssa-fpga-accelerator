/* Time of a refill job on the board's direct lanes (ssafpga/promise.py).
 *
 *     lane_a jobs IN.bin OUT.bin [THREADS]
 *
 * A slot takes one turn every 64 clocks. A trajectory is a list of records, each with the turns the slot takes before it.
 * One server, the ARM, handles the records of all lanes in the order they arrive. A slot runs on after a grid record,
 * takes the lane's next trajectory after a final record, and waits for the ARM's answer after a pause record.
 * All times in clocks. IN.bin, 8-byte words (integers, then doubles where marked):
 *     lanes per_lane jobs seed exact groups n k nrec | d latency, resume, begin (the ARM's start)
 *     off[n + 1]  turns[nrec]  kind[nrec] (0 final, 1 grid, 2 pause)  | d service[nrec]
 *     per group: order[n], trajectories by total turns; d threshold, scale, shape of the tail above the largest k
 * exact: trajectory i of slot s of lane l is number (64 l + s) n / (64 lanes) + i, and there are no groups.
 * Otherwise job j draws trajectories from group j mod groups. OUT.bin, doubles: per job, end of the last record's
 * handling, last turn of any lane, total service. */
typedef struct { double t; int slot; } JobEv;

static inline void job_push(JobEv *h, int *n, JobEv e) {
    int i = (*n)++;
    while (i > 0 && h[(i - 1) >> 1].t > e.t) { h[i] = h[(i - 1) >> 1]; i = (i - 1) >> 1; }
    h[i] = e;
}

static inline void job_replace(JobEv *h, int n, JobEv e) {      /* the root becomes e */
    int i = 0;
    for (;;) {
        int c = 2 * i + 1;
        if (c >= n) break;
        if (c + 1 < n && h[c + 1].t < h[c].t) ++c;
        if (h[c].t >= e.t) break;
        h[i] = h[c];
        i = c;
    }
    h[i] = e;
}

static inline uint64_t job_rand(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

static int job_main(int argc, char **argv) {
    if (argc < 4) die("usage: lane_a jobs IN.bin OUT.bin [THREADS]");
#ifdef _OPENMP
    if (argc > 4) omp_set_num_threads(atoi(argv[4]));
#endif
    FILE *f = fopen(argv[2], "rb");
    if (!f) die("cannot open the job file");
    int64_t h[9];
    double par[3];
    if (fread(h, 8, 9, f) != 9 || fread(par, 8, 3, f) != 3) die("job file too short");
    const int64_t L = h[0], per = h[1], J = h[2], exact = h[4], G = h[5], n = h[6], k = h[7], R = h[8];
    if (L < 1 || L > 16 || per < 64 || J < 1 || n < 1 || R < n || k < 0 || k > n || (!exact && G < 1) || (exact && n % (64 * L)))
        die("invalid job file");
    int64_t *off = malloc(8 * (n + 1)), *turns = malloc(8 * R), *kind = malloc(8 * R), *order = malloc(8 * n * G + 8);
    double *svc = malloc(8 * R), *tail = malloc(8 * 3 * G + 8), *out = malloc(8 * 3 * J);
    if (!off || !turns || !kind || !order || !svc || !tail || !out) die("cannot allocate the job");
    int ok = fread(off, 8, n + 1, f) == (size_t)n + 1 && fread(turns, 8, R, f) == (size_t)R && fread(kind, 8, R, f) == (size_t)R
        && fread(svc, 8, R, f) == (size_t)R;
    for (int64_t g = 0; g < G; ++g)
        ok = ok && fread(order + g * n, 8, n, f) == (size_t)n && fread(tail + 3 * g, 8, 3, f) == 3;
    fclose(f);
    if (!ok) die("job file too short");
    for (int64_t i = 0; i < n; ++i)
        if (off[i] >= off[i + 1] || off[i + 1] > R || kind[off[i + 1] - 1] != 0) die("a trajectory does not end with a final record");
    for (int64_t i = 0; i < n * G; ++i) if (order[i] < 0 || order[i] >= n) die("invalid order");
    int64_t *total = calloc(n, 8);
    for (int64_t i = 0; i < n; ++i) for (int64_t q = off[i]; q < off[i + 1]; ++q) total[i] += turns[q];
    const int S = (int)(64 * L);
    const int64_t deep = n / S;
    int bad = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(|:bad)
    for (int64_t job = 0; job < J; ++job) {
        JobEv q[1024];
        int64_t at[1024], used[1024], left[16];
        double stretch[1024], busy[16], free_at = par[2], last = 0, work = 0;
        int nq = 0;
        const int64_t g = exact ? 0 : job % G;
        uint64_t rs = (uint64_t)h[3] * 0xD1342543DE82EF95ull + (uint64_t)job * 0x2545F4914F6CDD1Dull + 1;
#define NEXT_TRAJECTORY(s) do { \
            int64_t tr; \
            stretch[s] = 1; \
            if (exact) { \
                if (used[s] >= deep) { bad = 1; tr = 0; } else tr = (int64_t)(s) * deep + used[s]++; \
            } else { \
                double u = (double)(job_rand(&rs) >> 11) * 0x1p-53; \
                tr = order[g * n + (int64_t)(u * (double)n)]; \
                const double *tl = tail + 3 * g; \
                if (tl[1] > 0 && u >= 1 - (double)k / (double)n) { \
                    double v = (1 - u) * (double)n / (double)k; \
                    if (v < 1e-300) v = 1e-300; \
                    double want = fabs(tl[2]) < 1e-6 ? tl[0] - tl[1] * log(v) : tl[0] + tl[1] * (pow(v, -tl[2]) - 1) / tl[2]; \
                    stretch[s] = want / (double)total[tr]; \
                } \
            } \
            at[s] = off[tr]; } while (0)
#define SPAN(s) (64 * (stretch[s] == 1 ? (double)turns[at[s]] : ceil((double)turns[at[s]] * stretch[s])))
        for (int l = 0; l < L; ++l) { left[l] = per - 64; busy[l] = 0; }
        for (int s = 0; s < S; ++s) {
            used[s] = 0;
            NEXT_TRAJECTORY(s);
            job_push(q, &nq, (JobEv){(s & 63) + SPAN(s), s});
        }
        while (nq && !bad) {
            const JobEv e = q[0];
            const int s = e.slot, l = s >> 6;
            const int64_t r = at[s]++;
            double start = e.t + par[0], next = e.t;
            if (start < free_at) start = free_at;
            free_at = start + svc[r];
            work += svc[r];
            last = e.t;
            if (kind[r] == 2) {                      /* the answer waits for the lane's previous one, then for the slot's turn */
                if (free_at < busy[l]) free_at = busy[l];
                const double cmd = free_at + par[1];
                next = (s & 63) + 64 * ceil((cmd - (s & 63)) / 64);
                busy[l] = next;
            } else if (kind[r] == 0) {
                if (left[l] == 0) {
                    const JobEv tailev = q[--nq];
                    if (nq) job_replace(q, nq, tailev);
                    continue;
                }
                --left[l];
                NEXT_TRAJECTORY(s);
            }
            job_replace(q, nq, (JobEv){next + SPAN(s), s});
        }
        out[3 * job] = free_at; out[3 * job + 1] = last; out[3 * job + 2] = work;
    }
    if (bad) die("a slot took more trajectories than the file holds");
    f = fopen(argv[3], "wb");
    if (!f || fwrite(out, 8, 3 * J, f) != (size_t)(3 * J) || fclose(f)) die("cannot write the job times");
    return 0;
}
