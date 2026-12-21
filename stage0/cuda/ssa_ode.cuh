// W3b. CUDA variant of study/hybrid_ode.h. Included by ssa_ir.cu for
// -DSSA_IR_ODE. One Philox subsequence per trajectory, independent of
// batching, sample grid and watchdog launch boundaries.
constexpr double ODE_RTOL = 1e-9, ODE_ATOL = 1e-11;

// Dormand-Prince 5(4). Every active thread reads the same stage weights.
__constant__ double ode_c[7] = {0, 1./5, 3./10, 4./5, 8./9, 1, 1};
__constant__ double ode_a[7][6] = {
    {0},
    {1./5},
    {3./40, 9./40},
    {44./45, -56./15, 32./9},
    {19372./6561, -25360./2187, 64448./6561, -212./729},
    {9017./3168, -355./33, 46732./5247, 49./176, -5103./18656},
    {35./384, 0, 500./1113, 125./192, -2187./6784, 11./84}
};
__constant__ double ode_e[7] = {71./57600, 0, -71./16695, 71./1920, -17253./339200, 22./525, -1./40};

__device__ double ode_threshold(Thr& h) {
    double u;
    do u = unif(h); while (u >= 1);
    return -log(u);
}

__device__ void ode_install(const DM& d, int k, const double* y) {
    for (int i = 0; i < d.nr; ++i) {
        Rule r = d.rules[i];
        if (r.param) PP(r.idx) = y[i];
        else X(r.idx) = y[i];
    }
}

// Evaluate raw intensities. Never silently clip an invalid law or freeze a
// parameter scale at the start of the current step.
__device__ double ode_rates(const DM& d, int k, Thr& h, double t, bool save) {
    double total = 0;
    for (int j = 0; j < d.M; ++j) {
        double a;
        if (d.isprog[j]) a = peval(d, k, d.rprog[j], h.V, t, h, false);
        else {
            a = cnt_prod(d, k, j);
            if (a) for (int q = d.sc_off[j]; q < d.sc_off[j + 1]; ++q)
                a *= pow(d.sc_k[q] ? PP(d.sc_i[q]) : h.V[d.sc_i[q]], d.sc_e[q]);
        }
        if (!(a >= 0) || !isfinite(a)) return CUDART_NAN;
        total += a;
        if (save) AA(j) = a;
    }
    return total;
}

__device__ bool ode_rhs(const DM& d, int k, Thr& h, double t, const double* y, double* dy) {
    ode_install(d, k, y);
    for (int i = 0; i < d.nr; ++i) {
        dy[i] = peval(d, k, d.rules[i].rhs, h.V, t, h, false);
        if (!isfinite(dy[i])) return false;
    }
    dy[d.nr] = ode_rates(d, k, h, t, false);
    return isfinite(dy[d.nr]);
}

// Shampine's quartic continuous extension. The last component is the total
// integrated propensity H, so the same interpolation locates the firing.
template<int D>
__device__ double ode_dense(int i, double u, double dt, const double* y, const double* end, double (*a)[D]) {
    double delta = end[i] - y[i], b = dt * a[0][i] - delta, c = delta - dt * a[6][i] - b;
    double v = dt * (-12715105075./11282082432 * a[0][i] + 87487479700./32700410799 * a[2][i]
                     -10690763975./1880347072 * a[3][i] + 701980252875./199316789632 * a[4][i]
                     -1453857185./822651844 * a[5][i] + 69997945./29380423 * a[6][i]);
    return y[i] + u * (delta + (1 - u) * (b + u * (c + (1 - u) * v)));
}

template<int D>
__device__ bool ode_sample(const DM& d, int k, double u, double dt, double* y, const double* end,
                           double (*a)[D], bool accept) {
    for (int i = 0; i < d.nr; ++i) {
        double z = u == 1 ? end[i] : ode_dense(i, u, dt, y, end, a);
        Rule r = d.rules[i];
        if (!isfinite(z) || (!r.param && z < -ODE_ATOL)) return false;
        if (r.param) PP(r.idx) = z;
        else X(r.idx) = z;
        if (accept) y[i] = z;
    }
    return true;
}

__device__ bool ode_jump(const DM& d, int k, Thr& h, double t) {
    double total = ode_rates(d, k, h, t, true);
    if (!(total > 0) || !isfinite(total)) return false;
    double u = fmin(unif(h) * total, nextafter(total, 0.)), acc = 0;
    for (int j = 0; j < d.M; ++j) {
        acc += AA(j);
        if (u >= acc) continue;
        for (int q = d.net_off[j]; q < d.net_off[j + 1]; ++q) {
            int i = d.net_s[q];
            X(i) += d.net_d[q];
            if (X(i) < 0) return false;
        }
        return true;
    }
    return false;
}

// D includes the hazard. Specialize the common one-rule case to keep
// short stage vectors local. The generic variant only evaluates live rules.
template<int D>
__global__ void k_ode(DM d, unsigned long long seed, long long first, bool init, int trials,
                      int* active, int* bad) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= d.K || (!init && d.done[k])) return;
    Thr h;
    double y[D], end[D], stage[7][D];
    const int nr = D == 2 ? 1 : d.nr;
    const double hmax = .01 * d.T;
    for (int c = 0; c < d.NC; ++c) h.V[c] = d.csize[c];
    double t, dt, threshold;
    int gi;
    unsigned long long fired, steps;
    if (init) {
        curand_init(seed, first + k, 0, &h.st);
        for (int i = 0; i < d.N; ++i) X(i) = d.x0[i];
        for (int i = 0; i < d.NP; ++i) PP(i) = d.P0[i];
        gi = 0; t = 0; dt = hmax; y[nr] = 0; threshold = ode_threshold(h);
        fired = steps = 0;
        while (gi < d.G && d.grid[gi] == 0) record(d, k, gi++, 0, h);
    } else {
        h.st = d.rng[k]; t = d.t[k]; dt = d.wst[k]; threshold = d.wend[k]; y[nr] = d.A[k];
        gi = d.gi[k]; fired = d.fired[k]; steps = d.cand[k];
    }
    for (int i = 0; i < nr; ++i) {
        Rule r = d.rules[i];
        y[i] = r.param ? PP(r.idx) : X(r.idx);
    }
    for (int iter = 0; iter < trials && t < d.T; ++iter) {
        dt = fmin(dt, d.T - t);
        if (!(t + dt > t)) { atomicCAS(bad, 0, 1); return; }
        if (!ode_rhs(d, k, h, t, y, stage[0])) { atomicCAS(bad, 0, 2); return; }
        bool valid = true;
        for (int s = 1; s < 7 && valid; ++s) {
            for (int i = 0; i <= nr; ++i) {
                double sum = 0;
                for (int j = 0; j < s; ++j) sum += ode_a[s][j] * stage[j][i];
                end[i] = y[i] + dt * sum;
                valid &= isfinite(end[i]);
            }
            if (valid) valid = ode_rhs(d, k, h, t + ode_c[s] * dt, end, stage[s]);
        }
        if (!valid) { dt *= .2; continue; }
        double error = 0;
        for (int i = 0; i <= nr; ++i) {
            double diff = 0;
            for (int s = 0; s < 7; ++s) diff += ode_e[s] * stage[s][i];
            double scale = ODE_ATOL + ODE_RTOL * fmax(fabs(y[i]), fabs(end[i]));
            error = isfinite(diff) ? fmax(error, fabs(dt * diff) / scale) : CUDART_INF;
        }
        double factor = error == 0 ? 5 : fmin(5., fmax(.2, .9 * pow(error, -.2)));
        if (error > 1) { dt *= factor; continue; }
        ++steps;
        bool fire = end[nr] >= threshold;
        double u = 1;
        if (fire) {
            double lo = 0;
            for (int j = 0; j < 128; ++j) {
                double mid = (lo + u) / 2;
                if (mid == lo || mid == u) break;
                if (ode_dense(nr, mid, dt, y, end, stage) < threshold) lo = mid;
                else u = mid;
            }
        }
        double stop = u == 1 && dt == d.T - t ? d.T : t + u * dt;
        if (!(stop > t)) { atomicCAS(bad, 0, 1); return; }
        while (gi < d.G && d.grid[gi] < stop) {
            if (!ode_sample(d, k, (d.grid[gi] - t) / dt, dt, y, end, stage, false)) {
                atomicCAS(bad, 0, 3); return;
            }
            record(d, k, gi, d.grid[gi], h);
            ++gi;
        }
        if (!ode_sample(d, k, u, dt, y, end, stage, true)) { atomicCAS(bad, 0, 3); return; }
        t = stop;
        y[nr] = fire ? 0 : end[nr];
        if (fire) {
            if (!ode_jump(d, k, h, t)) { atomicCAS(bad, 0, 4); return; }
            ++fired;
            threshold = ode_threshold(h);
        }
        while (gi < d.G && d.grid[gi] == t) record(d, k, gi++, t, h);
        dt = fmin(hmax, dt * factor);
    }
    d.fired[k] = fired; d.cand[k] = steps; d.done[k] = t >= d.T;
    if (t < d.T) {
        // A launch may end on a rejected trial. Restore all accepted state.
        ode_install(d, k, y);
        d.rng[k] = h.st; d.t[k] = t; d.wst[k] = dt; d.wend[k] = threshold;
        d.A[k] = y[nr]; d.gi[k] = gi;
        atomicAdd(active, 1);
    } else if (gi != d.G) atomicCAS(bad, 0, 5);
}

int main(int argc, char** argv) {
    if (argc == 2 && !strcmp(argv[1], "--rate-rules")) { puts("ssair 2"); return 0; }
    if (argc < 4 || argc > 6) die("usage: ssa_ode MODEL.txt T_END N_TRAJ [SEED] [BATCH]");
    HModel m = load(argv[1]);
    double T = atof(argv[2]);
    long long nt = atoll(argv[3]);
    unsigned long long seed = argc > 4 ? strtoull(argv[4], nullptr, 10) : 12345ULL;
    if (nt < 1 || !std::isfinite(T) || fabs(T - m.grid.back()) > 1e-9 * std::max(1., T))
        die("requires positive trajectory count and output grid ending at T");
    int mb = mom_batches();
    if ((long long)m.N + m.NO > INT_MAX / mb / m.G) die("output grid too large");
    int nv = m.N + m.NO, ng = nv * m.G;
    // Keep state and records under a gigabyte and avoid oversized watchdog launches.
    size_t bytes = 8 * ((size_t)ng + m.N + m.NP + m.M + 12) + sizeof(curandStatePhilox4_32_10_t);
    long long batch = argc > 5 ? atoll(argv[5]) : 65536;
    if (batch < 1) die("batch must be positive");
    int b = (int)std::min({nt, batch, 65536LL, std::max(1LL, (long long)(1.e9 / bytes))});
    CK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    cudaDeviceProp gpu; CK(cudaGetDeviceProperties(&gpu, 0));
    DM d{};
    d.N = m.N; d.M = m.M; d.NC = m.NC; d.NP = m.NP; d.NO = m.NO; d.G = m.G;
    d.T = m.grid.back(); d.nr = (int)m.rules.size(); d.rules = up(m.rules);
    d.ops = up(m.ops); d.obs = up(m.obs); d.rprog = up(m.rprog); d.grid = up(m.grid);
    d.x0 = up(m.x0); d.P0 = up(m.P0); d.csize = up(m.csize); d.c = up(m.c); d.isprog = up(m.isprog);
    d.re_off = up(m.re_off); d.re_s = up(m.re_s); d.re_n = up(m.re_n);
    d.sc_off = up(m.sc_off); d.sc_k = up(m.sc_k); d.sc_i = up(m.sc_i); d.sc_e = up(m.sc_e);
    d.net_off = up(m.net_off); d.net_s = up(m.net_s); d.net_d = up(m.net_d);
    d.x = alloc<double>((size_t)m.N * b); d.P = alloc<double>((size_t)m.NP * b);
    d.a = alloc<double>((size_t)m.M * b); d.rec = alloc<double>((size_t)ng * b);
    d.t = alloc<double>(b); d.wst = alloc<double>(b); d.wend = alloc<double>(b); d.A = alloc<double>(b);
    d.gi = alloc<int>(b); d.done = alloc<int>(b); d.rng = alloc<curandStatePhilox4_32_10_t>(b);
    d.fired = alloc<unsigned long long>(b); d.cand = alloc<unsigned long long>(b);
    int* flags = alloc<int>(2);
    std::vector<double> values((size_t)ng * b);
    std::vector<unsigned long long> counts(b);
    Mom* mom = mom_new(mb * ng);
    unsigned long long fired = 0, steps = 0;
    long long launches = 0;
    int trials = 16;
    puts("@@ENERGY_START"); fflush(stdout);
    auto start = std::chrono::steady_clock::now();
    for (long long first = 0; first < nt; first += b) {
        d.K = (int)std::min<long long>(b, nt - first);
        int gr = (d.K + 127) / 128;
        bool init = true;
        int status[2];
        do {
            auto tick = std::chrono::steady_clock::now();
            CK(cudaMemset(flags, 0, sizeof(status)));
            if (d.nr == 1) k_ode<2><<<gr, 128>>>(d, seed, first, init, trials, flags, flags+1);
            else k_ode<MAX_RULES + 1><<<gr, 128>>>(d, seed, first, init, trials, flags, flags+1);
            CK(cudaGetLastError());
            CK(cudaMemcpy(status, flags, sizeof(status), cudaMemcpyDeviceToHost));
            switch (status[1]) {
                case 1: die("rate rule step underflow");
                case 2: die("invalid derivative or stochastic propensity");
                case 3: die("invalid continuous state");
                case 4: die("invalid stochastic jump");
                case 5: die("output grid incomplete");
            }
            ++launches;
            init = false;
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - tick).count();
            if (elapsed < .02 && trials < 512) trials *= 2;
            else if (elapsed > .2 && trials > 1) trials /= 2;
        } while (status[0]);
        if (ng) CK(cudaMemcpy(values.data(), d.rec, sizeof(double) * (size_t)ng * d.K, cudaMemcpyDeviceToHost));
        for (int k = 0; k < d.K; ++k) {
            Mom* row = mom + (size_t)((first+k) % mb) * ng;
            for (int i = 0; i < ng; ++i) {
                double value = values[(size_t)i * d.K + k];
                if (!std::isfinite(value)) die("non-finite rate rule output or observable");
                mom_add(row + i, value);
            }
        }
        CK(cudaMemcpy(counts.data(), d.fired, sizeof(unsigned long long) * d.K, cudaMemcpyDeviceToHost));
        for (int k = 0; k < d.K; ++k) fired += counts[k];
        CK(cudaMemcpy(counts.data(), d.cand, sizeof(unsigned long long) * d.K, cudaMemcpyDeviceToHost));
        for (int k = 0; k < d.K; ++k) steps += counts[k];
    }
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    puts("@@ENERGY_STOP"); fflush(stdout);
    Mom* last = mom_new(m.N);
    for (int i = 0; i < mb; ++i) mom_merge_all(last, mom + (size_t)i * ng + ng - nv, m.N);
    printf("{\"engine\":\"cuda_ode\",\"mode\":\"rate_rules\",\"gpu\":\"%s\",\"species\":%d,\"reactions\":%d,"
           "\"trajectories\":%lld,\"seed\":%llu,\"t_end\":%.17g,\"batch\":%d,\"launches\":%lld,\"grid\":%d,\"values\":%d,"
           "\"ode_rtol\":%.17g,\"ode_atol\":%.17g,\"ode_events\":%llu,\"events\":%llu,\"ode_steps\":%llu,"
           "\"sim_wall_s\":%.9g,\"mean\":[",
           gpu.name, m.N, m.M, nt, seed, d.T, b, launches, m.G, nv, ODE_RTOL, ODE_ATOL, fired, fired, steps, wall);
    for (int i = 0; i < m.N; ++i) printf("%s%.17g", i ? "," : "", last[i].mean);
    printf("],\"var\":[");
    for (int i = 0; i < m.N; ++i) printf("%s%.17g", i ? "," : "", last[i].M2 / nt);
    printf("]");
    if (mom_wanted()) mom_print_b(stdout, mom, ng, mb);
    puts("}");
    return 0;
}
