/* W3b. The ssair 2 path of hybrid.c. In between stochastic jumps, integrate
 * the NR rule targets and H' = sum(a_j) using Dormand-Prince 5(4). Use the
 * quartic continuous extension for both sample times and the firing root.
 * The discrete counts in w->x stay fixed throughout all trial stages. */
#define ODE_RTOL 1e-9
#define ODE_ATOL 1e-11

static void ode_install(Work *w, const double *y) {
    for (int i = 0; i < NR; ++i)
        (RULE[i].param ? w->P : w->x)[RULE[i].i] = y[i];
}

/* Use raw program values so an invalid stochastic intensity cannot silently
 * disappear from the hazard. A failed internal stage can retry at smaller h. */
static double ode_rates(Work *w, double t) {
    double total = 0;
    for (int j = 0; j < M; ++j) {
        const Rx *r = &R[j];
        double a = r->isprog ? peval(&r->pr, w->x, w->V, w->P, t, w->sl) : cnt_prod(r, w->x);
        if (a && r->nsc) a *= scale(r, w->V, w->P);
        if (!(a >= 0) || !isfinite(a)) return NAN;
        w->a[j] = a;
        total += a;
    }
    return total;
}

static int ode_rhs(Work *w, double t, const double *y, double *dy) {
    ode_install(w, y);
    for (int i = 0; i < NR; ++i) {
        dy[i] = peval(&RULE[i].rhs, w->x, w->V, w->P, t, w->sl);
        if (!isfinite(dy[i])) return 0;
    }
    dy[NR] = ode_rates(w, t);
    return isfinite(dy[NR]);
}

/* Stage 7 evaluates the fifth-order solution at t+h. Compare with the
 * embedded fourth-order method, controlling the largest scaled error. */
static double ode_step(Work *w, double t, double h, const double *y, double *end, double **k) {
    static const double c[] = {0, 1./5, 3./10, 4./5, 8./9, 1, 1};
    static const double a[7][6] = {
        {0},
        {1./5},
        {3./40, 9./40},
        {44./45, -56./15, 32./9},
        {19372./6561, -25360./2187, 64448./6561, -212./729},
        {9017./3168, -355./33, 46732./5247, 49./176, -5103./18656},
        {35./384, 0, 500./1113, 125./192, -2187./6784, 11./84}
    };
    static const double e[] = {71./57600, 0, -71./16695, 71./1920, -17253./339200, 22./525, -1./40};
    if (!ode_rhs(w, t, y, k[0])) die("invalid rate rule derivative or propensity");
    for (int s = 1; s < 7; ++s) {
        for (int i = 0; i <= NR; ++i) {
            double sum = 0;
            for (int j = 0; j < s; ++j) sum += a[s][j] * k[j][i];
            end[i] = y[i] + h * sum;
            if (!isfinite(end[i])) return INFINITY;
        }
        if (!ode_rhs(w, t + c[s] * h, end, k[s])) return INFINITY;
    }
    double error = 0;
    for (int i = 0; i <= NR; ++i) {
        double diff = 0;
        for (int s = 0; s < 7; ++s) diff += e[s] * k[s][i];
        double scale_i = ODE_ATOL + ODE_RTOL * fmax(fabs(y[i]), fabs(end[i]));
        if (!isfinite(diff)) return INFINITY;
        error = fmax(error, fabs(h * diff) / scale_i);
    }
    return error;
}

/* Shampine's continuous extension, in nested form around the two endpoints. */
static double ode_dense(int i, double u, double h, const double *y, const double *end, double **k) {
    double delta = end[i] - y[i], b = h * k[0][i] - delta, c = delta - h * k[6][i] - b;
    double d = h * (-12715105075./11282082432 * k[0][i] + 87487479700./32700410799 * k[2][i]
                    -10690763975./1880347072 * k[3][i] + 701980252875./199316789632 * k[4][i]
                    -1453857185./822651844 * k[5][i] + 69997945./29380423 * k[6][i]);
    return y[i] + u * (delta + (1 - u) * (b + u * (c + (1 - u) * d)));
}

static void ode_sample(Work *w, double u, double h, const double *y, const double *end, double **k, double *z) {
    for (int i = 0; i < NR; ++i) {
        z[i] = u == 1 ? end[i] : ode_dense(i, u, h, y, end, k);
        if (!isfinite(z[i]) || (!RULE[i].param && z[i] < -ODE_ATOL)) die("invalid rate rule state");
    }
    ode_install(w, z);
}

static double ode_threshold(Rng *g) {
    double u;
    do u = unif(g); while (u >= 1);
    return -log(u);
}

static void ode_jump(Work *w, double t, Rng *g) {
    double total = ode_rates(w, t);
    if (!(total > 0) || !isfinite(total)) die("invalid rate at hazard crossing");
    double u = fmin(unif(g) * total, nextafter(total, 0)), acc = 0;
    for (int j = 0; j < M; ++j) {
        acc += w->a[j];
        if (u >= acc) continue;
        for (int q = 0; q < R[j].nnet; ++q) {
            int i = R[j].ns[q];
            w->x[i] += R[j].nd[q];
            if (w->x[i] < 0) die("negative count after stochastic jump");
        }
        return;
    }
    die("no reaction at hazard crossing");
}

static void run_traj_ode(double T, Rng *g, Work *w, Cnt *cnt) {
    traj_init(w, g);
    int n = NR + 1, gi = 0;
    double *y = w->ode, *end = y + n, *z = end + n, *k[7];
    for (int s = 0; s < 7; ++s) k[s] = z + (s + 1) * n;
    for (int i = 0; i < NR; ++i) y[i] = (RULE[i].param ? w->P : w->x)[RULE[i].i];
    y[NR] = 0;
    double t = 0, hmax = T * .01, h = hmax, threshold = ode_threshold(g);
    while (gi < G && grid[gi] == 0) record(w, gi++, 0);
    while (t < T) {
        h = fmin(h, T - t);
        if (!(t + h > t)) die("rate rule step underflow");
        double error = ode_step(w, t, h, y, end, k);
        double factor = error == 0 ? 5 : fmin(5, fmax(.2, .9 * pow(error, -.2)));
        if (error > 1) { h *= factor; continue; }
        ++cnt->steps;
        int fire = end[NR] >= threshold;
        double u = 1;
        if (fire) {
            double lo = 0;
            for (int iter = 0; iter < 128; ++iter) {
                double mid = (lo + u) / 2;
                if (mid == lo || mid == u) break;
                if (ode_dense(NR, mid, h, y, end, k) < threshold) lo = mid;
                else u = mid;
            }
        }
        double stop = u == 1 && h == T - t ? T : t + u * h;
        if (!(stop > t)) die("rate rule firing time underflow");
        while (gi < G && grid[gi] < stop) {
            ode_sample(w, (grid[gi] - t) / h, h, y, end, k, z);
            record(w, gi, grid[gi]);
            ++gi;
        }
        ode_sample(w, u, h, y, end, k, z);
        memcpy(y, z, sizeof(double) * NR);
        y[NR] = fire ? 0 : end[NR];
        t = stop;
        if (fire) {
            ode_jump(w, t, g);
            ++cnt->slow_events;
            threshold = ode_threshold(g);
        }
        /* At a firing the output is right-continuous. */
        while (gi < G && grid[gi] == t) record(w, gi++, t);
        h = fmin(hmax, h * factor);
    }
    if (gi != G) die("rate rule output grid incomplete");
}
