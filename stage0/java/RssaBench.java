// Stage-0 reference baseline: ensembles of RSSALib simulators (V. H. Thanh, GPL-3.0), timed and counted.
//
// RSSALib runs one trajectory per simulator object. This driver runs N_TRAJ of them on a fixed thread
// pool (each thread owns its simulator; a model is loaded once per trajectory, outside the timed window),
// and reads each algorithm's private counters by reflection:
//   firing      - reactions fired (all algorithms)          -> "events"
//   totalTrial  - candidates drawn (RSSA family)            -> acceptance = firing / totalTrial
//   updateStep  - firings that left a fluctuation interval  -> bound recomputations (RSSA family)
// Each trajectory's java.util.Random is replaced by new Random(seed * 1_000_003 + i), so runs are
// reproducible. (java.util.Random is a 48-bit LCG: adequate for timing, not for production statistics.)
//
// Usage:
//   java -cp RSSALib.jar;. RssaBench MODEL.txt METHOD T_END N_TRAJ THREADS [SEED]
//     METHOD: RSSA | RSSA_CR | RSSA_Binary | RSSA_Lookup | PRSSA | DM | SDM | TreeSSA | SSA_CR | NRM | PDM | PSSA_CR
// The last stdout line is one JSON object (read by stage0/energy.py); the timed window is marked with
// @@ENERGY_START / @@ENERGY_STOP.
import java.lang.reflect.Field;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicInteger;
import simulator.IAlgorithm;

public class RssaBench {
    static final Map<String, String> CLASSES = new LinkedHashMap<>();
    static {
        CLASSES.put("RSSA", "simulator.nondelay.rssa.RSSA");
        CLASSES.put("RSSA_CR", "simulator.nondelay.rssa.cr.RSSA_CR");
        CLASSES.put("RSSA_Binary", "simulator.nondelay.rssa.tree_search.RSSA_Binary");
        CLASSES.put("RSSA_Lookup", "simulator.nondelay.rssa.lookup.RSSA_Lookup");
        CLASSES.put("PRSSA", "simulator.nondelay.prssa.PRSSA");
        CLASSES.put("DM", "simulator.nondelay.gillespie.DM");
        CLASSES.put("SDM", "simulator.nondelay.gillespie.sorting.SDM");
        CLASSES.put("TreeSSA", "simulator.nondelay.gillespie.tree_search.TreeSSA");
        CLASSES.put("SSA_CR", "simulator.nondelay.gillespie.cr.SSA_CR");
        CLASSES.put("NRM", "simulator.nondelay.nrm.NRM");
        CLASSES.put("PDM", "simulator.nondelay.pdm.PDM");
        CLASSES.put("PSSA_CR", "simulator.nondelay.pdm.cr.PSSA_CR");
    }

    static Field field(Class<?> c, String name) {
        for (Class<?> k = c; k != null; k = k.getSuperclass()) {
            try { Field f = k.getDeclaredField(name); f.setAccessible(true); return f; }
            catch (NoSuchFieldException e) { /* try the superclass */ }
        }
        return null;
    }

    static long getLong(Object o, Field f) throws IllegalAccessException { return f == null ? -1 : f.getLong(o); }

    public static void main(String[] a) throws Exception {
        if (a.length < 5) { System.err.println("usage: RssaBench MODEL METHOD T_END N_TRAJ THREADS [SEED]"); System.exit(2); }
        final String model = a[0], method = a[1];
        final double T = Double.parseDouble(a[2]);
        final int ntraj = Integer.parseInt(a[3]), threads = Integer.parseInt(a[4]);
        final long seed = a.length > 5 ? Long.parseLong(a[5]) : 1L;
        final Class<?> cls = Class.forName(CLASSES.get(method));
        final Field fRand = field(cls, "rand"), fFiring = field(cls, "firing"),
                    fTrial = field(cls, "totalTrial"), fUpd = field(cls, "updateStep");
        if (fRand == null || fFiring == null) throw new IllegalStateException(method + ": no rand/firing field");

        // Load every simulator before the timed window (parsing is not part of the SSA's cost).
        long tl0 = System.nanoTime();
        IAlgorithm[] sims = new IAlgorithm[ntraj];
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        List<Future<?>> fs = new ArrayList<>();
        for (int i = 0; i < ntraj; i++) {
            final int k = i;
            fs.add(pool.submit(() -> {
                IAlgorithm s = (IAlgorithm) cls.getDeclaredConstructor().newInstance();
                s.loadModel(model);
                fRand.set(s, new Random(seed * 1_000_003L + k));
                sims[k] = s;
                return null;
            }));
        }
        for (Future<?> f : fs) f.get();
        double loadS = (System.nanoTime() - tl0) / 1e9;

        // Warm-up for the JIT: a short run on a separate simulator.
        IAlgorithm w = (IAlgorithm) cls.getDeclaredConstructor().newInstance();
        w.loadModel(model);
        long tw0 = System.nanoTime();
        w.runSim(T * 1e-3, T, false, "");
        double warmS = (System.nanoTime() - tw0) / 1e9;
        System.gc();

        // Silence RSSALib's own console output during the timed window.
        java.io.PrintStream out = System.out;
        System.out.println("@@ENERGY_START"); System.out.flush();
        System.setOut(new java.io.PrintStream(java.io.OutputStream.nullOutputStream()));
        final List<Map<String, Vector<Double>>> results = Collections.synchronizedList(new ArrayList<>());
        final double[][] finals = new double[ntraj][];
        final String[][] names = new String[1][];
        AtomicInteger next = new AtomicInteger(0);
        long t0 = System.nanoTime();
        fs.clear();
        for (int th = 0; th < threads; th++) {
            fs.add(pool.submit(() -> {
                int i;
                while ((i = next.getAndIncrement()) < ntraj) {
                    Hashtable<String, Vector<Double>> r = sims[i].runSim(T, T, false, "");
                    List<String> ks = new ArrayList<>(r.keySet());
                    ks.remove("t");
                    Collections.sort(ks, Comparator.comparingInt(RssaBench::speciesIndex));
                    double[] v = new double[ks.size()];
                    for (int q = 0; q < v.length; q++) { Vector<Double> col = r.get(ks.get(q)); v[q] = col.get(col.size() - 1); }
                    finals[i] = v;
                    synchronized (names) { if (names[0] == null) names[0] = ks.toArray(new String[0]); }
                }
                return null;
            }));
        }
        for (Future<?> f : fs) f.get();
        double simS = (System.nanoTime() - t0) / 1e9;
        System.setOut(out);
        System.out.println("@@ENERGY_STOP"); System.out.flush();
        pool.shutdown();

        long ev = 0, trials = 0, upd = 0, evMin = Long.MAX_VALUE, evMax = 0;
        for (IAlgorithm s : sims) {
            long f = getLong(s, fFiring);
            ev += f; evMin = Math.min(evMin, f); evMax = Math.max(evMax, f);
            trials += Math.max(0, getLong(s, fTrial));
            upd += Math.max(0, getLong(s, fUpd));
        }
        int ns = Math.min(64, finals[0].length);
        StringBuilder ms = new StringBuilder(), vs = new StringBuilder(), nm = new StringBuilder();
        for (int q = 0; q < ns; q++) {
            double s1 = 0, s2 = 0;
            for (double[] v : finals) { s1 += v[q]; s2 += v[q] * v[q]; }
            double mu = s1 / ntraj, var = ntraj > 1 ? (s2 - ntraj * mu * mu) / (ntraj - 1) : 0;
            ms.append(q > 0 ? "," : "").append(mu);
            vs.append(q > 0 ? "," : "").append(var);
            nm.append(q > 0 ? "," : "").append('"').append(names[0][q]).append('"');
        }
        String base = model.replaceAll(".*[/\\\\]", "").replaceAll("\\.rssa\\.txt$|\\.txt$", "");
        System.out.printf(Locale.ROOT,
            "{\"engine\":\"rssalib\",\"method\":\"%s\",\"model\":\"%s\",\"t_end\":%s,\"trajectories\":%d,\"threads\":%d," +
            "\"seed\":%d,\"java\":\"%s\",\"load_s\":%.3f,\"warmup_s\":%.3f,\"sim_wall_s\":%.4f,\"events\":%d," +
            "\"events_min\":%d,\"events_max\":%d,\"candidates\":%d,\"bound_updates\":%d,\"acceptance\":%s," +
            "\"events_per_s\":%.6g,\"species_order\":[%s],\"mean\":[%s],\"var\":[%s]}%n",
            method, base, Double.toString(T), ntraj, threads, seed, System.getProperty("java.version"), loadS, warmS,
            simS, ev, evMin, evMax, trials, upd, trials > 0 ? Double.toString((double) ev / trials) : "null",
            ev / simS, nm, ms, vs);
    }

    // RSSALib returns species by name in a Hashtable; restore the .net order (names are S<k>).
    static int speciesIndex(String s) {
        try { return Integer.parseInt(s.substring(1)); } catch (Exception e) { return Integer.MAX_VALUE; }
    }
}
