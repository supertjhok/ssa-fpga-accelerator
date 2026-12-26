# Examples

Worked runs, in the order a new model would go through them: inspect, simulate, check the RTL, run
on the board. The original runs date to 2026-12-15, with W7 examples added on 2026-12-21; timings depend on the machine. Setup is
in [user_guide.md §2](user_guide.md#2-install). The exact-answer test models come from
`python stage0/test_models.py`, which writes them to `third_party/converted/tests/`.

## 1. Inspect a model

```
$ ssafpga info stage0/models/vilar_oscillator.net
vilar_oscillator: 9 species, 16 reactions (max order 2)
lane size 16x16: board image img_9x16x16_net (9 lanes)
Features  mass_action
initial counts: DA()=1, DAp()=0, DR()=1, DRp()=0, MA()=0, MR()=0, A()=0, R()=0, C()=0
reactions:
    0  DA() + A() -> DAp()   c = 1
    1  DAp() -> DA() + A()   c = 50
    ...
   10  A() + R() -> C()   c = 2
   ...
   15  MR() -> 0   c = 0.5
```

The larger EGFR network is a candidate for the resident W7 array.

```
$ ssafpga info third_party/catalyst_models/egfr_net.net
egfr_net: 356 species, 3749 reactions (max order 2)
Board geometry candidate w7_array (use supervise for eligibility)
Features  mass_action
...
  ... 3729 more (--all lists every one)
```

For a larger coupled model, inspect DDR residency before running on the board.
Fetch the Catalyst files with `python stage0/fetch_third_party.py`.

```sh
ssafpga partition third_party/catalyst_models/BCR.net 0.01
ssafpga supervise third_party/catalyst_models/BCR.net 0.01 --devices board -n 32 --seed 73 --top 2 --json bcr.json
```

The v12 board reported the following over 10G with the image already loaded.

```text
W7 over 10G  55B80101  repair on ARM
DDR proposals on FPGA  resident blocks [0, 3, 4, 5]  812,935 hits  0 misses
```

The 32 trajectories accepted 657,887 events. A hit counts a proposal served
from a resident block, including proposals that the acceptance test rejects.

## 2. An ensemble against an exact answer

Closed dimerisation 2A ⇌ B, with 40 A at the start. Its stationary distribution is known exactly:
mean A = 26.3607, variance 13.4381 (`exact.json`).

```
$ ssafpga simulate third_party/converted/tests/dimerisation.net 10 -n 20000
dimerisation, T = 10: 20000 trajectories, 2735921 events, 0.15 s (1.85e+07 events/s)
species          mean      variance
A()           26.3353        13.488
B()           6.83235       3.37201
```

With 20,000 trajectories the standard error of the mean is √(13.44 / 20000) = 0.026, so 26.335 is
1.0 standard error from the exact value. Short runs like this one are dominated by start-up; on
long runs the C model reaches about 1.5 × 10⁸ events/s.

The validation script does the same comparison as z-scores, for every test model. `--only` matches
substrings, so this also runs the large-count `dimerisation_big`, which takes 205 s:

```
$ python stage1/validate.py --only dimerisation --k 2000
PASS dimerisation: K=2000, T=10, 137 events/trajectory, 1 s; stalls 0, truncated-to-zero 0
    species 0: mean 26.3790 (exact 26.3607, z +0.22); var 13.5371 (exact 13.4381, z +0.24)
    species 1: mean 6.8105 (exact 6.8196, z -0.22); var 3.3843 (exact 3.3595, z +0.24)
PASS dimerisation_big: K=2000, T=10, 25136 events/trajectory, 205 s; stalls 0, truncated-to-zero 0
    ...
```

## 3. End states of individual trajectories

```
$ ssafpga simulate third_party/converted/tests/dimerisation.net 10 -n 5 --traj -
stream,events,t_last,absorbed,A(),B()
0,130,9.8504908,0,28,6
1,125,9.97649053,0,22,9
2,138,9.99633807,0,24,8
3,126,9.94273208,0,24,8
4,132,9.90408352,0,32,4
```

Stream 2 always gives 138 events ending at A = 24, B = 8, whether it runs in software, in RTL
simulation or on the board.

## 4. SBML in and out

```
$ ssafpga export third_party/converted/tests/dimerisation.net d.xml
wrote d.xml (stochastic style)
$ ssafpga info d.xml
dimerisation: 2 species, 2 reactions (max order 2)
lane size 16x16: board image img_9x16x16_net (9 lanes)
Features  mass_action
initial counts: S0=40, S1=0
reactions:
    0  2 S0 -> S1   c = 0.02
    1  S1 -> 2 S0   c = 1
$ ssafpga simulate d.xml 10 -n 20000
...
S0       26.3353        13.488
S1       6.83235       3.37201
```

The SBML copy gives the same numbers as the `.net`, to the last digit: same rate constants, same
streams. Species come back named by their SBML ids.

In the deterministic style, the law for 2A → B is written `k*A^2` in concentrations. The importer
reads it as mass action and says so:

```
$ ssafpga export third_party/converted/tests/dimerisation.net d_det.xml --style deterministic
$ python compiler/sbml_import.py d_det.xml
model dimerisation: 2 species, 2 reactions -> 2 lane channels, 0 slow-path reactions
  R0        mass action (deterministic form) lane   1 ch  deterministic form 0.0099999999999999991*n_S0^2 read as mass action (falling factorial); --literal keeps the extra lower-order terms
  R1        mass action                      lane   1 ch
```

## 5. A time course from Python

The lane reports end states, so a time course is one ensemble per time point. With the same seed
and streams at every T, the points are as consistent as one set of paths sampled at several times.

```python
from ssafpga import Model, simulate

m = Model.load("third_party/converted/tests/dimerisation.net")
print(m, m.x0)
for T in (0.1, 0.25, 0.5, 1, 2, 5):
    e = simulate(m, T, n=20000)
    print(f"T={T:<5} mean A={e.mean['A()']:7.3f}  var A={e.var['A()']:6.3f}  "
          f"events/traj={e.events / e.trajectories:6.1f}")
```

```
Model('dimerisation': 2 species, 2 reactions) {'A()': 40, 'B()': 0}
T=0.1   mean A= 37.269  var A= 4.769  events/traj=   1.5
T=0.25  mean A= 34.201  var A= 8.640  events/traj=   3.7
T=0.5   mean A= 30.932  var A=11.034  events/traj=   7.2
T=1     mean A= 27.976  var A=12.845  events/traj=  14.1
T=2     mean A= 26.549  var A=13.307  events/traj=  27.8
T=5     mean A= 26.387  var A=13.418  events/traj=  68.6
```

The mean relaxes to the exact stationary value, 26.36, with relaxation time about 1.

## 6. Check the RTL lane

```
$ ssafpga check third_party/converted/tests/dimerisation.net 5 --size auto
...
RTL: 4411 events in 5507 cycles (0.801 events/cycle), simulated in 7 s
PASS: 64/64 slots identical (4411 events, every field)
```

`--size auto` builds the 16 × 16 configurable lane, the one in the board image. Without it, the lane
is built for this model only (5500 cycles here). Either way, every slot's events, end time,
diagnostic counters and counts match the C model.

From Python:

```python
from ssafpga import check_rtl
r = check_rtl("stage1/tests/models/decay.net", 5)
print(bool(r), r.summary)        # True PASS: 64/64 slots identical (509 events, every field)
```

## 7. Check the multi-lane top with refill and the record DMA

Two lanes with different models; each runs 64 more trajectories after its 64 loaded ones. Records
go through the record DMA into a 4 KB ring:

```
$ ssafpga check-top --size 16 16 third_party/converted/tests/dimerisation.net:5 \
      third_party/converted/tests/telegraph.net:2 --refill 64 --dma 12
...
lane 0: dimerisation.net T=5: PASS 128 records (per slot 2..2), 8804 events, 0 absorbed
lane 1: telegraph.net T=2: PASS 128 records (per slot 1..4), 340 events, 0 absorbed
PASS: 2 lanes, 9144 events in 10639 cycles, 0.86 events/cycle (0.430 per lane)
```

"per slot 1..4" means the telegraph lane's short trajectories finished at different rates, so some
slots ran 4 trajectories and others 1. The check follows the lane's actual refill order (the C
model's `seq` mode).

## 8. A board run

Five lanes of the 32 × 16 image, each with a different model. Each lane runs 64 + 2000 trajectories;
records are drained by DMA, and the ARM keeps only their hashes.

```
$ ssafpga board --size 32 16 --lanes 5 --program --refill 2000 --dma 24 --hash \
      stage1/tests/models/chain15.net:20 stage0/models/vilar_oscillator.net:50 \
      third_party/converted/tests/dimerisation.net:10 third_party/converted/tests/telegraph.net:2 \
      third_party/converted/tests/two_stage.net:5
FPGA programmed: ssa_zc706.bit
xsdb session 20.6 s; ARM status 0x600d, 373 output words, 10320 records
lane 0: chain15.net T=20: PASS 2064 records (hash) (per slot 32..33), 12412980 events, 0 absorbed
lane 1: vilar_oscillator.net T=50: PASS 2064 records (hash) (per slot 31..33), 298987440 events, 0 absorbed
lane 2: dimerisation.net T=10: PASS 2064 records (hash) (per slot 31..34), 282907 events, 0 absorbed
lane 3: telegraph.net T=2: PASS 2064 records (hash) (per slot 25..41), 5928 events, 0 absorbed
lane 4: two_stage.net T=5: PASS 2064 records (hash) (per slot 31..34), 1030918 events, 0 absorbed
PASS: 5 lanes, 312720173 events in 304607077 cycles, 1.03 events/cycle (0.205 per lane)
run on the board: 1.523035 s between the marks (RUN set .. all drained/done), 312720173 events, 2.053e+08 events/s; PC wait 1.6 s
```

All 10,320 trajectories matched the C model. The rate here is set by the Vilar lane: it runs 96 % of
the events while the other four lanes finish early and sit idle. With every lane busy, the image
runs at its peak:

| Image | Workload | Events/s |
|---|---|---:|
| `img_10x16x16` | Vilar × 10 | 1.99 × 10⁹ |
| `img_7x24x16` | multistate × 7 | 1.40 × 10⁹ |
| `img_5x32x16` | chain15 × 5 | 1.00 × 10⁹ |

These figures, with power, are in [stage3/README.md](../stage3/README.md).
