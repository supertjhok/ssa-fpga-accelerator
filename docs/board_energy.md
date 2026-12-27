# Energy at the board input

Measured on 2026-12-24 with a GPP-3323 supplying the ZC706 (its CH1 reads the board's whole 12 V input),
the CPU package counter and the graphics card's own meter. Script:
[study/board_energy.py](../study/board_energy.py). All windows:
[board_energy.json](../study/results/board_energy.json).

Every engine ran the same model, end time and trajectory count. The time runs from the PC's request to the result
in Python. Image loads, model set-up and compilation are not included.

- **Board:** everything it draws, idle power included.
- **CPU and GPU:** the reading above idle, since the PC does other work too.
- The PC's own share of a board or GPU job is not in the table. For most board jobs it was at most 0.8 mJ per
  trajectory. EGFR added about 2 to 3 mJ at T = 1 and 31 mJ at T = 10, next to the board's 65 mJ. The JSON holds
  it for every window.

**Correction, same day.** The GPU figures for the oscillator, Multisite and EGFR below come from a float32 engine that
gave wrong results on EGFR and a 1 % error on Multisite. The engine is fixed. Corrected GPU figures, and larger jobs
on more networks: [device_comparison.md](device_comparison.md).

## Results

mJ per trajectory. Two values are two job sizes. "GPU" is its best size.

| Job | Requirement | Board image | Board | Best CPU | GPU | CPU / board | GPU / board |
|---|---|---|---|---|---|---|---|
| Oscillator, T = 50 | R1 | 9 direct lanes | 1.54, 1.64 | 26, 51 | 4.6 | 17 to 31 | 3.0 |
| Multisite, 288 reactions, T = 1 | R1 | 5-lane array | 2.46 | 20, 26 | 22 | 8 to 10 | 8.9 |
| EGFR, 3,749 reactions, T = 1 | R1 | 5-lane array | 7.8, 7.9 | 64, 76 | 210 | 8 to 10 | 26 |
| EGFR, T = 10 | R1 | 5-lane array | 65 | 1,200 | not run | 19 | |
| Dimerisation in a growing, dividing cell | R2 | 9 direct lanes | 0.080 | 0.25 | 0.089 | 3.1 | 1.1 |
| Hill law in a growing cell | R2, R3 | not measured: the [image that can run it](rational_lane.md#laws-of-several-counts) came later | | 0.55 | 0.17 | | |
| 4³ lattice, 10³ copies | R6 | 4 voxel lanes | 6.5 | 115 | 21 | 18 | 3.3 |
| 4³ lattice, 10⁵ copies | R6 | 4 voxel lanes | 12.8 | 364 | 40 | 29 | 3.1 |

Trajectories per second:

| Job | Board | Best CPU | GPU |
|---|---|---|---|
| Oscillator, 10,000 / 100,000 trajectories | 11,400 / 12,300 | 2,330 | 7,200 / 12,300 |
| Multisite, T = 1 | 5,290 | 3,570 | 4,130 (at 16,384 trajectories; 380 at 1,280 and 730 at 40,960) |
| EGFR, T = 1 | 1,630 | 1,170 | 210 |
| EGFR, T = 10 | 225 | 72 | not run |
| Growing, dividing cell | 205,000 | 427,000 | 252,000 |
| Hill law in a growing cell | | 192,000 | 214,000 |
| Lattice, 10³ copies | 2,510 | 920 | 2,540 |
| Lattice, 10⁵ copies | 1,280 | 235 | 1,350 |

- **Per event** the array needs 25 nJ on EGFR to T = 10 (576 M events/s) and 47 nJ on Multisite. The direct
  lanes need 11 nJ on the oscillator.
- **The dividing cell** has only 34 events per trajectory. The board's time goes into the ARM's work per record,
  so the CPU is twice as fast. The board and the GPU are level in energy there: the 10 % between them is less
  than the drift of the GPU's idle power.
- **The lattices** use operator splitting on all three devices. [Earlier figures](voxel_lane.md) for the board
  covered its PL rails only. At the board input its advantage over the GPU is about 3×, not 8×.

## Board power

| Image | Idle | Running |
|---|---|---|
| 9 direct lanes (55A10910) | 12.3 W | 16.3 to 19.0 W |
| 5-lane array (55B60501) | 10.9 W | 12.7 to 14.4 W |
| 4 voxel lanes (55A10410) | 12.4 W | 16.3 W |

Idle power is 65 to 86 % of the total, so a faster run is nearly always the more economical one. The
supervisor plans with these figures per image: 12.3 W idle and 6.0 W more when running for the direct lanes, 10.9 and
2.5 W for the array, 12.4 and 3.9 W for the voxel lanes, 14.5 and 0.5 W for the DRAM-backed image (from the
[device comparison](device_comparison.md)). Before, it assumed 17 and 9 W for every image.

## How far to trust it

- **Board:** windows of one job agree within 4 %.
- **CPU:** other programs share the PC. Its idle power read 17 to 41 W, and the same job's energy above idle
  differed by up to 2× between runs. Treat the CPU ratios as rough. Gross CPU energy is in the JSON.
- **Agreement of results:** the means of all engines agree. The largest deviations, on EGFR, disappeared with
  fresh samples: the board against 99,000 new CPU trajectories gave 3.0 standard errors at worst over 77
  species, 0.95 on average (root mean square).
- **EGFR at T = 10** was measured on the GPU later: 17,670 mJ and 572 s per job of 1,280 trajectories.

## What the supervisor picks

These choices were recorded with the old 17 and 9 W. Without history and with the matching image already running, it chose the board alone for the oscillator, Multisite and
EGFR at weights 0.5 and 1. At weight 0 (speed only) it added the CPU, and on some large jobs the GPU. It chose the
CPU for the dividing cell and for the Hill law. For these lattice jobs it chose exact simulation on the CPU: every
approximate run needs about 7,300 exact trajectories as an accuracy check, as many as the job itself.

## Running it

The script loads the image a group needs, so make sure nobody else is using the board. Each group takes 3 to 8
minutes. Leave the PC alone meanwhile.

```powershell
python study/board_energy.py direct
python study/board_energy.py array
python study/board_energy.py voxel
python study/board_energy.py show
```
