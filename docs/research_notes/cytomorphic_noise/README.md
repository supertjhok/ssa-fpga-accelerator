# What level of stochastic approximation do cytomorphic chips emulate?

A research note on the noise circuits in the analog reaction-network chips of Sarpeshkar and co-workers (2009–2023).
Read [cytomorphic_noise.pdf](cytomorphic_noise.pdf); the source is [cytomorphic_noise.tex](cytomorphic_noise.tex).

**Finding.** The chips behave like a chemical Langevin equation with one noise source per circuit block in place of one
per reaction. The variances are right when every noisy reaction is balanced by its own reverse, and wrong when there is
a net flow through the network. Waveforms published in 2016 show the predicted error. The chips are not equivalent to
mass fluctuation kinetics (MFK). The note also looks at the noise generator published in 2023: it sets the variance
correctly, but its bandwidth or gain control would need to change for use inside a network. The last part explains how the limitation arose and simulates a design that avoids it.

## Reproduce

Needs Python with NumPy, SciPy and Matplotlib, plus a LaTeX installation. Run from `scripts/`; everything takes about two minutes.

```
python single_species.py
python networks_study.py
python bistable.py
python check_switching.py
python generator_2023.py
python combined_design.py
python make_figures.py
```

Then run `latexmk -pdf cytomorphic_noise.tex` in this directory.

The waveform analysis starts from a thesis that is not included here: S. S. Woo, MIT, 2016
([DSpace](https://dspace.mit.edu/handle/1721.1/107292)). With the PDF at hand and PyMuPDF installed:

```
python extract_fig47.py THESIS.pdf OUT_DIR
python fit_fig47.py OUT_DIR
```

Keep `OUT_DIR` outside the repository. Only summary statistics are stored in `results/fig47.json`.

| Script | Purpose |
|---|---|
| `networks.py` | Networks, linear noise, MFK, exact simulation and the switched-current chip model |
| `pdmp.py` | One switched species solved on a grid, without random sampling |
| `single_species.py`, `networks_study.py`, `bistable.py` | Tables 2, 4 and 7 |
| `check_switching.py` | Independent simulation of the switching times |
| `generator_2023.py` | The 2023 generator feeding the capacitor of a log-domain circuit, Table 9 |
| `combined_design.py` | One generator per flux direction with conserved totals, Table 10 (run after `bistable.py`) |
| `extract_fig47.py`, `fit_fig47.py` | Waveform recovery and model fits, Tables 5 and 6 |
| `make_figures.py` | Figures 1 to 4; the block diagrams are drawn in the LaTeX source |
