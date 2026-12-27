# Dipole response of a doped four-copper impurity with twelve bath levels at 200 K

Materials for the Physics Commons problem "How large is the vertex correction to the dipole response of a doped four-copper impurity with twelve bath levels at 200 K?". The problem, the definitions and the tolerances are in the issue text. All results here are floating point. The model is the one of [PC-90832](https://github.com/OpenRSI-Foundation/physics-commons/issues/6870).

## Files

- `model.json`: $U$, $\varepsilon_d$ and the bath levels $[e_{Kl},V_{Kl}]$ in eV for the doping labels 0.15, 0.18, 0.21 and 0.26. The chemical potential is included.
- `impurity.py`: the model in the occupation basis, $H\psi=T_\uparrow\psi+\psi T_\downarrow^T+UD\circ\psi$ for a state with fixed $(N_\uparrow,N_\downarrow)$; Lanczos.
- `response.py`: the operators $P$ and $P'$, and $B_m$ from the poles of $G_K$.
- `small.py`: exact thermal values with one bath level per momentum. `small_0.15_1.json` is its output for the second level of each momentum (index 1): electron number `N`, partition function `Z` relative to the ground state, `nu`, `D`, `B`, `R` and `D_moved` ($D'_m$) for m = 1, 2, 3. `python small.py 0.15 1 0` sets U = 0 and prints R = 1.
- `zero.py`: ground state of the full model and its $D_m$, $B_m$, $D'_m$. `zero_0.15.txt` and `zero_0.26.txt` are its output. "Lowest level" there is the lowest Lanczos level, without a cut on its weight.
- `log.md`, `trace/excerpts.md`: what was tried.

## Baseline (T = 0, frequencies of the temperature in the second column, 1/eV)

| label | $\nu_m$ of | electrons | ground-state energy (eV) | $D_1$, $D_2$ | $B_1$, $B_2$ | $R_1$, $R_2$ | $D'_1$, $D'_2$ |
|---|---|---:|---:|---|---|---|---|
| 0.15 | 200 K | 20 | −50.811570 | 0.08974, 0.08759 | 0.29437, 0.27304 | 0.3049, 0.3208 | 16.12484, 8.28759 |
| 0.15 | 100 K | 20 | −50.811570 | 0.09116, 0.08974 | 0.30755, 0.29437 | 0.2964, 0.3049 | 23.91100, 16.12484 |
| 0.26 | 200 K | 18 | −47.887344 | 0.10955, 0.10685 | 0.34188, 0.30878 | 0.3205, 0.3460 | 10.33408, 6.63587 |
| 0.26 | 100 K | 18 | −47.887344 | 0.11177, 0.10955 | 0.37652, 0.34188 | 0.2968, 0.3205 | 14.86208, 10.33408 |

## Replay

```sh
python -m pip install numpy scipy              # tested: Python 3.12, NumPy 2.5, SciPy 1.18
export OPENBLAS_NUM_THREADS=1 THREADS=6        # THREADS: threads for one application of H
python small.py 0.15 1                         # 12 minutes with OPENBLAS_NUM_THREADS=4, up to 4 GB
python small.py 0.15 1 0                       # the same at U = 0
python zero.py 0.15 10 1                       # ground state of the 8-orbital case, seconds
python zero.py 0.15 20                         # 65 minutes with six threads, 6 GB
python zero.py 0.26 18                         # about 90 minutes with six threads, 11 GB
```

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
