# Drafting excerpts (redacted)

Reviewed excerpts of the agent run that drafted this problem (Pi coding agent, Claude Opus 5.6), 26 December 2026, times in US Eastern. Local paths and scheduler output are removed. Commands run from the materials folder.

**10:05 · Check without interaction, first version** (`python small.py 0.15 1 0`):

```
200 {"N": 13.9118630896187, "Z": 1.4449514411933282, ..., "R": [1.0000000008386651, 1.0000000008276122, 1.0000000008236911]}
```

The closed sum over pairs of poles did not finish at 400 K. The frequency sum with a subtracted single pole replaced it and was checked again at the end:

```
200 {..., "D": [0.00023241667194874726, ...], "B": [0.0002324181875130619, ...], "R": [0.9999934791492402, 0.999993349872738, 0.9999932926809045], ...}
400 {..., "R": [0.9999993408376642, 0.999999333771339, 0.9999993272824316], ...}
```

**By 10:23 · With interaction, one bath level per momentum** (`python small.py 0.15 1`):

```
200 {"N": 10.013416716629562, "Z": 17.19608624899152, ..., "R": [0.15460967961617153, 0.15139077802292086, 0.14785097938120434], ...}
```

**10:04 · Ground state of the same small model** (`python zero.py 0.15 10 1`, first version with 200 steps), as a check of `zero.py`:

```
  T 200 K  Lanczos steps 100  D 0.02999 0.02888 0.02792  B 0.18417 0.18119 0.17923  D/B 0.1628 0.1594 0.1558
  T 200 K  Lanczos steps 200  D 0.02999 0.02888 0.02792  B 0.18417 0.18119 0.17923  D/B 0.1628 0.1594 0.1558
```

**11:43 · Full model, label 0.15** (`zero_0.15.txt`):

```
  T 200 K  Lanczos steps 90  D 0.08974 0.08759 0.08579  B 0.29437 0.27304 0.25665  D/B 0.3049 0.3208 0.3343  D' 16.12484 8.28759 4.98906
  T 200 K  Lanczos steps 120  D 0.08974 0.08759 0.08579  B 0.29437 0.27304 0.25665  D/B 0.3049 0.3208 0.3343  D' 16.12484 8.28759 4.98906
```
