# carter-phase-type
Reproducible R code for "On the rarity of technological life under major evolutionary transitions"
# On the Rarity of Technological Life Under Major Evolutionary Transitions

Reproducible base-R code (`Compute_tables_and_figures.R`) for Daniel Andrés Díaz-Pachón,
*"On the rarity of technological life under major evolutionary transitions."*

## Contents
- `Compute_tables_and_figures.R`: Computes exact Erlang and phase-type absorption probabilities
  (using Abel-summed uniformization for catastrophe rates $\mu > 0$) to reproduce
  Tables 1–3, Figure 1–2 coordinates and verification PDFs, and all Section 5 checks.

## Usage
Requires only base R (no external packages):
```bash
Rscript compute_tables.R
