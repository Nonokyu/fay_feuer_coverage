# Fay–Feuer gamma interval: counterexamples and limit theory

R and Python scripts and data for the article

> Yuta Nonomiya. *The Fay–Feuer gamma interval for weighted sums of Poisson counts is not always conservative.*

Author: Yuta Nonomiya (ORCID [0000-0003-0511-0244](https://orcid.org/0000-0003-0511-0244)).

Archived on Zenodo: [doi:10.5281/zenodo.24782846](https://doi.org/10.5281/zenodo.24782846) (version 0.1.0).
Citation metadata are in `CITATION.cff`.

The article concerns the gamma confidence interval of Fay and Feuer (1997, *Statistics in Medicine* 16:791–801)
for a weighted sum of independent Poisson counts, such as a directly standardized rate. Its upper limit adds
one event of the largest weight, and Fay and Feuer hypothesized that the interval is conservative. The article
gives an explicit configuration in which the one-sided coverage of the upper limit is 0.9590 at the nominal
0.975, derives the limit of the upper error probability when one cell of large weight is combined with many
events of small weight, gives the supremum of that limit and the confidence levels at which one-sided and
two-sided counterexamples exist, and explains the failure by the loss of the skewness term of Garwood's exact
Poisson limit. The scripts compute every number, figure and table of the article and of its Supporting
Information (SI).

## Requirements

- R with the base packages only. The recorded outputs were produced with R 4.4.3 (aarch64-apple-darwin20,
  macOS). No additional R packages are used.
- For the computer-assisted proofs in `py/`: Python 3.11 with python-flint 0.9.0 (the Arb ball-arithmetic
  library of FLINT 3.6.0), pinned in `py/requirements.txt`; see "Python environment" below. The recorded
  outputs were produced with Python 3.11.12 on the same machine.
- A POSIX shell for `run_all.sh`.
- For the figure scripts `R/07a` and `R/07b`: `pdffonts` (poppler) and Ghostscript (`gs`), which the
  scripts call to check that the fonts are embedded in the PDF and EPS files. The fonts are drawn with the
  family "Arial" through the Cairo devices of R.

## Layout

| Path | Content |
| --- | --- |
| `R/` | Scripts, run from the repository root as `Rscript R/<script>.R [arguments] > output/<name>.txt 2>&1` |
| `py/` | The computer-assisted proofs in ball arithmetic (Arb through python-flint), run from the repository root as `.venv/bin/python py/<script>.py > output/<name>.txt 2>&1`; `arb_lib.py` holds the shared functions, `requirements.txt` the pinned version |
| `data/` | Public aggregated data (sources, processing and terms of use in `data/README.md`) |
| `output/` | Outputs of the computations as recorded for the article |
| `figures/`, `tables/` | Figures (PDF and EPS) and LaTeX table fragments made by `R/07a`–`R/07c` from `output/`, with check logs in `logs/`: the figures of the main text (`figures/Nonomiya_Fig1`, `Nonomiya_Fig2`), the limits table of the main text (`tables/table_limits.tex`) and the two-weight table of the SI (`tables/table_two_weight.tex`). Tables are named by content, the figures by the journal's convention |
| `notes/` | `error_bounds_R.tex`: the assumption and the lemmas (E1–E3) on which the error bounds of the independent base-R check `R/08a`–`R/08e` rest (cited by SI Section S2.1); `derivation_exp_log.md`: the full derivation of the error bounds of the exponential, the logarithm and log(1 + d) computed from the basic operations (`rig_exp`, `rig_log`, `rig_log1p` of `R/08_rigor_lib.R`; Lemma E3); `lower_limit_bound.md`: the full derivation of the bound for α = 0.10 and n > 10⁴ in the proof of Lemma S1.8 of the SI (constants computed by `py/arb_lower_limit.py`) |
| `run_all.sh` | Runs the scripts and compares the new outputs with the recorded ones |

## Reproducing the results

```sh
sh run_all.sh --list              # print every command, its order and the expected time; runs nothing
sh run_all.sh                     # full run: moves output/ to a backup directory, runs everything, compares
sh run_all.sh --only 08           # only the commands whose script starts with R/08 (R/08a-R/08e)
sh run_all.sh --only 02e,06,08    # several prefixes, separated by commas (--only 03 selects R/03 and R/03b)
sh run_all.sh --figures-only      # only the figures and tables, from the existing output/ (under a minute)
```

The full run takes about 47 minutes (an estimate, see below) with two R processes at a time (set `MAXJOBS` to
change the number). It has three stages, run in this order: (1) the computations `R/01`–`R/05`, `R/06` and
`R/08a`–`R/08e`, which read only `data/` and the functions in `R/`, at most `MAXJOBS` at a time; (2) the two
scripts that start 4 worker processes of their own (package `parallel` of base R; the number is their
argument), one at a time: `R/03b`, which reads `data/`, and `R/02e`, which recomputes the values recorded in the
outputs of `R/02b` and `R/02d`; (3) the figure and table scripts `R/07a`–`R/07c`, which read `output/`
(`R/07c` reads `output/06_theory_checks.txt`). Each file of the new
`output/`, `tables/` and of the check logs is then compared with the recorded one and classified as
identical, identical except for lines with running times, or different, and the summary is written to
`run_all_diff_<date-time>.txt`. The figure and table scripts check every number they use against the
recorded values and print `OK` or stop.

With `--only`, the outputs of the selected commands are moved to `output_backup_<date-time>/`, the selected
commands are run in the order of the stages, and only their outputs are compared (with `--only 07` the
figures and tables). After re-running computations whose outputs `R/02e` or the figures read, run
`sh run_all.sh --only 02e` or `sh run_all.sh --figures-only` as well. `run_all.sh` deletes nothing; remove
the backup directories and the comparison files when they are no longer needed.

Random seeds are fixed in the scripts, so the Monte Carlo results are reproduced exactly with the same R
version; other versions of R may change the random-number streams or the last digits of some quantiles.

A single script can also be run by hand from the repository root, with the command printed by
`sh run_all.sh --list`, for example

```sh
Rscript R/02a_limit_two_weight.R > output/02a_limit_two_weight.txt 2>&1
Rscript R/02e_direct_check.R 4 > output/02e_direct_check.txt 2>&1
```

## Scripts and results

The article's Supporting Information (SI) refers to this table for the correspondence between scripts and
results. Numbers of results, sections, tables and figures are those of the article and its SI. The R scripts
carry them only in comments, never in printed output, so a renumbering of the article changes no output of an
R script; the outputs of the Python scripts in `py/` name the results they prove in their headings and
messages (for example "Proposition 2", "Theorem S1", "Lemma S1.7"). Values for finite configurations are obtained by direct summation of
Poisson probabilities, without simulation (SI Section S2.3); maxima over a search grid of θ<sub>M</sub> approximate the
supremum from below. Proposition 1 of the article is analytic; `py/arb_analytic_check.py` checks its numerical facts.

Notation. The article writes the two-weight family as Y = r N<sub>S</sub> + N<sub>M</sub>, with N<sub>M</sub> ~ Poisson(θ<sub>M</sub>) the
count of the cell with the largest weight (normalized to 1) and N<sub>S</sub> ~ Poisson(θ<sub>S</sub>) the count of the cell
with the small weight r, so that c = r θ<sub>S</sub>. The printed outputs of the scripts use `N2`, `n2`, `theta2`
or `th2` for the largest-weight cell (N<sub>M</sub>, θ<sub>M</sub>) and `N1`, `n1`, `theta1` or `th1` for the small-weight
cell (N<sub>S</sub>, θ<sub>S</sub>).

Each script is run from the repository root as `Rscript R/<script> [argument] > <output> 2>&1` (the Python
scripts as `.venv/bin/python py/<script> > <output> 2>&1`), with the output file of its row; `sh run_all.sh --list` prints every command in order. Arguments: `02d` takes the
levels (`0.1,0.05`, `0.01`, `0.001`), `02e` and `03b` the number of worker processes (`4` in `run_all.sh`).

| Script | What it computes | Results of the article it supports | Output | Time |
| --- | --- | --- | --- | --- |
| `01_two_weight_exact.R` | One-sided coverage in the two-weight family by a double sum over a window of lattice points, on a grid of θ<sub>M</sub>; Monte Carlo check | Table S2 (panel A); SI Sections S2.3, S4.1 | `output/01_two_weight_exact.txt` | 8 s |
| `02a_limit_two_weight.R` | Joint limit (peaks, supremum, two-sided limits, increments k0 and k_as), fixed-*c* and fixed-τ limits | Theorems 1–3, Proposition 3, Table 1, Figure 1; SI Sections S1.3, S1.4, S1.6, S3.1, S3.2, S4.1 (the share 0.429) | `output/02a_limit_two_weight.txt` | 4 s |
| `02b_finite_exact.R` | Finite two-weight configurations at α = 0.05 with the threshold method (which assumes that the upper limit increases in N<sub>S</sub>): refined minima, panel B, maxima over the search grid on 81 cells | Section 6 (the maximum 0.02916 at r = 0.01, c = 3; the two-sided coverage 0.94532), Table S2 (refined minima, panel B), Figure 2 (α = 0.05); SI Sections S2.3, S4.1 (the maxima on 81 cells and the maximizing θ<sub>M</sub>) | `output/02b_finite_exact.txt` | 6 min |
| `02c_more_weights.R` | Three or more distinct weights in the limiting model | SI Section S3.3 | `output/02c_more_weights.txt` | 40 s |
| `02d_levels_map.R` | Maxima over the search grid at α = 0.10, 0.05, 0.01, 0.001 with the interval method (the values of N<sub>S</sub> with U < μ taken as an integer interval); three runs (argument: the levels) | Section 6 (the configurations with detected undercoverage at the 99% and 99.9% levels), Figure 2; SI Section S2.3 | `output/02d_levels_map_a010_005.txt`, `_a001.txt`, `_a0001.txt` | 9, 6 and 6 min |
| `02e_direct_check.R` | Recomputes every value found by the threshold method of `02b` and the interval method of `02d` by a double sum over a window that evaluates the limits at every lattice point, and checks monotonicity and the interval structure on every window; reads the outputs of `02b` and `02d`. Optional argument: number of worker processes (default 4; package `parallel`) | Table S2, Figure 2, the 81-cell map; SI Section S2.3 (cites this output) | `output/02e_direct_check.txt` | 3 min (4 processes) |
| `03_realistic_example.R` | Two-weight screening by *c* and *V*; Table II of Fay and Feuer (1997); 180 age-adjusted configurations from public data (95%). Needs the three data files that are not distributed (see Data) | Section 6; SI Sections S4.1 (screening), S4.2 (Table II), S4.3 | `output/03_realistic_example.txt` | 10 min |
| `03b_higher_levels.R` | Table II of Fay and Feuer (1997) and the 180 configurations at the 99% and 99.9% levels (95% as reference for Table II). Needs the three data files that are not distributed. Optional argument: number of worker processes (default 4); the results do not depend on it | Section 6; SI Sections S4.2, S4.3 | `output/03b_higher_levels.txt` | 11 min (4 processes) |
| `04_published_settings.R` | Settings 1–3 and 7–9 of Ng et al. (2008) by direct summation | Section 6; SI Section S4.2 | `output/04_published_settings.txt` | 10 min |
| `05_table2_tau_limit.R` | Fixed-τ limit for the Table II structure scaled by a common factor. Needs `data/fay1997_table2.csv` | None: no value of this output is cited in the article or the SI (the Table II results there come from `03` and `03b`) | `output/05_table2_tau_limit.txt` | < 1 s |
| `06_theory_checks.R` | Floating-point values with the distribution functions of R; not part of the proofs | Theorems 1–3, Proposition 3, Table 1 (two-sided infima, read by `R/07c`); SI Sections S3.1 (h<sub>c</sub>(0) at α = 0.05), S4.1 (the peaks of the limiting upper error for α between 0.20 and 0.40) | `output/06_theory_checks.txt` | 3 s |
| `py/arb_moderate.py` | Computer-assisted proof in ball arithmetic for the moderate configuration r = 1/100, θ<sub>S</sub> = 300: (a) one-sided coverage of the 95% upper limit below 0.975 at θ<sub>M</sub> = 3.45, (b) two-sided coverage of the 99% interval below 0.99 at θ<sub>M</sub> = 4.35; every lattice point of the window decided separately | Proposition 2; SI Section S2.2 | `output/arb_moderate.txt` | < 1 s |
| `py/arb_ratio1e4.py` | Computer-assisted proof for the configuration with weight ratio 10⁴:1 (r = 10⁻⁴, θ<sub>S</sub> = 10⁶, θ<sub>M</sub> = 3.15): lower bound and enclosure of the upper error | Proposition S2.1; SI Section S2.2 | `output/arb_ratio1e4.txt` | < 1 s |
| `py/arb_sup.py` | Computer-assisted proof for the supremum of the joint limit, α ∈ [10⁻⁴, 0.10] (Berry–Esseen bound of Korolev and Shevtsova 2012, finite range 2 ≤ K ≤ 16,252); 4 worker processes (`ARB_PROCS`) | Theorem 2; SI Sections S1.4, S2.2 | `output/arb_sup.txt` | 20 s |
| `py/arb_twosided.py` | Computer-assisted proof for the infimum of the limiting two-sided coverage at α = 0.05, 0.01, 0.001; 4 worker processes (`ARB_PROCS`) | Theorem S1; SI Sections S1.6, S2.2, Table S1 | `output/arb_twosided.txt` | 2.5 min |
| `py/arb_fixed_c.py` | Computer-assisted proof of ψ_p(a) < ψ_p(1) (Proposition S3.2), hence the fixed-*c* counterexamples | Theorem S2; SI Sections S2.2, S3.1, Table S1 | `output/arb_fixed_c.txt` | 7 s |
| `py/arb_analytic_check.py` | The numerical facts used in the analytic proof of Proposition 1, checked in ball arithmetic (the proof itself uses no computer) | Proposition 1; SI Section S1.2 | `output/arb_analytic_check.txt` | < 1 s |
| `py/arb_alpha010.py` | The limiting two-sided coverage at α = 0.10 at all 48,000 one-sided limits with θ<sub>M</sub> < 24,000, in ball arithmetic (numerical; repeats the double-precision search of `02a`) | Section 4.4; SI Section S2.2 | `output/arb_alpha010.txt` | 11 s |
| `py/arb_lower_limit.py` | Computer-assisted part of the proof that the exact (Garwood) lower limit exceeds n − z√n for every count n ≥ 1 at α = 0.10, 0.05, 0.01, 0.001: P{Gamma(n) ≤ n − z√n} < α/2 in ball arithmetic for n ≤ 10⁴ (part of the proof at α = 0.10; a check at the other levels, where the proof is analytic) and the constants of the analytic bound for n > 10⁴ at α = 0.10 | Section 5; SI Lemma S1.8, Sections S1.7, S2.2 | `output/arb_lower_limit.txt` | 2 s |
| `08a_rigor_ratio1e4.R` | Independent base-R check with explicit error bounds (`notes/error_bounds_R.tex`): the configuration with weight ratio 10⁴:1 | Proposition S2.1; SI Section S2.1 | `output/08a_rigor_ratio1e4.txt` | < 1 s |
| `08b_rigor_sup.R` | Independent base-R check: the supremum of the joint limit (with the Berry–Esseen constant 0.7975 of van Beek 1972, a larger bound than that of the SI, so its finite range, 2 ≤ K ≤ 66,504, contains that of `py/arb_sup.py`; `08c` and `08d` use the same constant) | Theorem 2; SI Section S2.1 | `output/08b_rigor_sup.txt` | 36 s |
| `08c_rigor_twosided.R` | Independent base-R check: the infimum of the limiting two-sided coverage | Theorem S1; SI Section S2.1 | `output/08c_rigor_twosided.txt` | 1.6 min |
| `08d_rigor_fixed_c.R` | Independent base-R check: ψ_p(a) < ψ_p(1) | Theorem S2; SI Section S2.1 | `output/08d_rigor_fixed_c.txt` | 18 s |
| `08e_rigor_moderate.R` | Independent base-R check: the moderate configuration; its floating-point check line also gives the two-sided coverage in (a), 0.9613982 (numerical, not part of the proof) | Proposition 2, Section 3 (two-sided coverage 0.9614); SI Sections S2.1, S2.2 (two-sided coverage 0.9613982) | `output/08e_rigor_moderate.txt` | 10 s |
| `07a_stat_fig_limit.R` | Limiting upper error, α = 0.05 | Figure 1 | `figures/Nonomiya_Fig1.pdf`, `.eps`; log `figures/logs/07a_stat_fig_limit_log.txt` | about 1 s |
| `07b_stat_fig_maps.R` | Finite two-weight maps by level | Figure 2 | `figures/Nonomiya_Fig2.pdf`, `.eps`; log `figures/logs/07b_stat_fig_maps_log.txt` | about 1 s |
| `07c_stat_tables.R` | The limits table and the table of finite two-weight configurations | Tables 1 and S2 | `tables/table_limits.tex`, `tables/table_two_weight.tex`; log `tables/logs/07c_stat_tables_log.txt` | < 1 s |

Files that are sourced by the scripts above and not run alone:

| File | Content |
| --- | --- |
| `A0_core.R` | Functions of the Fay–Feuer interval and the Garwood limits, used by `06` |
| `A0_data_check.R` | Check for the data files needed by `03`, `03b` and `05`; stops with instructions when one is missing |
| `07_stat_helpers.R` | Functions shared by `07a`–`07c` (reading `output/`, checks, figure devices) |
| `08_rigor_lib.R` | Functions of the independent base-R check with explicit error bounds (`notes/error_bounds_R.tex`): rounding (Lemma E1), Stirling's bound for log-gamma (Lemma E2), exp, log and log1p from the basic operations and the constants π and log 2 (Lemma E3), series (G), (P) and (N), enclosure of *z* |
| `py/arb_lib.py` | Functions shared by the Python scripts: gamma and Poisson probabilities from the regularized incomplete gamma function of Arb, the enclosure of *z*, outward-rounded printing, the Berry–Esseen constants |

## Running times and numerical accuracy

Times are wall-clock times measured on 2026-12-02 (R 4.4.3, Apple silicon laptop, two R processes at a time), from runs of `sh run_all.sh` with and without `--only`; `03b` was timed in a separate run. The total of about 47 minutes for a full run is an estimate from these runs, not a measured full run. `sh run_all.sh --list` prints rounded estimates in minutes.

The Python times are from 2026-12-03 (Python 3.11.12, python-flint 0.9.0, the same laptop; `ARB_PROCS=4`).

The computer-assisted proofs of the article are the Python scripts (SI Appendix S2): every quantity is a ball
of Arb that contains the exact value, every decision is taken on a ball whose sign is certified, and the
results rest on the correct implementation of Arb and of the software and hardware that run it. Their first
output line records the versions of python-flint, FLINT and Python; `run_all.sh` ignores that line when it
compares outputs.

The independent base-R check `08a`–`08e` rests on one assumption, (A1) of `notes/error_bounds_R.tex`: addition,
subtraction, multiplication, division and the square root follow IEEE 754 binary64 with rounding to nearest
(the result is exact when it is a double, and otherwise has relative error at most 2⁻⁵³ plus, for subnormal
results, an absolute error at most 2⁻¹⁰⁷⁵), and `floor`, `ceiling`, the absolute value, the change of sign
and comparisons are exact. The rounding-error bounds of Lemma E1 use the hypothesis (H) that every product
or quotient in a chain is finite, nonzero and normal; the scripts enforce it by checks at run time or by
truncating series at 2⁻⁹⁰⁰, and the few places where a subnormal value can occur are covered by explicit
absolute bounds. The bound for sums applies to summation in double precision; in the recorded runs `sum` and
`cumprod` operate in double precision (`capabilities("long.double")` is `FALSE`).
Overflow is excluded: every function stops unless its intermediate sums and its result are finite. The
distribution and quantile functions of R and its `exp`, `log`, `log1p`, power function and constant `pi`
enter no bound: they appear only in output lines marked as checks and in candidate values verified afterwards;
the exponential, the logarithm and log(1 + d) are computed from the basic operations (Lemma E3, relative
error at most 2⁻⁴⁷; the full derivation of these bounds is in `notes/derivation_exp_log.md`), and the error analysis uses the bound ε_f = 10⁻¹² for their relative errors (the
environment variable `RIGOR_EPS_F` sets another value; values below 2⁻⁴⁷ are refused). Decimal parameters are
entered as quotients of integers and enclosed by interval arithmetic. Printed enclosures are rounded outwards,
upper bounds upwards, lower bounds and margins downwards. Besides (A1), the results rest on the correct
execution of the code by the R interpreter and the processor.

## Python environment

The Python scripts need Python 3.11 and python-flint 0.9.0 in a virtual environment `.venv` at the repository
root (not part of the repository):

```sh
python3.11 -m venv .venv
.venv/bin/pip install -r py/requirements.txt
.venv/bin/python py/arb_moderate.py > output/arb_moderate.txt 2>&1
```

`run_all.sh` uses `.venv/bin/python` (or the interpreter named by the environment variable `PYTHON`). It does
not create the environment: if the interpreter is missing or cannot import python-flint, it skips the Python
scripts with a message and keeps their recorded outputs. `sh run_all.sh --only py` runs the Python scripts
only. `ARB_PROCS` sets the number of worker processes of `arb_sup.py` and `arb_twosided.py` (default 4; the
results do not depend on it).

## Data

`data/README.md` describes every file: source, date of access, processing and the terms of use of the source.
The analyses use public aggregated statistics and a published table; no individual-level data are used.

Distributed in `data/`: `standard_populations.csv` (SEER standard populations) and `wb_population_2020.csv`
(World Bank population estimates). Not distributed, because the terms of redistribution of their sources were
not confirmed:

| File | Source | Read by |
| --- | --- | --- |
| `data/gho_lifetable_2019.csv` | WHO Global Health Observatory, 2019 life tables (OData API) | `R/03`, `R/03b` |
| `data/kwt_population_2022.csv` | Population of Kuwait by nationality, sex and age group, Gulf Labour Markets, Migration and Population Programme (from the Kuwait Central Statistical Bureau) | `R/03`, `R/03b` |
| `data/fay1997_table2.csv` | Table II of Fay and Feuer (1997), p. 800 | `R/03`, `R/03b`, `R/05` |

To run `R/03`, `R/03b` and `R/05`, obtain these three files from their sources as described in `data/README.md`
(section "Files not distributed": the requests or the table to read, the columns, their order and the checks of
the transcription), and save them in `data/` under exactly these names. Without them,
`R/03_realistic_example.R`, `R/03b_higher_levels.R` and `R/05_table2_tau_limit.R` stop with a message naming the
missing files, `run_all.sh` skips the three scripts and keeps their recorded outputs, and all other scripts
run. The recorded outputs of `R/03`, `R/03b` and `R/05` are in `output/`.
The distributed data are not covered by the license of the code; their use is subject to the terms of their
sources.

## Citation

Bibliographic details of the article will be added here when they are available. Until then, please cite the
article by author and title, together with this repository.

## License

The code (the files in `R/`, `py/` and `run_all.sh`) is released under the MIT License; see `LICENSE`. The files in
`data/` are distributed under the terms of their sources (see `data/README.md`) and are not covered by that
license.
