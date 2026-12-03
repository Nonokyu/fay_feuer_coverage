#!/bin/sh
# Re-run the scripts and compare the new output with the recorded one.
# POSIX sh + Rscript (base R only) + Python for the computer-assisted proofs (py/; Python 3.11 with
# python-flint, pinned in py/requirements.txt). Run from the repository root:
#
#   sh run_all.sh --list            print the commands, stages and time estimates; runs nothing
#   sh run_all.sh                   full run (see README.md for the time)
#   sh run_all.sh --only 08         only the commands whose script name starts with R/08 (here R/08a-R/08e);
#                                   several prefixes separated by commas: --only 02e,06,08; --only py runs
#                                   the Python scripts py/arb_*.py
#
# The Python scripts run with .venv/bin/python (or the interpreter named by the environment variable PYTHON).
# If that interpreter is missing, or cannot import python-flint, they are skipped with a message and their
# recorded outputs are kept; README.md shows how to create .venv (the script does not install anything).
#   sh run_all.sh --figures-only    only the figure and table scripts R/07* (under a minute; needs output/)
#
# Full run:
#   1. moves output/ to output_backup_<date-time>/ and creates an empty output/; copies figures/ and tables/
#      to the same backup directory;
#   2. runs stage 1 (computations; they read only data/ and R/), at most MAXJOBS R processes at a time
#      (default 2); stage 2, one script at a time: the scripts that start 4 worker processes of their own
#      (R/03b, which reads data/; R/02e, which reads output/ of R/02b and R/02d) and the Python scripts
#      py/arb_*.py (computer-assisted proofs in ball arithmetic; two of them use ARB_PROCS=4 worker processes); stage 3 (figures and
#      tables, R/07*, which read output/), MAXJOBS at a time;
#   3. writes the comparison with the backup to run_all_diff_<date-time>.txt and prints its summary.
# With --only, the outputs of the selected commands are moved to output_backup_<date-time>/ (and figures/ and
# tables/ copied there if an R/07 script is selected), the selected commands are run, and only their outputs
# are compared.
# A file counts as "same except timing" if it differs only in lines with running times ("elapsed ...",
# "(... s)", "modification time", "job times"). PDF and EPS figures are not compared (they carry a creation date); the
# figure scripts check their numbers in their logs.
# Nothing is deleted: the backup directory stays until you remove it.

set -f                      # no globbing in the argument lists
MAXJOBS=${MAXJOBS:-2}
STAMP=$(date +%Y%m%d_%H%M%S)
BACKUP="output_backup_$STAMP"
DIFF="run_all_diff_$STAMP.txt"
SKIPLOG="$BACKUP/.skipped"
MODE="${1:-full}"
ONLY="${2:-}"
PY=${PYTHON:-.venv/bin/python}

if [ ! -f R/A0_core.R ] || [ ! -d data ]; then
  echo "run from the repository root (the directory with R/, data/ and output/)" >&2; exit 1
fi

# ---- command lists: one job per line,  <output file>|<estimated minutes>|<environment>|<Rscript arguments> ---
# <environment> is empty or VAR=value (passed to the script with env). Longest jobs first.
stage1() { cat <<'EOF'
output/03_realistic_example.txt|10||R/03_realistic_example.R
output/04_published_settings.txt|10||R/04_published_settings.R
output/02d_levels_map_a010_005.txt|10||R/02d_levels_map.R 0.1,0.05
output/01_two_weight_exact.txt|1||R/01_two_weight_exact.R
output/02d_levels_map_a001.txt|7||R/02d_levels_map.R 0.01
output/02d_levels_map_a0001.txt|7||R/02d_levels_map.R 0.001
output/02b_finite_exact.txt|6||R/02b_finite_exact.R
output/08c_rigor_twosided.txt|2||R/08c_rigor_twosided.R
output/02c_more_weights.txt|1||R/02c_more_weights.R
output/08b_rigor_sup.txt|1||R/08b_rigor_sup.R
output/06_theory_checks.txt|1||R/06_theory_checks.R
output/08d_rigor_fixed_c.txt|1||R/08d_rigor_fixed_c.R
output/02a_limit_two_weight.txt|1||R/02a_limit_two_weight.R
output/05_table2_tau_limit.txt|1||R/05_table2_tau_limit.R
output/08a_rigor_ratio1e4.txt|1||R/08a_rigor_ratio1e4.R
output/08e_rigor_moderate.txt|1||R/08e_rigor_moderate.R
EOF
}
# stage 2: scripts with 4 worker processes of their own (their argument; package parallel of base R), run one
# at a time so that at most 4 R workers compete: R/03b (99% and 99.9% public-data computations; reads data/);
# R/02e (recomputes the values of output/02b_finite_exact.txt and output/02d_levels_map_*.txt by a double sum)
stage2() { cat <<'EOF'
output/03b_higher_levels.txt|11||R/03b_higher_levels.R 4
output/02e_direct_check.txt|3||R/02e_direct_check.R 4
output/arb_twosided.txt|3||py/arb_twosided.py
output/arb_fixed_c.txt|1||py/arb_fixed_c.py
output/arb_sup.txt|1||py/arb_sup.py
output/arb_alpha010.txt|1||py/arb_alpha010.py
output/arb_moderate.txt|1||py/arb_moderate.py
output/arb_ratio1e4.txt|1||py/arb_ratio1e4.py
output/arb_analytic_check.txt|1||py/arb_analytic_check.py
output/arb_lower_limit.txt|1||py/arb_lower_limit.py
EOF
}
# stage 3: figures and tables (read output/, including output/06_theory_checks.txt; every number checked in the logs)
stage3() { cat <<'EOF'
figures/logs/07a_stat_fig_limit_log.txt|1||R/07a_stat_fig_limit.R
figures/logs/07b_stat_fig_maps_log.txt|1||R/07b_stat_fig_maps.R
tables/logs/07c_stat_tables_log.txt|1||R/07c_stat_tables.R
EOF
}

# ---- data files not distributed with the repository (data/README.md): scripts that need them are skipped -----
needs_data() {   # $1 script; prints the data files it needs
  case "$1" in
    R/03_realistic_example.R) echo "data/fay1997_table2.csv data/standard_populations.csv data/wb_population_2020.csv data/gho_lifetable_2019.csv data/kwt_population_2022.csv" ;;
    R/03b_higher_levels.R)    echo "data/fay1997_table2.csv data/standard_populations.csv data/wb_population_2020.csv data/gho_lifetable_2019.csv data/kwt_population_2022.csv" ;;
    R/05_table2_tau_limit.R)  echo "data/fay1997_table2.csv" ;;
  esac
}
missing_data() {
  case "$1" in
    *.py) if [ -x "$PY" ] && "$PY" -c "import flint" > /dev/null 2>&1; then echo ""
          else echo " Python with python-flint at $PY (see README.md, 'Python environment')"; fi
          return ;;
  esac
  m=""; for d in $(needs_data "$1"); do [ -f "$d" ] || m="$m $d"; done; echo "$m"; }
interp() { case "$1" in *.py) echo "$PY" ;; *) echo "Rscript" ;; esac; }

# ---- selection for --only: the lines whose script starts with R/<prefix> for one of the prefixes ------------
select_only() {
  while IFS='|' read -r out est envv args; do
    [ -z "$args" ] && continue
    script=${args%% *}
    for p in $(echo "$ONLY" | tr ',' ' '); do
      case "$script" in "R/$p"*|"$p"/*|"py/$p"*) printf '%s|%s|%s|%s\n' "$out" "$est" "$envv" "$args"; break ;; esac
    done
  done
}

# ---- run a list with at most MAXJOBS concurrent R processes (batches; each batch waits for its jobs) --------
run_list() {
  n=0
  while IFS='|' read -r out est envv args; do
    [ -z "$args" ] && continue
    mkdir -p "$(dirname "$out")"
    script=${args%% *}; miss=$(missing_data "$script")
    if [ -n "$miss" ]; then
      echo "$(date +%H:%M:%S) SKIP   $args  (not available:$miss; see README.md and data/README.md); recorded output kept"
      [ -f "$BACKUP/$(basename "$out")" ] && cp "$BACKUP/$(basename "$out")" "$out"
      echo "$out" >> "$SKIPLOG"
      continue
    fi
    echo "$(date +%H:%M:%S) start  ${envv:+$envv }$(interp "$script") $args  > $out"
    env $envv $(interp "$script") $args > "$out" 2>&1 < /dev/null &
    n=$((n + 1))
    if [ "$n" -ge "$MAXJOBS" ]; then wait; n=0; fi
  done
  wait
}
list_stage() {
  total=0
  while IFS='|' read -r out est envv args; do
    [ -z "$args" ] && continue
    script=${args%% *}; miss=$(missing_data "$script")
    if [ -n "$miss" ]; then note="   [skipped: not available:$miss]"; else note=""; fi
    printf '  %3s min  %s%s %s > %s 2>&1%s\n' "$est" "${envv:+$envv }" "$(interp "$script")" "$args" "$out" "$note"
    total=$((total + est))
  done
  printf '  stage total, one at a time: about %d min\n' "$total"
}

# ---- comparison ---------------------------------------------------------------------------------------------
normalize() {   # drop or mask running times (and the environment line of the Python outputs)
  sed -E -e '/elapsed/d' -e '/modification time/d' -e '/^real|^user|^sys/d' -e '/^job times/d' -e '/^python-flint [0-9]/d' \
         -e 's/[0-9]+(\.[0-9]+)? s\)/N s)/g' -e 's/\(time [0-9.]+ s\)/(time N s)/g' "$1"
}
compare_pair() {  # $1 old file, $2 new file
  f="$1"; g="$2"
  if [ ! -f "$g" ]; then echo "MISSING-IN-NEW   $g"; return; fi
  if cmp -s "$f" "$g"; then echo "identical        $g"
  elif [ "$(normalize "$f" | cksum)" = "$(normalize "$g" | cksum)" ]; then echo "same-but-timing  $g"
  else echo "DIFFERENT        $g"; fi
}
compare_dir() {   # $1 old directory, $2 new directory
  old="$1"; new="$2"
  for f in "$old"/*; do
    [ -f "$f" ] || continue
    b=$(basename "$f")
    case "$b" in *.pdf|*.eps) continue ;; esac
    compare_pair "$f" "$new/$b"
  done
  for f in "$new"/*; do
    [ -f "$f" ] || continue
    b=$(basename "$f"); [ -f "$old/$b" ] || echo "NEW-ONLY         $f"
  done
}
summary() {
  echo; echo "== comparison written to $DIFF =="
  if [ -s "$SKIPLOG" ]; then
    echo "  not re-run (data files or the Python environment missing; the recorded output was copied back, so it counts as identical):"
    sed 's/^/    /' "$SKIPLOG"
  fi
  for k in identical same-but-timing DIFFERENT MISSING-IN-NEW NEW-ONLY; do
    printf '  %-16s %s\n' "$k" "$(grep -c "^$k" "$DIFF")"
  done
  echo "  check logs (every check line starts with OK; a failed check stops the script):"
  for g in figures/logs/*_log.txt tables/logs/*_log.txt; do
    [ -f "$g" ] || continue
    printf '    %-40s OK %3s  FAIL %s  %s\n' "$g" "$(grep -c '^OK' "$g")" "$(grep -c '^FAIL' "$g")" "$(grep '^checks:' "$g")"
  done
  echo "  files marked DIFFERENT: compare with  diff $BACKUP/<file> output/<file>"
}
backup_figs() {
  mkdir -p "$BACKUP/figures" "$BACKUP/tables" "$BACKUP/figures_logs" "$BACKUP/tables_logs"
  cp figures/*.pdf figures/*.eps "$BACKUP/figures/" 2>/dev/null; cp tables/*.tex "$BACKUP/tables/" 2>/dev/null
  cp figures/logs/* "$BACKUP/figures_logs/" 2>/dev/null; cp tables/logs/* "$BACKUP/tables_logs/" 2>/dev/null
}
compare_figs() {
  compare_dir "$BACKUP/tables" tables; compare_dir "$BACKUP/tables_logs" tables/logs
  compare_dir "$BACKUP/figures_logs" figures/logs
}

set +f
case "$MODE" in
  --list)
    echo "stage 1 (computations; read data/ and R/ only; $MAXJOBS at a time):"; stage1 | list_stage
    echo "stage 2 (scripts with worker processes of their own, and the Python scripts; one at a time):"; stage2 | list_stage
    echo "stage 3 (figures and tables; read output/; $MAXJOBS at a time):"; stage3 | list_stage ;;
  --only)
    if [ -z "$ONLY" ]; then echo "usage: sh run_all.sh --only <prefix>[,<prefix>...]   (for example --only 08)" >&2; exit 1; fi
    if [ -d "$BACKUP" ]; then echo "$BACKUP exists" >&2; exit 1; fi
    mkdir -p "$BACKUP"
    set -f; { stage1 | select_only; stage2 | select_only; } > "$BACKUP/.only1"; stage3 | select_only > "$BACKUP/.only2"; set +f
    if [ ! -s "$BACKUP/.only1" ] && [ ! -s "$BACKUP/.only2" ]; then
      rm -rf "$BACKUP"; echo "no command of run_all.sh matches --only $ONLY (see --list)" >&2; exit 1; fi
    while IFS='|' read -r out est envv args; do [ -f "$out" ] && mv "$out" "$BACKUP/"; done < "$BACKUP/.only1"
    [ -s "$BACKUP/.only2" ] && backup_figs
    echo "outputs of the selected commands moved to $BACKUP"
    echo "== stages 1 and 2 (selected) =="; set -f
    stage1 | select_only | run_list; stage2 | select_only | MAXJOBS=1 run_list
    echo "== stage 3 (selected) =="; run_list < "$BACKUP/.only2"; set +f
    { while IFS='|' read -r out est envv args; do
        if [ -f "$BACKUP/$(basename "$out")" ]; then compare_pair "$BACKUP/$(basename "$out")" "$out"
        else echo "NEW-ONLY         $out"; fi
      done < "$BACKUP/.only1"
      if [ -s "$BACKUP/.only2" ]; then compare_figs; fi; } > "$DIFF"
    rm -f "$BACKUP/.only1" "$BACKUP/.only2"
    summary ;;
  --figures-only)
    mkdir -p "$BACKUP"; backup_figs
    set -f; stage3 | run_list; set +f
    compare_figs > "$DIFF"; summary ;;
  full)
    if [ -d "$BACKUP" ]; then echo "$BACKUP exists" >&2; exit 1; fi
    mv output "$BACKUP" && mkdir output || exit 1
    backup_figs
    echo "existing output moved to $BACKUP"
    echo "== stage 1 =="; stage1 > "$BACKUP/.stage1"; set -f; run_list < "$BACKUP/.stage1"; set +f
    echo "== stage 2 =="; set -f; stage2 | MAXJOBS=1 run_list
    echo "== stage 3 =="; stage3 | run_list; set +f
    rm -f "$BACKUP/.stage1"   # $BACKUP/.skipped is a dot file and is not compared
    { compare_dir "$BACKUP" output; compare_figs; } > "$DIFF"
    summary ;;
  *) echo "usage: sh run_all.sh [--list | --only <prefix>[,<prefix>...] | --figures-only]" >&2; exit 1 ;;
esac
