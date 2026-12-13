#!/bin/bash
# usage: 03_run_benchmark.sh <work_folder>
# Runs every operation in its own process under /usr/bin/time -l (macOS; on Linux use
# /usr/bin/time -v and adjust the two grep lines) and writes results.csv in <work_folder>.
set -e
W=$(cd "$1" && pwd); HERE=$(cd "$(dirname "$0")" && pwd); export HLCA_WORKDIR="$W"
cd "$W"; rm -f results.csv
for op in norm hvg dot umap_individual umap_cull umap_merge umap_cullmerge pseudobulk sketch wilcox wilcox_unblocked inmem gsea_pb; do
  log="log_${op}.txt"
  /usr/bin/time -l Rscript --vanilla "$HERE/02_bench.R" "$op" > "$log" 2>&1 || true
  real=$(grep -E "^ +[0-9.]+ real" "$log" | awk '{print $1}')
  rss=$(grep "maximum resident set size" "$log" | awk '{print $1}')
  foot=$(grep "peak memory footprint" "$log" | awk '{print $1}')
  echo "$op,wall_s=$real,max_rss_GB=$(python3 -c "print(round($rss/1e9,2))"),peak_footprint_GB=$(python3 -c "print(round($foot/1e9,2))"),$(grep '^RESULT' "$log" | tail -1)" >> results.csv
done
cat results.csv
