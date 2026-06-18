#!/bin/bash
#SBATCH --job-name=HT29_fastq_check
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/HT29_fastq_check_%j.out
#SBATCH --error=logs/HT29_fastq_check_%j.err

set -euo pipefail

FASTQ_ROOT=/groups/ac2248_gp/shares/HT29_TReK_fastq
OUT=results/fastq_integrity_check.tsv

mkdir -p results logs

echo -e "status\tfastq" > "$OUT"

find "$FASTQ_ROOT" -name "*.fastq.gz" -print0 |
  xargs -0 -n 1 -P 8 bash -c '
    f="$1"
    if gzip -t "$f" 2>/dev/null; then
      echo -e "OK\t$f"
    else
      echo -e "BAD_FASTQ\t$f"
    fi
  ' _ >> "$OUT"

echo "Done. Results: $OUT"
grep "^BAD_FASTQ" "$OUT" || true
