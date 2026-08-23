#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python "$root/scripts/download_data.py"
for task in lenti-mpra chip-seq cagi-variant-effect alternative-splicing insert-seq eclip-seq; do
  python "$root/$task/process.py"
done
python "$root/scripts/verify_outputs.py"
