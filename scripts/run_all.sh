#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
environment="${1:-glm-tang-processing}"
if [[ "$environment" == "-h" || "$environment" == "--help" ]]; then
  echo "usage: $0 [environment-name]"
  exit
fi
if [[ $# -gt 1 ]]; then
  echo "usage: $0 [environment-name]" >&2
  exit 2
fi
if [[ ! "$environment" =~ ^[A-Za-z0-9._-]+$ ]]; then
  echo "invalid environment name: $environment" >&2
  exit 2
fi
if ! command -v mamba >/dev/null 2>&1; then
  echo "mamba was not found; create the named environment first" >&2
  exit 1
fi

run_python() {
  mamba run --name "$environment" python "$@"
}

run_python "$root/scripts/download_data.py"
for task in lenti-mpra chip-seq cagi-variant-effect alternative-splicing insert-seq eclip-seq; do
  run_python "$root/$task/process.py"
done
run_python "$root/scripts/verify_outputs.py"
