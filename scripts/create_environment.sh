#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
name="glm-tang-processing"
locked=false
for argument in "$@"; do
  if [[ "$argument" == "--locked" ]]; then
    locked=true
  else
    name="$argument"
  fi
done
if $locked; then
  if mamba env list | awk '{print $1}' | grep -qx "$name"; then
    mamba env remove --name "$name" --yes
  fi
  mamba create --name "$name" --file "$root/environment-lock-linux-64.txt" --yes
  mamba run --name "$name" python -m pip install --requirement "$root/requirements-lock.txt"
  exit
fi
if mamba env list | awk '{print $1}' | grep -qx "$name"; then
  mamba env update --name "$name" --file "$root/environment.yml" --prune --yes
else
  mamba env create --name "$name" --file "$root/environment.yml" --yes
fi
