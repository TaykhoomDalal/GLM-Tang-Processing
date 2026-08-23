#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
name="glm-tang-processing"
locked=false
name_set=false
while [[ $# -gt 0 ]]; do
  case "$1" in
    --locked)
      locked=true
      ;;
    -h|--help)
      echo "usage: $0 [--locked] [environment-name]"
      exit
      ;;
    -*)
      echo "unknown option: $1" >&2
      exit 2
      ;;
    *)
      if $name_set; then
        echo "only one environment name may be supplied" >&2
        exit 2
      fi
      name="$1"
      name_set=true
      ;;
  esac
  shift
done

if [[ ! "$name" =~ ^[A-Za-z0-9._-]+$ ]]; then
  echo "environment name must contain only letters, numbers, '.', '_', or '-'" >&2
  exit 2
fi
if ! command -v mamba >/dev/null 2>&1; then
  echo "mamba was not found; install Miniforge first" >&2
  exit 1
fi

environment_exists() {
  mamba env list | awk '{print $1}' | grep -Fxq "$name"
}

validate_prefix() {
  mamba run --prefix "$1" python -c \
    'import h5py, numpy, openpyxl, pandas, pyarrow, pyfaidx, shutil; assert shutil.which("minimap2"); assert shutil.which("liftOver")'
}

validate_name() {
  mamba run --name "$name" python -c \
    'import h5py, numpy, openpyxl, pandas, pyarrow, pyfaidx, shutil; assert shutil.which("minimap2"); assert shutil.which("liftOver")'
}

if $locked; then
  platform="$(
    mamba info --json |
      python -c 'import json, sys; print(json.load(sys.stdin)["platform"])'
  )"
  if [[ "$platform" != "linux-64" ]]; then
    echo "--locked requires the audited linux-64 platform, found $platform" >&2
    exit 1
  fi

  if ! environment_exists; then
    mamba create \
      --name "$name" \
      --file "$root/environment-lock-linux-64.txt" \
      --yes
    mamba run --name "$name" python -m pip install \
      --requirement "$root/requirements-lock.txt"
    validate_name
    echo "validated locked environment: $name"
    exit
  fi

  base="$(mamba info --base)"
  candidate="$base/envs/.${name}.candidate.$$"
  keep_candidate=false
  cleanup() {
    if [[ -d "$candidate" ]]; then
      if $keep_candidate; then
        echo "validated candidate retained for recovery: $candidate" >&2
      else
        mamba env remove --prefix "$candidate" --yes >/dev/null 2>&1 || true
      fi
    fi
  }
  trap cleanup EXIT

  mamba create \
    --prefix "$candidate" \
    --file "$root/environment-lock-linux-64.txt" \
    --yes
  mamba run --prefix "$candidate" python -m pip install \
    --requirement "$root/requirements-lock.txt"
  validate_prefix "$candidate"
  echo "validated replacement candidate: $candidate"

  keep_candidate=true
  mamba env remove --name "$name" --yes
  mamba create --name "$name" --clone "$candidate" --yes
  validate_name
  keep_candidate=false
  mamba env remove --prefix "$candidate" --yes
  trap - EXIT
  echo "validated locked environment: $name"
  exit
fi

if environment_exists; then
  mamba env update --name "$name" --file "$root/environment.yml" --prune --yes
else
  mamba env create --name "$name" --file "$root/environment.yml" --yes
fi
validate_name
echo "validated environment: $name"
