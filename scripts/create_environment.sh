#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
name="glm-tang-processing"
locked=false
dry_run=false
name_set=false
while [[ $# -gt 0 ]]; do
  case "$1" in
    --locked)
      locked=true
      ;;
    --dry-run)
      dry_run=true
      ;;
    -h|--help)
      echo "usage: $0 [--locked] [--dry-run] [environment-name]"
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
if $dry_run && ! $locked; then
  echo "--dry-run requires --locked" >&2
  exit 2
fi

lock="$root/environment-lock-linux-64.txt"
requirements="$root/requirements-lock.txt"

validate_explicit_lock() {
  python - "$lock" <<'PY'
import sys
from pathlib import Path
from urllib.parse import urlsplit

path = Path(sys.argv[1])
lines = [
    line.strip()
    for line in path.read_text(encoding="utf-8").splitlines()
    if line.strip() and not line.lstrip().startswith("#")
]
if not lines or lines[0] != "@EXPLICIT":
    raise SystemExit(f"{path}: first non-comment line must be @EXPLICIT")
urls = lines[1:]
if not urls:
    raise SystemExit(f"{path}: explicit lock contains no package URLs")
platforms = set()
for line in urls:
    parsed = urlsplit(line)
    if (
        parsed.scheme != "https"
        or not parsed.netloc
        or parsed.username is not None
        or parsed.password is not None
        or parsed.query
        or parsed.fragment
        or not parsed.path.endswith((".conda", ".tar.bz2"))
    ):
        raise SystemExit(f"{path}: invalid explicit package URL: {line}")
    parts = set(parsed.path.split("/"))
    package_platforms = parts & {"linux-64", "noarch"}
    if len(package_platforms) != 1:
        raise SystemExit(f"{path}: package URL lacks one valid subdir: {line}")
    platforms.update(package_platforms)
if "linux-64" not in platforms:
    raise SystemExit(f"{path}: lock has no linux-64 packages")
PY
}

validate_lock_dry_run() {
  local base probe
  base="$(mamba info --base)"
  probe="$base/envs/.${name}.lock-dry-run.$$"
  if [[ -e "$probe" ]]; then
    echo "lock dry-run prefix already exists: $probe" >&2
    return 1
  fi
  mamba create \
    --dry-run \
    --prefix "$probe" \
    --file "$lock" \
    --yes \
    >/dev/null
  if [[ -d "$probe" ]]; then
    rmdir "$probe" 2>/dev/null || {
      echo "mamba dry-run unexpectedly populated $probe" >&2
      return 1
    }
  fi
}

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
  if [[ ! -f "$lock" || ! -f "$requirements" ]]; then
    echo "locked environment files are missing" >&2
    exit 1
  fi
  platform="$(
    mamba info --json |
      python -c 'import json, sys; print(json.load(sys.stdin)["platform"])'
  )"
  if [[ "$platform" != "linux-64" ]]; then
    echo "--locked requires the audited linux-64 platform, found $platform" >&2
    exit 1
  fi
  validate_explicit_lock
  validate_lock_dry_run
  if $dry_run; then
    echo "validated explicit linux-64 lock with the Mamba dry-run parser"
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
    --file "$lock" \
    --yes
  mamba run --prefix "$candidate" python -m pip install \
    --no-deps \
    --requirement "$requirements"
  validate_prefix "$candidate"
  echo "validated locked candidate: $candidate"

  keep_candidate=true
  if environment_exists; then
    mamba env remove --name "$name" --yes
  fi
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
