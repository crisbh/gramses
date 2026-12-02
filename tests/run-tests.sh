#!/usr/bin/env bash
# Run the GRAMSES tests.
#
# Usage: tests/run-tests.sh [-n NPROC] [-x EXECUTABLE] [CASE ...]
#
# A test is a directory tests/<test>/ holding one namelist per case, an optional setup.py that
# writes inputs into the work directory, and a check.py that prints PASSED or FAILED and exits
# non-zero on failure. A case is named <test>/<namelist without .nml>, e.g. zeldovich/newtonian;
# without arguments every case runs. Each case runs in tests/work/<test>/<case>/, which is
# kept for inspection (run.log, check.log, outputs).
#
#   -n NPROC        MPI processes per run (default 2)
#   -x EXECUTABLE   RAMSES binary (default bin/ramses3d; build it first, see
#                   docs/pages/building-and-running.md)
#
# MPIRUN overrides the launcher (default "mpirun"; e.g. MPIRUN="mpirun --oversubscribe").
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
root=$(dirname "$here")

usage() { sed -n '2,/^set /{/^set /d;s/^# \{0,1\}//;p;}' "${BASH_SOURCE[0]}"; }

nproc=2
exe="$root/bin/ramses3d"
while getopts "n:x:h" opt; do
  case $opt in
    n) nproc=$OPTARG ;;
    x) exe=$OPTARG ;;
    h)
      usage
      exit 0
      ;;
    *)
      usage >&2
      exit 2
      ;;
  esac
done
shift $((OPTIND - 1))

if [[ ! -x $exe ]]; then
  echo "error: no executable at $exe; build it in bin/ first" >&2
  exit 2
fi
exe="$(cd "$(dirname "$exe")" && pwd)/$(basename "$exe")"
read -ra launcher <<<"${MPIRUN:-mpirun}"

cases=("$@")
if ((${#cases[@]} == 0)); then
  for nml in "$here"/*/*.nml; do
    cases+=("$(basename "$(dirname "$nml")")/$(basename "$nml" .nml)")
  done
fi

failed=()
for case in "${cases[@]}"; do
  test=${case%%/*}
  name=${case#*/}
  src="$here/$test"
  if [[ ! -f $src/$name.nml || ! -f $src/check.py ]]; then
    echo "error: $case needs $src/$name.nml and $src/check.py" >&2
    exit 2
  fi
  work="$here/work/$test/$name"
  rm -rf "$work"
  mkdir -p "$work"
  cp "$src/$name.nml" "$work/"
  if [[ -f $src/setup.py ]]; then
    python3 "$src/setup.py" "$work"
  fi

  printf '%-32s ' "$case"
  start=$SECONDS
  # RAMSES exits with status 0 even when it stops on an error, so check.py decides.
  (cd "$work" && "${launcher[@]}" -np "$nproc" "$exe" "$name.nml" >run.log 2>&1) || true
  if python3 "$src/check.py" "$work" "$name" >"$work/check.log" 2>&1; then
    echo "PASSED ($((SECONDS - start)) s)"
  else
    echo "FAILED ($((SECONDS - start)) s)"
    failed+=("$case")
    sed 's/^/    /' "$work/check.log"
    echo "    --- last lines of $work/run.log:"
    tail -n 15 "$work/run.log" | sed 's/^/    /'
  fi
done

if ((${#failed[@]} > 0)); then
  echo "${#failed[@]} of ${#cases[@]} cases failed: ${failed[*]}"
  exit 1
fi
echo "all ${#cases[@]} cases passed"
