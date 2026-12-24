#!/usr/bin/env bash
# The real data the Python tests run on, from nothing: fetch it
# (scripts/fetch-test-data.sh), process it with this build's mxi, and say which
# environment variables name what.
#
# Usage:
#   scripts/setup_test_data.sh [--build DIR]
#
# --build DIR   the build whose mxi to run, and the tests are to: $MXI_BUILD, or
#               <repo>/build, where it is not given
#
# The results are in $MXI_TEST_DATA/ins10/processed/ (default:
# <repo>/test-data/), made afresh each time -- a build that has changed wants
# them again -- and the last ones kept if a step fails. The variables are
# printed, and written to environment.sh there, to be sourced.

set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/.." && pwd)"

build="${MXI_BUILD:-$root/build}"
while (( $# > 0 )); do
  case "$1" in
    --build)
      if (( $# < 2 )); then
        echo "--build wants a directory" >&2
        exit 2
      fi
      build="$2"
      shift 2
      ;;
    -h|--help)
      awk 'NR > 1 { if (!/^#/) exit; sub(/^# ?/, ""); print }' "${BASH_SOURCE[0]}"
      exit 0
      ;;
    *)
      echo "unknown argument: $1 (try --help)" >&2
      exit 2
      ;;
  esac
done

if [[ ! -x "$build/mxi" ]]; then
  echo "no mxi in $build: build it first (README.md), or say where with --build DIR" >&2
  exit 1
fi
build="$(cd "$build" && pwd)"
mxi="$build/mxi"

export MXI_TEST_DATA="${MXI_TEST_DATA:-$root/test-data}"
"$here/fetch-test-data.sh" ins10
data="$(cd "$MXI_TEST_DATA/ins10" && pwd)"
master="$data/ins10_1.nxs"
out="$data/processed"

# Only a directory this script made is replaced.
if [[ -e "$out" && ! -f "$out/environment.sh" ]]; then
  echo "$out is there, and not this script's: move it away" >&2
  exit 1
fi

work="$out.new"
rm -rf "$work"
mkdir "$work"
cd "$work"

step() {
  echo "mxi $*"
  if ! "$mxi" "$@" >> setup.log 2>&1; then
    tail -n 25 setup.log >&2
    echo "mxi $1 failed: $work/setup.log" >&2
    exit 1
  fi
}

step process "$master"
step convert refined.rflx      # refined.expt, refined.refl
step convert symmetrized.rflx  # symmetrized.expt, symmetrized.refl

# The images are named too, though the experiment lists find them: one left set
# from another data set would be read instead.
variables() {
  printf 'export %s=%q\n' \
    MXI_BUILD "$build" \
    MXI_POSTREFINE_EXPT "$out/refined.expt" \
    MXI_POSTREFINE_REFL "$out/refined.refl" \
    MXI_POSTREFINE_IMAGES "$master" \
    MXI_TEST_EXPT "$out/refined.expt" \
    MXI_TEST_REFL "$out/refined.refl" \
    MXI_TEST_IMAGES "$master" \
    MXI_SCALE_EXPT "$out/symmetrized.expt" \
    MXI_SCALE_REFL "$out/symmetrized.refl" \
    MXI_SYMMETRY_DATA "$out/integrated.rflx" \
    MXI_TEMPLATE_EXPT "$out/refined.expt"
}
variables > environment.sh

cd "$data"
rm -rf "$out"
mv "$work" "$out"

echo
echo "ins10 processed by $("$mxi" --version | head -n 1)"
echo "in $out"
echo
echo "The tests read these:"
echo
sed 's/^/  /' "$out/environment.sh"
echo
echo "To set them all, and run the tests:"
echo
printf '  . %q\n' "$out/environment.sh"
echo "  pytest -rs python/tests"

# Others the tests read, set in this shell: a program from another build, or
# data that is not this.
# (No case inside $( ): macOS's bash 3.2 ends the substitution at a pattern's
# closing parenthesis.)
others=""
for name in $(env | sed -n 's/^\(MXI_[A-Z0-9_]*\)=.*/\1/p' | sort); do
  if [[ "$name" == MXI_TEST_DATA || "$name" == MXI_NO_WINDOW_TESTS ]]; then
    continue
  fi
  if ! grep -q "^export $name=" "$out/environment.sh"; then
    others="$others $name"
  fi
done
if [[ -n "$others" ]]; then
  echo
  echo "Also set in this shell, and not by this; the tests may read them:"
  echo
  for name in $others; do
    printf '  %s=%s\n' "$name" "${!name}"
  done
fi
