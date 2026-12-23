#!/bin/sh
# Runs the stemloc regression tests. See tests/README.md.
#
# usage: tests/run-tests.sh [--update] STEMLOC [CASE...]
#
# Each line of tests/cases names a case and gives the arguments it passes to
# stemloc. The case runs in a fresh directory, with $EXAMPLES naming
# examples/ and $DATA naming tests/data/. Its standard output, its exit
# status, and every file it writes there are compared with the files in
# tests/expected/CASE/. A case with a file tests/expected/CASE/stderr.grep
# also requires every line of that file to appear in its standard error.
#
# --update writes the outputs into tests/expected/ in place of comparing
# them, for when a change to the output is intended.

set -u

update=0
if [ "${1:-}" = "--update" ]; then update=1; shift; fi
if [ $# -lt 1 ]; then
    echo "usage: $0 [--update] STEMLOC [CASE...]" >&2
    exit 2
fi

here=$(cd "$(dirname "$0")" && pwd)
top=$(dirname "$here")
case "$1" in
    /*) stemloc=$1 ;;
    *)  stemloc=$(pwd)/$1 ;;
esac
shift
if [ ! -x "$stemloc" ]; then
    echo "$0: $stemloc is not an executable" >&2
    exit 2
fi

EXAMPLES=$top/examples
DATA=$here/data
export EXAMPLES DATA

work=$(mktemp -d "${TMPDIR:-/tmp}/stemloc-tests.XXXXXX")
trap 'rm -rf "$work"' EXIT

pass=0
fail=0
failed=

while read -r name args; do
    case "$name" in ''|'#'*) continue ;; esac
    if [ $# -gt 0 ]; then
        wanted=0
        for c in "$@"; do [ "$c" = "$name" ] && wanted=1; done
        [ $wanted = 1 ] || continue
    fi

    dir=$work/$name
    mkdir -p "$dir/run"
    (cd "$dir/run" && eval "\"\$stemloc\" $args" > ../stdout 2> ../stderr; echo $? > ../status)
    expected=$here/expected/$name

    if [ $update = 1 ]; then
        mkdir -p "$expected"
        find "$expected" -type f ! -name stderr.grep -exec rm -f {} +
        cp "$dir/stdout" "$dir/status" "$expected/"
        cp "$dir/run/"* "$expected/" 2>/dev/null
        echo "updated $name"
        continue
    fi

    problems=
    for f in stdout status; do
        cmp -s "$expected/$f" "$dir/$f" || problems="$problems $f"
    done
    for f in "$expected"/*; do
        base=$(basename "$f")
        case "$base" in stdout|status|stderr.grep) continue ;; esac
        cmp -s "$f" "$dir/run/$base" || problems="$problems $base"
    done
    for f in "$dir/run"/*; do
        [ -e "$f" ] || continue
        base=$(basename "$f")
        [ -e "$expected/$base" ] || problems="$problems $base(unexpected)"
    done
    if [ -e "$expected/stderr.grep" ]; then
        while IFS= read -r line; do
            grep -qF -- "$line" "$dir/stderr" || problems="$problems stderr"
        done < "$expected/stderr.grep"
    fi

    if [ -z "$problems" ]; then
        pass=$((pass + 1))
        echo "ok   $name"
    else
        fail=$((fail + 1))
        failed="$failed $name"
        echo "FAIL $name:$problems"
        for f in stdout; do
            case "$problems" in *" $f"*) diff "$expected/$f" "$dir/$f" | head -20 ;; esac
        done
        tail -5 "$dir/stderr" | sed 's/^/     stderr: /'
    fi
done < "$here/cases"

[ $update = 1 ] && exit 0
echo "$pass passed, $fail failed"
[ $fail = 0 ] || { echo "failed:$failed"; exit 1; }
