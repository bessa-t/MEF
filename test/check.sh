#!/usr/bin/env bash
# Quick check: runs the test suite and compares outputs/ with the last commit.
# Prints OK (one line) or FALHOU with the details. Exit code 0 = OK, 1 = failed.
# Usage: test/check.sh   (from any directory)

cd "$(dirname "$0")/.." || exit 1

log=$(mktemp)
trap 'rm -f "$log"' EXIT

julia test/runtests.jl >"$log" 2>&1
tests_status=$?

# The tests never write to outputs/; a difference here means the reports were regenerated
# (e.g. by running the examples) and no longer match the committed version.
outputs_diff=$(git diff --stat -- outputs/)

if [[ $tests_status -eq 0 && -z $outputs_diff ]]; then
    summary=$(grep -A1 "^Test Summary" "$log" | tail -n 1 | tr -s ' ')
    echo "OK  ($summary)"
    exit 0
fi

echo "FALHOU"
if [[ $tests_status -ne 0 ]]; then
    echo
    echo "== Testes =="
    cat "$log"
fi
if [[ -n $outputs_diff ]]; then
    echo
    echo "== outputs/ diferente do último commit =="
    echo "$outputs_diff"
    echo "(detalhes: git diff outputs/)"
fi
exit 1
