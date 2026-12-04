#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
regenie="${1:?Pass the path to the regenie executable}"
regenie="$(cd "$(dirname "$regenie")" && pwd)/$(basename "$regenie")"
tmp="$(mktemp -d "${TMPDIR:-/tmp}/regenie-regression.XXXXXX")"
trap 'rm -rf "$tmp"' EXIT

common=(--step 2 --bed "$root/example/example" --phenoFile "$root/example/phenotype.txt"
        --bsize 100 --ignore-pred --threads 1)

for option in mcc multiphen; do
  args=(--"$option")
  if [[ "$option" == multiphen ]]; then args+=(--strict); fi
  for value in -0.1 0 1.000001 1.1; do
    if "$regenie" "${common[@]}" "${args[@]}" --"$option"-thr "$value" --out "$tmp/invalid" >"$tmp/output" 2>&1; then
      echo "Expected --$option-thr $value to be rejected" >&2
      exit 1
    fi
    grep -F -- "--$option-thr must be in (0; 1]" "$tmp/output" >/dev/null
  done
  for value in 1e-12 0.01 1; do
    "$regenie" "${common[@]}" "${args[@]}" --"$option"-thr "$value" --out "$tmp/valid" >"$tmp/output" 2>&1
  done
done

awk 'BEGIN { print "FID IID Y" } { print $1, $2, (NR % 2) }' "$root/example/example.fam" >"$tmp/balanced.txt"
"$regenie" --step 2 --bed "$root/example/example" --phenoFile "$tmp/balanced.txt" \
  --bsize 100 --ignore-pred --threads 1 --bt --niter 1 --debug --out "$tmp/logistic" >"$tmp/output" 2>&1
grep -E 'Log\. reg iter#1:.*score_max=0;dev_diff=0([[:space:]]|$)' "$tmp/output" >/dev/null

"$regenie" --step 2 --bed "$root/example/example" --phenoFile "$root/example/phenotype_bin.txt" \
  --bsize 100 --ignore-pred --threads 1 --bt --niter 1 --debug --out "$tmp/limited" >"$tmp/output" 2>&1
grep -F "WARNING: logistic regression did not converge for phenotype 'Y1'." "$tmp/output" >/dev/null
grep -E 'Log\. reg iter#2:.*score_max=.*;dev_diff=' "$tmp/output" >/dev/null

"$regenie" --step 2 --bed "$root/example/example" --phenoFile "$root/example/phenotype_bin.txt" \
  --bsize 100 --ignore-pred --threads 1 --bt --niter 4 --debug --out "$tmp/final-iteration" >"$tmp/output" 2>&1
grep -F 'Log. reg iter#4:' "$tmp/output" >/dev/null
if grep -F "WARNING: logistic regression did not converge" "$tmp/output" >/dev/null; then
  echo "Expected score convergence on the last iteration" >&2
  exit 1
fi

echo "Threshold and first-iteration logistic convergence regressions passed."
