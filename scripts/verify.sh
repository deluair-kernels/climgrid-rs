#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
unset PYTHONOPTIMIZE
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
    echo "Hosted workflows are disallowed" >&2
    exit 1
fi
if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    tracked="$(git ls-files)"
    if grep -E '(^|/)(\.(prompt\.txt|runner\.sh|run\.log|events\.jsonl|last\.md|status)|[^/]*\.DONE)$|^\.github/workflows/.*\.ya?ml$' <<<"$tracked"; then
        echo "Tracked runner files or hosted workflows" >&2
        exit 1
    fi
fi
cargo fmt --all --check
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo build --locked --workspace --release
cargo test --locked --workspace --release
python3 scripts/smoke.py
python3 benchmarks/check.py
