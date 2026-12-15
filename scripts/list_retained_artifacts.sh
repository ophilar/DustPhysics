#!/usr/bin/env bash
# Shared admission for replay of completed GitHub Actions evidence.
set -euo pipefail
if [[ $# != 1 || ! "$1" =~ ^[1-9][0-9]*$ ]]; then
    echo 'Require a positive explicit source run ID' >&2
    exit 2
fi
run_id=$1
endpoint="repos/${GITHUB_REPOSITORY:?}/actions/runs/$run_id"
if [[ "$(gh api "$endpoint" --jq '.conclusion')" != success ]]; then
    echo 'Require a successful source workflow run' >&2
    exit 1
fi
gh api --paginate "$endpoint/artifacts" --jq '.artifacts[] | select(.expired == false) | .name'
