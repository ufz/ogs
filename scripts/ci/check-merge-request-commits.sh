#!/usr/bin/env bash
# Checks the commits of a merge request, which `pre-commit run --from-ref`
# cannot see: it checks only the net diff.
#
# - every commit message and the MR title against the commit-msg hook;
# - no fixup!/amend!/squash!/WIP/DROP/drop/Draft: subjects unless the MR is a
#   draft;
# - no files under Tests/Data/ added and removed again inside the MR:
#   ogs.log, */output/*, *.ipynb (usually converted from a jupytext .py).
#
# Usage: check-merge-request-commits.sh <base> [<pre-commit command>]
# CI_MERGE_REQUEST_TITLE and CI_MERGE_REQUEST_DRAFT are read if set.

set -uo pipefail

base=$1
shift
pre_commit=(pre-commit)
[[ $# -gt 0 ]] && pre_commit=("$@")

msg=$(mktemp)
trap 'rm -f "$msg"' EXIT
status=0

# Subjects of commits to be squashed or dropped before merging. Keep in sync
# with MARKER in scripts/hooks/commit-msg-conventional.py.
markers='^(fixup! |amend! |squash! |WIP\b|DROP\b|drop(!|:|$)|[Dd]raft:)'
# GitLab's draft title prefixes, case-insensitive; "WIP" is none since 14.0.
draft_title='^(\[draft\]|\(draft\)|draft:) *'

draft=false
title=${CI_MERGE_REQUEST_TITLE-}
if [[ ${CI_MERGE_REQUEST_DRAFT-} == true ]] ||
    grep -qiE "$draft_title" <<<"$title"; then
    draft=true
fi

check_message() { # $1: label; message in $msg
    if ! out=$("${pre_commit[@]}" run --hook-stage commit-msg \
        --commit-msg-filename "$msg" commit-msg-conventional 2>&1); then
        echo "$1:"
        echo "$out" | grep -v '^\[\|^- \|^Check commit message\|^$' | sed 's/^/    /'
        status=1
    fi
    if [[ $draft == false ]] && head -n1 "$msg" | grep -qE "$markers"; then
        echo "$1: squash or drop '$(head -n1 "$msg")' before merging"
        status=1
    fi
}

for commit in $(git rev-list --no-merges "$base..HEAD"); do
    git log -1 --format=%B "$commit" >"$msg"
    check_message "Commit $(git rev-parse --short "$commit")"
done

if [[ -n $title ]]; then
    # GitLab's draft prefixes are not part of the commit message format.
    sed -E "s/$draft_title//I" <<<"$title" >"$msg"
    check_message "Merge request title"
fi

# Files added by some commit of the MR but absent at HEAD.
added_then_removed=$(comm -23 \
    <(git log --no-merges --diff-filter=A --name-only --format= "$base..HEAD" \
        -- Tests/Data | sort -u) \
    <(git ls-tree -r --name-only HEAD -- Tests/Data | sort -u))
while IFS= read -r file; do
    case $file in
        */ogs.log | */output/* | *.ipynb)
            echo "$file: added and removed again inside the MR; drop it from" \
                "the commit that added it"
            status=1
            ;;
    esac
done <<<"$added_then_removed"

exit $status
