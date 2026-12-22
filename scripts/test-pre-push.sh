#!/usr/bin/env bash
# Tests of .githooks/pre-push: real pushes between two repositories in a temporary folder.
# `gitleaks` is a stand-in, and `make tidy` is a target that writes down that it ran.
set -euo pipefail
unset $(git rev-parse --local-env-vars)
hooks=$(cd "$(dirname "$0")/../.githooks" && pwd)
folder=$(mktemp -d)
trap 'rm -rf -- "$folder"' EXIT
export GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_NOSYSTEM=1

mkdir "$folder/bin"
# It reads its input to the end, as the real one does: on Linux the hook sees a writer that a
# closed pipe stopped as a scan that failed.
printf '#!/bin/sh\ncat >/dev/null\n[ ! -e "%s/secret" ] || exit 23\n' "$folder" >"$folder/bin/gitleaks"
chmod +x "$folder/bin/gitleaks"
export PATH="$folder/bin:$PATH"

git init --quiet --bare "$folder/remote.git"
git init --quiet --initial-branch=main "$folder/work"
cd "$folder/work"
git config core.hooksPath "$hooks"
git config user.name Test
git config user.email test@example.org
git remote add origin "$folder/remote.git"
printf 'tidy:\n\t@echo "ran with GIT_DIR=$$GIT_DIR"\n\t@test ! -e bad\n' >Makefile
git add . && git commit --quiet -m one

# push <accepted|refused> <words of the message> <arguments of git push>
push() {
    local expected=$1 words=$2 result=accepted
    shift 2
    git push origin "$@" >"$folder/log" 2>&1 || result=refused
    if [[ $result != "$expected" ]] || ! grep -qF -- "$words" "$folder/log"; then
        echo "FAIL: git push $* was $result, expected $expected with \"$words\":" >&2
        cat "$folder/log" >&2
        exit 1
    fi
}
silent() {
    ! grep -qF -- "$1" "$folder/log" || { echo "FAIL: unexpected \"$1\"" >&2; cat "$folder/log" >&2; exit 1; }
}

push accepted 'ran with GIT_DIR=' main
grep -qx 'ran with GIT_DIR=' "$folder/log" || { echo 'FAIL: GIT_DIR reaches make tidy' >&2; exit 1; }
echo 'PASS the commit checked out runs the quick checks, without the variables of Git'

git branch topic && git tag -a v1 -m v1
push accepted 'ran with' topic v1
silent 'not run'
git push --quiet origin topic:gone >/dev/null 2>&1
push accepted '[deleted]' --delete gone
silent 'ran with'
echo 'PASS a tag runs them, a deletion does not'

git switch --quiet -c other && git commit --quiet --allow-empty -m two && git switch --quiet main
push accepted 'not the one checked out' other
silent 'ran with'
git commit --quiet --allow-empty -m three
git branch -f topic other
git commit --quiet --allow-empty -m four
push accepted 'not run on 1 other pushed ref' main other:refs/heads/second
echo 'PASS commits that are not checked out are named as not checked'

echo change >new
git commit --quiet --allow-empty -m five
push accepted 'not in the pushed commit' main
silent 'ran with'
echo 'PASS a working tree with changes is named as not checked'

git add new && touch bad && git add bad && git commit --quiet -m bad
push refused 'make tidy refused the push' main
echo 'PASS a refusal of the quick checks stops the push'

touch "$folder/secret"
push refused 'potential secret' other:refs/heads/third
push refused 'potential secret' main
silent 'ran with'
echo 'PASS Gitleaks still stops the push first, checked out or not'
