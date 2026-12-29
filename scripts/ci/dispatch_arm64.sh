#!/usr/bin/env bash
# From a trusted checkout, after reviewing the exact commit:
# ARM_CI_REPO=OWNER/PRIVATE_REPO bash scripts/ci/dispatch_arm64.sh PR SHA [both|Linux|macOS]
#
# The private repository must provide a manual arm.yml workflow on main
# accepting project, commit and platform inputs. Its runners stay private.
# Never run a PR's own scripts on the machine holding your gh credentials.
set -euo pipefail

project=impy-project/chromo
pr=${1:-}
sha=${2:-}
platform=${3:-both}
target=${ARM_CI_REPO:-}

die() { echo "$*" >&2; exit 1; }
[[ $# -ge 2 && $# -le 3 && $pr =~ ^[1-9][0-9]*$ && $sha =~ ^[0-9a-f]{40}$ ]] ||
    die "Usage: bash $0 PR FULL_REVIEWED_SHA [both|Linux|macOS]"
[[ $platform == both || $platform == Linux || $platform == macOS ]] ||
    die "Choose both, Linux or macOS."
[[ $target =~ ^[A-Za-z0-9-]+/[A-Za-z0-9_.-]+$ ]] ||
    die "Set ARM_CI_REPO to the private runner repository (owner/repo)."

export GH_HOST=github.com
login=$(gh api user --jq .login)
info=$(gh api "repos/$project/pulls/$pr" --jq '[.state,.head.repo.full_name,.user.login,.head.sha] | @tsv')
IFS=$'\t' read -r state source author head <<< "$info"
[[ $state == open && $source == "$project" && $author == "$login" ]] ||
    die "Only your own open, non-fork Chromo PRs are eligible."
[[ $head == "$sha" ]] || die "PR head is $head. Review it before starting another run."
[[ $(gh api "repos/$target" --jq .visibility) == private ]] ||
    die "The runner repository must be private."

echo "Dispatching $project#$pr at $sha on $platform"
gh workflow run arm.yml --repo "$target" --ref main \
    -f project="$project" -f commit="$sha" -f platform="$platform"
