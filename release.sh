#!/usr/bin/env bash
set -euo pipefail

TAG=""
COMMIT_MSG=""
RELEASE_MSG=""

usage() {
  cat <<'EOF'
Usage: release.sh -t <tag> -m "<commit message>" [-r "<release message>"]

Options:
  -t    Release tag (e.g., v0.1.0)
  -m    Commit message for local changes on develop
  -r    Annotated tag / release message (defaults to "Release <tag>")
  -h    Show this help message
EOF
}

while getopts ":t:m:r:h" opt; do
  case "$opt" in
    t) TAG="$OPTARG" ;;
    m) COMMIT_MSG="$OPTARG" ;;
    r) RELEASE_MSG="$OPTARG" ;;
    h) usage; exit 0 ;;
    :) echo "Error: -$OPTARG requires an argument." >&2; usage; exit 1 ;;
    \?) echo "Error: invalid option -$OPTARG" >&2; usage; exit 1 ;;
  esac
done

if [[ -z "$TAG" || -z "$COMMIT_MSG" ]]; then
  echo "Error: both -t <tag> and -m \"<commit message>\" are required." >&2
  usage
  exit 1
fi

if [[ -z "$RELEASE_MSG" ]]; then
  RELEASE_MSG="Release ${TAG}"
fi

# 1. Stage, commit, and push local changes on develop
git checkout develop
git pull --ff-only origin develop

if [[ -n "$(git status --porcelain)" ]]; then
  git add -A
  git commit -m "$COMMIT_MSG"
else
  echo "No local changes to commit on develop; proceeding with existing HEAD."
fi

git push origin develop

# 2. Merge develop into main and push remotely
git fetch origin
git checkout main
git pull --ff-only origin main
git merge --no-ff develop -m "Merge develop into main for ${TAG}"
git push origin main

# 2b. Delete existing GitHub release for TAG if one exists
if command -v gh >/dev/null 2>&1; then
  if gh release view "$TAG" >/dev/null 2>&1; then
    echo "Deleting existing GitHub release for ${TAG}..."
    gh release delete "$TAG" --yes
  fi
fi

# 3. Delete existing tag (locally and remotely if present) and recreate on main
if git rev-parse -q --verify "refs/tags/${TAG}" >/dev/null; then
  git tag -d "$TAG"
fi
if git ls-remote --exit-code --tags origin "refs/tags/${TAG}" >/dev/null 2>&1; then
  git push origin ":refs/tags/${TAG}"
fi
git tag -a "$TAG" -m "$RELEASE_MSG"
git push origin "$TAG"

# 4. Return to develop so working branch stays ready
git checkout develop
