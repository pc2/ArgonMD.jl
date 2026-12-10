#!/usr/bin/env bash
# Report the GitLab pipeline state for one commit as a GitHub commit status.
# Reads the public GitLab API, so no GitLab token is needed, and posts with the
# built-in GITHUB_TOKEN of the workflow.
# Usage: GITLAB_PROJECT=<path> GITLAB_API=<url> GITHUB_TOKEN=... GITHUB_REPOSITORY=... gitlab-status.sh <sha>
set -euo pipefail

sha="$1"
api="${GITLAB_API:-https://git.uni-paderborn.de/api/v4}"
project_enc=$(python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1], safe=""))' "$GITLAB_PROJECT")

post_status() {
  local state="$1" url="$2" desc="$3"
  local payload
  payload=$(python3 -c 'import json, sys; print(json.dumps({"state": sys.argv[1], "context": "gitlab-ci", "target_url": sys.argv[2], "description": sys.argv[3]}))' "$state" "$url" "$desc")
  curl -fsS -X POST \
    -H "Authorization: Bearer $GITHUB_TOKEN" \
    -H "Accept: application/vnd.github+json" \
    "https://api.github.com/repos/$GITHUB_REPOSITORY/statuses/$sha" \
    -d "$payload"
}

find_pipeline() {
  curl -fsS "$api/projects/$project_enc/pipelines?sha=$sha&per_page=1" \
    | python3 -c 'import json, sys
d = json.load(sys.stdin)
if d:
    p = d[0]
    print(p["id"], p["status"], p["web_url"])'
}

pipeline=""
for _ in $(seq 1 30); do
  pipeline=$(find_pipeline || true)
  [ -n "$pipeline" ] && break
  sleep 60
done
if [ -z "$pipeline" ]; then
  post_status error "" "no GitLab pipeline found for $sha"
  exit 0
fi

for _ in $(seq 1 300); do
  read -r _ status _ <<< "$pipeline"
  case "$status" in
    success|failed|canceled|skipped) break ;;
  esac
  sleep 60
  pipeline=$(find_pipeline || true)
done

read -r _ status web_url <<< "$pipeline"
case "$status" in
  success) state=success ;;
  failed) state=failure ;;
  canceled) state=error ;;
  *) state=success ;;
esac
post_status "$state" "$web_url" "GitLab pipeline $status"
