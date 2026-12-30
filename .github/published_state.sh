#!/usr/bin/env bash
# Usage: published_state.sh IMAGE INPUTS
# Compares the inputs of the image with those of the version published in GHCR, and prints
#   absent   the version tag does not exist
#   denied   GHCR refuses the question, which it also does for a package that does not exist
#   same     the version exists and was built from the same inputs
#   changed  the version exists and was built from other inputs, or does not say
# Any other answer is an error. TOKEN and GITHUB_ACTOR, when set, authenticate the request.
set -euo pipefail

IMAGE=$1
INPUTS=$2
REPO="${IMAGE%:*}"
REPO="${REPO#ghcr.io/}"
VERSION="${IMAGE##*:}"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

fail() { echo "published_state.sh: $1" >&2; exit 1; }

AUTH=()
if [ -n "${TOKEN:-}" ]; then AUTH=(-u "$GITHUB_ACTOR:$TOKEN"); fi
STATUS=$(curl -sS --retry 5 -o "$TMP/token" -w '%{http_code}' "${AUTH[@]}" \
  "https://ghcr.io/token?service=ghcr.io&scope=repository:$REPO:pull")
if [ "$STATUS" = 403 ]; then echo denied; exit; fi
[ "$STATUS" = 200 ] || fail "no token for $REPO (HTTP $STATUS)"
PULL=$(jq -er .token "$TMP/token")

STATUS=$(curl -sS --retry 5 -o "$TMP/manifest" -w '%{http_code}' -H "Authorization: Bearer $PULL" \
  -H 'Accept: application/vnd.oci.image.index.v1+json' \
  -H 'Accept: application/vnd.oci.image.manifest.v1+json' \
  -H 'Accept: application/vnd.docker.distribution.manifest.list.v2+json' \
  -H 'Accept: application/vnd.docker.distribution.manifest.v2+json' \
  "https://ghcr.io/v2/$REPO/manifests/$VERSION")
case "$STATUS" in
  404) echo absent ;;
  403) echo denied ;;
  200) CONFIG=$(jq -er .config.digest "$TMP/manifest") || fail "$IMAGE is not a single image"
       curl -sSfL --retry 5 -H "Authorization: Bearer $PULL" -o "$TMP/config" \
         "https://ghcr.io/v2/$REPO/blobs/$CONFIG"
       PUBLISHED=$(jq -r '.config.Labels["cmecuttag.inputs"] // empty' "$TMP/config")
       if [ "$PUBLISHED" = "$INPUTS" ]; then echo same; else echo changed; fi ;;
  *)   fail "could not tell whether $IMAGE exists (HTTP $STATUS)" ;;
esac
