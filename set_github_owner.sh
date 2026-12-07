#!/usr/bin/env bash
# Replace the YOUR_GITHUB_USER placeholder with your GitHub user or organisation name.
# EPI2ME Desktop refuses to import a workflow whose manifest name does not match
# <owner>/<repo>, so run this once before your first push.
#
#   ./set_github_owner.sh my-github-name
set -euo pipefail
owner=${1:?usage: ./set_github_owner.sh <github-user-or-org>}
owner_lc=$(echo "$owner" | tr '[:upper:]' '[:lower:]')   # container registries need lower case
for f in nextflow.config nextflow_schema.json README.md; do
    sed -i.bak -e "s#ghcr.io/YOUR_GITHUB_USER#ghcr.io/${owner_lc}#g" -e "s#YOUR_GITHUB_USER#${owner}#g" "$f"
    rm -f "$f.bak"
done
echo "Owner set to '${owner}'. Commit and push to https://github.com/${owner}/wf-phage"
