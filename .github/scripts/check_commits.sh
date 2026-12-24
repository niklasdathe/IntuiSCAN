#!/usr/bin/env bash
# Commits are authored as the repository owner, with no assistant names, trailers or session links (CLAUDE.md, issue #136).
# Usage: check_commits.sh BASE HEAD    checks every commit in BASE..HEAD
set -euo pipefail
owner='94556032+niklasdathe@users.noreply.github.com'
github='noreply@github.com'          # committer of merges made on github.com
traces='^[[:space:]]*(co-authored-by|claude-session)[[:space:]]*:|noreply@anthropic\.com|https?://claude\.(ai|com)|generated (with|by) \[?claude'

commits=$(git rev-list --reverse "$1..$2")
bad=0
for c in $commits; do
  say() { echo "::error::${c:0:9} $*"; bad=1; }
  IFS='|' read -r author committer <<<"$(git show -s --format='%ae|%ce' "$c")"
  [ "$author" = "$owner" ] || say "author is $(git show -s --format='%an <%ae>' "$c"), not the owner"
  [ "$committer" = "$owner" ] || [ "$committer" = "$github" ] || say "committer is $(git show -s --format='%cn <%ce>' "$c"), not the owner"
  if line=$(git show -s --format=%B "$c" | grep -iEm1 "$traces"); then say "message contains: $line"; fi
done
if [ "$bad" = 0 ]; then
  echo "$(wc -w <<<"$commits") commits, all authored as the owner"
else
  echo "To fix the last commit: git commit --amend --author='Niklas <$owner>' with user.name and user.email set to the same."
fi
exit "$bad"
