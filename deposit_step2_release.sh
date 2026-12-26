#!/bin/sh
# Step 2 of 2. Tags and releases, which is what causes Zenodo to mint the DOI.
# A Zenodo version cannot be changed afterwards. Run this only when the
# repository is final and the toggle for it is on in your Zenodo GitHub settings.
set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
TAG=${TAG:-v1.0.0}

echo "== re-verifying from the committed state"
sh run_verification.sh > /tmp/release_verification.txt 2>&1 || {
  echo "VERIFICATION FAILED. No tag was created."; exit 1; }
tail -4 /tmp/release_verification.txt

if [ -n "$(git status --porcelain)" ]; then
  echo "Working tree is not clean. Commit or revert before releasing."; git status --short; exit 1
fi

printf 'This creates tag %s and a GitHub release, which mints an immutable Zenodo DOI. Type RELEASE to proceed: ' "$TAG"
read answer
[ "$answer" = "RELEASE" ] || { echo "Aborted."; exit 1; }

git tag -a "$TAG" -m "Analysis deposit for manuscript two"
git push origin "$TAG"
gh release create "$TAG" --title "$TAG" --notes "Analysis deposit accompanying the specification-grid analysis of learned epitope prediction on measles haemagglutinin and fusion protein. Verification: 76 deterministic quantities agree between two independent implementations; 28 bootstrap bounds within the seed envelope."
echo
echo "Release created. Zenodo will mint the DOI within a few minutes."
echo "Collect it from https://zenodo.org/account/settings/github/ and send it to me"
echo "so it goes into the Data Availability Statement."
