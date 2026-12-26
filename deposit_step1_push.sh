#!/bin/sh
# Step 1 of 2. Creates the repository and pushes it. Creates NO release and no
# Zenodo record, because a Zenodo version is immutable and nothing immutable is
# created before verification is complete.
#
# Before running: authenticate once with
#   gh auth login
# and confirm with
#   gh auth status
set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
REPO=${REPO:-antigen-selection-ms2-measles}

echo "== verifying before anything is published"
sh run_verification.sh > /tmp/predeposit_verification.txt 2>&1 || {
  echo "VERIFICATION FAILED. Nothing was pushed. See /tmp/predeposit_verification.txt"; exit 1; }
tail -6 /tmp/predeposit_verification.txt
cp /tmp/predeposit_verification.txt predeposit_verification.txt

echo
echo "== git"
git init -q 2>/dev/null || true
git add -A
git -c user.name="${GIT_NAME:-Hector A. Cabrera-Fuentes}" \
    -c user.email="${GIT_EMAIL:-hector.cabrera@tectijuana.edu.mx}" \
    commit -q -m "Specification-grid analysis of learned epitope prediction on measles H and F" || echo "   nothing to commit"
git branch -M main

echo
echo "== remote"
if git remote get-url origin >/dev/null 2>&1; then
  echo "   origin already set: $(git remote get-url origin)"
  git push -u origin main
else
  if gh repo view "$REPO" >/dev/null 2>&1; then
    echo "   repository $REPO already exists on the account, attaching to it"
    gh repo set-default "$REPO" >/dev/null 2>&1 || true
    git remote add origin "$(gh repo view "$REPO" --json url -q .url).git"
    git push -u origin main
  else
    gh repo create "$REPO" --private --source=. --remote=origin --push
  fi
fi

echo
echo "Pushed. No release exists yet, so no Zenodo DOI exists yet."
echo "Next: review the repository, then enable it in Zenodo at"
echo "  https://zenodo.org/account/settings/github/"
echo "and only then run deposit_step2_release.sh"
