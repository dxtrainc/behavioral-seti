# Pushing this repository

The repository is public at https://github.com/dxtrainc/behavioral-seti (remote `origin`).
Pushing needs your GitHub login on the machine that holds this working copy (zeus).

## Review what is staged

    cd ~/beacon-repo
    git log --oneline main..clockfold-2026-10      # the update, on its own branch
    git show --stat clockfold-2026-10 | head -40   # files added or changed
    git diff main clockfold-2026-10 -- README.md   # the README change

`main` is unchanged and still equal to GitHub; nothing is pushed until you push it.

## Push

    gh auth login                                  # GitHub.com, HTTPS, browser; once per machine
    git checkout main && git merge --ff-only clockfold-2026-10
    git push origin main

## Before pushing, every time

- No data is committed; credentials, private hosts and e-mail addresses were removed and the
  tree was re-scanned (see clockfold/README.md for the five edited files).
- A public push is effectively irreversible: assume it is cached and forked at once.
- Zenodo can archive each GitHub release automatically (Zenodo > GitHub > enable this
  repository); a tagged release then gets a version under the concept DOI.
