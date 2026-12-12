#!/usr/bin/env bash

# Share the clean copy of a manuscript with the co-authors, through the
# share repository (.setup/repo/share-github.md) and its Overleaf project.
# Run it on the host, in the project, where SSH keys work:
#   bash .setup/scripts/share.sh <image> <stem> [share|noword|pull|done]
# share (default): make share FILE=<stem> (LatexClean, the Word copy and its
#   PDF in <stem>/word/, commit), then push; then click "Pull GitHub changes
#   into Overleaf" in the share project. noword: the same, without word/.
# pull: after "Push Overleaf changes to GitHub", make sharepull FILE=<stem>
#   (the edits in .setup/latex/clean/<stem>-incoming/).
# done: after the edits are ported, make sharepull FILE=<stem> DONE=TRUE.
# The clone is <work>/share/<project>, outside the project.
# A Word copy that comes back: make wordpull FILE=<stem> DOCX=<file>.

set -Eeuo pipefail

if [[ $# -lt 2 ]]; then
  sed -n '3,14p' "$0" >&2
  exit 2
fi
image="$1"
stem="$2"
action="${3:-share}"
if [[ ! -f "${image}" ]]; then
  echo "share.sh: no image ${image}" >&2
  exit 2
fi
if [[ ! -f .setup/repo/share-github.md ]]; then
  echo "share.sh: no .setup/repo/share-github.md (owner/repo)" >&2
  exit 1
fi
repo="$(tr -d '[:space:]' < .setup/repo/share-github.md)"
if [[ ! "${repo}" =~ ^[A-Za-z0-9._-]+/[A-Za-z0-9._-]+$ ]]; then
  echo "share.sh: .setup/repo/share-github.md is not owner/repo" >&2
  exit 1
fi
project="$(sed -n 's/^project <- "\(.*\)"$/\1/p' .setup/scripts/project.R | head -n 1)"
project="${project:-$(basename "$(pwd)")}"
clone="$(dirname "$(pwd)")/share/${project}"
binds=(-B "${HOME}/work:$(readlink -f "${HOME}/work")")
if [[ -d /scratch/ibp5092 ]]; then
  binds+=(-B /scratch/ibp5092)
fi
envs=()
if [[ "${action}" == "noword" ]]; then
  envs=(--env RPROJECT_SHARE_WORD=FALSE)
fi
run() {
  apptainer exec "${binds[@]}" ${envs[@]+"${envs[@]}"} "${image}" "$@"
}

# the clone, at the share repository's head
if [[ -d "${clone}/.git" ]]; then
  git -C "${clone}" fetch -q origin
  if git -C "${clone}" rev-parse -q --verify '@{upstream}' > /dev/null; then
    git -C "${clone}" reset -q --hard '@{upstream}'
  fi
else
  mkdir -p "$(dirname "${clone}")"
  git clone -q "git@github.com:${repo}.git" "${clone}"
fi

case "${action}" in
  share | noword)
    run make share FILE="${stem}"
    if git -C "${clone}" rev-parse -q --verify '@{upstream}' > /dev/null &&
      [[ -z "$(git -C "${clone}" log --oneline '@{upstream}..HEAD')" ]]; then
      echo "share.sh: nothing to push."
      exit 0
    fi
    git -C "${clone}" push -q -u origin HEAD
    echo "share.sh: pushed $(git -C "${clone}" log --oneline -1)"
    echo "Now click \"Pull GitHub changes into Overleaf\" in the share project."
    ;;
  pull)
    run make sharepull FILE="${stem}"
    ;;
  done)
    run make sharepull FILE="${stem}" DONE=TRUE
    ;;
  *)
    echo "share.sh: action must be share, noword, pull, or done" >&2
    exit 2
    ;;
esac
