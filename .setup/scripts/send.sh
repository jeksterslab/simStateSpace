#!/usr/bin/env bash

# Send a change set to the private repository (GitHub is primary): pull
# .verify, commit the files the change-set log lists (make send), push, and
# verify and record the push (make verify RECORD=TRUE). Run it on the host,
# in the project, where SSH keys work:
#   bash .setup/scripts/send.sh <image> <topic> [--fixup]
# <image>: the .sif to run make in (for example ~/work/sif/docs.sif).
# A project with an Overleaf mirror: then click "Pull GitHub changes into
# Overleaf" in its Overleaf project.

set -Eeuo pipefail

if [[ $# -lt 2 ]]; then
  sed -n '3,10p' "$0" >&2
  exit 2
fi
image="$1"
topic="$2"
fixup=FALSE
if [[ "${3:-}" == "--fixup" ]]; then
  fixup=TRUE
fi
if [[ ! -f "${image}" ]]; then
  echo "send.sh: no image ${image}" >&2
  exit 2
fi
binds=(-B "${HOME}/work:$(readlink -f "${HOME}/work")")
if [[ -d /scratch/ibp5092 ]]; then
  binds+=(-B /scratch/ibp5092)
fi
run() {
  apptainer exec "${binds[@]}" "${image}" "$@"
}

bash .setup/scripts/verify.sh
run make send TOPIC="${topic}" FIXUP="${fixup}"
if [[ -z "$(git -C .verify log --oneline '@{upstream}..HEAD')" ]]; then
  echo "send.sh: nothing to push."
  exit 0
fi
git -C .verify push -q
echo "send.sh: pushed $(git -C .verify log --oneline -1)"
bash .setup/scripts/verify.sh
run make verify RECORD=TRUE
