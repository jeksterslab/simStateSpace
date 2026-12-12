#!/usr/bin/env bash

# Clone or pull the private repository into .verify (local only; never
# uploaded), so that Verify() can compare it with this project.
#
# Git only: no R and no Apptainer. Usually called by
#   apptainer exec -B ~/work:$(readlink -f ~/work) -B /scratch/ibp5092 ~/work/sif/docs.sif make verify RECORD=TRUE
# Where SSH keys are not visible in the container (e.g., Roar), run it on the
# host first:
#   bash .setup/scripts/verify.sh

set -Eeuo pipefail

path="$(pwd)"
project="$(sed -n 's/^project <- "\(.*\)"$/\1/p' .setup/scripts/project.R | head -n 1)"
if [[ -z "${project}" ]]; then
  echo "Cannot find project in .setup/scripts/project.R" >&2
  exit 1
fi

# the private repository: .setup/repo/private-github.md (owner/repo), else
# jeksterslab-psu/<project>
repo="jeksterslab-psu/${project}"
if [[ -f .setup/repo/private-github.md ]]; then
  recorded="$(tr -d '[:space:]' < .setup/repo/private-github.md)"
  if [[ "${recorded}" =~ ^[A-Za-z0-9._-]+/[A-Za-z0-9._-]+$ ]]; then
    repo="${recorded}"
  fi
fi

private="${VERIFY_DIR:-${path}/.verify}"
# quiet: the git output goes to <work>/tmp, and one line is printed
work="$(dirname "${path}")"
mkdir -p "${work}/tmp"
log_file="${work}/tmp/$(date +%Y-%m-%d)-verify.log"
{
  echo "[$(date '+%F %T')] ${project}: ${repo}"
  if [[ -d "${private}/.git" ]]; then
    # the clone may be on no branch, and send.sh needs one to push: put it on
    # the default branch of the repository, at the pushed commit
    git -C "${private}" fetch -q origin &&
      git -C "${private}" remote set-head origin --auto &&
      git -C "${private}" reset -q --hard &&
      branch="$(git -C "${private}" symbolic-ref --short refs/remotes/origin/HEAD)" &&
      branch="${branch#origin/}" &&
      git -C "${private}" checkout -q -f -B "${branch}" --track "origin/${branch}"
  else
    git clone -q "git@github.com:${repo}.git" "${private}"
  fi
} >> "${log_file}" 2>&1 || {
  echo "verify.sh: FAILED to pull ${repo}; log: ${log_file}" >&2
  exit 1
}

echo ".verify is at $(git -C "${private}" log --oneline -1)"
