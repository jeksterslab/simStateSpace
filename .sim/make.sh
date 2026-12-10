#! /bin/bash
#SBATCH --job-name=make
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --output=make.out
#SBATCH --error=make.err

###############################################################################
# Written once by rProject::Template() (inst/template/once/sim-make.sh);
# Conform() flags a copy that differs.
#
# Every project type (package, talk, lib, docker) has one.
#
# Usage (on the submit node, from .sim/):
#   sbatch -A open make.sh                 # build and publish the project
#   PUSH=0 sbatch make.sh                  # make all only; nothing is pushed
#   FRESH=1 sbatch make.sh                 # publish a fresh private clone
#   CLEAN=1 sbatch make.sh                 # make clean first (a full rebuild)
#   CLEAN_DATA=1 sbatch make.sh            # rerun every data script (slow)
#   PROJECT=/path/to/clone sbatch make.sh  # build another copy
#   SBATCH_JOB_NAME=<name> sbatch make.sh  # name the job from the queue on
#
# Description:
#   make project, then make release (make all, the secret scan, make auto),
#   which stops at the first failure; PUSH=0 runs make all instead. The job
#   waits in the queue as "make" and takes the project folder's name when it
#   starts (squeue). A name given with SBATCH_JOB_NAME= (read by sbatch, so
#   it shows in the queue too; it combines with the settings below, as
#   SBATCH_JOB_NAME=<name> PUSH=0 sbatch make.sh) or sbatch -J is kept.
#   make all is serial, so one CPU and one BLAS thread keep the CPU busy;
#   more CPUs would sit idle. After a run, check with seff <jobid>, and set
#   --mem to the peak plus 10%.
#
# Settings (environment variables):
#   PROJECT      the project folder (default: the folder above .sim/)
#   SIF          the image; default, the first that exists: the <name>.sif
#                that .sif/pull.sh of PROJECT builds, in ~/work/sif/; then
#                ~/work/sif/<project folder in lower case>.sif; then
#                ~/work/sif/docs.sif
#   PUSH=0       make all only: no secret scan, no make auto (default: 1)
#   FRESH=1      clone the private repository (.setup/repo/private-github.md
#                of PROJECT) into ${FRESH_DIR}/fresh-<repo>-<job>/ and build
#                that clone, so make auto publishes the pushed state, not the
#                working copy (default: 0)
#   FRESH_DIR    where the fresh clone goes (default: tmp/ next to the
#                project, as for the other host scripts)
#   CLEAN=1      make clean (rProject::Clean(): man/, NAMESPACE, README.md,
#                detritus/, .setup/latex/pdf/, the sites, ...; sources, data,
#                and results stay), then remove the generated vignette files
#                (vignettes/<name> for every .setup/vignettes/<name>.orig, so
#                every precompiled vignette is knitted again) and
#                ${CLEAN_FILES}, before make project
#   CLEAN_FILES  more files or folders to remove, relative to PROJECT
#   CLEAN_DATA=1 before make project, remove the outputs of the data scripts:
#                every *.Rds under .setup/data-process/ and
#                .setup/data-analysis/, and data/*.rda when
#                .setup/data-process/ has an .R script; make all runs the
#                scripts again (independent of CLEAN; default: 0).
#                WARNING: this reruns every analysis, which can take hours
#                and more than this job's --time, --mem, and CPUs: raise
#                them first. Private inputs the scripts read must be in the
#                private repository (FRESH=1); a script skips without them.
###############################################################################

set -Eeuo pipefail

PROJECT=${PROJECT:-${SLURM_SUBMIT_DIR:-${PWD}}/..}
PROJECT=$(readlink -f "${PROJECT}")
# name the job after the project, unless sbatch -J gave a name
if [ -n "${SLURM_JOB_ID:-}" ] && [ "${SLURM_JOB_NAME:-make}" = "make" ]; then
  scontrol update JobId="${SLURM_JOB_ID}" JobName="$(basename "${PROJECT}")" ||
    true
fi
# the project's image (before FRESH=1: .sif/ is local, not in the clone)
if [ -z "${SIF:-}" ]; then
  SIF_DIR=${HOME}/work/sif
  NAME=$(basename "${PROJECT}")
  PULLED=""
  if [ -f "${PROJECT}/.sif/pull.sh" ]; then
    PULLED=$(grep -oE '[A-Za-z0-9_.-]+\.sif' "${PROJECT}/.sif/pull.sh" | head -n 1 || true)
  fi
  for CANDIDATE in "${PULLED}" "${NAME,,}.sif" docs.sif; do
    if [ -n "${CANDIDATE}" ] && [ -f "${SIF_DIR}/${CANDIDATE}" ]; then
      SIF=${SIF_DIR}/${CANDIDATE}
      break
    fi
  done
  SIF=${SIF:-${SIF_DIR}/docs.sif}
fi
# ~/work is a symlink on some machines: bind its target, so that git in the
# container finds the SSH keys (make auto clones and pushes)
WORK=$(readlink -f "${HOME}/work")
BINDS=(-B "${HOME}/work:${WORK}")
if [ -d /scratch/ibp5092 ]; then
  BINDS+=(-B /scratch/ibp5092)
fi

# one thread per library, one make job
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-Haswell}
export MAKEFLAGS=-j1

if [ "${FRESH:-0}" = "1" ]; then
  REPO_FILE="${PROJECT}/.setup/repo/private-github.md"
  if [ ! -f "${REPO_FILE}" ]; then
    echo "FRESH=1: no ${REPO_FILE}" >&2
    exit 1
  fi
  REPO=$(head -n 1 "${REPO_FILE}" | tr -d '[:space:]')
  if [[ ! "${REPO}" =~ ^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+$ ]]; then
    echo "FRESH=1: not an OWNER/REPO: ${REPO}" >&2
    exit 1
  fi
  OWNER=${REPO%%/*}
  # the SSH host: github-<owner> when ~/.ssh/config defines that alias
  HOST=github.com
  ALIAS="^Host[[:space:]]+(.*[[:space:]])?github-${OWNER}([[:space:]]|$)"
  if grep -Eqs "${ALIAS}" "${HOME}/.ssh/config"; then
    HOST=github-${OWNER}
  fi
  FRESH_DIR=${FRESH_DIR:-$(dirname "${PROJECT}")/tmp}
  CLONE="${FRESH_DIR}/fresh-${REPO##*/}-${SLURM_JOB_ID:-$$}/${REPO##*/}"
  mkdir -p "$(dirname "${CLONE}")"
  git clone "git@${HOST}:${REPO}.git" "${CLONE}"
  # .setup/repo/ is private: the clone has it only when Overleaf does
  if [ ! -d "${CLONE}/.setup/repo" ]; then
    cp -R "${PROJECT}/.setup/repo" "${CLONE}/.setup/repo"
  fi
  PROJECT=${CLONE}
fi

if [ ! -f "${PROJECT}/Makefile" ]; then
  echo "No Makefile in ${PROJECT}" >&2
  exit 1
fi

cd "${PROJECT}"
COMMIT=$(git log -1 --format='%h %s' 2>/dev/null || true)
echo "Processing: ${PROJECT} (${COMMIT})"
echo "Image: ${SIF}"

if [ "${CLEAN:-}" = "1" ]; then
  echo "Removing generated files..."
  apptainer exec "${BINDS[@]}" "${SIF}" make clean
  # precompiled vignettes: VignettesPrecompile() knits only missing ones
  if [ -d .setup/vignettes ]; then
    while IFS= read -r -d '' ORIG; do
      VIGNETTE=$(basename "${ORIG}" .orig)
      rm -f "vignettes/${VIGNETTE}"
    done < <(find .setup/vignettes -maxdepth 1 -type f -name '*.orig' -print0)
  fi
  # CLEAN_FILES is a list: split on spaces on purpose
  # shellcheck disable=SC2086
  rm -rf vignettes/session.Rmd vignettes/vignettes.bib ${CLEAN_FILES:-}
fi

if [ "${CLEAN_DATA:-0}" = "1" ]; then
  echo "Removing the outputs of the data scripts..."
  REMOVED=0
  for DIR in .setup/data-process .setup/data-analysis; do
    if [ -d "${DIR}" ]; then
      COUNT=$(find "${DIR}" -type f -name '*.Rds' -print -delete | wc -l)
      REMOVED=$((REMOVED + COUNT))
    fi
  done
  # package data only when a script rebuilds it
  if [ -d .setup/data-process ] && [ -d data ] &&
    [ -n "$(find .setup/data-process -type f -name '*.R' -print -quit)" ]; then
    COUNT=$(find data -maxdepth 1 -type f -name '*.rda' -print -delete | wc -l)
    REMOVED=$((REMOVED + COUNT))
  fi
  echo "CLEAN_DATA=1: removed ${REMOVED} files"
fi

apptainer exec "${BINDS[@]}" "${SIF}" make project
if [ "${PUSH:-1}" = "0" ]; then
  apptainer exec "${BINDS[@]}" "${SIF}" make all
else
  apptainer exec "${BINDS[@]}" "${SIF}" make release
fi

echo "done"
