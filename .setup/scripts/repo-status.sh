#!/usr/bin/env bash
# Report the private and public repositories of projects: versions, newest
# public tag and commit, and flags. Read-only (gh API only); no push, no clone.
# Usage: bash .setup/scripts/repo-status.sh [SET=<type>] [DRIFT=1] [WRITE=1]
#          [project ...]
#   (make status SET=<type> PROJECTS="a b" DRIFT=1 WRITE=1 does the same; needs
#   gh, logged in)
#   SET=<type>   every folder next to this project whose .setup/scripts/project.R
#                has type <type> (cran, man, lib, talk, docker, rProject);
#                SET=lib also matches folders named lib-*; SET=all takes every
#                folder with a project.R
#   DRIFT=1      also list jeksterslab-psu repositories no project names, public
#                repositories that moved, and folders without .setup/repo/
#   WRITE=1      also write the table (with the Overleaf project and the last
#                verified push) and the drift list to .setup/ai/repos.md here
#   project ...  folder names (default: the projects named in .setup/ai/handoff.md)
# Flags: unverified (the private main is not the .verify HEAD: a push not
# verified or pulled), public-behind, verify-behind, local-behind,
# tag!=version, not-auto, unpublished, no-public, no-repo, no-verify.
set -Eeuo pipefail

# RP_ROOT: the project, when this script runs from elsewhere (rp)
here="${RP_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
work="$(dirname "${here}")"

set_type="${SET:-}"
drift="${DRIFT:-}"
write="${WRITE:-}"
projects=()
for arg in "$@"; do
  case "${arg}" in
    SET=*) set_type="${arg#SET=}" ;;
    DRIFT=*) drift="${arg#DRIFT=}" ;;
    WRITE=*) write="${arg#WRITE=}" ;;
    *) projects+=("${arg}") ;;
  esac
done
[[ "${drift}" == "1" || "${drift}" == "TRUE" ]] && drift=1 || drift=""
[[ "${write}" == "1" || "${write}" == "TRUE" ]] && write=1 || write=""

proj_type() {
  # type of a project, from its project.R ("" when none)
  local f="${work}/$1/.setup/scripts/project.R"
  [[ -f "${f}" ]] || return 0
  sed -n 's/^type <- "\(.*\)".*/\1/p' "${f}" | head -n 1
}

if [[ -n "${set_type}" ]]; then
  for d in "${work}"/*/; do
    p="$(basename "${d}")"
    t="$(proj_type "${p}")"
    if [[ "${set_type}" == "all" && -f "${d}.setup/scripts/project.R" ]] ||
      [[ "${t}" == "${set_type}" ]] ||
      [[ "${set_type}" == "lib" && "${p}" == lib-* ]]; then
      projects+=("${p}")
    fi
  done
elif [[ ${#projects[@]} -eq 0 ]]; then
  handoff="${here}/.setup/ai/handoff.md"
  if [[ -f "${handoff}" ]]; then
    for d in "${work}"/*/; do
      p="$(basename "${d}")"
      [[ -f "${d}.setup/scripts/project.R" ]] || continue
      if grep -qE "(^|[^A-Za-z0-9_-])${p}([^A-Za-z0-9_-]|$)" "${handoff}"; then
        projects+=("${p}")
      fi
    done
  fi
fi

if [[ ${#projects[@]} -eq 0 ]]; then
  echo "no projects selected" >&2
  exit 1
fi

# version in DESCRIPTION of a GitHub repository ("" when none)
gh_version() {
  gh api "repos/$1/contents/DESCRIPTION" --jq .content 2> /dev/null |
    base64 -d 2> /dev/null | sed -n 's/^Version: *//p' | head -n 1 || true
}
# version in a local DESCRIPTION ("" when none)
file_version() {
  [[ -f "$1" ]] || return 0
  sed -n 's/^Version: *//p' "$1" | head -n 1
}
# a > b for versions (sort -V); false when either is empty
ver_gt() {
  [[ -n "$1" && -n "$2" && "$1" != "$2" ]] &&
    [[ "$(printf '%s\n%s\n' "$1" "$2" | sort -V | tail -n 1)" == "$1" ]]
}

# the newest verified push in a project's index.md: "date commit" ("" if none)
last_verified() {
  local f="$1/.setup/logs/index.md"
  [[ -f "${f}" ]] || return 0
  awk -F '|' '$6 ~ /Verify\(\): all checks pass/ {
    gsub(/^ +| +$/, "", $2); gsub(/^ +| +$/, "", $3); print $2 " " $3; exit
  }' "${f}"
}
# a Markdown cell: no pipes
cell() {
  printf '%s' "${1//|//}"
}

rows=()
printf '%-20s %-9s %-11s %-11s %-11s %-11s %-10s %s\n' \
  project type local .verify private public tag "flags | newest public commit"

for p in "${projects[@]}"; do
  d="${work}/${p}"
  if [[ ! -d "${d}/.setup/repo" ]]; then
    printf '%-20s no .setup/repo\n' "${p}"
    rows+=("| ${p} | | | | | | | no .setup/repo | | | |")
    continue
  fi
  t="$(proj_type "${p}")"
  [[ -n "${t}" ]] || t="type?"
  priv=""
  pub=""
  [[ -f "${d}/.setup/repo/private-github.md" ]] &&
    priv="$(tr -d '[:space:]' < "${d}/.setup/repo/private-github.md")"
  [[ -f "${d}/.setup/repo/public-github.md" ]] &&
    pub="$(tr -d '[:space:]' < "${d}/.setup/repo/public-github.md")"
  lv="$(file_version "${d}/DESCRIPTION")"
  vv="$(file_version "${d}/.verify/DESCRIPTION")"
  pv=""
  bv=""
  tag=""
  last=""
  flags=()
  if [[ -n "${priv}" ]]; then
    pv="$(gh_version "${priv}")"
    head_sha="$(gh api "repos/${priv}/commits/main" --jq .sha 2> /dev/null ||
      true)"
    if [[ ! -d "${d}/.verify/.git" ]]; then
      flags+=("no-verify")
    elif [[ -n "${head_sha}" ]] &&
      [[ "${head_sha}" != "$(git -C "${d}/.verify" rev-parse HEAD 2> /dev/null)" ]]; then
      flags+=("unverified")
    fi
  fi
  if [[ -z "${pub}" ]]; then
    flags+=("no-public")
  elif ! gh api "repos/${pub}" > /dev/null 2>&1; then
    flags+=("no-repo")
  else
    bv="$(gh_version "${pub}")"
    tag="$(gh api "repos/${pub}/tags" --jq '.[0].name' 2> /dev/null || true)"
    last="$(gh api "repos/${pub}/commits" \
      --jq '.[0].commit.committer.date[0:10] + " " + (.[0].commit.message | split("\n")[0])' \
      2> /dev/null || true)"
    if [[ -z "${bv}" && ("${t}" == "docker" || "${t}" == "lib") ]]; then
      : # not a package: no DESCRIPTION to compare
    elif [[ -z "${bv}" ]]; then
      flags+=("unpublished")
    else
      ver_gt "${pv}" "${bv}" && flags+=("public-behind")
      [[ -n "${tag}" && "${tag}" != "v${bv}" ]] && flags+=("tag!=version")
    fi
    [[ -n "${last}" && "${last}" != *"Automated build"* ]] &&
      flags+=("not-auto")
  fi
  ver_gt "${vv}" "${lv}" && flags+=("local-behind")
  ver_gt "${pv}" "${vv}" && flags+=("verify-behind")
  f="${flags[*]:-ok}"
  printf '%-20s %-9s %-11s %-11s %-11s %-11s %-10s %s | %s\n' \
    "${p}" "${t}" "${lv:--}" "${vv:--}" "${pv:--}" "${bv:--}" "${tag:--}" \
    "${f}" "${last:--}"
  if [[ -n "${write}" ]]; then
    ov=""
    [[ -f "${d}/.setup/repo/private-overleaf.md" ]] &&
      ov="$(tr -d '[:space:]' < "${d}/.setup/repo/private-overleaf.md")"
    rows+=("| ${p} | ${t} | ${priv:--} | ${pub:--} | ${lv:--} | ${vv:--} | \
${pv:--} | ${bv:--} | ${tag:--} | ${f} | ${ov:+<${ov}>} | \
$(cell "$(last_verified "${d}")") |")
  fi
done

# drift: GitHub repositories no project names, moved public repositories, and
# folders without .setup/repo/
drift_lines=()
if [[ -n "${drift}" ]]; then
  named=()
  for d in "${work}"/*/; do
    f="${d}.setup/repo/private-github.md"
    [[ -f "${f}" ]] && named+=("$(tr -d '[:space:]' < "${f}")")
  done
  while IFS= read -r repo; do
    [[ -n "${repo}" ]] || continue
    if ! grep -qxF "${repo}" <<< "$(printf '%s\n' "${named[@]}")"; then
      drift_lines+=("- ${repo}: no local project names it")
    fi
  done < <(gh repo list jeksterslab-psu --limit 1000 --json nameWithOwner \
    --jq '.[].nameWithOwner' 2> /dev/null || true)
  for d in "${work}"/*/; do
    p="$(basename "${d}")"
    f="${d}.setup/repo/public-github.md"
    if [[ -f "${f}" ]]; then
      pub="$(tr -d '[:space:]' < "${f}")"
      [[ -n "${pub}" && "${pub}" != "none" ]] || continue
      if ! info="$(gh api "repos/${pub}" \
        --jq '.full_name + " " + (.archived | tostring)' 2> /dev/null)"; then
        info=""
      fi
      if [[ -z "${info}" ]]; then
        drift_lines+=("- ${p}: public ${pub} not found")
      elif [[ "${info%% *}" != "${pub}" ]]; then
        drift_lines+=("- ${p}: public ${pub} moved to ${info%% *}")
      elif [[ "${info##* }" == "true" ]]; then
        drift_lines+=("- ${p}: public ${pub} is archived")
      fi
    elif [[ -f "${d}.setup/scripts/project.R" ]]; then
      drift_lines+=("- ${p}: project.R but no .setup/repo/")
    else
      drift_lines+=("- ${p}: not a project (no project.R)")
    fi
  done
  printf '\nDrift:\n'
  if [[ ${#drift_lines[@]} -eq 0 ]]; then
    echo "none"
  else
    printf '%s\n' "${drift_lines[@]}"
  fi
fi

if [[ -n "${write}" ]]; then
  out="${here}/.setup/ai/repos.md"
  {
    echo "# Repositories of the projects"
    echo
    echo "Generated $(date -u '+%Y-%m-%d %H:%M UTC') by"
    echo "\`bash .setup/scripts/repo-status.sh SET=${set_type:-handoff}${drift:+ DRIFT=1} WRITE=1\`"
    echo "(\`make status\`). Do not edit: rebuild it. The facts come from each project's"
    echo "\`.setup/repo/\`; the private repository is canonical, the public one is output."
    echo
    echo "| Project | Type | Private | Public | Local | .verify | Private v | Public v | Tag | Flags | Overleaf | Last verified |"
    echo "|---|---|---|---|---|---|---|---|---|---|---|---|"
    printf '%s\n' "${rows[@]}"
    if [[ -n "${drift}" ]]; then
      echo
      echo "## Drift"
      echo
      if [[ ${#drift_lines[@]} -eq 0 ]]; then
        echo "None."
      else
        printf '%s\n' "${drift_lines[@]}"
      fi
    fi
  } > "${out}"
  printf '\nWrote %s\n' "${out}"
fi
