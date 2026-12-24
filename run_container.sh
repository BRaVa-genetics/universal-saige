# Run $cmd inside the SAIGE image, with the working directory mounted at the
# same path.
#
# PATHS. A relative path is inside the working directory, the folder the driver
# is started from; it need not be this repository, and resources/ is taken from
# the working directory if it has one, else from beside this file. An absolute
# path works too: the directory of every input is mounted read-only and that of
# the output prefix read-write, at the same path (mount_inputs, mount_outputs
# below). So are the directories a symlinked input points to, since a link whose
# target is not mounted is a missing file inside the container -- and links are
# how Nextflow and most workflow managers stage inputs.
#
# The slim build's FIT GATES are on: a binary trait fitted on fewer than 100
# cases, a categorical covariate level with fewer than 10 cases or controls, a
# separated covariate model, or a fit that did not converge, is REFUSED with a
# message that names the gate (step 1 checks the fit; step 2 re-checks the
# model it loads). That refusal is correct: the run would not have been a
# valid analysis. SAIGE_FIT_GATES=0 in your environment turns them into
# warnings -- not recommended, and the log then says so on every run.
#
# SAIGE_EXTRA_MOUNTS: further directories to mount read-only, colon-separated.
# Needed only for something the drivers cannot see from their arguments.
#
# DRYRUN=true prints the command instead of running it.
REPO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [[ -d resources ]]; then RESOURCES="resources"; else RESOURCES="${REPO_DIR}/resources"; fi
MOUNTS_RO=(); MOUNTS_RW=()
# the exit status of a deliberate refusal, here and in the image's fit gates (after 1.5.2-dev-913d9ee9); a crash is 1
REFUSED_STATUS=65

container_path () {   # $1 as the container sees it: absolute as given, else under the working directory
  if [[ $1 == /* ]]; then echo "$1"; else echo "${WD}/$1"; fi
}
is_mounted () {   # $1 = a directory, the rest = directories already listed: is it one of them, or inside one?
  local d=$1 m; shift
  for m in "$@"; do [[ ${d}/ == "${m%/}/"* ]] && return 0; done
  return 1
}
mount_inputs () {   # every file or directory given: list what the container needs mounted to read it
  local p d t
  for p in "$@"; do
    [[ -n ${p} ]] || continue
    p=$(container_path "${p}")
    while :; do   # the path itself, then each hop of a chain of links
      if [[ -d ${p} && ! -L ${p} ]]; then d=${p}; else d=$(dirname "${p}"); fi
      if [[ -d ${d} && ${d} != / ]] && ! is_mounted "${d}" "${WD}" ${MOUNTS_RO[@]+"${MOUNTS_RO[@]}"}; then
        MOUNTS_RO+=("${d}")
      fi
      [[ -L ${p} ]] || break
      t=$(readlink "${p}")
      if [[ ${t} == /* ]]; then p=${t}; else p=$(cd "$(dirname "${p}")" && cd "$(dirname "${t}")" 2>/dev/null && pwd)/$(basename "${t}"); fi
    done
  done
}
mount_outputs () {   # every output prefix given: its directory must exist, and is mounted read-write
  local p d
  for p in "$@"; do
    d=$(dirname "$(container_path "${p}")")
    [[ -d ${d} ]] || { echo "the output directory ${d} does not exist" >&2; exit 1; }
    is_mounted "${d}" "${WD}" ${MOUNTS_RW[@]+"${MOUNTS_RW[@]}"} || MOUNTS_RW+=("${d}")
  done
}
ncpu () {   # portable core count (nproc is Linux-only)
  nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1
}
singularity_bin () {   # singularity, or apptainer (its renamed successor; many clusters now ship only apptainer)
  command -v singularity 2>/dev/null || command -v apptainer 2>/dev/null
}
check_relcutoff () {   # $1 = a --relatednessCutoff value; stops unless it is a number in (0, 1)
  # The same cutoff must reach steps 0, 1 and 2: step 0 keeps GRM entries at or
  # above it, and steps 1 and 2 thin the GRM they load to it again. Nothing in
  # SAIGE checks that they agree (All of Us: 0.05, but 0.125 for amr, whose
  # admixed GRM had ~46M entries at 0.05 and a fit that never finished).
  awk -v x="$1" 'BEGIN { exit !(x ~ /^(0?\.[0-9]+|0)$/ && x + 0 > 0) }' \
    || { echo "--relatednessCutoff must be a number between 0 and 1 (got '$1')" >&2; exit 1; }
}
grm_density_check () {   # $1 = sparse GRM .mtx, $2 = the cutoff this step uses; warns LOUDLY and returns 3 when it is dense
  # Mean relatives per sample, 2 x (stored entries - N) / N, read off the Matrix
  # Market size line ("N N entries"; a symmetric file stores each pair once,
  # with the N diagonal entries): instant at any size, and exact for the GRM as
  # built, since step 0 writes only the pairs at or above its cutoff. A GRM from
  # 5,000 random markers is noisy, and in an admixed cohort ancestry also reads
  # as relatedness, so a low cutoff can flood it. All of Us amr (71,609 samples
  # in the GRM): ~644 relatives per sample at 0.05 (23,137,932 stored entries;
  # 46,204,255 counting both triangles), a step-1 fit that never finished and
  # tau collapsed to 0 in ~95% of models; ~3.9 at 0.125 (349,445) and a fit in
  # 58 s. The other four AoU cohorts: ~0.6 at 0.05 (saige-slim handoff
  # 2026-09-25 and its note on the two GRM locations). The e2e pedigree: 2.4.
  # The threshold, 100, is a judgement between ~0.6 and ~644. Step 0 only
  # warns (the GRM exists by then); step 1 refuses, before paying for the fit,
  # unless it is passed --forceDenseGRM.
  local mtx=$1 cutoff=$2 stats n pairs rel built
  [[ -r ${mtx} ]] || return 0
  stats=$(awk 'NR == 1 { sym = ($0 ~ /symmetric/) }
               /^%/ { next }
               { p = $3 - $1; if (!sym) p /= 2; printf "%d %d %.1f\n", $1, p, $1 ? 2 * p / $1 : 0; exit }' "${mtx}")
  read -r n pairs rel <<< "${stats}"
  built=$(basename "${mtx}" | sed -n 's/.*_relatednessCutoff_\([0-9.]*\)_.*/\1/p')
  echo "sparse GRM: ${n} samples, ${pairs} related pairs, ${rel} relatives per sample (built at --relatednessCutoff ${built:-unknown})"
  if [[ -n ${built} ]] && awk -v a="${built}" -v b="${cutoff}" 'BEGIN { exit !(a + 0 != b + 0) }'; then
    echo "WARNING: this GRM was built at --relatednessCutoff ${built} and this step uses ${cutoff}." \
         "Pass the SAME value to steps 0, 1 and 2 (rebuild the GRM in step 0 at ${cutoff})." >&2
  fi
  if awk -v r="${rel}" 'BEGIN { exit !(r > 100) }'; then
    {
      echo "################################################################################"
      echo "WARNING: THE SPARSE GRM IS DENSE: ${rel} relatives per sample on average"
      echo "  (${pairs} pairs among ${n} samples, built at --relatednessCutoff ${built:-unknown})."
      echo "  At this density the step-1 fit can run for hours or never finish, and the"
      echo "  random effect can collapse to 0. Most of these 'relatives' are noise or"
      echo "  shared ancestry, not family. RAISE --relatednessCutoff -- All of Us used"
      echo "  0.125 for its admixed amr cohort: ~644 relatives per sample at 0.05, ~3.9"
      echo "  at 0.125, and a fit that never finished took 58 s -- rerun step 0 with it,"
      echo "  and pass the SAME value to steps 1 and 2. Step 1 REFUSES a GRM this dense"
      echo "  unless it is passed --forceDenseGRM (not recommended)."
      echo "################################################################################"
    } >&2
    return 3
  fi
  return 0
}
check_container_env () {   # $1 = true for singularity; stops early when the runtime or the image is missing
  if [[ ${1:-false} = true ]]; then
    singularity_bin >/dev/null || { echo "neither singularity nor apptainer found on PATH" >&2; exit 1; }
    [[ -s ${RESOURCES}/saige.sif ]] || { echo "${RESOURCES}/saige.sif missing: bash download_resources.sh --saige-image --singularity" >&2; exit 1; }
  else
    command -v docker >/dev/null || { echo "docker not found on PATH" >&2; exit 1; }
    [[ -s ${RESOURCES}/saige.tar ]] || { echo "${RESOURCES}/saige.tar missing: bash download_resources.sh --saige-image" >&2; exit 1; }
  fi
}
check_complete () {   # $1 = step 2's results file: are it and its sidecars whole?
  # Up to image 1.5.2-dev-913d9ee9 SAIGE did not notice a write that failed (a full disk, a quota): it exited 0 with
  # the file cut short, and its .index recorded the cut size (saige-slim LEDGER #189). A cut lands inside a row, so
  # the last line has no newline or, in the row-per-test files, fewer columns than the header.
  local f nh nl bad=0
  [[ -s $1 ]] || { echo "ERROR: $1 is missing or empty although SAIGE reported success." >&2; return 1; }
  for f in "$1" "$1".*.txt; do
    [[ -s ${f} ]] || continue
    if [[ $(tail -c 1 "${f}" | wc -l) -eq 0 ]]; then
      echo "ERROR: ${f} ends in the middle of a line." >&2; bad=1; continue
    fi
    case ${f} in
      "$1"|"$1".singleAssoc.txt|"$1".markerList.txt)
        nh=$(head -n 1 "${f}" | awk -F'\t' '{ print NF }'); nl=$(tail -n 1 "${f}" | awk -F'\t' '{ print NF }')
        [[ ${nh} == "${nl}" ]] || { echo "ERROR: the last row of ${f} has ${nl} columns, the header ${nh}." >&2; bad=1; } ;;
    esac
  done
  (( bad == 0 )) && return 0
  echo "  The file was cut short: is the disk full, or a quota exceeded? Free some space and run the same command again." >&2
  return 1
}
gzip_outputs () {   # $1 = step 2's results file, already checked: compress it and its sidecars
  local f
  # the previous run's, which SAIGE replaces when they are plain: a sidecar this run did not write must not survive it
  for f in "$1".gz "$1".*.txt.gz; do [[ -e ${f} ]] && rm -f "${f}"; done
  for f in "$1" "$1".*.txt; do
    [[ -e ${f} ]] || continue
    # -n: no name or time in the header, so the same results give the same bytes. The plain file goes only once
    # its .gz is whole: gzip fails on a full disk
    if gzip -n -c "${f}" > "${f}.gz.part" && mv "${f}.gz.part" "${f}.gz"; then
      rm -f "${f}"
    else
      rm -f "${f}.gz.part"
      echo "ERROR: compressing ${f} failed (a full disk?); it is complete, and left as it is. Free some space, then gzip it" >&2
      echo "  and any other plain file of ${1%.txt}, or run the same command again." >&2
      return 1
    fi
  done
}
extra_mounts () {   # one directory per line, from SAIGE_EXTRA_MOUNTS
  local d IFS=:
  for d in ${SAIGE_EXTRA_MOUNTS:-}; do [[ -n ${d} ]] && echo "${d}"; done
}
run_container () {
  local d mounts=() binds=() volumes=()
  while IFS= read -r d; do
    # docker would create a missing directory (as root) rather than complain
    [[ -d ${d} ]] || { echo "SAIGE_EXTRA_MOUNTS: ${d} is not a directory" >&2; return 1; }
    is_mounted "${d}" "${WD}" ${MOUNTS_RO[@]+"${MOUNTS_RO[@]}"} || MOUNTS_RO+=("${d}")
  done < <(extra_mounts)
  # a directory that also takes output is mounted once, read-write (docker refuses a duplicate mount point)
  for d in ${MOUNTS_RO[@]+"${MOUNTS_RO[@]}"}; do
    is_mounted "${d}" ${MOUNTS_RW[@]+"${MOUNTS_RW[@]}"} && continue
    mounts+=("${d}"); binds+=(--bind "${d}:${d}:ro"); volumes+=(-v "${d}:${d}:ro")
  done
  for d in ${MOUNTS_RW[@]+"${MOUNTS_RW[@]}"}; do
    mounts+=("${d} (output)"); binds+=(--bind "${d}:${d}"); volumes+=(-v "${d}:${d}")
  done
  if [[ ${DRYRUN:-false} = true ]]; then
    echo "DRY RUN -- would run inside the SAIGE image:"; echo "  ${cmd}"
    (( ${#mounts[@]} > 0 )) && echo "  also mounted: ${mounts[*]}"
    return 0
  fi
  local gates=()
  [[ -n ${SAIGE_FIT_GATES:-} ]] && gates=(SAIGE_FIT_GATES="${SAIGE_FIT_GATES}")
  if [[ ${SINGULARITY} = true ]]; then
    env ${gates[@]+"${gates[@]}"} "$(singularity_bin)" exec \
      --home "${WD}" --pwd "${WD}" \
      --bind "${WD}:${WD}" ${binds[@]+"${binds[@]}"} \
      "${RESOURCES}/saige.sif" ${cmd}
  else
    local ref image_id=""
    ref=$(cat "${RESOURCES}/saige.image" 2>/dev/null || true)
    # load the tar only when the image is not there already (~5 s per call otherwise)
    if [[ -z ${ref} ]] || ! docker image inspect "${ref}" > /dev/null 2>&1; then
      docker load -i "${RESOURCES}/saige.tar" > /dev/null
    fi
    [[ -n ${ref} ]] && image_id=$(docker images --filter=reference="${ref}" --format "{{.ID}}" | head -n 1)
    [[ -n ${image_id} ]] || image_id=$(docker images --format "{{.Repository}}:{{.Tag}} {{.ID}}" | awk '$1 ~ /saige-slim:/ {print $2; exit}')
    [[ -n ${image_id} ]] || { echo "no saige-slim image loaded; run download_resources.sh --saige-image" >&2; return 1; }
    local envs=(-e "HOME=${WD}")
    [[ -n ${SAIGE_FIT_GATES:-} ]] && envs+=(-e "SAIGE_FIT_GATES=${SAIGE_FIT_GATES}")
    docker run --rm "${envs[@]}" -v "${WD}/:${WD}/" ${volumes[@]+"${volumes[@]}"} "${image_id}" ${cmd}
  fi
}
