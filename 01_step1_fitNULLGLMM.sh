#!/bin/bash

source "$(dirname "${BASH_SOURCE[0]}")/run_container.sh"
source "$(dirname "${BASH_SOURCE[0]}")/check_pheno.sh"

POSITIONAL_ARGS=()

SINGULARITY=false
SAMPLEIDCOL="IID"
RELCUTOFF="0.05"
FORCE_DENSE_GRM=false
FEMALE_CODE="0"
MALE_CODE="1"
OUT="out"
TRAITTYPE=""
PLINK=""
SPARSEGRM=""
SPARSEGRMID=""
PHENOFILE=""
PHENOCOL=""
COVARCOLLIST=""
CATEGCOVARCOLLIST=""

WD=$(pwd)
HOME=$WD

while [[ $# -gt 0 ]]; do
  case $1 in
    -o|--outputPrefix)
      OUT="$2"
      echo "out: $OUT"
      shift # past argument
      shift # past value
      ;;
    -s|--isSingularity)
      SINGULARITY="$2"
      shift # past argument
      shift # past value
      ;;
    -t|--traitType)
      TRAITTYPE="$2"
      if ! ( [[ ${TRAITTYPE} == "quantitative" ]] || [[ ${TRAITTYPE} == "binary" ]] ); then
        echo "Trait type is not in {quantitative,binary}"
        exit 1
      fi
      echo "trait type: ${TRAITTYPE}"
      shift # past argument
      shift # past value
      ;;
    -p|--genotypePlink)
      GENOTYPE_PLINK="$2"
      echo "genotype plink: ${GENOTYPE_PLINK}"
      shift # past argument
      shift # past value
      ;;
    --genotypePgen)
      GENOTYPE_PGEN="$2"
      echo "genotype pgen: ${GENOTYPE_PGEN}"
      shift # past argument
      shift # past value
      ;;
    --dryRun)
      DRYRUN=true
      shift # past argument
      ;;
    --sparseGRM)
      SPARSEGRM="$2"
      echo "sparse GRM: ${SPARSEGRM}"
      shift # past argument
      shift # past value
      ;;
    --sparseGRMID)
      SPARSEGRMID="$2"
      echo "sparse GRM ID: ${SPARSEGRMID}"
      shift # past argument
      shift # past value
      ;;
    --phenoFile)
      PHENOFILE="$2"
      echo "phenotype file: ${PHENOFILE}"
      shift # past argument
      shift # past value
      ;;
    --phenoCol)
      PHENOCOL="$2"
      echo "phenotype column: ${PHENOCOL}"
      shift # past argument
      shift # past value
      ;;
    -c|--covarColList)
      COVARCOLLIST="$2"
      echo "covariate column list: ${COVARCOLLIST}"
      shift # past argument
      shift # past value
      ;;
    --categCovarColList)
      CATEGCOVARCOLLIST="$2"
      shift # past argument
      shift # past value
      ;;
    --sampleIDs)
      SAMPLEIDS="$2"
      # an empty value (e.g. an unset variable) would let --sampleIDs swallow the next flag
      [[ ${SAMPLEIDS} == "" || ${SAMPLEIDS} == -* ]] && { echo "--sampleIDs needs a file; to use every sample, leave the flag out"; exit 1; }
      shift
      shift
      ;;
    -i|--sampleIDCol)
      SAMPLEIDCOL="$2"
      echo "sample ID column: ${SAMPLEIDCOL}"
      shift # past argument
      shift # past value
      ;;
    --relatednessCutoff)
      RELCUTOFF="$2"
      shift # past argument
      shift # past value
      ;;
    --forceDenseGRM)
      FORCE_DENSE_GRM=true
      shift # past argument
      ;;
    --sex)
      SEX="$2"
      shift # past argument
      shift # past value
      ;;
    --femaleCode)
      FEMALE_CODE="$2"
      shift # past argument
      shift # past value
      ;;
    --maleCode)
      MALE_CODE="$2"
      shift # past argument
      shift # past value
      ;;
    -h|--help)
      echo "usage: 01_step1_fitNULLGLMM.sh
  required:
    -t,--traitType: type of the trait {quantitative,binary}.
    --genotypePlink: plink 1 filename prefix of bim/bed/fam files (the variance-ratio markers from step 0). This is relative to the current working directory, or an absolute path.
    --genotypePgen: plink 2 filename prefix of pgen/pvar/psam files, the alternative to --genotypePlink.
    --sparseGRM: filename of the sparseGRM .mtx file. This is relative to the current working directory, or an absolute path.
    --sparseGRMID: filename of the sparseGRM ID file. This is relative to the current working directory, or an absolute path.
    --phenoFile: filename of the phenotype file. This is relative to the current working directory, or an absolute path.
    --phenoCol: the column names of the phenotype to be analysed in the file specified in --phenoFile.
  optional:
    -o,--outputPrefix: output prefix of the SAIGE step 1 output. This is relative to the current working directory, or an absolute path.
    -s,--isSingularity (default: false): is singularity (or apptainer) available? If not, it is assumed that docker is available.
    -c,--covarColList: comma separated column names (e.g. age,pc1,pc2) of continuous covariates to include as fixed effects in the file specified in --phenoFile.
    --categCovarColList: comma separated column names of categorical variables to include as fixed effects in the file specified in --phenoFile.
    --sampleIDs: single-column file of sample IDs to restrict the fit to; leave the flag out to use every sample.
    --sampleIDCol (default: IID): column containing the sample IDs in the phenotype file, which must match the sample IDs in the plink files.
    --forceDenseGRM: fit even when the sparse GRM is dense (more than 100 relatives per sample), which is otherwise
      refused; not recommended.
    --relatednessCutoff (default: 0.05): the GRM is thinned to entries above it. MUST equal steps 0, 2 and 3's
      (All of Us: 0.05, and 0.125 for amr); nothing in SAIGE checks it.
    --sex ('M' or 'F'): for a sex-specific trait. SAIGE fits only the samples whose 'sex' column holds that sex's code
      (--FemaleOnly/--MaleOnly, as All of Us did) and drops the rest. Leave every sex term out of the covariates:
      with --sex, any covariate with 'sex' as a word in its name (sex, Sex, age_sex, age2_sex) is refused, so a
      covariate that is not a sex term but has such a name must be renamed.
    --femaleCode, --maleCode (default 0, 1: BRaVa's phenotype coding): the values of the 'sex' column for each sex, when it
      is numeric; a column of M and F is read as such. SAIGE's own default, and the All of Us file, use 1 for female.
    --dryRun: print the SAIGE command instead of running it.
  fit gates (the slim build): a binary trait fitted on fewer than 100 cases, a categorical covariate level with fewer
    than 10 cases or controls, a separated covariate model or a fit that did not converge is REFUSED, with the gate
    named in the log. SAIGE_FIT_GATES=0 in the environment downgrades the refusal to a warning (not recommended).
  dense GRM: a sparse GRM with more than 100 relatives per sample on average is REFUSED before the fit (All of Us amr
    at 0.05: ~644, a fit that never finished). Raise --relatednessCutoff in steps 0, 1 and 2; --forceDenseGRM
    fits anyway (not recommended).
      "
      exit 0
      shift # past argument
      ;;
    -*|--*)
      echo "Unknown option $1"
      exit 1
      ;;
    *)
      POSITIONAL_ARGS+=("$1") # save positional arg
      shift # past argument
      ;;
  esac
done

set -- "${POSITIONAL_ARGS[@]}" # restore positional parameters

# Checks
check_relcutoff "${RELCUTOFF}"
# A dense GRM is refused before the fit is paid for (see grm_density_check)
dense=0; grm_density_check "${SPARSEGRM}" "${RELCUTOFF}" || dense=$?
if (( dense == 3 )); then
  if [[ ${FORCE_DENSE_GRM} = true ]]; then
    echo "--forceDenseGRM: fitting on the dense GRM anyway" >&2
  else
    echo "REFUSED: the sparse GRM is too dense to fit (above). Rerun step 0 with a higher --relatednessCutoff and" >&2
    echo "pass the same value here and to step 2, or pass --forceDenseGRM to fit anyway (not recommended)." >&2
    exit ${REFUSED_STATUS}
  fi
fi
if [[ ${TRAITTYPE} == "" ]]; then
  echo "traitType not set"
  exit 1
fi

if [[ ${SAMPLEIDS} != "" ]]; then
  SAMPLEIDS=$(container_path "${SAMPLEIDS}")
fi

if [[ ${SPARSEGRM} == "" || ${SPARSEGRMID} == "" ]]; then
  echo "Sparse GRM .mtx file not set. Generate a GRM in step 0."
fi

if [[ ${PHENOFILE} == "" ]]; then
  echo "phenoFile not set"
  exit 1
fi

if [[ ${PHENOCOL} == "" ]]; then
  echo "phenoCol not set"
  exit 1
fi

# A sex-specific trait, as All of Us fitted them: SAIGE keeps the samples whose
# 'sex' equals the code (--FemaleOnly/--MaleOnly) and appends _FemaleOnly or
# _MaleOnly to the output prefix, renamed back after the fit. The code is the
# phenotype file's: F/M when the column holds F and M, else --femaleCode and
# --maleCode, default 0 and 1 as BRaVa's phenotype curation writes them
# (extract_BRaVa_phenotypes.r: female = sex 0). SAIGE's defaults and the All of
# Us file use 1 for female, so the counts printed here are the check that the
# code names the sex meant; no sample of that code with a phenotype is refused.
SEX_ARGS=""; SEX_SUFFIX=""
if [[ ${SEX:-} != "" ]]; then
  if [[ ${SEX} != "M" && ${SEX} != "F" ]]; then
    echo "--sex must be M or F"
    exit 1
  fi
  # Within one sex, every sex term is constant (sex) or zero or a copy of another covariate
  # (age_sex = 0 for one sex, = age for the other). SAIGE drops such columns itself, with a
  # "multi collinearity" warning, and the results are unchanged (measured, both traits), so
  # this is not about correctness: a sex term in a sex-specific fit means the run was not set
  # up as intended, and saying so here is clearer than a warning deep in the log. Any covariate
  # with "sex" as a word in its name, in any case (sex, Sex, age_sex, age2_sex, sex_age), is
  # taken to be one; "essex" or "sexual" are not.
  sex_terms=""
  for name in $(tr ',' ' ' <<< "${COVARCOLLIST},${CATEGCOVARCOLLIST}"); do
    lc=$(tr '[:upper:]' '[:lower:]' <<< "${name}")
    if [[ ${lc} =~ (^|[^a-z])sex([^a-z]|$) ]]; then sex_terms="${sex_terms:+${sex_terms}, }${name}"; fi
  done
  if [[ ${sex_terms} != "" ]]; then
    echo "--sex ${SEX}: 'sex' is also a covariate (${sex_terms}); leave every sex term (sex, age_sex, age2_sex) out of a sex-specific fit."
    echo "  A covariate is read as a sex term when 'sex' is a word in its name. If one of these is not a sex term, rename the column."
    exit 1
  fi
  fs=' '   # awk's whitespace splitting, unless the file is tab-delimited (empty fields keep their place)
  [[ $(head -n 1 "${PHENOFILE}") == *$'\t'* ]] && fs='\t'
  header=$(head -n 1 "${PHENOFILE}" | awk -F"${fs}" '{for (i = 1; i <= NF; i++) print $i}')
  sex_col_num=$(grep -n -x 'sex' <<< "${header}" | cut -d: -f1)
  pheno_col_num=$(grep -n -x -F "${PHENOCOL}" <<< "${header}" | cut -d: -f1)
  if [[ ${sex_col_num} == "" || ${pheno_col_num} == "" ]]; then
    echo "--sex ${SEX}: ${PHENOFILE} needs a 'sex' column and a '${PHENOCOL}' column"
    exit 1
  fi
  if awk -F"${fs}" -v s="${sex_col_num}" 'NR > 1 && $s != "" && $s != "NA" && $s != "M" && $s != "F" { exit 1 }' "${PHENOFILE}"; then
    female="F"; male="M"
  else
    female="${FEMALE_CODE}"; male="${MALE_CODE}"
  fi
  # 2 and 2.0 are one code: take the file's own spelling, so every comparison below holds
  sex_spelling () {   # $1 = a code; the value of the column equal to it, as text or as a number; else $1
    awk -F"${fs}" -v s="${sex_col_num}" -v c="$1" '
      function isnum(x) { return x ~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)$/ }
      NR > 1 && !found && ($s "" == c "" || (isnum($s) && isnum(c) && $s + 0 == c + 0)) { found = 1; v = $s }
      END { print found ? v : c }' "${PHENOFILE}"
  }
  female=$(sex_spelling "${female}"); male=$(sex_spelling "${male}")
  if [[ ${SEX} == "F" ]]; then code="${female}"; other="${male}"; else code="${male}"; other="${female}"; fi
  # one pass: the sex column's values; samples with a phenotype kept and dropped;
  # for a binary trait, the cases (1) kept and dropped
  read -r n_kept n_dropped cases_kept cases_dropped sex_values <<< "$(awk -F"${fs}" -v s="${sex_col_num}" -v p="${pheno_col_num}" -v c="${code}" '
    NR > 1 && $s != "" && $s != "NA" && !($s in seen) { seen[$s]; vals = vals (vals == "" ? "" : ",") $s }
    NR > 1 && $p != "NA" && $p != "" { if ($s == c) { k++; ck += ($p == 1) } else { d++; cd += ($p == 1) } }
    END { print k + 0, d + 0, ck + 0, cd + 0, vals }' "${PHENOFILE}")"
  case_note=""; [[ ${TRAITTYPE} == "binary" ]] && case_note=" (${cases_kept} cases kept, ${cases_dropped} dropped)"
  echo "--sex ${SEX}: the 'sex' column holds ${sex_values}; ${SEX} is coded ${code}"
  # refusals: the code names nobody, or nobody with a phenotype, or (binary) no case
  if [[ ,${sex_values}, != *,${code},* ]]; then
    echo "REFUSED: --sex ${SEX} is coded ${code}, which is not a value of the 'sex' column (${sex_values})." >&2
    echo "Set --femaleCode/--maleCode to the file's coding (default 0 female, 1 male: BRaVa's; SAIGE and All of Us use 1 for female)." >&2
    exit ${REFUSED_STATUS}
  fi
  if (( n_kept == 0 )); then
    echo "REFUSED: no sample with sex == ${code} has a non-missing ${PHENOCOL} (${n_dropped} of the other sex do)." >&2
    echo "Check --femaleCode/--maleCode (default 0 female, 1 male: BRaVa's coding; SAIGE and All of Us use 1 for female)." >&2
    exit ${REFUSED_STATUS}
  fi
  if [[ ${TRAITTYPE} == "binary" ]] && (( cases_kept == 0 && cases_dropped > 0 )); then
    echo "REFUSED: all ${cases_dropped} cases of ${PHENOCOL} have sex == ${other}, the sex being dropped: the codes look flipped." >&2
    echo "Check --femaleCode/--maleCode (default 0 female, 1 male: BRaVa's coding; SAIGE and All of Us use 1 for female)." >&2
    exit ${REFUSED_STATUS}
  fi
  # loud warnings: what flipped or mismatched codes look like when they still leave samples to fit
  warn=()
  # Genetic sex, where the genotype file has it, is a reference whose coding the
  # format fixes (PLINK: 1 male, 2 female), so it can check the phenotype file's
  # codes. The phenotype file still decides who is fitted (SAIGE filters on it).
  # A .psam may have no SEX column, and a .fam may carry 0 (unknown) for all, as
  # data converted from VCF usually does: then the codes cannot be checked.
  if [[ ${GENOTYPE_PGEN} != "" ]]; then genofile="${GENOTYPE_PGEN}.psam"; else genofile="${GENOTYPE_PLINK}.fam"; fi
  id_col_num=$(grep -n -x -F "${SAMPLEIDCOL}" <<< "${header}" | cut -d: -f1)
  if [[ ! -r ${genofile} || ${id_col_num} == "" ]]; then
    echo "--sex ${SEX}: genetic sex not checked (${genofile} not readable, or no ${SAMPLEIDCOL} column in ${PHENOFILE})"
  else
    # genetic sex per IID: 1 male, 2 female, anything else unknown
    read -r g_males g_females n_compared n_discordant <<< "$(awk -v psam="${GENOTYPE_PGEN}" -v gf="${genofile}" \
        -v idc="${id_col_num}" -v s="${sex_col_num}" -v fc="${female}" -v mc="${male}" '
      FILENAME == gf {
        if (psam != "") {                       # .psam: a #FID/#IID header naming IID and SEX
          if (FNR == 1) { for (i = 1; i <= NF; i++) { h = $i; sub(/^#/, "", h); if (h == "IID") ic = i; if (toupper(h) == "SEX") sc = i }; next }
          id = $ic; g = sc ? $sc : ""
        } else { id = $2; g = $5 }              # .fam: FID IID father mother sex phenotype
        g = (g == "1" || g == "M" || g == "m") ? 1 : (g == "2" || g == "F" || g == "f") ? 2 : 0
        if (g) { gsex[id] = g; if (g == 1) nm++; else nf++ }
        next
      }
      FNR > 1 && ($idc in gsex) && ($s == fc || $s == mc) { n++; if (($s == fc ? 2 : 1) != gsex[$idc]) d++ }
      END { print nm + 0, nf + 0, n + 0, d + 0 }' "${genofile}" FS="${fs}" "${PHENOFILE}")"   # whitespace for the genotype file, the phenotype file's own after
    if (( g_males == 0 || g_females == 0 || n_compared == 0 )); then
      warn+=("The genotype file (${genofile}) has no usable genetic sex (${g_males} male, ${g_females} female, ${n_compared} matched), so the codes cannot be checked against it. The phenotype file's 'sex' column decides who is fitted.")
    else
      pct=$(awk -v d="${n_discordant}" -v n="${n_compared}" 'BEGIN { printf "%.1f", 100 * d / n }')
      echo "--sex ${SEX}: genetic sex (${genofile}) agrees with the phenotype file's for $(( n_compared - n_discordant )) of ${n_compared} samples (${pct}% discordant)"
      if awk -v d="${n_discordant}" -v n="${n_compared}" 'BEGIN { exit !(d > n / 2) }'; then
        echo "REFUSED: under --femaleCode ${female} / --maleCode ${male}, ${pct}% of samples disagree with their genetic sex" >&2
        echo "(${genofile}, where 1 is male and 2 female): the codes are flipped. Set --femaleCode/--maleCode to the phenotype file's coding." >&2
        exit ${REFUSED_STATUS}
      elif awk -v d="${n_discordant}" -v n="${n_compared}" 'BEGIN { exit !(d > n / 100) }'; then
        warn+=("${n_discordant} of ${n_compared} samples (${pct}%) have a 'sex' that disagrees with their genetic sex in ${genofile}: more than sample QC usually leaves. The phenotype file's 'sex' decides who is fitted.")
      fi
    fi
  fi
  if [[ ,${sex_values}, != ",${code},${other}," && ,${sex_values}, != ",${other},${code}," ]]; then
    warn+=("The 'sex' column holds ${sex_values}, not just ${female} (female) and ${male} (male): its coding may not be the one assumed.")
  fi
  # (quantitative only: a binary trait's other sex may be coded 0, controls, and its cases are the sharper test)
  if [[ ${TRAITTYPE} != "binary" ]] && (( n_dropped > n_kept )); then
    warn+=("More samples with a ${PHENOCOL} are of the sex being dropped (${n_dropped}) than kept (${n_kept}): are the codes flipped?")
  fi
  if [[ ${TRAITTYPE} == "binary" ]] && (( cases_dropped > 0 )); then
    warn+=("${cases_dropped} cases of ${PHENOCOL} have sex == ${other}, the sex being dropped: flipped codes, or a trait that is not sex-specific?")
  fi
  if (( ${#warn[@]} > 0 )); then
    {
      echo "################################################################################"
      echo "WARNING: CHECK THE SEX CODING for --sex ${SEX} (coded ${code}; female ${female}, male ${male})."
      for w in "${warn[@]}"; do echo "  - ${w}"; done
      echo "  --femaleCode/--maleCode default to 0 and 1, BRaVa's coding; SAIGE and the All of"
      echo "  Us file use 1 for female. Check the counts below before using this model."
      echo "################################################################################"
    } >&2
  fi
  echo "--sex ${SEX}: fitting the ${n_kept} samples with sex == ${code} and a non-missing ${PHENOCOL}; ${n_dropped} of the other sex are dropped${case_note}"
  # SAIGE reads an all-numeric column as numbers and, up to image 913d9ee9, compares the code with them as text:
  # 2.0 in the file is 2 there (saige-slim LEDGER #192). A column with any text value stays text, as spelled.
  saige_code=$(awk -F"${fs}" -v s="${sex_col_num}" -v c="${code}" '
    NR > 1 && $s != "" && $s != "NA" && $s !~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)$/ { text = 1; exit }
    END { if (text) print c; else printf "%.15g\n", c }' "${PHENOFILE}")
  if [[ ${SEX} == "F" ]]; then
    SEX_ARGS="--FemaleOnly=TRUE --sexCol=sex --FemaleCode=${saige_code}"; SEX_SUFFIX="_FemaleOnly"
  else
    SEX_ARGS="--MaleOnly=TRUE --sexCol=sex --MaleCode=${saige_code}"; SEX_SUFFIX="_MaleOnly"
  fi
fi

if [[ $OUT = "out" ]]; then
  echo "Warning: outputPrefix not set, setting outputPrefix to ${PHENOCOL}. Check that this will not overwrite existing files."
  OUT="${PHENOCOL}"
fi

if [[ $COVARCOLLIST = "" ]]; then
  echo "Warning: no continuous fixed effect covariates included."
fi

if [[ $CATEGCOVARCOLLIST = "" ]]; then
  echo "Warning: no categorical fixed effect covariates included."
fi

echo "OUT               = ${OUT}"
echo "SINGULARITY       = ${SINGULARITY}"
echo "TRAITTYPE         = ${TRAITTYPE}"
echo "PLINK             = ${PLINK_WES}.{bim/bed/fam}"
echo "SPARSEGRM         = ${SPARSEGRM}"
echo "SPARSEGRMID       = ${SPARSEGRMID}"
echo "PHENOFILE         = ${PHENOFILE}"
echo "PHENOCOL          = ${PHENOCOL}"
echo "COVARCOLLIST      = ${COVARCOLLIST}"
echo "CATEGCOVARCOLLIST = ${CATEGCOVARCOLLIST}"
echo "SAMPLEIDS         = ${SAMPLEIDS}"
echo "SAMPLEIDCOL       = ${SAMPLEIDCOL}"


# every name SAIGE puts in its formula: the phenotype and each covariate (check_pheno.sh)
for name in "${PHENOCOL}" $(tr ',' ' ' <<< "${COVARCOLLIST},${CATEGCOVARCOLLIST}"); do
  is_valid_r_var "${name}" || exit 1
done

# The ancestry PCs, as they are in the samples being fitted (those in the GRM). SAIGE fits whatever it is given,
# and none of these shows in its log: PCs computed over the whole biobank barely describe the structure inside one
# ancestry group; PCs passed through an outlier cap (a phenotype pipeline treating them as lab values) hold a whole
# ancestry at one value; PCs rounded to a few decimals keep a handful of values. A warning, not a refusal: the
# choice of PCs is the biobank's. A PC is a covariate with "PC" and a number as a word in its name (PC1, exome_PC5_mean).
check_pcs () {
  local pcs name fs=' ' report
  pcs=$(tr ',' '\n' <<< "${COVARCOLLIST}" | grep -iE '(^|[^a-z])pc_?[0-9]+([^0-9]|$)' | paste -sd, - || true)
  if [[ ${pcs} == "" ]]; then echo "PCs: no covariate is named like one (PC1, PC2, ...), so none was checked"; return 0; fi
  [[ $(head -n 1 "${PHENOFILE}") == *,* ]] && fs=','
  [[ $(head -n 1 "${PHENOFILE}") == *$'\t'* ]] && fs='\t'
  # -F and a BEGIN read: macOS awk splits the first line of a file before an FS=... argument takes effect
  report=$(awk -F "${fs}" -v pcs="${pcs}" -v idname="${SAMPLEIDCOL}" -v grm="${SPARSEGRMID}" '
    BEGIN { while ((getline line < grm) > 0) { sub(/\r$/, "", line); k = split(line, id, /[ \t]+/); fit[id[k]] } }
    { sub(/\r$/, "") }
    FNR == 1 {
      np = split(pcs, want, ",")
      for (i = 1; i <= NF; i++) { if ($i == idname) idc = i; for (j = 1; j <= np; j++) if ($i == want[j]) col[j] = i }
      next
    }
    idc && ($idc in fit) {
      for (j = 1; j <= np; j++) {
        x = $(col[j]); if (!col[j] || x == "" || x == "NA" || x == "NaN") continue
        x += 0; n[j]++; d = x - mean[j]; mean[j] += d / n[j]; ss[j] += d * (x - mean[j])
        if (!((j, x) in seen)) { seen[j, x]; distinct[j]++ }
        if (n[j] == 1 || x < lo[j]) { lo[j] = x; nlo[j] = 0 }
        if (n[j] == 1 || x > hi[j]) { hi[j] = x; nhi[j] = 0 }
        if (x == lo[j]) nlo[j]++
        if (x == hi[j]) nhi[j]++
      }
    }
    END {
      for (j = 1; j <= np; j++) {
        if (n[j] < 50) { few++; continue }                       # nothing to say about so few
        sd = sqrt(ss[j] / n[j]); m = mean[j] < 0 ? -mean[j] : mean[j]; end = nlo[j] > nhi[j] ? nlo[j] : nhi[j]
        if (distinct[j] == 1) one = one " " want[j]
        else {
          if (end >= 10 && end >= n[j] / 200) capped = capped sprintf(" %s (%.0f%%)", want[j], 100 * end / n[j])
          if (distinct[j] < 100 && distinct[j] < n[j] / 2) coarse = coarse sprintf(" %s", want[j])
        }
        if (m > sd / 2) off = off " " want[j]
      }
      if (one != "") print "The same value in every sample, so it adjusts for nothing:" one
      if (capped != "") print "Many samples at exactly the lowest or the highest value, as an outlier cap (winsorising) leaves them:" capped
      if (coarse != "") print "Fewer than 100 distinct values, as rounding leaves them:" coarse
      if (off != "") print "Not centred on 0 in these samples, so computed over a larger set (all ancestries?), not within this group:" off
      if (few == np) print "NOT_CHECKED"
    }' "${PHENOFILE}")
  if [[ ${report} == "NOT_CHECKED" ]]; then
    echo "PCs: not checked (${pcs}: under 50 samples of ${PHENOFILE} matched the GRM's by ${SAMPLEIDCOL})"
  elif [[ ${report} == "" ]]; then
    echo "PCs: ${pcs} vary, uncapped, and are centred in the samples being fitted"
  else
    {
      echo "################################################################################"
      echo "WARNING: CHECK THE PCs. In the samples being fitted:"
      sed 's/^/  - /' <<< "${report}"
      echo "  Use PCs computed WITHIN this ancestry group, exactly as the PCA wrote them: not capped,"
      echo "  not rounded, not put through a phenotype pipeline. Otherwise a trait that follows the"
      echo "  group's own structure or admixture is not adjusted for it (README, checklist item 4)."
      echo "################################################################################"
    } >&2
  fi
}
[[ -r ${PHENOFILE} && -r ${SPARSEGRMID} ]] && check_pcs

GENOTYPE_PLINK="${GENOTYPE_PLINK:-}"; GENOTYPE_PGEN="${GENOTYPE_PGEN:-}"
if [[ ${GENOTYPE_PLINK} == "" && ${GENOTYPE_PGEN} == "" ]]; then
  echo "Genotype file not specified (--genotypePlink or --genotypePgen). Note, this is the file used to determine the variance ratio."
  echo "You can automatically generate it in step 0, the collection of plink files end with .plink_for_var_ratio.{bim,bed,fam}."
  exit 1
fi
if [[ ${GENOTYPE_PLINK} != "" && ${GENOTYPE_PGEN} != "" ]]; then
  echo "Pass ONE of --genotypePlink and --genotypePgen"
  exit 1
fi

# For debugging
set -exo pipefail

## Set up directories
WD=$( pwd )

# Get number of threads
n_threads=$(( $(ncpu) - 1 )); (( n_threads < 1 )) && n_threads=1

# --useSparseGRMforVarRatio=TRUE: step 2 is given the sparse GRM, and a model
# whose variance-ratio file carries no `sparse` rows is REFUSED there (the
# All of Us models carry them). Without it every step-2 run fails on load.
# --tol is 0.02 (SAIGE's default) for BOTH trait types: the All of Us
# production runs used it for both, and the earlier 1e-5 for quantitative
# traits bought nothing measurable at a real cost in fit time.
TOL="0.02"
# Quantitative traits are ALWAYS inverse-rank normalised on import (a BRaVa
# requirement): --invNormalize=TRUE makes SAIGE replace the phenotype by
# qnorm((rank - 0.5) / n) on the final analysis set (after intersecting
# genotypes, GRM and complete covariates), before the covariates are fitted.
if [[ ${TRAITTYPE} == "quantitative" ]]; then
  echo "Quantitative trait passed to SAIGE, perform IRNT"
  INVNORMALISE=TRUE
else
  echo "Binary trait passed to SAIGE"
  INVNORMALISE=FALSE
fi

# what lies outside the working directory (run_container.sh)
geno=$(container_path "${GENOTYPE_PGEN:-${GENOTYPE_PLINK}}")
mount_inputs "${PHENOFILE}" "${SAMPLEIDS}" "${SPARSEGRM}" "${SPARSEGRMID}"
if [[ ${GENOTYPE_PGEN} != "" ]]; then mount_inputs "${geno}".{pgen,pvar,psam}; else mount_inputs "${geno}".{bed,bim,fam}; fi
mount_outputs "${OUT}"

if [[ ${GENOTYPE_PGEN} != "" ]]; then
  GENO_ARGS="--pgenFile ${geno}.pgen --pvarFile ${geno}.pvar --psamFile ${geno}.psam"
else
  GENO_ARGS="--plinkFile ${geno}"
fi

cmd="""step1_fitNULLGLMM.R \
      ${GENO_ARGS} \
      --relatednessCutoff ${RELCUTOFF} \
      --sparseGRMFile $(container_path "${SPARSEGRM}") \
      --sparseGRMSampleIDFile $(container_path "${SPARSEGRMID}") \
      --useSparseGRMtoFitNULL=TRUE \
      --useSparseGRMforVarRatio=TRUE \
      --phenoFile $(container_path "${PHENOFILE}") \
      --skipVarianceRatioEstimation FALSE \
      --traitType=${TRAITTYPE} \
      --invNormalize=${INVNORMALISE} \
      --phenoCol ""${PHENOCOL}"" \
      --covarColList=""${COVARCOLLIST}"" \
      --qCovarColList=""${CATEGCOVARCOLLIST}"" \
      --sampleIDColinphenoFile=${SAMPLEIDCOL} \
      --outputPrefix=$(container_path "${OUT}") \
      --IsOverwriteVarianceRatioFile=TRUE \
      --nThreads=${n_threads} \
      --isCateVarianceRatio=TRUE \
      --tol ${TOL} \
      --SampleIDIncludeFile=${SAMPLEIDS} \
      --isCovariateOffset TRUE \
      ${SEX_ARGS}"""

# A REFUSED fit (a gate, or any error after the output files were opened)
# leaves 0-byte <prefix>.rda and .varianceRatio.txt behind, which a later step
# 2 would load blindly and fail on uselessly. Remove them, so a refused trait
# leaves nothing that looks like a model; the log has the reason.
set +e
run_container; rc=$?
set -e
# a sex-specific fit's files carry SAIGE's _FemaleOnly/_MaleOnly suffix; step 2 expects <prefix>.rda
if [[ -n ${SEX_SUFFIX} ]]; then
  for ext in rda varianceRatio.txt; do
    [[ -f ${OUT}${SEX_SUFFIX}.${ext} ]] && mv -f "${OUT}${SEX_SUFFIX}.${ext}" "${OUT}.${ext}"
  done
fi
if (( rc != 0 )); then
  for f in "${OUT}.rda" "${OUT}.varianceRatio.txt"; do
    [[ -f ${f} && ! -s ${f} ]] && rm -f "${f}" && echo "removed empty ${f} (the fit was refused or failed; see the log)" >&2
  done
  exit ${rc}
fi
