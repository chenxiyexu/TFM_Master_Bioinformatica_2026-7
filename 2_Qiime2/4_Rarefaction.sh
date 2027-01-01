#!/usr/bin/env bash
set -euo pipefail
#
#These scripts were written by Chen Xi Ye Xu as part of her Master´s Thesis 
# for UAM - Master of Bioinformatics and Computational Biology. 
#
#The full analysis requires 13 steps, which comprise of 7 files/scripts. The rest of the analysis 
# continues in R. 
#
#This script/file covers the first 3 steps in the microbiome analysis
# using Qiime2 version 2026.7.0:
#    1.   Import data -> demux.qza (demultiplexed)
#    2.   Import metadata (.tsv) -> metadata.qzv
#    3.   Trim primers/adapters using Cutadapt -> trimmed_demux.qza
#    4.   Base quality assessment -> trimmed_demux.qzv (manual review in Qiime2 View)
#    5.   Quality filtering and denoising using DADA2 -> ASV_table.qza AND Denoising_stats.tsv
#    6.   Train Naive Bayes classifier for taxonomic assignation -> SILVA or GREENGENES classifier.qza (or pre-trained)
#    7.   ASV taxonomy classification using classifier -> Taxonomy.qza
#    8.   Rarefaction analysis.
#    8a.  Finding maximum depth.
#    8b.  ALPHA RAREFACTION (observed_features + shannon).
#    8c.  Build the MASTER per-sample table (reads at every stage + metadata).
#    8d.  Static plots + candidate depths (using R).
#   *9.   Choosing sampling depth (manually).
#   *9a.  Filter samples below rarefaction depth.
#   *9b.  Rarefy the feature table.
#   *9c.  Collapse rarefied table at every taxonomic level and export.
#    10.  Export ASV and genus level rarefied and raw tables.
#    10a. Export non-rarefied ASV table.
#    10b. Collapse and export non-rarefied genus table
#    10c. Export rarefied ASV table
#    10d. Collapse and export rarefied genus table
#    10e. Export ASV taxonomy mapping
#    10f. Separate abundance tables by sex
#    11.  Building phylogenetic tree from ASV representative sequences.
#    12. Core metrics (only at ASV-level, for exploratory purposes, for a more complete analysis go to the R scripts).
#    13. Core metrics (at genus-level, for exploratory purposes, for a more complete analysis go to the R scripts).
#
#Resulting .qzv files must be viewed using https://view.qiime2.org/, in this
# case for manual quality assessment to decide which bases/positions to 
# remove from the reads.  

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/Global_functions.sh"
trap 'error_check "$?" "$LINENO" "$BASH_COMMAND"' ERR

########################################################
## Computing power assigned to the script
########################################################
# Change this depending on which PC you use 
# (nproc --all #this shows total amount of cores/CPUs)
THREADS=8

########################################################
## Variables needed!!!
########################################################
QZA_DIR="${SCRIPT_DIR}/Output_qza"
QZV_DIR="${SCRIPT_DIR}/Output_qzv"
METADATA="${SCRIPT_DIR}/metadata_Qiime_adapted.tsv"
FINAL="${SCRIPT_DIR}/Final_results"

RAREDIR="${FINAL}/Rarefaction"
MAX_DEPTH=$(tail -n +2 "${RAREDIR}/sample_depths.tsv" | cut -f2 | sort -n | tail -1 | cut -d"." -f1)

#Read which type of database was used.
DB_CHOICE_DIR="${SCRIPT_DIR}/Classifier/TEMP_FILE_DB_CHOICE.txt"
if [[ -f "$DB_CHOICE_DIR" ]]; then
    IFS= read -r TAXA_DB < "$DB_CHOICE_DIR"
else
    echo "Error! Database choice file not found: $DB_CHOICE_DIR" >&2
    exit 1111
fi










#########################################################
### STEP 9: Choosing sampling depth (manually). 
#########################################################
log "STEP 9: Choosing sampling depth (manually). "

#Ask the user to introduce a valid SAMPLING_DEPTH (positive integer!!).
echo "Please revise rarefaction_depth_candidates.tsv and the rarefaction figures to choose the sampling depth!"
echo "Bear in mind it must be a positive interger (for example: 7000):"
read -r SAMPLING_DEPTH

#Check if SAMPLING_DEPTH is a positive integer. 
if ! [[ "${SAMPLING_DEPTH}" =~ ^[0-9]+$ ]]; then
  echo "SAMPLING_DEPTH must be a positive integer."
  exit 1111
fi

#Check if SAMPLING_DEPTH is smaller than MAX_DEPTH.
if [ "${SAMPLING_DEPTH}" -gt "${MAX_DEPTH}" ]; then
  log "FAIL - SAMPLING_DEPTH (${SAMPLING_DEPTH}) cannot exceed MAX_DEPTH (${MAX_DEPTH})."
  exit 1111
fi

log "The chosen sampling depth was: ${SAMPLING_DEPTH}."
log "FINISHED STEP 9: Choosing sampling depth (manually)."

check_file "${QZA_DIR}/ASV_table.qza" "ASV feature table (from step 2)"
check_file "${QZA_DIR}/Taxonomy.qza" "Taxonomy assignments (from step 2)"




#########################################################
### STEP 9a: Filter samples below rarefaction depth
#########################################################
log "STEP 9a: Filtering samples below selected rarefaction depth."

#This step is added from a concern from Dicker´s study which had samples
# with very low amount of reads. Like around 300-7000 reads which if kept in the 
# raw analysis would skewer data with a bias.

FILTERED_METADATA="${FINAL}/metadata_filtered.tsv"
FILTERED_TABLE="${QZA_DIR}/ASV_table_filtered.qza"
FILTERED_EXPORT_DIR="$(mktemp -d)"
EXCLUDED_SAMPLES="${FINAL}/Samples_excluded_below_rarefaction_depth.tsv"


#--------------------------------------------------------
# 1. Filter ASV table based on minimum frequency
#--------------------------------------------------------
qiime feature-table filter-samples \
  --i-table "${QZA_DIR}/ASV_table.qza" \
  --p-min-frequency "${SAMPLING_DEPTH}" \
  --o-filtered-table "${FILTERED_TABLE}" \
  2>&1 | tee -a "${LOGFILE}"

check_file "${FILTERED_TABLE}" "Filtered ASV feature table"


#--------------------------------------------------------
# 2. Export filtered table to identify retained samples
#--------------------------------------------------------
qiime tools export \
  --input-path "${FILTERED_TABLE}" \
  --output-path "${FILTERED_EXPORT_DIR}" \
  2>&1 | tee -a "${LOGFILE}"

check_file "${FILTERED_EXPORT_DIR}/feature-table.biom" \
  "Filtered BIOM table"

biom convert \
  -i "${FILTERED_EXPORT_DIR}/feature-table.biom" \
  -o "${FILTERED_EXPORT_DIR}/filtered_table.tsv" \
  --to-tsv


#--------------------------------------------------------
# 3. Synchronize metadata with filtered ASV table
#--------------------------------------------------------
python - "${FILTERED_EXPORT_DIR}/filtered_table.tsv" \
  "${METADATA}" "${FILTERED_METADATA}" \
  "${EXCLUDED_SAMPLES}" <<'PY'

import csv
import sys

table_file, metadata_file, output_metadata, excluded_file = sys.argv[1:]


#Read sample IDs from filtered ASV table.
with open(table_file, newline="") as f:

    lines = [line for line in f if line.strip()]

    header = next(
        line for line in lines
        if line.startswith("#OTU ID")
    )

    retained_samples = set(
        next(csv.reader([header], delimiter="\t"))[1:]
    )


#Read metadata.
with open(metadata_file, newline="") as f:
    metadata_lines = f.readlines()


#Identify metadata header.
header_index = next(
    (
        i for i, line in enumerate(metadata_lines)
        if line.startswith("sample-id\t")
        or line.startswith("#SampleID\t")
    ),
    None
)

if header_index is None:
    sys.exit("ERROR: Metadata header could not be identified.")


header = metadata_lines[header_index]

metadata_ids = set()
kept_lines = []
excluded_lines = []


#Separate retained and excluded samples.
for line in metadata_lines[header_index + 1:]:

    if not line.strip():
        kept_lines.append(line)
        continue

    if line.startswith("#"):
        kept_lines.append(line)
        continue

    sample_id = line.rstrip("\r\n").split("\t")[0]

    metadata_ids.add(sample_id)

    if sample_id in retained_samples:
        kept_lines.append(line)


#Check that all retained samples have metadata.
missing_metadata = retained_samples - metadata_ids

if missing_metadata:
    sys.exit(
        "ERROR: Retained ASV samples missing from metadata: "
        + ", ".join(sorted(missing_metadata))
    )


#Identify genuinely excluded samples.
# Only samples present in both original metadata
# and absent from the filtered ASV table
excluded_lines = sorted(metadata_ids - retained_samples)


#Check that at least one sample remains.
if len(retained_samples) == 0:
    sys.exit(
        "ERROR: No samples remain after filtering. "
        "Reconsider the rarefaction depth."
    )


#Write filtered metadata, preserving original header
# and metadata directives.
with open(output_metadata, "w", newline="") as f:

    f.writelines(metadata_lines[:header_index + 1])
    f.writelines(kept_lines)


#Write excluded sample IDs.
with open(excluded_file, "w") as f:

    f.write("SampleID\n")

    for sample in excluded_lines:
        f.write(sample + "\n")


#Print filtering results
print("-----------------------------------")
print("SAMPLE FILTERING RESULTS")
print("-----------------------------------")
print("Retained samples:", len(retained_samples))
print("Excluded samples:", len(excluded_lines))
print("-----------------------------------")

PY


#--------------------------------------------------------
# 4. Check output files
#--------------------------------------------------------
check_file "${FILTERED_METADATA}" "Filtered metadata"
check_file "${EXCLUDED_SAMPLES}" "Excluded sample list"


#--------------------------------------------------------
# 5. Clean temporary directory
#--------------------------------------------------------
rm -rf "${FILTERED_EXPORT_DIR}"

log "FINISHED STEP 9a: Filtering samples below selected rarefaction depth."



#########################################################
### STEP 9b: Rarefy the feature table
#########################################################
log "STEP 9b: Rarefying feature table at sampling depth = ${SAMPLING_DEPTH}"

qiime feature-table rarefy \
  --i-table "${FILTERED_TABLE}" \
  --p-sampling-depth "${SAMPLING_DEPTH}" \
  --o-rarefied-table "${QZA_DIR}/ASV_table_rarefied.qza" \
  2>&1 | tee -a "${LOGFILE}"

check_file "${QZA_DIR}/ASV_table_rarefied.qza" "Rarefied ASV feature table"

qiime feature-table summarize \
  --i-table "${QZA_DIR}/ASV_table_rarefied.qza" \
  --m-metadata-file "${FILTERED_METADATA}" \
  --o-feature-frequencies "${QZA_DIR}/Feature_frequencies_rarefied.qza" \
  --o-sample-frequencies "${QZA_DIR}/Sample_frequencies_rarefied.qza" \
  --o-summary "${QZV_DIR}/ASV_table_rarefied.qzv" \
  2>&1 | tee -a "${LOGFILE}"

check_file "${QZV_DIR}/ASV_table_rarefied.qzv" "Rarefied feature table summary"

log "FINISHED STEP 9b: Rarefaction completed."
log "Rarefied ASV table: ${QZA_DIR}/ASV_table_rarefied.qza"
log "Rarefied table summary: ${QZV_DIR}/ASV_table_rarefied.qzv"
log "All retained samples should have exactly ${SAMPLING_DEPTH} reads."



#########################################################
### STEP 9c: Collapse rarefied table at every taxonomic level and export
#########################################################
log "STEP 9c: Collapse rarefied table at every taxonomic level and export."


TAXA_QZA_DIR="${QZA_DIR}/taxa_tables_rarefied"
TAXA_TSV_DIR="${FINAL}/taxa_tables_rarefied"

mkdir -p "${TAXA_QZA_DIR}" "${TAXA_TSV_DIR}"

check_file "${QZA_DIR}/ASV_table_rarefied.qza" "Rarefied ASV table"
check_file "${QZA_DIR}/Taxonomy.qza" "ASV taxonomy assignments"

#==============================================================
# Checking which database was used!!!!
#==============================================================
case "${TAXA_DB}" in
    SILVA)
        echo "The chosen database was SILVA. Using the SILVA taxonomic levels: domain, kingdom, phylum, class, order, family, genus."

        #SILVA taxonomic levels
        declare -A LEVEL_NAMES=(
            [1]="domain"
            [2]="kingdom"
            [3]="phylum"
            [4]="class"
            [5]="order"
            [6]="family"
            [7]="genus"
        )
        ;;
    GREENGENES)
        echo "The chosen database was GREENGENES. Using the GREENGENES taxonomic levels: domain, phylum, class, order, family, genus, species."

        #Configured Greengenes taxonomic levels
        declare -A LEVEL_NAMES=(
            [1]="domain"
            [2]="phylum"
            [3]="class"
            [4]="order"
            [5]="family"
            [6]="genus"
            [7]="species"
        )
        ;;
    *)
        echo "ERROR! Unknown or unsupported database: '${TAXA_DB}'" >&2
        exit 1111
        ;;
esac


log "Collapsing the rarefied table at every taxonomic level."
for level in 1 2 3 4 5 6 7; do
  rank_name="${LEVEL_NAMES[$level]}"
  log "  Level ${level} (${rank_name})..."

  collapsed_qza="${TAXA_QZA_DIR}/table-level${level}-${rank_name}-rarefied.qza"
  qiime taxa collapse \
    --i-table "${QZA_DIR}/ASV_table_rarefied.qza" \
    --i-taxonomy "${QZA_DIR}/Taxonomy.qza" \
    --p-level "${level}" \
    --o-collapsed-table "${collapsed_qza}" \
    2>&1 | tee -a "${LOGFILE}"

  check_file "${collapsed_qza}" "Rarefied collapsed table (level ${level}, ${rank_name})"

  export_dir="$(mktemp -d)" #Temporary folder
  qiime tools export \
    --input-path "${collapsed_qza}" \
    --output-path "${export_dir}" \
    2>&1 | tee -a "${LOGFILE}"

  #File name cannot be changed since Qiime2 here creates a folder with the file inside. 
  check_file "${export_dir}/feature-table.biom" "Exported rarefied BIOM (level ${level}, ${rank_name})"

  tsv_out="${TAXA_TSV_DIR}/table-level${level}-${rank_name}-rarefied.tsv"
  biom convert -i "${export_dir}/feature-table.biom" -o "${tsv_out}" --to-tsv \
    2>&1 | tee -a "${LOGFILE}"

  rm -rf "${export_dir}"

  check_file "${tsv_out}" "Rarefied TSV table (level ${level}, ${rank_name})"
done

log "FINISHED STEP 9c: All seven taxonomic levels successfully collapsed and exported."
log "Rarefied taxonomic QIIME2 artifacts: ${TAXA_QZA_DIR}"
log "Rarefied taxonomic TSV tables: ${TAXA_TSV_DIR}"



########################################################
## Summary
########################################################
log "==========================================================================================================="
log "Script 4_Rarefaction.sh finished running!"
log "                                                                                                           "
log "RAREFACTION AND TAXONOMIC COLLAPSING COMPLETE."
log "                                                                                                           "
log "Sampling depth selected: ${SAMPLING_DEPTH}"
log "                                                                                                           "
log "Sample filtering outputs:"
log "  - ${QZA_DIR}/ASV_table_filtered.qza"
log "  - ${FINAL}/metadata_filtered.tsv"
log "  - ${FINAL}/Samples_excluded_below_rarefaction_depth.tsv"
log "                                                                                                           "
log "Rarefied outputs:"
log "  - ${QZA_DIR}/ASV_table_rarefied.qza"
log "  - ${QZV_DIR}/ASV_table_rarefied.qzv"
log "                                                                                                           "
log "Taxonomic collapsing outputs:"
log "  - ${TAXA_QZA_DIR}/ (Rarefied QIIME2 tables, levels 1-7)"
log "  - ${TAXA_TSV_DIR}/ (Exported rarefied TSV tables)"
log "==========================================================================================================="
log "NEXT STEPS:"
log "  1. Proceed to Script 5 for final table organization and exportation!"
log "  2. Export filtered raw and rarefied ASV/genus tables."
log "==========================================================================================================="
