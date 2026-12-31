#!/usr/bin/env bash
# Download the public reference databases used by species-id-nf.
# The FRDR Mash sketch is 4.46 GB and is never vendored in this repository.
# The rMLST database is licence-restricted and is NEVER downloaded by this script.
set -euo pipefail

DEST="${1:-./databases}"
DOWNLOAD_MASH="${DOWNLOAD_MASH:-0}"

mkdir -p "${DEST}/mash" "${DEST}/16s"

echo "=== NCBI RefSeq 16S Targeted Loci ==="
if [[ ! -s "${DEST}/16s/bacteria.16SrRNA.fna" ]]; then
  curl -L --fail -o "${DEST}/16s/bacteria.16SrRNA.fna.gz" \
    "https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz"
  gzip -dc "${DEST}/16s/bacteria.16SrRNA.fna.gz" > "${DEST}/16s/bacteria.16SrRNA.fna"
fi
if command -v makeblastdb >/dev/null 2>&1; then
  makeblastdb -in "${DEST}/16s/bacteria.16SrRNA.fna" -dbtype nucl -parse_seqids \
    -out "${DEST}/16s/bacteria_16s_refseq"
else
  echo "makeblastdb not on PATH; the pipeline will build the BLAST index on first run."
fi

echo
echo "=== FRDR RefSeq Bacterial Mash Database v237 ==="
echo "Landing page: https://www.frdr-dfdr.ca/repo/dataset/0b33a364-0abe-4d2d-bdf2-4f2857b88ced"
echo "DOI:          https://doi.org/10.20383/103.01916"
echo "Files:        RefSeq_bacteria_v237.msh  and  assembly_report.txt"
echo
echo "Place both files in ${DEST}/mash/ or pass their paths with --mash_db and --assembly_report."
echo "If you already have a local copy, reuse it; do not download a second 4.46 GB sketch."

MASH_URL="https://g-772fa5.cd4fe.0ec8.data.globus.org/1/published/publication_1911/submitted_data/RefSeq_bacteria_v237.msh"
REPORT_URL="https://g-772fa5.cd4fe.0ec8.data.globus.org/1/published/publication_1911/submitted_data/assembly_report.txt"

if [[ "${DOWNLOAD_MASH}" == "1" ]]; then
  echo "DOWNLOAD_MASH=1 set; fetching the 4.46 GB sketch (this can take a long time)..."
  curl -L --fail -o "${DEST}/mash/RefSeq_bacteria_v237.msh" "${MASH_URL}"
  curl -L --fail -o "${DEST}/mash/assembly_report.txt" "${REPORT_URL}"
else
  echo "Skipping automatic Mash download. Re-run with DOWNLOAD_MASH=1 to fetch it."
fi

echo
echo "=== rMLST (optional, user-supplied only) ==="
echo "The rMLST database cannot be packaged or redistributed."
echo "Register at https://pubmlst.org/, accept the rMLST licence, download your own copy,"
echo "and pass --run_rmlst --rmlst_db /path/to/your/rmlst_db"
echo
echo "Setup finished. Suggested run:"
echo "  nextflow run . -profile docker --input samplesheet.csv \\"
echo "    --mash_db ${DEST}/mash/RefSeq_bacteria_v237.msh \\"
echo "    --assembly_report ${DEST}/mash/assembly_report.txt \\"
echo "    --rrna16s_fasta ${DEST}/16s/bacteria.16SrRNA.fna \\"
echo "    --outdir ./results"
