#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
FIXTURES="${SCRIPT_DIR}/quantitation"
TEMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TEMP_DIR}"' EXIT

run_reader() {
    python3 "${REPO_DIR}/src/SummarizeQuantitationReport.py" \
        --input "${FIXTURES}/$3" \
        --sample-csv "${FIXTURES}/$2" \
        --dataset-id example \
        --method "$1" \
        --output "${TEMP_DIR}/$4"
}

assert_metric() {
    awk -F '\t' -v sample="$2" -v fraction="$3" -v metric="$4" \
        -v value="$5" -v method="$6" '
        NR > 1 && $4 == sample && $6 == fraction && $7 == metric {
            found++
            if ($2 != "quantification" || $3 != method || $8 != "all" || $9 != value) {
                bad = 1
            }
        }
        END { if (bad || found != 1) exit 1 }
    ' "$1"
}

assert_no_fractional_proteins() {
    awk -F '\t' '
        NR > 1 && $7 ~ /^protein_group_quantity_log10/ && $6 != "" { bad = 1 }
        NR > 1 && $7 == "quantified_protein_group_count" && $6 != "" { bad = 1 }
        END { if (bad) exit 1 }
    ' "$1"
}

run_reader OpenSWATH unfractionated.csv openswath-unfractionated.tsv unfractionated.tsv
assert_metric "${TEMP_DIR}/unfractionated.tsv" s1 1 quantified_precursor_count 2 OpenSWATH
assert_metric "${TEMP_DIR}/unfractionated.tsv" s1 '' quantified_protein_group_count 1 OpenSWATH
assert_metric "${TEMP_DIR}/unfractionated.tsv" s1 '' protein_group_quantity_log10_count 1 OpenSWATH
assert_no_fractional_proteins "${TEMP_DIR}/unfractionated.tsv"

run_reader OpenSWATH fractionated.csv openswath-fractionated.tsv fractionated.tsv
assert_metric "${TEMP_DIR}/fractionated.tsv" s1 F1 quantified_precursor_count 1 OpenSWATH
assert_metric "${TEMP_DIR}/fractionated.tsv" s1 F2 quantified_precursor_count 2 OpenSWATH
assert_metric "${TEMP_DIR}/fractionated.tsv" s1 F1 precursor_quantity_log10_count 1 OpenSWATH
assert_metric "${TEMP_DIR}/fractionated.tsv" s1 F2 precursor_quantity_log10_count 2 OpenSWATH
assert_metric "${TEMP_DIR}/fractionated.tsv" s1 '' quantified_protein_group_count 2 OpenSWATH
assert_metric "${TEMP_DIR}/fractionated.tsv" s1 '' protein_group_quantity_log10_count 2 OpenSWATH
assert_no_fractional_proteins "${TEMP_DIR}/fractionated.tsv"

run_reader DIA-NN fractionated.csv diann-fractionated.tsv diann.tsv
assert_metric "${TEMP_DIR}/diann.tsv" s1 '' quantified_precursor_count 2 DIA-NN
assert_metric "${TEMP_DIR}/diann.tsv" s1 '' quantified_protein_group_count 1 DIA-NN
assert_no_fractional_proteins "${TEMP_DIR}/diann.tsv"

awk -F '\t' 'BEGIN { OFS = "\t" } NR == 3 { $2 = "F9" } { print }' \
    "${FIXTURES}/openswath-fractionated.tsv" > "${TEMP_DIR}/invalid-fraction.tsv"
if python3 "${REPO_DIR}/src/SummarizeQuantitationReport.py" \
    --input "${TEMP_DIR}/invalid-fraction.tsv" \
    --sample-csv "${FIXTURES}/fractionated.csv" \
    --dataset-id example \
    --method OpenSWATH \
    --output "${TEMP_DIR}/invalid.tsv" 2>/dev/null; then
    echo "Unknown OpenSWATH fraction was accepted" >&2
    exit 1
fi

echo "Quantitation report summaries passed"
