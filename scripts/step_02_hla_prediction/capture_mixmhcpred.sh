#!/usr/bin/env bash
# Biological logic | HLA-I prediction
# Run the native MixMHCpred command invoked by PRIME and preserve its requested output before
# PRIME removes intermediate files.
# Keep the original peptide and allele columns so binding ranks can be reconciled with the PRIME
# scores for the same pair.

set -euo pipefail

# =============================================================================
# Parameters: retain the native dependency output before PRIME removes its copy.
# =============================================================================
NATIVE_MIX="${HLA114_SOFTWARE:?Set HLA114_SOFTWARE}/MixMHCpred-3.0/MixMHCpred"
arguments=("$@")
native_output=''
while (($#)); do
    case "$1" in
        -o|--output) native_output="$2"; shift 2 ;;
        *) shift ;;
    esac
done
"$NATIVE_MIX" "${arguments[@]}"
if [[ -n "$native_output" ]]; then
    test -s "$native_output"
    cp -- "$native_output" "$MIXMHC_RAW_DIRECTORY/$(basename -- "$native_output")"
fi
