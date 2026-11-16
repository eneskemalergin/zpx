#!/usr/bin/env bash
# Runs sage-space on one FASTA under one definition given as arguments, so a bench lane needs no
# configuration file of its own: writes Sage's `database` object to RUN.json, then builds.
#
#   space.sh SAGE-SPACE FASTA RUN count|tsv MISSED MIN MAX MIN_MASS MAX_MASS MAX_VARIABLE full|semi
#
# Trypsin not before P, C +57.0216 fixed, M +15.9949 variable, reversed decoys tagged rev_.
set -euo pipefail
[[ $# -eq 11 ]] || { sed -n '2,6p' "$0" >&2; exit 2; }
semi=false
[[ "${11}" != semi ]] || semi=true
# Sage reads max_variable_mods 0 as 1, so no variable modification is said by
# listing none.
variable='{"M":[15.9949]}' max="${10}"
if ((max == 0)); then variable='{}' max=1; fi
printf '{"enzyme":{"missed_cleavages":%s,"min_len":%s,"max_len":%s,"cleave_at":"KR","restrict":"P","c_terminal":true,"semi_enzymatic":%s},"peptide_min_mass":%s,"peptide_max_mass":%s,"static_mods":{"C":57.0216},"variable_mods":%s,"max_variable_mods":%s,"generate_decoys":true,"decoy_tag":"rev_","fasta":"%s"}\n' \
    "$5" "$6" "$7" "$semi" "$8" "$9" "$variable" "$max" "$(realpath -- "$2")" >"$3.json"
exec "$1" "$3.json" "$4"
