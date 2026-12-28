#!/usr/bin/env bash
#
# read_role.sh <fastq>
#
# Prints the read role of a FASTQ file from its name: R1, R2 or S (singleton /
# unpaired). A name that carries no role is an error (exit 1): the file would
# otherwise drop out of the co-assembly unnoticed. Co-assembly pools every
# sample's reads into one list, and MEGAHIT, BOWTIE2_SAMTOOLS and
# BWAMEM3_SAMTOOLS all sort them by name with this script.
#
# The extension is stripped and the name split on '_' and '.'. The LAST
# explicit role token wins (R1, R2, singleton(s), unpaired; any case); only a
# name without one falls back to its last bare 1 or 2. So a sample id can
# hold role-like parts, and chunk numbers do not override the role:
#   S_1.2_R2_clean -> R2   (a substring match on "_1." put it in R1)
#   unpaired_s2_R1_clean -> R1
#   S_L001_R1_001 -> R1    ("001" is not a role)
#   S1_R1_2 -> R1          (the trailing 2 is a chunk number)
#   S_1.2_1 -> R1          (no explicit token: last bare 1/2)
# A name with none of these may carry the role after a hyphen, at its end or
# before a chunk number of three or more digits:
#   S1-R2.fastq.gz, S1-R2_001.fastq.gz -> R2
# Nothing else is split on '-': in S-2_clean the 2 belongs to the id, and in
# A-R1-2 or A-R1_single the R1 may (a replicate), so those stay errors.
set -euo pipefail

name=$(basename "$1")
for ext in .gz .bz2 .fastq .fq; do
    name=${name%"$ext"}
done

IFS='_.' read -r -a tokens <<< "$name"
for (( i = ${#tokens[@]} - 1; i >= 0; i-- )); do
    case "${tokens[i],,}" in
        r1) echo R1; exit 0 ;;
        r2) echo R2; exit 0 ;;
        singleton|singletons|unpaired) echo S; exit 0 ;;
    esac
done
for (( i = ${#tokens[@]} - 1; i >= 0; i-- )); do
    case "${tokens[i]}" in
        1) echo R1; exit 0 ;;
        2) echo R2; exit 0 ;;
    esac
done
if [[ "${name,,}" =~ -(r1|r2|singletons?|unpaired)([-_.][0-9]{3,})*$ ]]; then
    case "${BASH_REMATCH[1]}" in
        r1) echo R1 ;;
        r2) echo R2 ;;
        *)  echo S ;;
    esac
    exit 0
fi
echo "ERROR: cannot tell the read role of $1 from its name. Co-assembly needs an R1, R2, singleton or unpaired token (or a trailing _1/_2) in each read file name, e.g. sample_R1.fastq.gz, sample_singleton.fastq.gz" >&2
exit 1
