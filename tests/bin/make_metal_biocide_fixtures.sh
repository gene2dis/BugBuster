#!/bin/bash
#
# Generate the committed fixtures of --metal_biocide_contigs (roadmap Phase
# 36b, MR1 and MR3) under tests/data/metal_biocide/, from the public class 1
# integron of tests/data/integronfinder/ (GenBank OQ116833.1, renamed as
# assembly sampleI), whose 3' conserved segment holds qacEdelta1:
#
#   sampleI.faa.gz             Pyrodigal's proteins of it (-p meta; the same
#                              six genes as integronfinder/sampleI.gff.gz)
#   sampleI.amrfinderplus.tsv  AMRFinderPlus's combined-mode --plus table of it
#                              (the ARG cassettes as AMR rows, qacEdelta1 as a
#                              STRESS / BIOCIDE row)
#   panres_mini/               five genes of PanRes with their rows of
#                              PanGenes.tsv and PanProteins.tsv and their
#                              proteins: qacEdelta1 (PAN3617) and qacE (PAN4223,
#                              the second hit of the same gene), a mercury gene,
#                              a biocide + drug gene and a drug-only gene. No
#                              version.txt, so the count check of a full
#                              release does not apply
#
# Usage: make_metal_biocide_fixtures.sh <PanRes 3.0.0 directory> <AMRFinderPlus database directory>
# Neither is downloaded here. Requirements: docker, python3.
#
set -euo pipefail

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <PanRes directory> <AMRFinderPlus database directory>" >&2
    exit 1
fi
PANRES="$( cd "$1" && pwd )"
AMRDB="$( cd "$2" && pwd )"
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
OUT_DIR="${REPO_DIR}/tests/data/metal_biocide"
FASTA="${REPO_DIR}/tests/data/integronfinder/OQ116833.1.fa"
PYRODIGAL_IMG=$(grep -o "community.wave.seqera.io/library/pyrodigal_pigz:[0-9a-f]*" "${REPO_DIR}/modules/nf-core/pyrodigal/main.nf" | tail -1)
AMRFINDER_IMG=$(grep -o "community.wave.seqera.io/library/ncbi-amrfinderplus:[^']*" "${REPO_DIR}/modules/nf-core/amrfinderplus/run/main.nf" | tail -1)

WORK=$(mktemp -d)
trap 'rm -rf "${WORK}"' EXIT
mkdir -p "${OUT_DIR}/panres_mini"
cp "${FASTA}" "${WORK}/sampleI.fa"

docker run --rm -u "$(id -u):$(id -g)" -v "${WORK}:/w" -w /w "${PYRODIGAL_IMG}" \
    pyrodigal -p meta -i sampleI.fa -a sampleI.faa -o sampleI.gff -f gff > /dev/null
# the committed GFF must be the one these proteins belong to
if ! diff <(grep -v '^#' "${WORK}/sampleI.gff" | cut -f1,4,5,7) \
          <(gzip -cd "${REPO_DIR}/tests/data/integronfinder/sampleI.gff.gz" | grep -v '^#' | cut -f1,4,5,7) > /dev/null; then
    echo "ERROR: Pyrodigal's genes differ from tests/data/integronfinder/sampleI.gff.gz" >&2
    exit 1
fi
gzip -9 -n -c "${WORK}/sampleI.faa" > "${OUT_DIR}/sampleI.faa.gz"

# as NFCORE_AMRFINDERPLUS_RUN: combined mode, the args of config/modules.config
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "${WORK}:/w" -v "${AMRDB}:/amrfinderdb:ro" -w /w "${AMRFINDER_IMG}" \
    amrfinder -n sampleI.fa -p sampleI.faa -g sampleI.gff --plus --annotation_format prokka \
    --database /amrfinderdb --threads 2 > "${OUT_DIR}/sampleI.amrfinderplus.tsv" 2> "${WORK}/amrfinder.log"

python3 - "${PANRES}" "${OUT_DIR}/panres_mini" <<'PYEOF'
import csv, sys
src, out = sys.argv[1:3]
keep = ["PAN3617", "PAN4223"]          # qacEdelta1, qacE
with open(f"{src}/PanProteins.tsv", newline="") as fh:
    proteins = list(csv.DictReader(fh, delimiter="\t"))
    pcols = list(proteins[0])
with open(f"{src}/PanGenes.tsv", newline="") as fh:
    genes = list(csv.DictReader(fh, delimiter="\t"))
    gcols = list(genes[0])
by_gene = {g["PanGene"]: g for g in genes}
def first(test):
    # the first retained protein, in file order, whose gene passes the test
    for p in proteins:
        g = by_gene.get(p["translates_from_PanGene"])
        if g and g["is_discarded"] in ("0", "False", "false", "") and test(g) and p["PanProtein"] not in keep:
            return p["PanProtein"]
    raise SystemExit("ERROR: no PanRes protein for a fixture class")
types = lambda g: set(g["ResistanceType"].split("|"))
keep.append(first(lambda g: types(g) == {"MetalResistanceGene"} and "Mercury" in g["AntibioticResistancePhenotype"]))
keep.append(first(lambda g: types(g) == {"BiocideResistanceGene", "AntimicrobialResistanceGene"}))
keep.append(first(lambda g: types(g) == {"AntimicrobialResistanceGene"}))
rows = [p for p in proteins if p["PanProtein"] in keep]
assert len(rows) == 5, rows
pangenes = {p["translates_from_PanGene"] for p in rows}
with open(f"{out}/PanProteins.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, pcols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
with open(f"{out}/PanGenes.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, gcols, delimiter="\t", lineterminator="\n"); w.writeheader()
    w.writerows(g for g in genes if g["PanGene"] in pangenes)
name, seqs = None, {}
for line in open(f"{src}/panres_proteins.faa"):
    if line.startswith(">"):
        name = line[1:].split()[0]
        name = name if name in keep else None
        if name:
            seqs[name] = [line]
    elif name:
        seqs[name].append(line)
with open(f"{out}/panres_proteins.faa", "w") as fh:
    for p in rows:
        fh.writelines(seqs[p["PanProtein"]])
# its own release name: 3.0.0 is checked for its 748 proteins
with open(f"{out}/version.txt", "w") as fh:
    fh.write("# PanRes – version 3.0.0-mini\n")
print("panres_mini:", ", ".join(f"{p['PanProtein']} ({by_gene[p['translates_from_PanGene']]['display_name']})" for p in rows))
PYEOF
echo "Wrote ${OUT_DIR}"
