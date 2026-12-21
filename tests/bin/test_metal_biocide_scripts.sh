#!/bin/bash
#
# Tests for the scripts of --metal_biocide_contigs (roadmap Phase 36b, MR1 and
# MR3), --metal_biocide_reads (Phase 36c, MR2) and --metal_biocide_mags (Phase
# 36d, MR4), run in the report image
# their modules pin:
#   bin/panres_metal_biocide.py       the metal / biocide subset of PanRes
#   bin/metal_biocide_genes.py        best PanRes hit + AMRFinderPlus stress rows per gene
#   bin/metal_biocide_contig_report.py  the genes with bin, plasmid / virus, integron, IS and ARG context
#   bin/metal_biocide_mag_report.py   the genes of the refined bins, from that table (Phase 36d, MR4)
#   bin/isescan_contig_subset.py      the metal / biocide contigs in ISEScan's set (and arg_contig_subset.py unchanged)
#   bin/metal_biocide_read_report.py  the read-level genes and cells tables of a run
# Fixtures are written here (synthetic), except the integron positive control
# of tests/data/integronfinder (a public class 1 integron and IntegronFinder's
# real output on it).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
IMG=$(grep -o "'community.wave.seqera.io/library/python_pandas[^']*'" "${REPO_DIR}/modules/local/metal_biocide_genes/main.nf" | tr -d "'" | head -1)
if [ -z "${IMG}" ]; then
    echo "ERROR: no report image found in modules/local/metal_biocide_genes/main.nf" >&2
    exit 1
fi

WORK=$(mktemp -d)
cleanup() { rm -rf "${WORK}"; }
trap cleanup EXIT

PASS=0
FAIL=0
ok() { echo "✓ $1"; PASS=$((PASS + 1)); }
ko() { echo "✗ $1"; FAIL=$((FAIL + 1)); }

run() {
    # run <workdir> <script> [args...]: the script in the report image, from <workdir>
    local dir="$1" script="$2"; shift 2
    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "${REPO_DIR}/bin:/pipeline_bin:ro" \
        -v "${dir}:/work" -w /work "${IMG}" python3 "/pipeline_bin/${script}" "$@"
}
passes() {  # passes <desc> <workdir> <script> [args...]
    local desc="$1" dir="$2"; shift 2
    if run "${dir}" "$@" > "${dir}/run.log" 2>&1; then ok "${desc}"; else ko "${desc}: $(tail -3 "${dir}/run.log")"; fi
}
fails() {  # fails <desc> <message> <workdir> <script> [args...]: nonzero exit with <message>, no traceback
    local desc="$1" msg="$2" dir="$3"; shift 3
    if run "${dir}" "$@" > "${dir}/run.log" 2>&1; then
        ko "${desc}: expected a failure"
    elif ! grep -qF -- "${msg}" "${dir}/run.log"; then
        ko "${desc}: failed without '${msg}': $(tail -2 "${dir}/run.log")"
    elif grep -q 'Traceback (most recent call last)' "${dir}/run.log"; then
        ko "${desc}: a traceback, not its own error"
    else
        ok "${desc}"
    fi
}
check() {  # check <desc> <python expression over t(path) -> list of dict rows>
    local desc="$1" expr="$2"
    if python3 - "$expr" <<'PY'
import csv, sys
def t(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
def header(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n").split("\t")
sys.exit(0 if eval(sys.argv[1]) else 1)
PY
    then ok "${desc}"; else ko "${desc}"; fi
}

echo "=== metal / biocide script test suite ==="

#
# panres_metal_biocide.py
#
echo "--- panres_metal_biocide.py ---"
P="${WORK}/panres"; mkdir -p "${P}/db" "${P}/nometal" "${P}/v3"
GH=$'PanGene\tdisplay_name\thas_length\tmember_of_PanGeneCluster\tis_from_database\tsame_as_OriginalGene\tis_discarded\tdiscard_reason\tAntibioticResistanceMechanism\tAntibioticResistanceClass\tAntibioticResistancePhenotype\tResistanceType'
PH=$'PanProtein\ttranslates_from_PanGene\tis_ecoli_homolog\thas_length\tmember_of_PanProteinCluster'
{
    printf '%s\n' "${GH}"
    printf 'pan_1\tmerA\t9\tcl1\tMegaRes|MetalRes\tx\t0\t\t\t\tMercury\tMetalResistanceGene\n'
    printf 'pan_2\tqacB\t9\tcl2\tCARD|MegaRes\tx\t0\t\t\tQuaternary_Ammonium_Compounds_(Qacs)|Quinolone\tNorfloxacin\tBiocideResistanceGene|AntimicrobialResistanceGene\n'
    printf 'pan_3\tsodB\t9\tcl3\tMegaRes\tx\t0\t\t\tPeroxide\tSelenium\tMetalResistanceGene|BiocideResistanceGene\n'
    printf 'pan_4\tcopA\t9\tcl4\tMetalRes\tx\t1\tnot complete\t\t\tCopper\tMetalResistanceGene\n'
    printf 'pan_5\tblaTEM\t9\tcl5\tResFinder\tx\t0\t\t\tBeta_Lactam\tAmpicillin\tAntimicrobialResistanceGene\n'
    printf 'pan_6\tgolS\t9\tcl6\tCARD\tx\t0\t\t\tAminoglycoside\tGold|Gentamicin\tMetalResistanceGene|AntimicrobialResistanceGene\n'
} > "${P}/db/PanGenes.tsv"
{
    printf '%s\n' "${PH}"
    for i in 1 2 3 4 5 6; do printf 'PAN%s\tpan_%s\t%s\t3\tPANCL%s\n' "$i" "$i" "$([ "$i" = 3 ] && echo 1 || echo 0)" "$i"; done
} > "${P}/db/PanProteins.tsv"
for i in 1 2 3 4 5 6; do printf '>PAN%s some description\nMKV\nLL*\n' "$i"; done > "${P}/db/panres_proteins.faa"
passes "panres subset: a directory without version.txt is accepted" "${P}" panres_metal_biocide.py db out
check "panres subset: retained metal / biocide proteins only (no discarded, no drug-only gene)" \
    "[r['id'] for r in t('${P}/out_labels.tsv')] == ['PAN1', 'PAN2', 'PAN3', 'PAN6']"
check "panres subset: class, with +drug as its own column" \
    "[(r['class'], r['also_drug']) for r in t('${P}/out_labels.tsv')] == [('metal', '0'), ('biocide', '1'), ('metal+biocide', '0'), ('metal', '1')]"
check "panres subset: compound = metals' element names, biocides' classes as PanRes writes them" \
    "[r['compound'] for r in t('${P}/out_labels.tsv')] == ['Mercury', 'Quaternary_Ammonium_Compounds_(Qacs);Quinolone', 'Selenium;Peroxide', 'Gold']"
check "panres subset: gene, source, E. coli homolog flag and length" \
    "[(r['gene'], r['source'], r['ecoli_homolog'], r['length_aa']) for r in t('${P}/out_labels.tsv')][2] == ('sodB', 'MegaRes', '1', '5')"
[ "$(tr '\n' ' ' < "${P}/out.faa")" = ">PAN1 MKVLL >PAN2 MKVLL >PAN3 MKVLL >PAN6 MKVLL " ] \
    && ok "panres subset: FASTA of the same proteins, one line each, no stop symbol" || ko "panres subset FASTA: $(tr '\n' ' ' < "${P}/out.faa")"
cp "${P}"/db/* "${P}/v3/" && printf '# PanRes – version 3.0.0\n' > "${P}/v3/version.txt"
fails "panres subset: release 3.0.0 with another number of proteins fails" "PanRes 3.0.0: 4 metal / biocide proteins, expected 748" "${P}" panres_metal_biocide.py v3 out
cp "${P}/db/PanProteins.tsv" "${P}/nometal/" && cp "${P}/db/panres_proteins.faa" "${P}/nometal/"
{ printf '%s\n' "${GH}"; sed -n 6p "${P}/db/PanGenes.tsv"; } > "${P}/nometal/PanGenes.tsv"
fails "panres subset: no metal or biocide gene fails" "ERROR: no metal or biocide resistance protein" "${P}" panres_metal_biocide.py nometal out
rm "${P}/nometal/PanProteins.tsv"
fails "panres subset: a missing table fails and names it" "ERROR: PanProteins.tsv not found" "${P}" panres_metal_biocide.py nometal out
cut -f1-6 "${P}/db/PanGenes.tsv" > "${P}/nometal/PanGenes.tsv" && cp "${P}/db/PanProteins.tsv" "${P}/nometal/"
fails "panres subset: a table without PanRes's columns fails" "ERROR: PanGenes.tsv: not a PanRes table (lacks is_discarded" "${P}" panres_metal_biocide.py nometal out

#
# metal_biocide_genes.py
#
echo "--- metal_biocide_genes.py ---"
G="${WORK}/genes"; mkdir -p "${G}"
LABELS=$'id\tgene\tclass\talso_drug\tcompound\tpangene\tsource\tecoli_homolog\tlength_aa'
{
    printf '%s\n' "${LABELS}"
    printf 'PAN1\tmerA\tmetal\t0\tMercury\tpan_1\tMegaRes|MetalRes\t0\t100\n'
    printf 'PAN2\tqacB\tbiocide\t1\tQuaternary_Ammonium_Compounds_(Qacs);Quinolone\tpan_2\tCARD\t0\t100\n'
    printf 'PAN3\tsodB\tmetal+biocide\t0\tSelenium;Peroxide\tpan_3\tMegaRes\t1\t100\n'
} > "${G}/labels.tsv"
DH=$'qseqid\tsseqid\tpident\tlength\tqlen\tslen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore'
{
    printf '%s\n' "${DH}"
    # c1_1: two hits; the one with the higher bit score (PAN1, 92 %) is the gene's, not the more identical PAN3
    printf 'c1_1\tPAN3\t99.0\t50\t100\t100\t1\t50\t1\t50\t1e-20\t80\n'
    printf 'c1_1\tPAN1\t92.0\t95\t100\t100\t1\t95\t3\t97\t1e-50\t180\n'
    # c1_2: passes; also an AMRFinderPlus stress gene (found_by both)
    printf 'c1_2\tPAN2\t95.5\t85\t100\t100\t1\t85\t1\t85\t1e-40\t150\n'
    # c2_1: 60 % identity at 90 % coverage: below the cutoff, in the 50-70 band (metal and biocide)
    printf 'c2_1\tPAN3\t60.0\t90\t100\t100\t1\t90\t1\t90\t1e-20\t90\n'
    # c2_2: 95 % identity over half the PanRes protein: no gene and in no band
    printf 'c2_2\tPAN1\t95.0\t50\t60\t100\t1\t50\t1\t50\t1e-20\t95\n'
    # c2_3: 75 % identity at 80 % coverage: the 70-90 band
    printf 'c2_3\tPAN1\t75.0\t80\t100\t100\t1\t80\t11\t90\t1e-20\t99\n'
} > "${G}/sampleM.panres.blastp.tsv"
AH=$'Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description'
{
    printf '%s\n' "${AH}"
    printf 'c1_2\tc1\t400\t700\t+\tqacEdelta1\tquaternary ammonium compound efflux SMR transporter QacE delta 1\tplus\tSTRESS\tBIOCIDE\tQUATERNARY AMMONIUM\tQUATERNARY AMMONIUM\tEXACTP\t115\t115\t100.00\t100.00\t115\tWP_1\tx\tNA\tNA\n'
    # called from the nucleotide sequence (Protein id NA): placed on the gene it overlaps, c3_1
    printf 'NA\tc3\t110\t390\t+\tsilE\tsilver-binding protein SilE\tplus\tSTRESS\tMETAL\tCOPPER/SILVER\tCOPPER/SILVER\tBLASTX\t93\t143\t65.00\t97.00\t93\tWP_2\tx\tNA\tNA\n'
    # on no predicted gene: kept with an empty gene id and its own coordinates
    printf 'NA\tc3\t2000\t2300\t-\tarsD\tarsenite efflux transporter metallochaperone ArsD\tplus\tSTRESS\tMETAL\tARSENIC\tARSENITE\tINTERNAL_STOP\t78\t120\t65.00\t92.31\t78\tWP_3\tx\tNA\tNA\n'
    # not metal / biocide rows: heat, acid, virulence, an ARG
    printf 'c3_2\tc3\t500\t800\t+\thsp20\tsmall heat shock protein\tplus\tSTRESS\tHEAT\tNA\tNA\tBLASTP\t100\t100\t100.00\t99.00\t100\tWP_4\tx\tNA\tNA\n'
    printf 'c3_3\tc3\t900\t1200\t+\tasr\tacid resistance protein\tplus\tSTRESS\tACID\tNA\tNA\tHMM\t100\t100\t100.00\t67.00\t100\tWP_5\tx\tNA\tNA\n'
    printf 'c1_3\tc1\t800\t1100\t+\tblaTEM-1\tclass A beta-lactamase TEM-1\tcore\tAMR\tAMR\tBETA-LACTAM\tBETA-LACTAM\tALLELEP\t286\t286\t100.00\t100.00\t286\tWP_6\tx\tNA\tNA\n'
} > "${G}/sampleM.amrfinderplus.tsv"
gff() {  # gff <file> <contig:n:start:stop>...
    local out="$1"; shift
    { echo "##gff-version 3"; local g c n a b
      for g in "$@"; do IFS=: read -r c n a b <<< "$g"; printf '%s\tpyrodigal\tCDS\t%s\t%s\t.\t+\t0\tID=%s_%s;partial=00\n' "$c" "$a" "$b" "$c" "$n"; done
    } | gzip -c > "${out}"
}
gff "${G}/sampleM.gff.gz" c1:1:10:310 c1:2:400:700 c1:3:800:1100 c2:1:1:300 c2:2:400:580 c2:3:600:900 c3:1:100:400 c3:2:500:800 c3:3:900:1200
passes "genes: PanRes hits and AMRFinderPlus stress rows joined" "${G}" metal_biocide_genes.py sampleM sampleM.panres.blastp.tsv labels.tsv
GT="${G}/sampleM.metal_biocide_genes.tsv"
check "genes: one row per gene, in contig order; heat, acid and AMR rows left out" \
    "[(r['gene_id'], r['gene'], r['found_by']) for r in t('${GT}')] == [('c1_1', 'merA', 'panres'), ('c1_2', 'qacEdelta1', 'both'), ('c3_1', 'silE', 'amrfinderplus'), ('', 'arsD', 'amrfinderplus')]"
check "genes: the best hit is the one with the highest bit score" \
    "t('${GT}')[0]['panres_id'] == 'PAN1' and t('${GT}')[0]['panres_identity'] == '92.0' and t('${GT}')[0]['panres_coverage'] == '95.0'"
check "genes: class and compound of each source; AMRFinderPlus's class in PanRes's spelling is not repeated" \
    "[(r['class'], r['compound'], r['also_drug']) for r in t('${GT}')] == [('metal', 'Mercury', '0'), ('biocide', 'Quaternary_Ammonium_Compounds_(Qacs);Quinolone', '1'), ('metal', 'Copper;Silver', ''), ('metal', 'Arsenic', '')]"
check "genes: identity is PanRes's when it found the gene, else AMRFinderPlus's (one decimal); both kept in their columns" \
    "[(r['identity'], r['amrfinderplus_identity']) for r in t('${GT}')] == [('92.0', ''), ('95.5', '100.00'), ('97.0', '97.00'), ('92.3', '92.31')]"
check "genes: coordinates from the Pyrodigal gene, or the call's own without a gene; subtype and subclass kept" \
    "[(r['contig_name'], r['start'], r['stop'], r['amrfinderplus_subtype'], r['amrfinderplus_subclass']) for r in t('${GT}')][2:] == [('c3', '100', '400', 'METAL', 'COPPER/SILVER'), ('c3', '2000', '2300', 'METAL', 'ARSENITE')]"
check "genes: identity bands of the best hits at the coverage cutoff, per class" \
    "[(r['class'], r['identity_band'], r['genes']) for r in t('${G}/sampleM.metal_biocide_identity_bands.tsv')] == [('metal', '50-70', '1'), ('metal', '70-90', '1'), ('metal', '>=90', '1'), ('biocide', '50-70', '1'), ('biocide', '70-90', '0'), ('biocide', '>=90', '1')]"
# the bands are fixed and count every hit at the coverage cutoff whatever the identity cutoff, which the table now
# states (roadmap Phase 38a, RW3; review W6-01): at 70 the 75 % gene c2_3 is reported and still in band 70-90, at 95
# the 92 % gene c1_1 is not reported and still in band >=90
for cut in 70 90 95; do
    mkdir -p "${G}/cut${cut}" && cp "${G}"/{labels.tsv,sampleM.panres.blastp.tsv,sampleM.amrfinderplus.tsv,sampleM.gff.gz} "${G}/cut${cut}/"
    passes "genes: identity cutoff ${cut}" "${G}/cut${cut}" metal_biocide_genes.py sampleM sampleM.panres.blastp.tsv labels.tsv --min-identity "${cut}"
    check "genes: at cutoff ${cut} the same six band counts, with the cutoffs as columns" \
        "[(r['class'], r['identity_band'], r['genes'], r['min_coverage'], r['min_identity']) for r in t('${G}/cut${cut}/sampleM.metal_biocide_identity_bands.tsv')] == [(c, b, n, '80', '${cut}') for c, b, n in [('metal', '50-70', '1'), ('metal', '70-90', '1'), ('metal', '>=90', '1'), ('biocide', '50-70', '1'), ('biocide', '70-90', '0'), ('biocide', '>=90', '1')]]"
done
check "genes: the reported genes follow the identity cutoff, the bands do not" \
    "'c2_3' in [r['gene_id'] for r in t('${G}/cut70/sampleM.metal_biocide_genes.tsv')] and 'c2_3' not in [r['gene_id'] for r in t('${G}/cut90/sampleM.metal_biocide_genes.tsv')] and 'c1_1' in [r['gene_id'] for r in t('${G}/cut90/sampleM.metal_biocide_genes.tsv')] and 'c1_1' not in [r['gene_id'] for r in t('${G}/cut95/sampleM.metal_biocide_genes.tsv')]"
passes "genes: lower cutoffs" "${G}" metal_biocide_genes.py sampleM sampleM.panres.blastp.tsv labels.tsv --min-identity 60 --min-coverage 50
check "genes: lower cutoffs keep the genes below the defaults" \
    "[r['gene_id'] for r in t('${GT}')] == ['c1_1', 'c1_2', 'c2_1', 'c2_2', 'c2_3', 'c3_1', '']"
check "genes: a metal+biocide PanRes protein gives one row in both classes" \
    "[r['class'] for r in t('${GT}') if r['gene_id'] == 'c2_1'] == ['metal+biocide']"
fails "genes: a cutoff outside 0-100 fails" "ERROR: --min-identity must be between 0 and 100" "${G}" metal_biocide_genes.py sampleM sampleM.panres.blastp.tsv labels.tsv --min-identity 120
# one gene with a METAL and a BIOCIDE row (a fusion protein) keeps both, and an HMM-only call's NA identity is blank
# (roadmap Phase 38a, RW5; review W6-04, W6-05)
F="${WORK}/fusion"; mkdir -p "${F}"
cp "${G}/labels.tsv" "${F}/" && printf '%s\n' "${DH}" > "${F}/sampleF.panres.blastp.tsv"
{
    printf '%s\n' "${AH}"
    printf 'f1_1\tf1\t10\t900\t+\tqacE\tquaternary ammonium efflux\tplus\tSTRESS\tBIOCIDE\tQUATERNARY AMMONIUM\tQUATERNARY AMMONIUM\tBLASTP\t300\t300\t90.00\t95.00\t300\tWP_7\tx\tNA\tNA\n'
    printf 'f1_1\tf1\t10\t900\t+\tmerT\tmercuric transport protein\tplus\tSTRESS\tMETAL\tMERCURY\tMERCURY\tEXACTP\t300\t300\t100.00\t100.00\t300\tWP_8\tx\tNA\tNA\n'
    printf 'f1_2\tf1\t1000\t1300\t+\tarsR\tarsenical resistance regulator\tplus\tSTRESS\tMETAL\tARSENIC\tARSENIC\tHMM\t100\tNA\tNA\tNA\t100\tNA\tNA\tPF01022\tx\n'
    # f1_3: the BIOCIDE row ranks first (EXACTP), so it comes first in every joined column, compound included
    printf 'f1_3\tf1\t1400\t1700\t+\tmerA\tmercury(II) reductase\tplus\tSTRESS\tMETAL\tMERCURY\tMERCURY\tBLASTP\t100\t100\t80.00\t90.00\t100\tWP_9\tx\tNA\tNA\n'
    printf 'f1_3\tf1\t1400\t1700\t+\tqacF\tquaternary ammonium efflux\tplus\tSTRESS\tBIOCIDE\tQUATERNARY AMMONIUM\tQUATERNARY AMMONIUM\tEXACTP\t100\t100\t100.00\t100.00\t100\tWP_10\tx\tNA\tNA\n'
} > "${F}/sampleF.amrfinderplus.tsv"
gff "${F}/sampleF.gff.gz" f1:1:10:900 f1:2:1000:1300 f1:3:1400:1700
passes "genes: a gene with a METAL and a BIOCIDE row" "${F}" metal_biocide_genes.py sampleF sampleF.panres.blastp.tsv labels.tsv
FT="${F}/sampleF.metal_biocide_genes.tsv"
check "genes: both rows of one gene kept: metal+biocide, both compounds, the better-ranked row first" \
    "[(r['gene_id'], r['gene'], r['class'], r['compound'], r['amrfinderplus_subtype'], r['identity']) for r in t('${FT}')][0] == ('f1_1', 'merT;qacE', 'metal+biocide', 'Mercury;Quaternary_Ammonium_Compounds_(Qacs)', 'METAL;BIOCIDE', '100.0')"
check "genes: the better-ranked BIOCIDE row first in the joined columns and the compounds" \
    "[(r['gene'], r['amrfinderplus_class'], r['compound'], r['identity']) for r in t('${FT}')][2] == ('qacF;merA', 'QUATERNARY AMMONIUM;MERCURY', 'Quaternary_Ammonium_Compounds_(Qacs);Mercury', '100.0')"
check "genes: an identity AMRFinderPlus gives as NA is blank" \
    "[(r['gene_id'], r['identity'], r['amrfinderplus_identity']) for r in t('${FT}')][1] == ('f1_2', '', 'NA')"
E="${WORK}/empty"; mkdir -p "${E}"
cp "${G}/labels.tsv" "${E}/" && printf '%s\n' "${DH}" > "${E}/sampleE.panres.blastp.tsv" && : > "${E}/sampleE.amrfinderplus.tsv"
passes "genes: no hit and an empty AMRFinderPlus table (no GFF needed)" "${E}" metal_biocide_genes.py sampleE sampleE.panres.blastp.tsv labels.tsv
check "genes: header-only table, and six band rows of zero" \
    "t('${E}/sampleE.metal_biocide_genes.tsv') == [] and header('${E}/sampleE.metal_biocide_genes.tsv')[:3] == ['Sample', 'contig_name', 'gene_id'] and [r['genes'] for r in t('${E}/sampleE.metal_biocide_identity_bands.tsv')] == ['0'] * 6"
rm "${E}/sampleE.amrfinderplus.tsv"
fails "genes: no AMRFinderPlus table fails" "ERROR: no AMRFinderPlus table for sampleE" "${E}" metal_biocide_genes.py sampleE sampleE.panres.blastp.tsv labels.tsv
cp "${G}/sampleM.panres.blastp.tsv" "${E}/sampleE.panres.blastp.tsv" && : > "${E}/sampleE.amrfinderplus.tsv"
fails "genes: PanRes hits without a Pyrodigal GFF fail" "but no Pyrodigal GFF (sampleE.gff.gz)" "${E}" metal_biocide_genes.py sampleE sampleE.panres.blastp.tsv labels.tsv
printf 'a\tb\n1\t2\n' > "${E}/bad.tsv"
fails "genes: a table that is not DIAMOND's fails" "is not the PanRes DIAMOND table (lacks qseqid" "${E}" metal_biocide_genes.py sampleE bad.tsv labels.tsv
fails "genes: a table that is not the label table fails" "is not a PanRes metal / biocide label table" "${E}" metal_biocide_genes.py sampleE sampleE.panres.blastp.tsv bad.tsv

#
# metal_biocide_contig_report.py
#
echo "--- metal_biocide_contig_report.py ---"
run "${G}" metal_biocide_genes.py sampleM sampleM.panres.blastp.tsv labels.tsv > /dev/null 2>&1
R="${WORK}/report"; mkdir -p "${R}/alone" "${R}/all"
cp "${G}"/sampleM.metal_biocide_*.tsv "${G}/sampleM.amrfinderplus.tsv" "${G}/sampleM.gff.gz" "${R}/alone/"
passes "report: the genes with AMRFinderPlus alone (no other tool ran)" "${R}/alone" metal_biocide_contig_report.py
RT="${R}/alone/Contig_metal_biocide_genes.tsv"
check "report: no bin, geNomad, integron or IS column without those tools" \
    "not [c for c in header('${RT}') if c in ('bin', 'mobile_class', 'integron_id', 'is_distance_bp')] and header('${RT}')[-5:] == ['is_arg', 'arg_called_by', 'contig_other_arg_genes', 'contig_other_args', 'arg_tools']"
check "report: the ARG gene of the contig (AMRFinderPlus's AMR row) is another gene of c1's two genes" \
    "[(r['gene_id'], r['is_arg'], r['contig_other_arg_genes'], r['contig_other_args'], r['arg_tools']) for r in t('${RT}')][:2] == [('c1_1', '0', '1', 'blaTEM-1', 'amrfinderplus'), ('c1_2', '0', '1', 'blaTEM-1', 'amrfinderplus')]"
check "report: identity bands of every assembly in one table" \
    "len(t('${R}/alone/Contig_metal_biocide_identity_bands.tsv')) == 6"
check "report: the bands table carries the run's cutoffs" \
    "header('${R}/alone/Contig_metal_biocide_identity_bands.tsv') == ['Sample', 'class', 'identity_band', 'genes', 'min_coverage', 'min_identity'] and {r['min_identity'] for r in t('${R}/alone/Contig_metal_biocide_identity_bands.tsv')} == {'90'}"
mkdir -p "${R}/old" && cp "${R}"/alone/sampleM.{metal_biocide_genes.tsv,amrfinderplus.tsv,gff.gz} "${R}/old/"
cut -f1-5 "${R}/alone/sampleM.metal_biocide_identity_bands.tsv" > "${R}/old/sampleM.metal_biocide_identity_bands.tsv"
passes "report: a bands table made before the identity column" "${R}/old" metal_biocide_contig_report.py
check "report: without the column in its input, the bands table has none" \
    "header('${R}/old/Contig_metal_biocide_identity_bands.tsv') == ['Sample', 'class', 'identity_band', 'genes', 'min_coverage']"

# every tool: a second assembly, sampleI, is the public class 1 integron of tests/data/integronfinder, with the
# gene of its 3' conserved segment (OQ116833.1_5, 3779-4126, inside integron_01) as a biocide gene
A="${R}/all"
cp "${R}/alone"/sampleM.* "${A}/"
cp "${REPO_DIR}/tests/data/integronfinder/sampleI_filtered_contigs.integrons" "${REPO_DIR}/tests/data/integronfinder/sampleI.gff.gz" "${A}/"
{
    head -1 "${GT}"
    awk -F'\t' -v OFS='\t' 'NR == 3 { $1 = "sampleI"; $2 = "OQ116833.1"; $3 = "OQ116833.1_5"; $4 = 3779; $5 = 4126; print }' "${GT}"
    awk -F'\t' -v OFS='\t' 'NR == 2 { $1 = "sampleI"; $2 = "OQ116833.1"; $3 = "OQ116833.1_6"; $4 = 4120; $5 = 4959; print }' "${GT}"
} > "${A}/sampleI.metal_biocide_genes.tsv"
: > "${A}/sampleI.amrfinderplus.tsv"
: > "${A}/sampleM_filtered_contigs.integrons"
printf 'contig\tbin\nc1\tsampleM_binette_bin1\nc9\tsampleM_binette_bin2\n' > "${A}/sampleM_contig_bins.tsv"
printf 'seq_name\tchromosome_score\tplasmid_score\tvirus_score\nc1\t0.1\t0.8\t0.1\nc3\t0.9\t0.05\t0.05\n' > "${A}/sampleM_filtered_contigs_aggregated_classification.tsv"
printf 'seq_name\tlength\ttopology\tn_genes\tgenetic_code\tplasmid_score\tfdr\tn_hallmarks\tmarker_enrichment\tconjugation_genes\tamr_genes\nc1\t5000\tNo terminal repeats\t3\t11\t0.8\tNA\t1\t1.0\ttraG\tNA\n' > "${A}/sampleM_filtered_contigs_plasmid_summary.tsv"
printf 'seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\tmarker_enrichment\ttaxonomy\nc3|provirus_50_450\t401\tProvirus\t50-450\t1\t11\t0.9\tNA\t1\t1.0\tViruses;Caudoviricetes\n' > "${A}/sampleM_filtered_contigs_virus_summary.tsv"
printf 'seqID\tfamily\tcluster\tisBegin\tisEnd\tisLen\tncopy4is\tstart1\tend1\tstart2\tend2\tscore\tirId\tirLen\tnGaps\torfBegin\torfEnd\tstrand\torfLen\tE-value\tE-value4copy\ttype\tov\ttir\nc1\tIS26\tIS6_1\t1500\t2320\t821\t1\t1\t14\t800\t821\t40\t14\t14\t0\t1560\t2260\t+\t700\t1e-50\t1e-50\tc\t1\tx\nc3\tIS3\tIS3_1\t3000\t4200\t1201\t1\t1\t14\t800\t821\t40\t14\t14\t0\t1560\t2260\t+\t700\t1e-50\t1e-50\tp\t1\tx\n' > "${A}/sampleM.isescan.tsv"
printf '#ARG\tquery-start\tquery-end\tread_id\tpredicted_ARG-class\tbest-hit\tprobability\tidentity\talignment-length\talignment-bitscore\talignment-evalue\tcounts\nQACE\t1\t100\tc1_2\tmultidrug\tx|FEATURES|qacE|multidrug|QACE\t0.99\t95.0\t100\t200\t1e-50\t1\nTETA\t1\t100\tc3_9\ttetracycline\tx\t0.9\t90\t100\t200\t1e-50\t1\n' > "${A}/sampleM_contigs_deep_arg.out.mapping.ARG"
printf 'ORF_ID\tContig\tStart\tStop\tOrientation\tCut_Off\tPass_Bitscore\tBest_Hit_Bitscore\tBest_Hit_ARO\tBest_Identities\tARO\tModel_type\tSNPs_in_Best_Hit_ARO\tOther_SNPs\tDrug Class\tResistance Mechanism\tAMR Gene Family\tPredicted_DNA\tPredicted_Protein\tCARD_Protein_Sequence\tPercentage Length of Reference Sequence\tID\tModel_ID\tNudged\tNote\tHit_Start\tHit_End\tAntibiotic\nc1_2 # 400 # 700 # 1 # ID=1_2\t\t\t\t\tStrict\t100\t210\tqacEdelta1\t100.0\t3005010\tprotein homolog model\tn/a\tn/a\tdisinfecting agents and antiseptics\tantibiotic efflux\tSMR\t\tM\tM\t100.0\tx\t1\t\t\t\t\t\n' > "${A}/sampleM.rgi_main.txt"
passes "report: every tool's table" "${A}" metal_biocide_contig_report.py
RT="${A}/Contig_metal_biocide_genes.tsv"
row() { echo "[r for r in t('${RT}') if r['Sample'] == '$1' and r['gene'] == '$2'][0]"; }
check "report: the columns of each tool that ran, between the gene columns and the ARG columns" \
    "header('${RT}')[-15:] == ['bin', 'mobile_class', 'plasmid_score', 'virus_score', 'provirus', 'integron_id', 'integron_type', 'is_nearest_family', 'is_nearest_type', 'is_distance_bp', 'is_arg', 'arg_called_by', 'contig_other_arg_genes', 'contig_other_args', 'arg_tools']"
check "report: the gene in the integron's 3' conserved segment is in the complete integron; the next gene, outside its span, is not" \
    "$(row sampleI qacEdelta1)['integron_id'] == 'integron_01' and $(row sampleI qacEdelta1)['integron_type'] == 'complete' and $(row sampleI merA)['integron_id'] == ''"
check "report: an assembly IntegronFinder ran on without an integron has empty integron columns" \
    "all(r['integron_id'] == '' for r in t('${RT}') if r['Sample'] == 'sampleM')"
check "report: bin and geNomad's plasmid call and scores of the contig" \
    "[$(row sampleM merA)[c] for c in ('bin', 'mobile_class', 'plasmid_score', 'virus_score')] == ['sampleM_binette_bin1', 'plasmid', '0.8', '0.1']"
check "report: an unbinned chromosome contig, and the provirus region the gene overlaps" \
    "[$(row sampleM silE)[c] for c in ('bin', 'mobile_class', 'provirus')] == ['', 'chromosome', '50-450'] and $(row sampleM arsD)['provirus'] == ''"
check "report: the nearest IS element and its distance (0 when the gene overlaps it)" \
    "[$(row sampleM merA)[c] for c in ('is_nearest_family', 'is_nearest_type', 'is_distance_bp')] == ['IS26', 'complete', '1190'] and $(row sampleM arsD)['is_distance_bp'] == '700' and $(row sampleM arsD)['is_nearest_type'] == 'partial'"
check "report: a gene an ARG tool itself calls is marked with the tools, and is not among the contig's other ARG genes" \
    "[$(row sampleM qacEdelta1)[c] for c in ('is_arg', 'arg_called_by', 'contig_other_arg_genes', 'contig_other_args')] == ['1', 'deeparg;rgi', '1', 'blaTEM-1']"
check "report: a gene that is not an ARG counts the ARG genes of its contig; arg_tools names the tools read" \
    "[$(row sampleM merA)[c] for c in ('is_arg', 'contig_other_arg_genes', 'contig_other_args', 'arg_tools')] == ['0', '2', 'QACE;blaTEM-1', 'deeparg;amrfinderplus;rgi'] and $(row sampleM silE)['contig_other_args'] == 'TETA'"
check "report: an assembly without a table of a tool has blanks, not an error" \
    "$(row sampleI qacEdelta1)['bin'] == '' and $(row sampleI qacEdelta1)['is_distance_bp'] == '' and $(row sampleI qacEdelta1)['mobile_class'] == ''"
N="${R}/none"; mkdir -p "${N}"
fails "report: no genes table fails" "ERROR: no *.metal_biocide_genes.tsv table" "${N}" metal_biocide_contig_report.py
printf 'Sample\tcontig_name\n' > "${N}/x.metal_biocide_genes.tsv"
fails "report: a table that is not a genes table fails" "is not a metal / biocide genes table (lacks gene_id" "${N}" metal_biocide_contig_report.py

#
# metal_biocide_mag_report.py: the genes of the refined bins, from the contig
# report's table and its bin column
#
echo "--- metal_biocide_mag_report.py ---"
M="${WORK}/mags"; mkdir -p "${M}/all" "${M}/nobin" "${M}/unbinned" "${M}/bad"
cp "${A}/Contig_metal_biocide_genes.tsv" "${M}/all/"
passes "MAG report: the contig table with a bin column" "${M}/all" metal_biocide_mag_report.py Contig_metal_biocide_genes.tsv
MG="${M}/all/Mag_metal_biocide_genes.tsv"; MC="${M}/all/Mag_metal_biocide_counts.tsv"
check "MAG report: only the genes on a binned contig, Sample and bin first, the contig table's other columns in its order" \
    "header('${MG}')[:3] == ['Sample', 'bin', 'contig_name'] and sorted(header('${MG}')) == sorted(header('${RT}')) and len(t('${MG}')) == len([r for r in t('${RT}') if r['bin']]) > 0 and all(r['bin'] for r in t('${MG}'))"
check "MAG report: every row is the contig table's row of that gene" \
    "all(r == [x for x in t('${RT}') if (x['Sample'], x['gene_id']) == (r['Sample'], r['gene_id'])][0] for r in t('${MG}'))"
check "MAG report: one count row per bin with a gene; a metal+biocide gene counts in both classes" \
    "header('${MC}') == ['Sample', 'bin', 'genes', 'metal_genes', 'biocide_genes'] and [(r['Sample'], r['bin'], int(r['genes']), int(r['metal_genes']), int(r['biocide_genes'])) for r in t('${MC}')] == [(s, b, len(g), sum('metal' in x['class'].split('+') for x in g), sum('biocide' in x['class'].split('+') for x in g)) for (s, b), g in sorted({(r['Sample'], r['bin']): [x for x in t('${MG}') if (x['Sample'], x['bin']) == (r['Sample'], r['bin'])] for r in t('${MG}')}.items())]"
cp "${R}/alone/Contig_metal_biocide_genes.tsv" "${M}/nobin/"
passes "MAG report: a contig table without a bin column" "${M}/nobin" metal_biocide_mag_report.py Contig_metal_biocide_genes.tsv
check "MAG report: header-only tables and a warning without a bin column" \
    "t('${M}/nobin/Mag_metal_biocide_genes.tsv') == [] and header('${M}/nobin/Mag_metal_biocide_genes.tsv')[:2] == ['Sample', 'bin'] and t('${M}/nobin/Mag_metal_biocide_counts.tsv') == [] and 'has no bin column' in open('${M}/nobin/run.log').read()"
awk -F'\t' -v OFS='\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "bin") b = i; print; next } { $b = ""; print }' "${RT}" > "${M}/unbinned/Contig_metal_biocide_genes.tsv"
passes "MAG report: no gene on a binned contig" "${M}/unbinned" metal_biocide_mag_report.py Contig_metal_biocide_genes.tsv
check "MAG report: header-only tables when no gene is in a bin" \
    "t('${M}/unbinned/Mag_metal_biocide_genes.tsv') == [] and header('${M}/unbinned/Mag_metal_biocide_counts.tsv') == ['Sample', 'bin', 'genes', 'metal_genes', 'biocide_genes']"
printf 'Sample\tcontig_name\n' > "${M}/bad/Contig_metal_biocide_genes.tsv"
fails "MAG report: a table that is not the contig table fails" "is not a metal / biocide contig table (lacks gene, class)" "${M}/bad" metal_biocide_mag_report.py Contig_metal_biocide_genes.tsv
: > "${M}/bad/empty.tsv"
fails "MAG report: an empty file fails" "empty.tsv is empty (no header)" "${M}/bad" metal_biocide_mag_report.py empty.tsv

#
# isescan_contig_subset.py: the contigs with a metal / biocide gene join
# ISEScan's set; arg_contig_subset.py, which a run without the flag uses, keeps
# its AMR filter and output
#
echo "--- isescan_contig_subset.py ---"
S="${WORK}/subset"; mkdir -p "${S}"
printf '>c1\nACGT\n>c2\nAC\nGT\n>c3\nAAAA\n>c4\nCCCC\n' > "${S}/contigs.fa"
cp "${G}/sampleM.amrfinderplus.tsv" "${GT}" "${S}/"
run "${G}" metal_biocide_genes.py sampleM sampleM.panres.blastp.tsv labels.tsv > /dev/null 2>&1 && cp "${GT}" "${S}/"
passes "subset: ARG tables alone, as before" "${S}" arg_contig_subset.py contigs.fa arg.fa --amrfinderplus sampleM.amrfinderplus.tsv
[ "$(grep '>' "${S}/arg.fa" | tr '\n' ' ')" = ">c1 " ] && [ ! -e "${S}/reasons.tsv" ] \
    && ok "subset: arg_contig_subset.py selects no contig from the stress rows and writes no list" || ko "subset without the table: $(grep '>' "${S}/arg.fa" | tr '\n' ' ')"
grep -q "1 of the contigs carry an ARG gene (1 named by the ARG tables), 4 bp" "${S}/run.log" \
    && ok "subset: the log line of a run without the table is unchanged" || ko "subset log: $(cat "${S}/run.log")"
passes "subset: with the metal / biocide genes table" "${S}" isescan_contig_subset.py contigs.fa both.fa --amrfinderplus sampleM.amrfinderplus.tsv \
    --metal-biocide sampleM.metal_biocide_genes.tsv --reasons reasons.tsv
[ "$(grep '>' "${S}/both.fa" | tr '\n' ' ')" = ">c1 >c3 " ] && ok "subset: the contigs with a metal / biocide gene join the set" || ko "subset with the table: $(grep '>' "${S}/both.fa" | tr '\n' ' ')"
check "subset: the list says why each contig was chosen" \
    "[(r['contig'], r['arg'], r['metal_biocide']) for r in t('${S}/reasons.tsv')] == [('c1', '1', '1'), ('c3', '0', '1')]"
printf 'a\tb\n' > "${S}/bad.tsv"
fails "subset: a table without contig_name fails" "is not a metal / biocide genes table (no contig_name column)" "${S}" isescan_contig_subset.py contigs.fa x.fa \
    --amrfinderplus sampleM.amrfinderplus.tsv --metal-biocide bad.tsv --reasons x.tsv

#
# metal_biocide_read_report.py: the per-sample ARGs-OAP folders of the PanRes
# search as the run's genes and cells tables
#
echo "--- metal_biocide_read_report.py ---"
R="${WORK}/reads"; mkdir -p "${R}"
printf 'id\tgene\tclass\talso_drug\tcompound\tpangene\tsource\tecoli_homolog\tlength_aa\n' > "${R}/labels.tsv"
printf 'PAN10\tmerA\tmetal\t0\tMercury\tpan_10\tMetalRes\t0\t500\n' >> "${R}/labels.tsv"
printf 'PAN20\tqacE\tbiocide\t0\tQuaternary_Ammonium\tpan_20\tCARD\t0\t110\n' >> "${R}/labels.tsv"
printf 'PAN30\tczcA\tmetal+biocide\t1\tCadmium;Zinc;Quaternary_Ammonium\tpan_30\tMegaRes\t1\t1000\n' >> "${R}/labels.tsv"
printf 'PAN40\tmerA\tmetal\t0\tMercury\tpan_40\tMetalRes\t0\t480\n' >> "${R}/labels.tsv"
HITS='qseqid\tsseqid\tpident\tlength\tqlen\tslen\tevalue\tbitscore\tqcov\tsample\tscov\tgene\tsubtype\ttype\tcount\tcopy\trpk\trpksum\n'
hit() {  # hit <ARGs-OAP sample> <protein> <copy>
    printf 'r\t%s\t95.0\t50\t150\t500\t1e-20\t90\t1.0\t%s\t0.1\t%s\tx__y\tx\t1\t%s\t1\t1\n' "$2" "$1" "$2" "$3"
}
# sampleA: pairs and singletons (two ARGs-OAP samples), three proteins
d="${R}/sampleA_metal_biocide_args_oap"; mkdir -p "${d}"
printf 'sample\tnRead\tn16S\tnCell\nsampleA_tmp_reads\t1000\t3.0\t1.5\nsampleA_tmp_reads_S\t100\t1.0\t0.5\n' > "${d}/metadata.txt"
{ printf "${HITS}"; hit sampleA_tmp_reads PAN10 0.2; hit sampleA_tmp_reads PAN10 0.3; hit sampleA_tmp_reads_S PAN10 0.5
  hit sampleA_tmp_reads PAN30 0.4; hit sampleA_tmp_reads PAN20 0.1; } > "${d}/blastout.filtered.txt"
echo ok > "${d}/stage_two_status.txt"
# sampleB: no read left after the search; sampleC: no 16S, stage two did not run
d="${R}/sampleB_metal_biocide_args_oap"; mkdir -p "${d}"
printf 'sample\tnRead\tn16S\tnCell\nsampleB_tmp_reads\t500\t2.0\t1.0\n' > "${d}/metadata.txt"; echo no_hit > "${d}/stage_two_status.txt"
d="${R}/sampleC_metal_biocide_args_oap"; mkdir -p "${d}"
printf 'sample\tnRead\tn16S\tnCell\nsampleC_tmp_reads\t40\t0\t0\n' > "${d}/metadata.txt"; echo not_normalised > "${d}/stage_two_status.txt"
passes "read report: three samples" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir out \
    sampleC_metal_biocide_args_oap sampleA_metal_biocide_args_oap sampleB_metal_biocide_args_oap
RG="${R}/out/metal_biocide_read_genes.tsv"; RC="${R}/out/metal_biocide_read_cells.tsv"
[ "$(head -1 "${RG}")" = "$(printf 'sample\tpanres_id\tgene\tclass\talso_drug\tcompound\thits\tcopies\tcopies_per_cell\tcopies_per_16S')" ] \
    && ok "read report: the genes table's columns" || ko "read report genes header: $(head -1 "${RG}")"
check "read report: one row per sample and protein with reads, by class and gene; labels joined" \
    "[(r['sample'], r['panres_id'], r['gene'], r['class'], r['also_drug'], r['compound'], r['hits']) for r in t('${RG}')] == [('sampleA', 'PAN20', 'qacE', 'biocide', '0', 'Quaternary_Ammonium', '1'), ('sampleA', 'PAN10', 'merA', 'metal', '0', 'Mercury', '3'), ('sampleA', 'PAN30', 'czcA', 'metal+biocide', '1', 'Cadmium;Zinc;Quaternary_Ammonium', '1')]"
check "read report: pairs and singletons summed, copies / cells and / 16S of both (2 cells, 4 16S copies)" \
    "[(round(float(r['copies']), 6), round(float(r['copies_per_cell']), 6), round(float(r['copies_per_16S']), 6)) for r in t('${RG}') if r['panres_id'] == 'PAN10'] == [(1.0, 0.5, 0.25)]"
check "read report: the cells table, with the outcome of each sample" \
    "[(r['sample'], r['nRead'], r['n16S'], r['nCell'], r['hits'], r['status']) for r in t('${RC}')] == [('sampleA', '1100', '4.0', '2.0', '5', 'ok'), ('sampleB', '500', '2.0', '1.0', '0', 'no_hit'), ('sampleC', '40', '0.0', '0.0', '0', 'not_normalised')]"
mkdir -p "${R}/empty"
passes "read report: no sample with a hit" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir empty sampleB_metal_biocide_args_oap sampleC_metal_biocide_args_oap
[ "$(wc -l < "${R}/empty/metal_biocide_read_genes.tsv")" -eq 1 ] && [ "$(wc -l < "${R}/empty/metal_biocide_read_cells.tsv")" -eq 3 ] \
    && ok "read report: header-only genes table, every sample in the cells table" || ko "read report without hits: $(cat "${R}/empty/metal_biocide_read_genes.tsv")"
# a zero-byte hits file is no hits, as a missing one: no traceback (roadmap Phase 38a, RW7; review W6-03)
d="${R}/sampleZ_metal_biocide_args_oap"; mkdir -p "${d}"
printf 'sample\tnRead\tn16S\tnCell\nsampleZ_tmp_reads\t500\t2.0\t1.0\n' > "${d}/metadata.txt"; echo no_hit > "${d}/stage_two_status.txt"
: > "${d}/blastout.filtered.txt"
mkdir -p "${R}/zero"
passes "read report: a zero-byte hits file" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir zero sampleZ_metal_biocide_args_oap
check "read report: a zero-byte hits file gives no gene row and a no_hit sample" \
    "t('${R}/zero/metal_biocide_read_genes.tsv') == [] and [(r['sample'], r['hits'], r['status']) for r in t('${R}/zero/metal_biocide_read_cells.tsv')] == [('sampleZ', '0', 'no_hit')]"
d="${R}/sampleD_metal_biocide_args_oap"; mkdir -p "${d}"
printf 'sample\tnRead\tn16S\tnCell\nsampleD_tmp_reads\t500\t2.0\t1.0\n' > "${d}/metadata.txt"; echo ok > "${d}/stage_two_status.txt"
{ printf "${HITS}"; hit sampleD_tmp_reads PAN99 0.2; } > "${d}/blastout.filtered.txt"
fails "read report: a protein that is not in the labels table fails" "proteins that are not in the labels table: PAN99" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir x sampleD_metal_biocide_args_oap
echo strange > "${d}/stage_two_status.txt"
fails "read report: an unknown status fails" "unknown status 'strange'" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir x sampleD_metal_biocide_args_oap
rm "${d}/stage_two_status.txt"
fails "read report: a folder without its status file fails" "stage_two_status.txt not found" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir x sampleD_metal_biocide_args_oap
mkdir -p "${R}/sampleA_args_oap"
fails "read report: a SARG folder is not taken" "is not a <sample>_metal_biocide_args_oap directory" "${R}" metal_biocide_read_report.py --labels labels.tsv --outdir x sampleA_args_oap
printf 'id\tgene\n' > "${R}/bad_labels.tsv"
fails "read report: a labels table without class fails" "lacks columns: class, also_drug, compound" "${R}" metal_biocide_read_report.py --labels bad_labels.tsv --outdir x sampleA_metal_biocide_args_oap

echo
echo "=== Results: ${PASS} passed, ${FAIL} failed ==="
[ "${FAIL}" -eq 0 ]
