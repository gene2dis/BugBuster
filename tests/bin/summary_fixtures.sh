# shellcheck shell=bash
#
# The results directories tests/bin/test_results_summary.sh and
# test_summary_report_language.sh run the summary on: make_results writes the
# reads-level part from tests/data/, and each add_<stage> adds what one
# optional stage publishes. Sourced, not run; the caller defines
#   FIX, KM, NP   tests/data/summary, tests/data/kmarvel, tests/data/nonpareil
#   py            python3 in the module's image
# What a function adds to which sample is said at its call in
# test_results_summary.sh, next to the checks that depend on it.
#

# make_results <dir> <samples...>: a BugBuster results directory for the samples
make_results() {
    local dir="$1"
    shift
    mkdir -p "${dir}/01_quality_control/summary" "${dir}/02_taxonomy/tables" "${dir}/02_taxonomy/sylph"
    head -1 "${FIX}/Reads_report.csv" > "${dir}/01_quality_control/summary/Reads_report.csv"
    for s in "$@"; do
        grep "^${s}," "${FIX}/Reads_report.csv" >> "${dir}/01_quality_control/summary/Reads_report.csv"
        mkdir -p "${dir}/05_arg_prediction/read_level/kmarvel/${s}"
        cp "${KM}/${s}_kmarvel.tsv" "${dir}/05_arg_prediction/read_level/kmarvel/${s}/"
        [ -e "${FIX}/${s}_sylph_gtdb.tsv" ] && cp "${FIX}/${s}_sylph_gtdb.tsv" "${dir}/02_taxonomy/sylph/"
        if [ -e "${FIX}/rgi/${s}_rgi_bwt.allele_mapping_data.txt" ]; then
            mkdir -p "${dir}/05_arg_prediction/read_level/rgi/${s}"
            cp "${FIX}/rgi/${s}_rgi_bwt.allele_mapping_data.txt" "${dir}/05_arg_prediction/read_level/rgi/${s}/"
        fi
        if [ -e "${FIX}/rgi/${s}_rgi_kmer_61mer_analysis.gene.txt" ]; then
            mkdir -p "${dir}/05_arg_prediction/read_level/rgi_kmer/${s}"
            cp "${FIX}/rgi/${s}_rgi_kmer_61mer_analysis.gene.txt" "${dir}/05_arg_prediction/read_level/rgi_kmer/${s}/"
        fi
    done
    # the tables hold sampleA only (sampleB has no sylph genome, so a run of
    # sampleB alone has no taxonomy tables)
    case " $* " in *" sampleA "*) cp "${FIX}"/sylph_gtdb_*.tsv "${dir}/02_taxonomy/tables/" ;; esac
    # run-level ARGs-OAP and read functional tables, with this directory's samples only
    local oap="${dir}/05_arg_prediction/read_level/args_oap_summary" func="${dir}/07_functional_annotation/summary"
    mkdir -p "${oap}" "${func}"
    for t in args_oap_long args_oap_cells; do
        head -1 "${FIX}/args_oap/${t}.tsv" > "${oap}/${t}.tsv"
        for s in "$@"; do grep "^${s}"$'\t' "${FIX}/args_oap/${t}.tsv" >> "${oap}/${t}.tsv" || true; done
    done
    for t in read_function_abundance read_annotated_fraction read_sample_summary; do
        head -1 "${FIX}/functional/${t}.tsv" > "${func}/${t}.tsv"
        for s in "$@"; do grep "^${s}"$'\t' "${FIX}/functional/${t}.tsv" >> "${func}/${t}.tsv" || true; done
    done
    for s in "$@"; do
        if [ -e "${FIX}/functional/${s}.ags.tsv" ]; then
            mkdir -p "${dir}/07_functional_annotation/microbecensus/${s}"
            cp "${FIX}/functional/${s}.ags.tsv" "${dir}/07_functional_annotation/microbecensus/${s}/"
        fi
    done
    # software_versions.yml as published by older runs: the (removed) KARGVA entry indented with its heredoc
    # terminator left in (tab-indented module) and RGI's multi-line junk, so it is not valid YAML
    mkdir -p "${dir}/pipeline_info"
    printf '       "KARGVA":\n           kargva: 1.0\n       END_VERSIONS\n"KARGA":\n    karga: 1.1\n"KMARVEL":\n    kmarvel: 1.0.0\n"ARGS_OAP":\n    args_oap: 4.0.0\n"RGI_BWT":\n    rgi:\n\n\nunknown\n    kma:  Invalid option:\t--version\n"QC:FASTP":\n    fastp: 1.0.1\n"READ_FUNCTIONAL:WOLTKA_CLASSIFY":\n    woltka: 0.1.7\n"TAXONOMY:SYLPH_PROFILE":\n    sylph: 1.0.0\n' \
        > "${dir}/pipeline_info/software_versions.yml"
}

add_versions() {
    # add_versions <results dir> <process> <tool> <version>: a process block appended to software_versions.yml
    printf '"%s":\n    %s: %s\n' "$2" "$3" "$4" >> "$1/pipeline_info/software_versions.yml"
}

add_nonpareil() {
    # add_nonpareil <results dir> <sample>...: the NONPAREIL tables of the samples, at their published paths
    local res="$1"
    shift
    for s in "$@"; do
        mkdir -p "${res}/01_quality_control/nonpareil/${s}"
        cp "${NP}/${s}_nonpareil.tsv" "${NP}/${s}_nonpareil_curve.tsv" "${res}/01_quality_control/nonpareil/${s}/"
    done
}

add_motus() {
    # add_motus <results dir>: mOTUs as a further profiler of the sylph run in <results dir>
    local dir="$1"
    cp "${FIX}"/motus/motus_4.1_*.tsv "${dir}/02_taxonomy/tables/"
    cp "${FIX}/motus/Reads_report_taxonomy_motus.csv" "${dir}/02_taxonomy/tables/"
    # two mOTUs with one species name, as the full database has (the captures have none): mOTUv4.0_005937
    # gets the name of mOTUv4.0_005936
    sed -i '/^mOTUv4.0_005937\t/s/Turicimonas sp900542195$/Turicimonas muris/' "${dir}/02_taxonomy/tables/motus_4.1_tax_table.tsv"
    printf 'profiler\tdatabase\tprimary\nsylph\tgtdb\ttrue\nmotus\t4.1\tfalse\n' > "${dir}/pipeline_info/taxonomic_profilers.tsv"
    printf '"TAXONOMY:MOTUS_PROFILE":\n    motus: 4.1.0\n    motus_db: 4.1\n' >> "${dir}/pipeline_info/software_versions.yml"
}

add_checkv() {
    # add_checkv <contig table>: CheckV's four columns after geNomad's, filled for ACRA and BCRA
    py - "$1" <<'PYEOF'
import sys
import pandas as pd
p = sys.argv[1]
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
i = list(t.columns).index("plasmid_conjugation_genes") + 1
for k, c in enumerate(["checkv_quality", "checkv_completeness", "checkv_contamination", "checkv_provirus"]):
    t.insert(i + k, c, "")
acra = t["ARG_gene"] == "ACRA"
t.loc[acra, ["provirus", "checkv_quality", "checkv_completeness", "checkv_contamination", "checkv_provirus"]] = \
    ["200-900;1000-1200", "Low-quality;Medium-quality", "12.5;61.0", "0.0;3.2", "No;Yes"]
t.loc[t["ARG_gene"] == "BCRA", ["checkv_quality", "checkv_completeness", "checkv_contamination", "checkv_provirus"]] = \
    ["High-quality", "93.4", "0.0", "No"]
t.to_csv(p, sep="\t", index=False)
PYEOF
}

add_amrfinderplus() {
    # add_amrfinderplus <results dir> [assembly]: gene_id and AMRFinderPlus columns in the contig table, and the
    # assembly's argNorm table (assembly sampleA by default)
    py - "$1" "${2:-sampleA}" <<'PYEOF'
import os, sys
import pandas as pd
root, assembly = sys.argv[1], sys.argv[2]
p = f"{root}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
genes = {"ACRA": "k141_0_1", "TETM": "k141_0_2", "MEFA": "k141_820_1", "BCRA": "k141_231_1"}
t.insert(2, "gene_id", t["ARG_gene"].map(genes).fillna(""))
cols = ["amrfinderplus_symbol", "amrfinderplus_name", "amrfinderplus_class", "amrfinderplus_subclass",
        "amrfinderplus_method", "amrfinderplus_identity", "amrfinderplus_coverage", "amrfinderplus_accession",
        "amrfinderplus_start", "amrfinderplus_stop"]
for c in cols:
    t[c] = ""
tem = ["blaTEM-1", "class A beta-lactamase TEM-1", "BETA-LACTAM", "BETA-LACTAM", "ALLELEX", "100.00", "100.00",
       "WP_000027057.1", "1", "397"]
t.loc[t["ARG_gene"] == "ACRA", cols] = tem
new = t[t["contig_name"] == "k141_820"].iloc[[0]].copy()
for c in t.columns[t.columns.get_loc("ARG_gene"):t.columns.get_loc("counts") + 1]:
    new[c] = ""
new["gene_id"] = "k141_820_2"
new[cols] = ["tet(W)", "tetracycline resistance ribosomal protection protein Tet(W)", "TETRACYCLINE", "TETRACYCLINE",
             "BLASTP", "98.50", "100.00", "WP_000691735.1", "400", "900"]
pd.concat([t, new], ignore_index=True).to_csv(p, sep="\t", index=False)
d = f"{root}/05_arg_prediction/contig_level/amrfinderplus/{assembly}"
os.makedirs(d, exist_ok=True)
head = ["Protein id", "Contig id", "Start", "Stop", "Strand", "Element symbol", "Element name", "Scope", "Type",
        "Subtype", "Class", "Subclass", "Method", "Target length", "Reference sequence length",
        "% Coverage of reference", "% Identity to reference", "Alignment length", "Closest reference accession",
        "Closest reference name", "HMM accession", "HMM description", "ARO", "ARO_name", "Cut_Off",
        "confers_resistance_to", "confers_resistance_to_names", "resistance_to_drug_classes",
        "resistance_to_drug_classes_names"]
rows = [["NA", "k141_0", "1", "397", "+", "blaTEM-1", "class A beta-lactamase TEM-1", "core", "AMR", "AMR",
         "BETA-LACTAM", "BETA-LACTAM", "ALLELEX", "286", "286", "100.00", "100.00", "286", "WP_000027057.1", "TEM-1",
         "NA", "NA", "ARO:3000873", "TEM-1", "Strict", "ARO:0000054", "ampicillin", "ARO:0000044", "penam"],
        ["k141_820_2", "k141_820", "400", "900", "+", "tet(W)", "tetracycline resistance ribosomal protection protein Tet(W)",
         "core", "AMR", "AMR", "TETRACYCLINE", "TETRACYCLINE", "BLASTP", "639", "639", "100.00", "98.50", "639",
         "WP_000691735.1", "Tet(W)", "NA", "NA", "ARO:3000194", "tet(W)", "Strict", "ARO:0000051", "tetracycline",
         "ARO:3000050", "tetracycline antibiotic"],
        ["k141_231_1", "k141_231", "10", "300", "+", "merR", "mercury resistance regulator MerR", "plus", "STRESS",
         "METAL", "MERCURY", "MERCURY", "BLASTP", "96", "144", "66.00", "80.00", "96", "WP_000000004.1", "MerR",
         "NA", "NA", "", "", "", "", "", "", ""]]
with open(f"{d}/{assembly}.amrfinderplus.argnorm.tsv", "w") as fh:
    fh.write("# argNorm version: 1.1.0\n" + "\t".join(head) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
PYEOF
}

add_rgi_contig() {
    # add_rgi_contig <results dir>: RGI columns in the contig table (and gene_id when it has none)
    py - "$1" <<'PYEOF'
import sys
import pandas as pd
p = f"{sys.argv[1]}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
if "gene_id" not in t:
    genes = {"ACRA": "k141_0_1", "TETM": "k141_0_2", "MEFA": "k141_820_1", "BCRA": "k141_231_1"}
    t.insert(2, "gene_id", t["ARG_gene"].map(genes).fillna(""))
cols = ["rgi_aro_name", "rgi_aro_id", "rgi_cut_off", "rgi_identity", "rgi_coverage", "rgi_model_type", "rgi_snps",
        "rgi_drug_class", "rgi_resistance_mechanism", "rgi_gene_family"]
at = t.columns.get_loc("amrfinderplus_stop" if "amrfinderplus_stop" in t else "counts") + 1
for i, c in enumerate(cols):
    t.insert(at + i, c, "")
hom = "protein homolog model"
tem = ["TEM-1", "ARO:3000873", "Perfect", "100.0", "100.0", hom, "", "monobactam; cephalosporin; penam",
       "antibiotic inactivation", "TEM beta-lactamase"]
tetm = ["tet(M)", "ARO:3000186", "Strict", "97.5", "100.0", hom, "", "tetracycline antibiotic",
        "antibiotic target protection", "tetracycline-resistant ribosomal protection protein"]
tetw = ["tet(W)", "ARO:3000194", "Strict", "98.5", "100.0", hom, "", "tetracycline antibiotic",
        "antibiotic target protection", "tetracycline-resistant ribosomal protection protein"]
vant = ["vanTG", "ARO:3002972", "Strict", "32.96", "101.4", hom, "", "glycopeptide antibiotic",
        "antibiotic target alteration", "glycopeptide resistance gene cluster; vanT"]
t.loc[t["ARG_gene"] == "ACRA", cols] = tem
t.loc[(t["ARG_gene"] == "TETM") & (t["contig_name"] == "k141_0"), cols] = tetm
new = []
if "amrfinderplus_symbol" in t:
    t.loc[t["gene_id"] == "k141_820_2", cols] = tetw
else:
    new.append(("k141_820", "k141_820_2", tetw))
new.append(("k141_231", "k141_231_9", vant))
for contig, gene, values in new:
    row = t[t["contig_name"] == contig].iloc[[0]].copy()
    for c in t.columns[t.columns.get_loc("ARG_gene"):t.columns.get_loc("rgi_aro_name")]:
        row[c] = ""
    row["gene_id"] = gene
    row[cols] = values
    t = pd.concat([t, row], ignore_index=True)
t.to_csv(p, sep="\t", index=False)
PYEOF
}

add_integrons() {
    # add_integrons <results dir> <assemblies...>: integron columns in the contig table (ACRA's gene in a complete
    # integron), and an IntegronFinder .summary per assembly (the first with one complete integron)
    py - "$@" <<'PYEOF'
import os, sys
import pandas as pd
root, assemblies = sys.argv[1], sys.argv[2:]
p = f"{root}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
t["integron_id"], t["integron_type"] = "", ""
t.loc[t["ARG_gene"] == "ACRA", ["integron_id", "integron_type"]] = ["integron_01", "complete"]
t.to_csv(p, sep="\t", index=False)
for k, a in enumerate(assemblies):
    d = f"{root}/06_contig_taxonomy/integronfinder/{a}/Results_Integron_Finder_{a}_filtered_contigs"
    os.makedirs(d, exist_ok=True)
    rows = "k141_0\t0\t1\t0\tlin\t1196\nk141_820\t0\t0\t0\tlin\t1015\n" if k == 0 else "k141_5\t0\t0\t0\tlin\t900\n"
    open(f"{d}/{a}_filtered_contigs.summary", "w").write(
        "# integron_finder 2.0.5 \n# cmd: integron_finder --cpu 1 x.fa\nID_replicon\tCALIN\tcomplete\tIn0\ttopology\tsize\n" + rows)
PYEOF
}

add_is() {
    # add_is <results dir> <assemblies...>: IS columns in the contig table, and an ISEScan table per assembly (the
    # first with two elements, the others empty)
    py - "$@" <<'PYEOF'
import os, sys
import pandas as pd
root, assemblies = sys.argv[1], sys.argv[2:]
p = f"{root}/05_arg_prediction/contig_level/summary/Contig_tax_and_arg_prediction.tsv"
t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
for c in ("is_nearest_family", "is_nearest_type", "is_distance_bp"):
    t[c] = ""
t.loc[t["ARG_gene"] == "ACRA", ["is_nearest_family", "is_nearest_type", "is_distance_bp"]] = ["IS3", "complete", "120"]
t.loc[(t["ARG_gene"] == "TETM") & (t["contig_name"] == "k141_0"),
      ["is_nearest_family", "is_nearest_type", "is_distance_bp"]] = ["IS3", "complete", "8000"]
t.to_csv(p, sep="\t", index=False)
head = ("seqID\tfamily\tcluster\tisBegin\tisEnd\tisLen\tncopy4is\tstart1\tend1\tstart2\tend2\tscore\tirId\tirLen\t"
        "nGaps\torfBegin\torfEnd\tstrand\torfLen\tE-value\tE-value4copy\ttype\tov\ttir\n")
for k, a in enumerate(assemblies):
    d = f"{root}/06_contig_taxonomy/isescan/{a}"
    os.makedirs(d, exist_ok=True)
    rows = ("k141_0\tIS3\tIS3_12\t520\t1200\t681\t2\t520\t540\t1180\t1200\t30\t18\t21\t0\t540\t1160\t-\t621\t2e-60\t2e-60\tc\t0\t-\n"
            "k141_820\tIS256\tIS256_47\t2000\t2900\t901\t1\t0\t0\t0\t0\t0\t0\t0\t0\t2000\t2900\t+\t901\t8e-11\t8e-11\tp\t0\t-\n")
    open(f"{d}/{a}.isescan.tsv", "w").write(head + rows if k == 0 else "")
PYEOF
}

add_metal_biocide() {
    # add_metal_biocide <results dir> <assembly> [core]: the report's two tables for one assembly; with "core" the
    # table has no bin / geNomad / integron / IS column (no other tool ran)
    py - "$@" <<'PYEOF'
import os, sys
root, assembly, core = sys.argv[1], sys.argv[2], len(sys.argv) > 3
cols = ["Sample", "contig_name", "gene_id", "start", "stop", "gene", "class", "also_drug", "compound", "found_by",
        "identity", "panres_id", "panres_gene", "panres_identity", "panres_coverage", "panres_ecoli_homolog",
        "panres_source", "amrfinderplus_symbol", "amrfinderplus_name", "amrfinderplus_subtype", "amrfinderplus_class",
        "amrfinderplus_subclass", "amrfinderplus_method", "amrfinderplus_identity", "amrfinderplus_coverage"]
opt = ["bin", "mobile_class", "plasmid_score", "virus_score", "provirus", "integron_id", "integron_type",
       "is_nearest_family", "is_nearest_type", "is_distance_bp"]
arg = ["is_arg", "arg_called_by", "contig_other_arg_genes", "contig_other_args", "arg_tools"]
tools = "deeparg;amrfinderplus"
rows = [
    # a mercury gene of both sources, in an integron, next to an IS element, on a plasmid contig with one ARG gene
    dict(contig_name="k141_0", gene_id="k141_0_3", start="2100", stop="3800", gene="merA", **{"class": "metal"},
         also_drug="0", compound="Mercury", found_by="both", identity="99.1", panres_id="PAN1", panres_gene="merA",
         panres_identity="99.1", panres_coverage="100.0", panres_ecoli_homolog="0", panres_source="MegaRes|MetalRes",
         amrfinderplus_symbol="merA", amrfinderplus_name="mercury(II) reductase", amrfinderplus_subtype="METAL",
         amrfinderplus_class="MERCURY", amrfinderplus_subclass="MERCURY", amrfinderplus_method="BLASTP",
         amrfinderplus_identity="99.10", amrfinderplus_coverage="100.00", bin="sampleA_binette_bin1",
         mobile_class="plasmid", plasmid_score="0.91", virus_score="0.02", integron_id="integron_01",
         integron_type="complete", is_nearest_family="IS3", is_nearest_type="complete", is_distance_bp="900",
         is_arg="0", arg_called_by="", contig_other_arg_genes="1", contig_other_args="ACRA", arg_tools=tools),
    # a biocide efflux pump DeepARG itself calls an ARG: marked, and not co-occurrence
    dict(contig_name="k141_0", gene_id="k141_0_1", start="1", stop="950", gene="acrA", **{"class": "biocide"},
         also_drug="1", compound="Disinfecting_Agents_And_Antiseptics;Tetracycline", found_by="panres",
         identity="93.0", panres_id="PAN2", panres_gene="acrA", panres_identity="93.0", panres_coverage="98.0",
         panres_ecoli_homolog="1", panres_source="CARD|MegaRes", mobile_class="plasmid", plasmid_score="0.91",
         virus_score="0.02", bin="sampleA_binette_bin1", is_nearest_family="IS3", is_nearest_type="complete",
         is_distance_bp="0", is_arg="1", arg_called_by="deeparg", contig_other_arg_genes="0", contig_other_args="",
         arg_tools=tools),
    # a metal+biocide gene only PanRes finds, on a contig without any ARG
    dict(contig_name="k141_77", gene_id="k141_77_2", start="300", stop="900", gene="sodB", **{"class": "metal+biocide"},
         also_drug="0", compound="Selenium;Peroxide", found_by="panres", identity="90.2", panres_id="PAN3",
         panres_gene="sodB", panres_identity="90.2", panres_coverage="100.0", panres_ecoli_homolog="1",
         panres_source="MegaRes", mobile_class="chromosome", plasmid_score="0.03", virus_score="0.01", is_arg="0",
         arg_called_by="", contig_other_arg_genes="0", contig_other_args="", arg_tools=tools),
]
use = cols + ([] if core else opt) + arg
d = f"{root}/05_arg_prediction/contig_level/summary"
os.makedirs(d, exist_ok=True)
with open(f"{d}/Contig_metal_biocide_genes.tsv", "w") as fh:
    fh.write("\t".join(use) + "\n")
    for r in rows:
        r["Sample"] = assembly
        fh.write("\t".join(r.get(c, "") for c in use) + "\n")
with open(f"{d}/Contig_metal_biocide_identity_bands.tsv", "w") as fh:
    fh.write("Sample\tclass\tidentity_band\tgenes\tmin_coverage\n")
    for cls, counts in (("metal", (12, 4, 2)), ("biocide", (3, 1, 2))):
        for band, n in zip(("50-70", "70-90", ">=90"), counts):
            fh.write(f"{assembly}\t{cls}\t{band}\t{n}\t80\n")
PYEOF
}

add_metal_biocide_mags() {
    # add_metal_biocide_mags <results dir>: three genes in sampleA's binette_bin10 (a metal, a metal+biocide and a
    # biocide gene) and none in its other bins
    local d="$1/05_arg_prediction/bin_level/metal_biocide"
    mkdir -p "${d}"
    {
        printf 'Sample\tbin\tcontig_name\tgene_id\tstart\tstop\tgene\tclass\talso_drug\tcompound\tfound_by\tidentity\tmobile_class\tintegron_id\tintegron_type\tis_arg\n'
        printf 'sampleA\tbinette_bin10\tk141_0\tk141_0_3\t2100\t3800\tmerA\tmetal\t0\tMercury\tboth\t99.1\tplasmid\tintegron_01\tcomplete\t0\n'
        printf 'sampleA\tbinette_bin10\tk141_77\tk141_77_2\t300\t900\tsodB\tmetal+biocide\t0\tSelenium;Peroxide\tpanres\t90.2\tchromosome\t\t\t0\n'
        printf 'sampleA\tbinette_bin10\tk141_0\tk141_0_1\t1\t950\tacrA\tbiocide\t1\tDisinfecting_Agents_And_Antiseptics;Tetracycline\tpanres\t93.0\tplasmid\t\t\t1\n'
    } > "${d}/Mag_metal_biocide_genes.tsv"
    printf 'Sample\tbin\tgenes\tmetal_genes\tbiocide_genes\nsampleA\tbinette_bin10\t3\t2\t2\n' > "${d}/Mag_metal_biocide_counts.tsv"
}

add_metal_biocide_reads() {
    # add_metal_biocide_reads <results dir> <sampleB status> [sample...]: the read report's tables for the samples
    # (default sampleA and sampleB)
    local res="$1" status_b="$2"
    shift 2
    local d="${res}/05_arg_prediction/read_level/metal_biocide_summary"
    mkdir -p "${d}"
    printf 'sample\tpanres_id\tgene\tclass\talso_drug\tcompound\thits\tcopies\tcopies_per_cell\tcopies_per_16S\n' > "${d}/metal_biocide_read_genes.tsv"
    printf 'sample\tnRead\tn16S\tnCell\thits\tstatus\n' > "${d}/metal_biocide_read_cells.tsv"
    local samples=("$@"); [ "${#samples[@]}" -gt 0 ] || samples=(sampleA sampleB)
    for s in "${samples[@]}"; do
        if [ "${s}" = sampleA ]; then
            {
                printf 'sampleA\tPAN20\tqacE\tbiocide\t0\tQuaternary_Ammonium\t4\t1.0\t0.25\t0.1\n'
                printf 'sampleA\tPAN10\tmerA\tmetal\t0\tMercury\t12\t3.0\t0.75\t0.3\n'
                printf 'sampleA\tPAN40\tmerA\tmetal\t0\tMercury\t2\t0.4\t0.1\t0.04\n'
                printf 'sampleA\tPAN30\tczcA\tmetal+biocide\t1\tCadmium;Zinc;Quaternary_Ammonium\t8\t2.0\t0.5\t0.2\n'
            } >> "${d}/metal_biocide_read_genes.tsv"
            printf 'sampleA\t200000\t10.0\t4.0\t26\tok\n' >> "${d}/metal_biocide_read_cells.tsv"
        else
            local n16=3.0 ncell=1.5
            [ "${status_b}" = not_normalised ] && n16=0.0 && ncell=0.0
            printf '%s\t150000\t%s\t%s\t0\t%s\n' "${s}" "${n16}" "${ncell}" "${status_b}" >> "${d}/metal_biocide_read_cells.tsv"
        fi
    done
}
