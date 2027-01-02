"""Documentation of bin/results_summary.py's outputs: the column dictionary (one source for the Excel README
sheet, README.md, LLM_GUIDE.md and the report's data dictionary), the tier explanations, and the README / guide
writers (Markdown).
"""

import re

import pandas as pd

from summary_catalog import STAGES
from summary_common import IS_NEAR_KB, generated_date

# ---------------------------------------------------------------------------------------------------------------
# What ran. The reader sees no text about a tool that did not run: a clause about one is written
#   [[condition|text]]   the text is kept when the condition holds: a key of RUN["ran"] (a stage of
#                        summary_catalog.STAGES, a profiler, a backend, or a key of results_summary.tools_ran()),
#                        !key for its absence, a,b for any of them, a&b for all; clauses can be nested
#   <<name>>             a value of the run (RUN["values"]), such as a cutoff
# and resolve() is applied before it is printed. Without set_run() (the tests' look at the tables) every clause holds.
# ---------------------------------------------------------------------------------------------------------------

RUN = {"ran": None, "values": {}}
KO_LIST_DATE = "2026-12-31"  # of assets/report/ko_names.tsv.gz (ko_names.NOTICE.md)
_CLAUSE = re.compile(r"\[\[([^\[\]|]+)\|((?:(?!\[\[|\]\]).)*)\]\]", re.S)
_VALUE = re.compile(r"<<(\w+)>>")


def set_run(ran, values):
    """ran: the keys of what ran in at least one batch (None: everything); values: {name: text} for <<name>>."""
    RUN.update(ran=None if ran is None else set(ran), values=dict(values))


def holds(condition, here=()):
    """Whether a condition holds for this summary; '' always does. here: more keys that hold, for a text of one
    section (summary_interpret.py)."""
    if not condition:
        return True
    while "(" in condition:  # an inner group becomes a key that is always, or never, there
        condition = re.sub(r"\(([^()]*)\)", lambda m: "+" if holds(m[1], here) else "-", condition)

    def one(key):
        if key in "+-":
            return key == "+"
        if key.startswith("!"):
            return RUN["ran"] is not None and key[1:] not in RUN["ran"] and key[1:] not in here
        return RUN["ran"] is None or key in RUN["ran"] or key in here
    return any(all(one(k.strip()) for k in part.split("&")) for part in condition.split(","))


def resolve(text, here=()):
    """text with its clauses and values filled in for this summary (here: as in holds())."""
    while _CLAUSE.search(text):
        text = _CLAUSE.sub(lambda m: m[2] if holds(m[1], here) else "", text)
    text = _VALUE.sub(lambda m: str(RUN["values"].get(m[1], f"the run's {m[1].replace('_', ' ')}")), text)
    return re.sub(r"  +", " ", re.sub(r"[;,] ?\)", ")", text)).strip()


# names as their authors write them, for sentences; a table keeps the value the tool's files hold
TOOL_LABELS = {"woltka": "Woltka", "superfocus": "SUPER-FOCUS", "humann": "HUMAnN", "kraken2": "Kraken2",
               "motus": "mOTUs", "eggnog-mapper": "eggNOG-mapper"}
ONTOLOGY_LABELS = {"cazy": "CAZy", "cazy_dbcan": "CAZy by dbCAN", "cog": "COG", "ec": "EC", "ko": "KEGG orthologs",
                   "metacyc": "MetaCyc", "pfam": "Pfam", "seed_level1": "SEED level 1",
                   "seed_level2": "SEED level 2", "seed_level3": "SEED level 3"}


def tool_label(name):
    return TOOL_LABELS.get(name, name)


def unit_label(unit):
    return unit.upper() if unit in ("cpge", "tpm") else unit


def ontology_words(ontologies):
    return ", ".join(ONTOLOGY_LABELS.get(o, o) for o in ontologies)


def profile_words(label):
    """A profile's label (<profiler>_<database>) in words: 'sylph with database gtdb-r232-c200-dbv2'."""
    profiler, _, database = str(label).partition("_")
    return tool_label(profiler) + (f" with database {database}" if database else "")


# ---------------------------------------------------------------------------------------------------------------
# Column dictionary. Per table: a description and its columns as (names, meaning). A name is a column name or a
# token: <metadata> (columns from --metadata), <sample> (one column per sample, in wide tables), <rank> (a
# taxonomic rank column), or re:<regex>. Tables named with <rank> / <ontology> cover a family of tables.
# tests/bin/test_results_summary.sh fails when an emitted column is not documented here.
# ---------------------------------------------------------------------------------------------------------------

SAMPLE_KEY = [("sample", "sample name (the samplesheet's sample column)"),
              ("batch", "the results directory (batch) the sample came from"),
              ("<metadata>", "columns of the sample metadata table (named meta_<name> when they clash with a "
                             "summary column)")]

WIDE_CELL = ("<sample>", "one column per sample. 0 = not detected in a sample of adequate depth; NA_low_depth = "
                         "not detected in a low-depth sample (unknown, not absent); NA_not_run = the method did not "
                         "run on the sample")

WIDE_RPKG = ("<sample>", "one column per sample: RPKM x clean read pairs / 1e6 / genome equivalents. 0 = "
                             "not detected; blank = a call without an RPKM; NA_no_ags = no MicrobeCensus estimate for "
                             "the sample; NA_low_depth / NA_not_run as in the other wide tables")

ASSEMBLY_KEY = [("assembly", "the assembly: a sample name[[coassembly|, coassembly, or a co-assembly group's label]]"),
                ("batch", "the results directory (batch) the assembly came from[[merge|; read it with the assembly, "
                          "as two batches can have assemblies of the same name]]")]

TABLE_DOCS = {
    "samples_qc": {
        "title": "Per-sample summary",
        "description": "One row per sample: read pairs per step, depth flags, taxonomy and ARG counts, and the "
                       "functional and cell-count estimates of the stages that ran.",
        "columns": SAMPLE_KEY + [
            ("raw_pairs", "read pairs before QC (Reads_report.csv counts single reads; this is reads / 2, as in the "
                          "next two columns)"),
            ("qc_pass_pairs", "read pairs after [[qc|fastp]][[!qc|read QC]]; equal to raw_pairs when read QC was off"),
            ("clean_pairs", "read pairs after host/contaminant removal; equal to raw_pairs when read QC was off. "
                            "Blank for a sample dropped after read QC for having too few reads"),
            ("classified_fraction", "fraction of reads the taxonomic profiler classified[[sylph| (sylph: it reads "
                                    "too high when many reads come from genomes absent from the database)]]"),
            ("pct_removed_qc", "% of raw read pairs removed by [[qc|fastp]][[!qc|read QC]] (0 when read QC was off: "
                               "not checked)"),
            ("pct_removed_decontam", "% of raw read pairs removed by host/contaminant filtering (0 when read QC was "
                                     "off: not checked)"),
            ("pct_clean", "% of raw read pairs kept"),
            ("low_depth", "clean_pairs below <<min_pairs>>: absence calls in this sample are not informative. Blank "
                          "when the sample has no read count (it is in other tables of its results directory but "
                          "not in Reads_report.csv), so its depth is unknown"),
            ("depth_class", "clean read pairs in classes (<1M, 1M-10M, ...)"),
            ("mean_read_length", "mean read length after [[qc|fastp]][[!qc|read QC]] (mean of R1 and R2), bp"),
            ("nonpareil_coverage", "Nonpareil: estimated average coverage (0-1) of the sample's community at its "
                                   "sequenced depth, from the redundancy of the k-mers of its R1 reads; below "
                                   "<<min_nonpareil>> the sample is listed under Attention"),
            ("nonpareil_diversity", "Nonpareil's sequence diversity index Nd (the fitted curve's location on a log "
                                    "scale of sequencing effort; higher = more diverse); blank when the curve could "
                                    "not be fitted"),
            ("nonpareil_depth_95pct", "read pairs Nonpareil's model projects for 95 % coverage (LR* in read "
                                      "pairs); blank when the curve could not be fitted. Above clean_pairs: more "
                                      "sequencing would still find new sequence diversity"),
            ("taxonomy_db", "taxonomic profiler and database label of the taxonomy tables"),
            ("n_species, shannon", "named species detected and Shannon index (natural log) of their relative "
                                   "abundance, renormalised over them; taxa without a species name are left out. "
                                   "Blank when the profile stops above species[[kraken2| (Bracken run at genus "
                                   "level or above)]]"),
            ("arg_status", "ok, NA_low_depth or NA_not_run (the primary ARG method has no output for the sample)"),
            ("n_arg_calls_tier1, n_arg_calls_tier2, n_arg_calls_tier3, n_arg_calls_tier4",
             "calls of the primary ARG method per tier (allele rows; tier 4 = mutation dependent, only "
             "resistance_snp_status card_snp_present rows carry a known resistance mutation)"),
            ("acquired_genes, acquired_rpkm", "distinct tier 1-2 genes of the primary ARG method and their summed "
                                              "gene RPKM"),
            ("n_genes_kmarvel, n_genes_rgi, n_genes_all_methods", "distinct genes each CARD-based ARG method found "
                                                                  "(K-MARVEL; RGI, over at least <<rgi_cov>> % of "
                                                                  "their length), and genes found by both"),
            ("n_genes_args_oap", "distinct CARD genes ARGs-OAP detected (argNorm's mapping of its SARG hits, at "
                                 "least <<min_hits>> Perfect, Strict or Manual hits; arg_method_comparison); blank "
                                 "where ARGs-OAP or a CARD method did not run"),
            ("args_oap_n16S, args_oap_ncell", "ARGs-OAP stage one estimates of 16S copies and of cells (from "
                                              "essential single-copy genes), pairs and singletons summed; nCell is "
                                              "the copies_per_cell denominator of the SARG tables"),
            ("sarg_n_subtypes, sarg_copies_per_cell", "ARGs-OAP: distinct SARG subtypes found and their summed copies "
                                                      "per cell; blank when ARGs-OAP did not run or had no 16S or cell "
                                                      "estimate"),
            ("mc_avg_genome_size_bp, mc_genome_equivalents", "MicrobeCensus average genome size (bp) and genome "
                                                             "equivalents (total bases / average genome size), an "
                                                             "estimate of cells[[cpge| and the CPGE "
                                                             "denominator]][[args_oap|. args_oap_ncell estimates "
                                                             "cells from other marker genes, so the two differ]]"),
            ("func_reads_assigned, func_fraction_annotated", "read functional profile: reads assigned ([[woltka|to "
                                                             "WoL genes]][[superfocus|by "
                                                             "SUPER-FOCUS]][[humann|HUMAnN: every read given to "
                                                             "it]]; mates counted separately) and the share of them "
                                                             "with any functional term[[humann| (the reads HUMAnN "
                                                             "did not leave unmapped)]]"),
            ("pct_reads_on_genes", "% of the sample's reads (mates counted separately) placed on predicted genes of "
                                   "its assembly (assembly_read_use)"),
            ("func_contig_genes_annotated_pct, func_contig_annotated_by_abundance_pct",
             "contig-level functional profile: % of the predicted genes with any eggNOG / dbCAN term, and their share "
             "of the sample's TPM"),
        ],
    },
    "diversity": {
        "title": "Alpha diversity per sample",
        "description": "One row per sample and method: each taxonomic profiler's species[[reads_arg|, and each "
                       "read-level ARG method's genes after the summary's cutoffs]]. Each method has its own unit "
                       "and cutoff, so values of different methods are not comparable and are never combined. "
                       "Richness grows with sequencing depth: compare samples of similar depth. A sample with no "
                       "count for a method has no row[[args_oap| (for ARGs-OAP also a sample that could not be "
                       "normalised or has no SARG hit table mapped to CARD)]].",
        "columns": SAMPLE_KEY + [
            ("method_kind", "taxonomy or arg"),
            ("method", "the taxonomic profiler[[reads_arg| or the read-level ARG method ([[kmarvel|kmarvel]][[kmarvel&rgi|, "
                       "]][[rgi|rgi]][[args_oap|[[kmarvel,rgi|, ]]args_oap]])]]"),
            ("counted_unit", "what is counted: species (named species of the profile, as samples_qc "
                             "n_species)[[reads_arg| or gene (]][[kmarvel|K-MARVEL: a gene, alleles collapsed; "
                             "]][[rgi|RGI: a CARD term; ]][[args_oap|ARGs-OAP: a SARG subtype; ]][[reads_arg|)]]"),
            ("counting_rule", "the rule an entry passes to be counted, with the cutoff used"),
            ("richness", "entries counted. 0 = the method ran and counted nothing; the other columns are then blank"),
            ("shannon", "Shannon index, -sum(p ln p), natural logarithm; p = an entry's share of the abundance: "
                        "relative abundance for species[[kmarvel,rgi|, reads per reference length for "
                        "<<kmarvel_rgi>> genes]][[args_oap|, SARG copies for ARGs-OAP subtypes]]"),
            ("simpson", "Gini-Simpson index, 1 - sum(p^2): the chance that two draws are different entries"),
            ("hill_q1, hill_q2", "Hill numbers (effective number of entries) of order 1, exp(shannon), and order 2, "
                                 "1 / sum(p^2); richness is the Hill number of order 0"),
            ("pielou", "Pielou's evenness, shannon / ln(richness); blank with one entry"),
        ],
    },
    "sequencing_depth": {
        "title": "Sequencing depth per sample",
        "description": "One row per sample: how far its depth goes for the community[[nonpareil| "
                       "(Nonpareil)]][[reads_arg| and for the resistance genes each read-level ARG method reports. "
                       "The ARG columns of a method are blank for a sample it gave no result for. The ARG load "
                       "itself is in samples_qc (<<load_cols>>)]].",
        "columns": SAMPLE_KEY + [
            ("clean_pairs", "read pairs after host/contaminant removal (as samples_qc)"),
            ("nonpareil_coverage, nonpareil_diversity, nonpareil_depth_95pct", "Nonpareil's values, as in samples_qc"),
            ("arg_richness_kmarvel, arg_richness_rgi, arg_richness_args_oap",
             "genes the method reports in the sample after the summary's cutoff. [[kmarvel|K-MARVEL: genes, the "
             "alleles of one gene counted once. ]][[rgi|RGI: CARD terms covered over at least <<rgi_cov>> % of "
             "their length. ]][[args_oap|ARGs-OAP: SARG subtypes with at least <<min_hits>> read hits. ]]0 = the "
             "method ran and counted nothing; blank = it did not run[[args_oap|, or ARGs-OAP ran and there is "
             "nothing to count from: the sample could not be normalised, or it has no table of hits mapped to CARD. "
             "samples_qc args_oap_n16S is blank only where ARGs-OAP did not run]]"),
            ("arg_saturation_kmarvel, arg_saturation_rgi, arg_saturation_args_oap",
             "half-depth ratio: genes expected with half the sample's reads / genes at full depth. Near 1: halving "
             "the reads would lose few genes. Blank when the method reports no gene.[[args_oap| ARGs-OAP: from "
             "thinning its read hits, which follows real subsamples closely[[saturation|; a ratio below "
             "<<min_saturation>> lists the sample under Attention]].]][[kmarvel,rgi| <<kmarvel_rgi>>: from a "
             "coverage model, a rough approximation[[rgi| that reads low for RGI]], so a low ratio is not listed "
             "under Attention.]]"),
            ("arg_detection_reads_kmarvel, arg_detection_reads_rgi, arg_detection_reads_args_oap",
             "detection limit: the reads a gene needs to be reported.[[kmarvel| K-MARVEL: supporting read pairs on "
             "a 1 kb gene until its expected coverage reaches <<kmarvel_cov>> %, at the sample's mean read "
             "length.]][[rgi| RGI: mapped reads on a 1 kb gene until its expected coverage reaches <<rgi_cov>> %, "
             "at the sample's mean read length.]][[args_oap| ARGs-OAP: expected read hits of a subtype for at least "
             "<<min_hits>> of them with 95 % probability, whatever its length.]]"),
        ],
    },
    "arg_rarefaction": {
        "title": "ARG richness rarefaction",
        "description": "One row per sample, read-level ARG method and share of the reads: the genes the method "
                       "would be expected to report with that share (the curves of figure "
                       "arg_rarefaction_curves).[[args_oap| ARGs-OAP: binomial thinning of each SARG subtype's read "
                       "hits.]][[kmarvel,rgi| <<kmarvel_rgi>>: each gene's coverage of its reference scaled with "
                       "the reads (Lander-Waterman), counted when it still reaches the cutoff, so the curve moves "
                       "in whole genes.]]",
        "columns": SAMPLE_KEY + [
            ("method", "the read-level ARG method"),
            ("read_fraction", "share of the sample's reads kept (0.05 to 1)"),
            ("read_pairs_kept", "clean_pairs x read_fraction"),
            ("expected_richness", "genes expected at that share; at read_fraction 1 the number counted now "
                                  "(sequencing_depth arg_richness_<method>[[kmarvel|; for K-MARVEL the calls whose "
                                  "reported coverage reaches <<kmarvel_cov>> %]])"),
        ],
    },
    "taxonomy_long": {
        "title": "Taxonomy, long format",
        "description": "One row per sample and taxon[[sylph| (sylph: a genome)]] with abundance > 0.",
        "columns": SAMPLE_KEY + [
            ("taxon_id", "taxon identifier of the profiler[[sylph| (sylph: GTDB genome accession)]]"),
            ("<rank>", "lineage of the taxon (GTDB names keep their suffixes, e.g. Enterococcus_B)"),
            ("relative_abundance", "% of the profiled (classified) community[[sylph|; sylph: taxonomic abundance]]"),
            ("est_read_pairs", "read pairs assigned to the taxon[[sylph| (sylph: sequence_abundance / 100 x clean "
                               "read pairs)]]"),
            ("sequence_abundance", "sylph: % of all reads, unclassified included"),
            ("adjusted_ani, ani_5_95, true_cov, eff_lambda", "sylph containment ANI, its 5-95% interval (given at "
                                                             "low coverage only; blank = coverage high enough that "
                                                             "sylph reports no interval), estimated true coverage, "
                                                             "and effective lambda (a number, or HIGH)"),
            ("species_call_uncertain", "the lower bound of sylph's ANI interval is below 95%: the genome present may "
                                       "be a different species of the same genus"),
        ],
    },
    "taxonomy_<rank>_wide": {
        "title": "Taxonomy per rank, wide",
        "description": "Relative abundance (%) of each taxon of one rank (sum of its species), one column per sample; "
                       "each column sums to 100 over the classified community.",
        "columns": [("<rank>", "taxon name at this rank ('unassigned <rank>' when the lineage has none)"),
                    ("<sample>", "relative abundance %; 0 = not detected; NA_low_depth = not detected in a low-depth "
                                 "sample. A sample with no taxon detected (or no profiler output) has no column")],
    },
    "taxonomy_species_prevalence": {
        "title": "Species prevalence",
        "description": "Per species: in how many samples it is detected and how abundant it is, over the samples "
                       "with taxonomy output. Low-depth samples count only where the species is detected; they are "
                       "left out of the denominator. Taxa without a species name (pooled as 'unassigned species' in "
                       "taxonomy_species_wide) are not a species and are not listed, as in n_species.",
        "columns": [
            ("<rank>", "species name"),
            ("n_samples_detected", "samples where the species is detected"),
            ("n_samples_evaluable", "samples with taxonomy output where absence is informative (adequate depth), "
                                    "plus low-depth samples where the species is detected: the denominator of "
                                    "pct_samples_detected"),
            ("re:^n_.+_detected$", "number of <<group_by>> groups with at least one detection"),
            ("pct_samples_detected", "n_samples_detected / n_samples_evaluable x 100"),
            ("mean_abundance", "mean relative abundance % over the evaluable samples"),
            ("median_abundance_when_detected, max_abundance", "median over the samples where detected, and maximum, "
                                                              "relative abundance %"),
        ],
    },
    "watchlist": {
        "title": "Watchlist taxa",
        "description": "Relative abundance (%) of each watchlist taxon (the list is in the report's Methods): "
                       "species rows match the species, genus rows every species of the genus, GTDB suffixes "
                       "removed.",
        "columns": [("taxon, rank, note", "the watchlist entry and its source"),
                    ("matched_names", "profiler names that matched (GTDB names with suffixes)"),
                    ("n_samples_detected", "samples where the taxon is detected (blank when not evaluated)"),
                    ("<sample>", "relative abundance %; 0 = not detected; NA_low_depth = not detected in a "
                                 "low-depth sample; NA_not_evaluated = the profile stops above the taxon's "
                                 "rank[[kraken2| (Bracken run at genus level or above)]]. A sample with no taxon "
                                 "detected has no column")],
    },
    "arg_long": {
        "title": "ARG calls of the CARD-based methods, long format",
        "description": "[[kmarvel|Every K-MARVEL call]][[kmarvel&rgi| and every]][[!kmarvel|Every]][[rgi| CARD term "
                       "(ARO) RGI covers over at least <<rgi_cov>> % of its length]], one row per sample and ARO "
                       "(allele). The primary method's rows come first.",
        "columns": SAMPLE_KEY + [
            ("method", "the ARG method; the ARG matrices use the primary method only"),
            ("tier, category, tier_note", "pipeline-defined reporting tier from the tier rule table (1 high-concern "
                                          "acquired, 2 other acquired, 3 intrinsic/efflux/regulator, 4 mutation dependent), the rule's "
                                          "category and note"),
            ("gene", "allele numbers collapsed (KPC-2 -> KPC; OXA alleles -> their CARD OXA subgroup)"),
            ("aro_full_name, aro_id, gene_family, drug_class, resistance_mechanism, model",
             "CARD annotation of the ARO: name, accession, AMR gene family, drug classes (';' separated), resistance "
             "mechanism and CARD model type"),
            ("identity, median_kmer_depth", "[[kmarvel|K-MARVEL: identity of the assembled gene to the CARD "
                                            "reference (%) and the median k-mer depth]][[rgi|[[kmarvel|; ]]blank "
                                            "for RGI]]"),
            ("assembly_coverage", "[[kmarvel|K-MARVEL: % of the reference covered by the assembled "
                                  "gene]][[kmarvel&rgi|; ]][[rgi|RGI: % of the ARO's best-covered reference "
                                  "sequence covered by reads]]"),
            ("supporting_reads", "read pairs: [[kmarvel|K-MARVEL supporting read pairs]][[kmarvel&rgi|; ]][[rgi|RGI "
                                 "mapped reads / 2, summed over the ARO's reference sequences (fractional when the "
                                 "reads are odd)]]"),
            ("gene_length_nt", "reference length in nt: [[kmarvel|K-MARVEL, CARD reference protein x "
                               "3]][[kmarvel&rgi|; ]][[rgi|RGI, its best-covered reference sequence]]"),
            ("rpm, rpkm", "supporting read pairs per million clean read pairs; RPM per kb of gene_length_nt"),
            ("gene_rpkm", "RPKM of the gene in the sample, on its gene_representative row ([[kmarvel|K-MARVEL: the "
                          "best-supported allele]][[kmarvel&rgi|; ]][[rgi|RGI: summed over all the gene's AROs with "
                          "reads, those below the coverage cutoff included, see rgi_gene_read_pairs]])"),
            ("resistance_snp_status", "tier 4 only: [[kmarvel|card_snp_present (K-MARVEL found a mutation CARD lists "
                                      "for resistance), no_card_snp, no_snp_definition, not_checked (no list of "
                                      "CARD mutations was given)]][[kmarvel&rgi|, ]][[rgi|not_checked_rgi (RGI on "
                                      "the reads does not report mutations)]]. CARD lists some common polymorphisms (E. coli MarR "
                                      "Y137H), so card_snp_present is necessary, not sufficient, evidence of "
                                      "resistance"),
            ("resistance_snps_found", "the CARD resistance mutation(s) found"),
            ("kmer_blast_discordant", "[[kmarvel|K-MARVEL: its k-mer assignment and its BLAST best hit name "
                                      "different AROs[[rgi| (blank for RGI)]]]][[!kmarvel|blank: the tool that "
                                      "fills it did not run]]"),
            ("blast_predicted_aro_name", "[[kmarvel|K-MARVEL: the ARO of the BLAST best hit]][[!kmarvel|blank: the "
                                         "tool that fills it did not run]]"),
            ("gene_representative", "True for the row that represents the gene in the sample ([[kmarvel|K-MARVEL: "
                                    "the best-supported allele, as alleles of one gene share their "
                                    "reads]][[kmarvel&rgi|; ]][[rgi|RGI: the detected, best-covered ARO]]); "
                                    "matrices and figures use these rows only"),
            ("card_plasmid_associated", "CARD prevalence lists this ARO on NCBI plasmids"),
            ("candidate_hosts", "species detected in the same sample that CARD prevalence lists as carriers of this "
                                "ARO, with their abundance. Co-occurrence only: reads are not linked to a host"),
            ("rgi_mapped_reads", "RGI: mapped reads (mates counted separately) summed over the ARO's sequences"),
            ("rgi_best_ref", "RGI: source of the best-covered reference sequence (CARD, or WildCARD and the species "
                             "it came from)"),
            ("rgi_gene_coverage", "RGI: best coverage of any ARO of the gene"),
            ("rgi_gene_read_pairs", "RGI: read pairs of the gene, summed over all its AROs with reads (the read "
                                    "count behind gene_rpkm)"),
            ("rgi_kmer_hosts, rgi_host_check", "RGI k-mer pathogen of origin (top hosts, reads) and whether the top "
                                               "host is a watchlist taxon (watchlist_host, non_watchlist_host, "
                                               "genus_level_host, no_kmer_host, no_kmer_data)"),
            ("mutation_data", "[[kmarvel|K-MARVEL: every amino-acid difference from the reference (not only "
                              "resistance mutations)]][[!kmarvel|blank: the tool that fills it did not run]]"),
        ],
    },
    "arg_gene_rpkm": {
        "title": "ARG genes x samples (RPKM)",
        "description": "Primary ARG method: RPKM of each gene (gene_rpkm), one column per sample.",
        "columns": [("gene", "gene (allele numbers collapsed)"), ("tier, category", "tier and category (arg_long)"),
                    WIDE_CELL],
    },
    "arg_family_rpkm": {
        "title": "ARG gene families x samples (RPKM)",
        "description": "Primary ARG method: gene RPKM summed over each CARD AMR gene family.",
        "columns": [("gene_family", "CARD AMR gene family"), WIDE_CELL],
    },
    "arg_presence": {
        "title": "ARG presence / absence",
        "description": "Primary ARG method: 1 detected, 0 not detected, NA_low_depth / NA_not_run unknown.",
        "columns": [("gene", "gene"), ("tier", "tier"), WIDE_CELL],
    },
    "arg_drug_class_rpkm": {
        "title": "ARG drug classes x samples (RPKM)",
        "description": "Primary ARG method: gene RPKM per drug class, split by tier group. A multi-class gene counts in "
                       "each class, so the rows are not additive.",
        "columns": [("tier_group", "acquired (tiers 1-2), intrinsic/efflux (tier 3), or CARD mutation present "
                                   "(tier 4 rows with resistance_snp_status card_snp_present)"),
                    ("drug_class", "CARD drug class"), WIDE_CELL],
    },
    "arg_priority_panel": {
        "title": "Tier 1 genes x samples (RPKM)",
        "description": "Primary ARG method: the tier 1 (high-concern acquired) rows of arg_gene_rpkm. Header only "
                       "when the primary method found no tier 1 gene.[[comparison| Tier 1 genes found only by "
                       "another method are in arg_method_comparison.]]",
        "columns": [("gene", "gene"), ("category", "tier 1 category"), WIDE_CELL],
    },
    "group_arg_detection": {
        "title": "Tier 1-2 genes per group",
        "description": "Per <<group_by>> and tier 1-2 gene of the primary method: detections, and their pattern "
                       "over the samples in order.",
        "columns": [("re:.*", "")],  # replaced at run time: the first column is the --group-by column
    },
    "arg_method_comparison": {
        "title": "Read-level ARG methods, per sample and gene",
        "description": "Genes (alleles collapsed) detected by any read-level method on the samples the CARD-based "
                       "methods (<<kmarvel_rgi>>) ran on.[[args_oap_compared| ARGs-OAP is compared through "
                       "argNorm's mapping of its SARG hits to CARD AROs (detection only: its copies per cell are "
                       "not comparable with read pairs).]]",
        "columns": SAMPLE_KEY + [
            ("gene, tier, category, gene_family", "gene and its annotation"),
            ("detected_by", "the methods that detected the gene, joined by +"),
            ("detected_kmarvel, detected_rgi", "True when the method detected the gene[[rgi| (RGI: over at least "
                                               "<<rgi_cov>> % of its length)]]"),
            ("detected_args_oap", "True when at least <<min_hits>> ARGs-OAP read hits map to the gene with a "
                                  "Perfect, Strict or Manual argNorm mapping (Loose mappings never count); "
                                  "NA_not_run where ARGs-OAP did not run"),
            ("args_oap_read_hits", "ARGs-OAP filtered read hits (single reads) with a strong mapping to the gene"),
            ("kmarvel_read_pairs", "K-MARVEL supporting read pairs of the gene's best-supported allele"),
            ("rgi_read_pairs", "RGI read pairs of the gene, summed over its AROs (rgi_gene_read_pairs)"),
            ("rgi_gene_coverage", "best coverage of any RGI ARO of the gene (0 = RGI mapped no read to it)"),
            ("rgi_below_cutoff", "a K-MARVEL gene RGI saw with reads below the coverage cutoff: partial coverage, "
                                 "not absence"),
            ("rgi_best_ref, rgi_kmer_hosts, rgi_host_check", "as in arg_long[[rgi| (blank when RGI mapped no read)]]"),
        ],
    },
    "arg_method_overlap": {
        "title": "Read-level ARG method overlap counts",
        "description": "Distinct genes, and sample x gene detections, by the methods that found them: overall, per "
                       "tier and per category.",
        "columns": [("unit", "genes, or detections (sample x gene)"), ("level", "all, tier or category"),
                    ("group", "the tier or category (all for level all)"),
                    ("re:.+ (only|\\+ .+)$", "count found by that combination of methods only"),
                    ("re:K-MARVEL only, RGI below cutoff", "of the K-MARVEL-only count: RGI saw reads below its cutoff"),
                    ("total", "all genes / detections of the row")],
    },
    "arg_sarg_long": {
        "title": "ARGs-OAP (SARG) subtypes, long format",
        "description": "SARG subtypes found by ARGs-OAP, one row per sample and subtype. A sample's singletons are "
                       "added to its pairs.",
        "columns": SAMPLE_KEY + [
            ("sarg_type, sarg_subtype", "SARG type (antibiotic class, e.g. tetracycline) and subtype (type__gene "
                                        "group, e.g. tetracycline__tetQ)"),
            ("read_count", "reads assigned to the subtype (single reads; a read on a two- or three-component "
                           "reference counts 1/2 or 1/3)"),
            ("copies_per_cell", "SARG copies (each read weighted by aligned length / reference length) / ARGs-OAP "
                                "nCell (samples_qc args_oap_ncell); blank when nCell is 0"),
            ("copies_per_16S", "SARG copies / ARGs-OAP 16S copies (args_oap_n16S)"),
            ("ppm", "read_count per million single reads (ARGs-OAP nRead)"),
        ],
    },
    "arg_sarg_card": {
        "title": "ARGs-OAP hits mapped to CARD (argNorm)",
        "description": "One row per sample, SARG subtype, the CARD ARO argNorm maps its hits to and the cut-off of "
                       "that mapping (argNorm maps each SARG sequence, so one subtype's sequences can reach an ARO by "
                       "different cut-offs). Detection only: the abundance units are in arg_sarg_long.",
        "columns": SAMPLE_KEY + [
            ("sarg_type, sarg_subtype", "SARG type and subtype, as in arg_sarg_long"),
            ("aro_id, aro_name", "the CARD ARO and its name (argNorm's name when the CARD release used lacks the "
                                 "ARO)"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed, as in arg_long) and AMR gene family"),
            ("cut_off", "cut-off of argNorm's mapping: Perfect, Strict, Loose (often a homolog: no tier, never "
                        "a detection) or Manual (argNorm's curation)"),
            ("read_hits", "ARGs-OAP filtered read hits of the subtype mapped to the ARO (single reads)"),
            ("tier, category", "reporting tier and category of the CARD gene, by the same rule table as arg_long; "
                               "NA_loose_mapping for a Loose mapping, NA_aro_not_in_card_metadata for an ARO the "
                               "CARD release lacks, NA_no_card_metadata when no CARD metadata was given, "
                               "NA_no_aro_mapping for a hit argNorm maps to no ARO"),
            ("drug_classes", "CARD drug classes the ARO confers resistance to (argNorm), ';'-separated"),
            ("in_comparison", "True when the sample x gene counts as detected by ARGs-OAP (at least <<min_hits>> "
                              "Perfect, Strict or Manual hits)"),
        ],
    },
    "arg_sarg_type_cpc": {
        "title": "ARGs-OAP SARG types x samples (copies per cell)",
        "description": "Copies per cell summed over each SARG type's subtypes. Blank: the sample had no 16S or cell "
                       "estimate, so nothing was normalised.",
        "columns": [("sarg_type", "SARG type"), WIDE_CELL],
    },
    "arg_sarg_subtype_cpc": {
        "title": "ARGs-OAP SARG subtypes x samples (copies per cell)",
        "description": "Copies per cell of each SARG subtype. Blank as in arg_sarg_type_cpc.",
        "columns": [("sarg_type, sarg_subtype", "SARG type and subtype"), WIDE_CELL],
    },
    "arg_contig_mobile": {
        "title": "Contig ARGs on mobile elements",
        "description": "DeepARG genes on the assembled contigs, per assembly and ARG class, and how many lie on or "
                       "near a mobile element.[[genomad| geNomad's plasmid class also takes integrative conjugative "
                       "elements and transposon cargo (e.g. tetM, ermG-mefA, cfxA2), which it has no class for: 'on "
                       "plasmid' means a mobile-element contig, not necessarily a plasmid.]][[merge| A tool's "
                       "columns are blank for a batch where it did not run.]]",
        "columns": [
            ("assembly", "the assembly the contigs come from: a sample name[[coassembly|, coassembly, or a "
                         "co-assembly group's label]]"),
            ("batch", "the results directory (batch) the assembly came from[[merge|; read it with the assembly, as "
                      "two batches can have assemblies of the same name]]"),
            ("arg_class", "DeepARG predicted ARG class"),
            ("arg_genes", "ARG genes of the class on the assembly's contigs"),
            ("arg_genes_on_plasmid", "of those, genes on contigs geNomad calls plasmid"),
            ("arg_genes_on_virus", "genes on contigs geNomad calls virus (whole contig)"),
            ("arg_genes_in_provirus", "genes overlapping a provirus region geNomad found inside a contig"),
            ("pct_mobile", "% of arg_genes on a plasmid or virus contig or in a provirus (each gene counted once)"),
            ("arg_genes_viral_checkv_high", "CheckV: of the genes on virus contigs or in proviruses, those whose "
                                            "virus CheckV rates Complete or High-quality (>= 90 % complete); a gene "
                                            "in several proviruses counts once, at its best tier[[merge|; blank for "
                                            "a batch without CheckV]]"),
            ("arg_genes_viral_checkv_medium", "those whose virus CheckV rates Medium-quality (50-90 % complete)"),
            ("arg_genes_viral_checkv_low", "those whose virus CheckV rates Low-quality (< 50 % complete)"),
            ("arg_genes_viral_checkv_not_determined", "those CheckV could not rate (Not-determined: no reference "
                                                      "match or viral HMM to estimate completeness from), or with no "
                                                      "CheckV row; the four columns sum to arg_genes_on_virus + "
                                                      "arg_genes_in_provirus"),
            ("arg_genes_in_integron", "IntegronFinder: genes with at least half their length inside an integron "
                                      "(complete, In0 or CALIN)[[merge|; blank for a batch without IntegronFinder]]"),
            ("arg_genes_near_is", f"ISEScan: genes within {IS_NEAR_KB} of an IS element on the same contig, "
                                  "overlapping ones included[[merge|; blank for a batch without ISEScan]]"),
        ],
    },
    "arg_contig_is_elements": {
        "title": "IS elements on the ARG-bearing contigs (ISEScan)",
        "description": "ISEScan on the contigs of each assembly that carry an ARG gene "
                       "([[deeparg|DeepARG]][[deeparg&amrfinderplus| or ]][[amrfinderplus|AMRFinderPlus]]), not on "
                       "the whole assembly: its IS elements per family.",
        "columns": ASSEMBLY_KEY + [
            ("family", "IS family (ISEScan's ISfinder families)"),
            ("is_elements", "IS elements of the family on the ARG-bearing contigs"),
            ("complete, partial", "of those, complete (both ends found, or a single copy with a strong hit) and "
                                  "partial elements"),
            ("contigs", "ARG-bearing contigs with an element of the family"),
        ],
    },
    "metal_biocide_contig": {
        "title": "Metal and biocide resistance genes on the contigs",
        "description": "One row per gene of each assembly that AMRFinderPlus reports as a metal or biocide stress "
                       "gene (its own cutoffs), or whose best hit among the metal / biocide proteins of PanRes "
                       "passes the run's identity and coverage cutoffs. Metals and biocides are two classes: filter "
                       "on class to read one alone. These genes are in no ARG table, tier or count. A context "
                       "column (bin, mobile_class, integron_id, is_distance_bp) is present only when its tool "
                       "ran[[merge|, and blank for a batch where it did not; the report's metal and biocide section "
                       "names those batches]].",
        "columns": ASSEMBLY_KEY + [
            ("contig, gene_id, start, stop", "the contig, the Pyrodigal gene (<contig>_<n>; blank for an AMRFinderPlus "
                                             "call on no predicted gene) and its coordinates"),
            ("gene", "gene name: AMRFinderPlus's symbol when it reports the gene, else PanRes's display name"),
            ("class", "metal, biocide or metal+biocide (a gene with both counts in each class)"),
            ("also_drug", "1 when PanRes also lists the gene as an antimicrobial resistance gene; blank for a gene "
                          "only AMRFinderPlus reports"),
            ("compound", "';'-separated: PanRes's metals (element names) and biocide classes as it writes them, then "
                         "AMRFinderPlus's class when PanRes does not name it (in PanRes's spelling: its metals are "
                         "the same element names, QUATERNARY AMMONIUM is Quaternary_Ammonium_Compounds_(Qacs)). For "
                         "an also_drug gene PanRes lists its drug classes here too"),
            ("found_by", "amrfinderplus, panres or both"),
            ("identity", "% identity: of the PanRes alignment when PanRes found the gene, else AMRFinderPlus's"),
            ("panres_id, panres_gene, panres_identity, panres_coverage",
             "the best PanRes protein, its gene name, the alignment's % identity and the % of the PanRes protein "
             "it covers"),
            ("panres_ecoli_homolog", "1 when PanRes flags the protein as a homolog of an Escherichia coli K-12 "
                                     "gene: usually a chromosomal housekeeping gene of Enterobacteriaceae. Such "
                                     "genes are kept and marked, not removed"),
            ("panres_source", "the databases PanRes took the gene from"),
            ("amrfinderplus_symbol, amrfinderplus_name, amrfinderplus_subtype, amrfinderplus_class, "
             "amrfinderplus_subclass", "AMRFinderPlus's gene symbol and name, METAL or BIOCIDE, and its class and "
                                       "subclass (for example ARSENIC / ARSENITE)"),
            ("amrfinderplus_method, amrfinderplus_identity, amrfinderplus_coverage",
             "how AMRFinderPlus found it (EXACTP, BLASTP, HMM, ...), % identity to and % coverage of its reference"),
            ("bin", "the refined bin of the contig (binning); blank for an unbinned contig"),
            ("mobile_class, plasmid_score, virus_score, provirus",
             "geNomad: plasmid, virus or chromosome call of the contig, its scores, and the provirus regions the "
             "gene overlaps"),
            ("integron_id, integron_type", "IntegronFinder: the integrons that hold at least half the gene, and "
                                           "their type (complete, In0, CALIN)"),
            ("is_nearest_family, is_nearest_type, is_distance_bp",
             "ISEScan: the nearest IS element on the contig, complete or partial, and its distance in bp (0 = "
             "overlapping); blank when the contig has none"),
            ("is_arg, arg_called_by", "1 when an ARG tool calls this same gene an ARG, and the tools that do"),
            ("contig_other_arg_genes, contig_other_args", "the other genes of the contig an ARG tool calls: their "
                                                          "number and names"),
            ("arg_tools", "the contig ARG tools whose calls were read, so that 'no ARG' can be told from a tool "
                          "that did not run"),
        ],
    },
    "metal_biocide_cooccurrence": {
        "title": "Metal and biocide resistance genes on contigs with an ARG",
        "description": "The rows of metal_biocide_contig whose contig also carries a gene an ARG tool calls. Many "
                       "biocide genes are multidrug efflux pumps that the ARG tools call themselves: such a gene "
                       "is kept and marked (is_arg = 1) but is not co-occurrence. Count cooccurs_with_arg = 1 for "
                       "the genes that share a contig with a different ARG gene. A contig is a lower bound of "
                       "linkage: genes on one replicon can lie on different contigs.",
        "columns": ASSEMBLY_KEY + [
            ("contig, gene_id, gene, class, compound, found_by", "as in metal_biocide_contig"),
            ("is_arg, arg_called_by", "1 when an ARG tool calls this same gene an ARG, and the tools that do"),
            ("cooccurs_with_arg", "1 when the gene is not itself called an ARG and another gene of its contig is"),
            ("contig_other_arg_genes, contig_other_args", "the other ARG genes of the contig: number and names"),
            ("arg_tools", "the contig ARG tools whose calls were read"),
            ("bin, mobile_class, integron_id, integron_type, is_nearest_family, is_distance_bp",
             "as in metal_biocide_contig, when the tools ran"),
        ],
    },
    "metal_biocide_mags": {
        "title": "Metal and biocide resistance genes per MAG",
        "description": "One row per refined MAG and metal / biocide resistance gene: the genes of "
                       "metal_biocide_contig whose contig is in a bin. Binners often leave plasmids and other "
                       "mobile elements out of a bin, so a MAG's list is a lower bound. These genes are in no ARG "
                       "table, tier or count.",
        "columns": ASSEMBLY_KEY + [
            ("bin", "the refined bin (MAG), as in mags"),
            ("mag_tier", "the MAG's MIMAG quality tier (mags quality_tier)"),
            ("mag_phylum, mag_family, mag_genus, mag_species", "the MAG's GTDB-Tk classification at those ranks "
                                                               "(mags); blank when GTDB-Tk gave none"),
            ("cluster", "the MAG's dereplication cluster (mag_clusters); blank for a MAG that was not clustered"),
            ("contig, gene_id, gene, class, also_drug, compound, found_by, identity", "as in metal_biocide_contig"),
            ("mobile_class, integron_id, integron_type, is_nearest_family, is_distance_bp",
             "as in metal_biocide_contig, when the tools ran"),
            ("is_arg", "1 when an ARG tool calls this same gene an ARG"),
        ],
    },
    "metal_biocide_contig_identity": {
        "title": "Genes by identity to the nearest PanRes metal / biocide protein",
        "description": "Per assembly and class, the genes whose best PanRes hit covers at least min_coverage % of "
                       "the PanRes protein, by the hit's identity. The bands are fixed (50-70, 70-90, >=90) and "
                       "count every such hit; metal_biocide_contig holds only the genes at or above the run's "
                       "identity cutoff (min_identity). Hits below it are distant homologs whose function was not "
                       "verified.",
        "columns": ASSEMBLY_KEY + [
            ("class", "metal or biocide (a metal+biocide protein counts in both)"),
            ("identity_band", "50-70, 70-90 or >=90 (% identity of the best hit)"),
            ("genes", "genes in the band"),
            ("min_coverage", "the coverage cutoff of the run (% of the PanRes protein)"),
            ("min_identity", "the run's identity cutoff (%) for the genes of metal_biocide_contig[[merge|; blank "
                             "for a batch whose results do not state it]]"),
        ],
    },
    "metal_biocide_read_long": {
        "title": "Metal and biocide resistance genes in the reads",
        "description": "One row per sample and PanRes metal / biocide protein with reads: ARGs-OAP with those "
                       "proteins as its database (a read counts at identity >= 80 %, >= 25 amino acids, e-value <= "
                       "1e-7). Class totals per sample are in samples_qc. A gene of class metal+biocide counts in "
                       "both classes, and a gene with several compounds in each of them, so compound totals do not "
                       "add up to the class total. A sample without a row has no read on these proteins, was not "
                       "normalised, or was not run: metal_biocide_read_status in samples_qc says which. Never "
                       "merged with the ARG tables or the contig-level metal / biocide genes.",
        "columns": SAMPLE_KEY[:1] + [
            ("batch", "the results directory the sample comes from"),
            ("panres_id", "the PanRes protein the reads were assigned to"),
            ("gene", "its gene name in PanRes (two proteins can share a name)"),
            ("class", "metal, biocide or metal+biocide"),
            ("also_drug", "1 when PanRes also lists the gene as an antimicrobial resistance gene (multidrug "
                          "efflux pumps and their regulators, mostly)"),
            ("compound", "the metals (element names) and biocide classes PanRes gives the gene, ';'-separated, in "
                         "the spelling of metal_biocide_contig"),
            ("hits", "reads assigned to the protein (pairs and singletons; each mate counts)"),
            ("copies_per_cell", "sum over those reads of aligned length / protein length, divided by ARGs-OAP's "
                                "cell estimate (blank without one)"),
            ("copies_per_16S", "the same sum divided by ARGs-OAP's 16S copy estimate"),
        ],
    },
    "contig_integrons": {
        "title": "Integrons on the contigs (IntegronFinder)",
        "description": "IntegronFinder on each assembly's contigs: complete integrons (an integrase and attC "
                       "sites), In0 (an integrase without attC sites) and CALIN (clusters of attC sites without an "
                       "integrase). A CALIN with two weak attC sites is a candidate, not a confirmed integron "
                       "remnant.[[contig_arg| The ARG genes inside an integron are counted in arg_contig_mobile.]]",
        "columns": ASSEMBLY_KEY + [
            ("integrons_complete", "complete integrons"),
            ("integrons_in0", "In0: an integron integrase without attC sites"),
            ("integrons_calin", "CALIN: clusters of attC sites without an integrase"),
            ("contigs_with_integron", "contigs with at least one of them"),
        ],
    },
    "function_read_long": {
        "title": "Read-level functional profile, long format",
        "description": "Functional profile of the reads, one row per sample and term. The terms of one ontology do "
                       "not add up to the annotated reads (a gene can carry several terms).",
        "columns": SAMPLE_KEY + [
            ("backend", "the tool that made the profile"),
            ("ontology", "the ontology of the term[[woltka| (ko, ec, cog = COG functional category letters, pfam, "
                         "metacyc)]][[superfocus| (seed_level1 to seed_level3)]][[humann| (ko, ec, metacyc)]]"),
            ("accession, term_description", "term and its name (blank where there is none)"),
            ("abundance_cpge", "CPGE: reads per kb per genome equivalent (see the units list). Blank without a "
                               "MicrobeCensus estimate[[superfocus| and for SUPER-FOCUS]]"),
            ("abundance_native, native_unit", "abundance in the tool's own unit ([[woltka,superfocus|reads, mates "
                                              "counted separately and fractional for multi-hit reads]][[humann|RPK, "
                                              "mates counted separately]])"),
        ],
    },
    "function_read_<ontology>": {
        "title": "Read-level functional profile per ontology, wide",
        "description": "One row per term, one column per sample, in the unit named in the table's title. Rows "
                       "sorted by mean abundance.",
        "columns": [("accession", "term"), ("description", "term name (COG categories named from NCBI COG)"),
                    ("<sample>", "abundance; 0 = term not found; NA_no_ags = no genome-equivalent estimate for the "
                                 "sample, so no CPGE; NA_low_depth / NA_not_run as in the other wide tables")],
    },
    "arg_gene_rpkg": {
        "title": "ARG genes x samples (RPKG)",
        "description": "arg_gene_rpkm per genome equivalent: supporting read pairs per kb of gene per genome "
                       "equivalent (an estimate of cells), so samples of different average genome size compare.",
        "columns": [("gene", "gene (allele numbers collapsed)"), ("tier, category", "tier and category (arg_long)"),
                    WIDE_RPKG],
    },
    "arg_family_rpkg": {
        "title": "ARG gene families x samples (RPKG)",
        "description": "arg_family_rpkm per genome equivalent.",
        "columns": [("gene_family", "CARD AMR gene family"), WIDE_RPKG],
    },
    "arg_drug_class_rpkg": {
        "title": "ARG drug classes x samples (RPKG)",
        "description": "arg_drug_class_rpkm per genome equivalent. A multi-class gene counts in each "
                       "class, so the rows are not additive.",
        "columns": [("tier_group", "acquired (tiers 1-2), intrinsic/efflux (tier 3), or CARD mutation present "
                                   "(tier 4 rows with resistance_snp_status card_snp_present)"),
                    ("drug_class", "CARD drug class"), WIDE_RPKG],
    },
    "assembly_stats": {
        "title": "Assemblies",
        "description": "One row per assembly (MEGAHIT): statistics of all its contigs, and how many passed the "
                       "length filter that every contig-based step uses. MEGAHIT is not reproducible run to run: "
                       "the same reads give slightly different contigs.",
        "columns": ASSEMBLY_KEY + [
            ("assembly_mode", "assembly (one per sample) or coassembly (several samples pooled)"),
            ("contigs, assembly_length_mb", "contigs MEGAHIT wrote and their total length (Mb)"),
            ("n50_kb, l50", "N50 (kb): half of the assembly is in contigs at least this long; L50: how many contigs "
                            "that takes"),
            ("max_contig_kb", "longest contig (kb)"),
            ("gc_pct", "GC content of the contigs (%)"),
            ("min_contig_length_bp, contigs_kept, pct_contigs_kept", "length filter (bp) and the contigs it kept, "
                                                                     "as a number and % of contigs"),
        ],
    },
    "assembly_read_use": {
        "title": "Reads on the assembly",
        "description": "Per sample, the share of its reads on the contigs of its assembly and on their predicted "
                       "genes. Reads not on contigs are outside every contig-based table. NA_not_run when the reads "
                       "on genes were not counted.",
        "columns": SAMPLE_KEY + [
            ("assembly", "the assembly the sample's reads were aligned to: the sample itself[[coassembly|, "
                         "coassembly, or its co-assembly group's label]]"),
            ("pct_reads_on_contigs", "% of the sample's reads (mates counted separately) aligned to a filtered contig"),
            ("pct_reads_on_genes", "% of its reads (mates counted separately) assigned to a predicted gene"),
        ],
    },
    "mags": {
        "title": "MAGs (refined bins)",
        "description": "One row per refined MAG: CheckM2 quality, MIMAG tier, GTDB-Tk lineage[[mag_functional| and "
                       "Bakta's rRNA, tRNA and gene counts]]. A MAG here is a refined bin, whatever its quality "
                       "tier, and is named in the column bin of every table. One species can appear once per "
                       "sample: this table is not dereplicated[[dereplication| (see mag_clusters)]].",
        "columns": ASSEMBLY_KEY + [
            ("bin", "MAG name in its assembly (binette_binN)"),
            ("binner", "binette (refinement of >= 2 binners) or the single binner"),
            ("completeness_pct, contamination_pct", "CheckM2 estimates (%)"),
            ("checkm2_model", "CheckM2 model behind the completeness (specific neural network or general gradient "
                              "boost)"),
            ("genome_size_mb, contigs, contig_n50_kb, gc_pct, coding_density", "CheckM2: MAG size (Mb), contigs, "
                                                                               "contig N50 (kb), GC (%), coding "
                                                                               "density"),
            ("quality_tier", "MIMAG (Bowers et al. 2017): high = completeness > 90, contamination < 5, 23S + 16S + "
                             "5S rRNA and >= 18 tRNA amino acids; medium = completeness >= 50, contamination < 10; "
                             "low = the rest"),
            ("tier_basis", "checkm2_rrna_trna: rRNA and tRNA genes were checked; checkm2_only: they were not, so "
                           "the MAG is at most medium"),
            ("gunc_pass", "GUNC: true, or false for a likely chimera (clade_separation_score > 0.45 at the level "
                          "where the MAG's genes split the most); blank when GUNC could not score it (fewer than 11 "
                          "genes mapped to its reference). quality_tier does not use it"),
            ("clade_separation_score", "GUNC's CSS (0-1) at that level: how cleanly the MAG's genes separate into "
                                       "clades by contig; high = genes of different lineages on different contigs"),
            ("contamination_portion", "GUNC: share of the mapped genes outside the MAG's main clade at that level"),
            ("reference_representation_score", "GUNC's RRS (0-1): how close the MAG is to GUNC's reference genomes; "
                                               "low values (a lineage the reference lacks) make the score unreliable"),
            ("domain, phylum, class, order, family, genus, species", "GTDB-Tk classification (GTDB names; blank where "
                                                                    "it stops)"),
            ("gtdb_closest_reference", "GTDB-Tk's closest reference genome (blank when there is none)"),
            ("rrna_16s, rrna_23s, rrna_5s", "Bakta found the rRNA gene (truncated genes at a contig end count)"),
            ("trna_aa_types", "standard amino acids with a Bakta tRNA (pseudo tRNAs not counted)"),
            ("cds, pct_hypothetical, crispr_arrays", "Bakta: coding sequences, % of them hypothetical proteins, CRISPR "
                                                     "arrays"),
        ],
    },
    "mag_abundance": {
        "title": "MAG depth per sample",
        "description": "Read depth of each MAG in each sample and the share of the sample's sequenced bases it "
                       "holds. The depth is the mean of its contigs' depths weighted by contig length (alignments "
                       "at >= 97 % identity, contig ends trimmed).[[!coassembly| A MAG has a row for its own sample "
                       "only.]][[coassembly| A co-assembly's MAG has a row per sample of its co-assembly; a "
                       "per-sample assembly's MAG, for its own sample only.]]",
        "columns": [
            ("assembly", "the assembly the MAG comes from: a sample name[[coassembly|, coassembly, or a co-assembly "
                         "group's label]]"),
            ("batch", "the results directory (batch)"),
            ("bin", "MAG name (mags)"),
            ("sample", "sample whose reads give the depth"),
            ("<metadata>", "columns of the sample metadata table"),
            ("mean_depth_x", "mean read depth on the MAG's contigs (raw, not normalised)"),
            ("pct_sample_bases", "depth x MAG size / bases sequenced in the sample x 100: comparable between "
                                 "samples, unlike raw depth"),
        ],
    },
    "mag_clusters": {
        "title": "Run-level MAG clusters",
        "description": "galah's clusters of the run's refined MAGs at ani_pct average nucleotide identity, one row "
                       "per clustered MAG. The representative of a cluster is its MAG with the highest completeness "
                       "- 5 x contamination. MAGs outside the run's completeness and contamination limits are in no "
                       "cluster. The clusters cover one run's samples only[[merge|: each batch keeps its own, and "
                       "the same species has different cluster names in two batches]].",
        "columns": [
            ("batch", "the results directory (batch); clusters never span batches"),
            ("cluster", "the cluster's representative, as <assembly>_<bin>"),
            ("assembly", "the assembly the MAG comes from: a sample name[[coassembly|, coassembly, or a co-assembly "
                         "group's label]]"),
            ("bin", "MAG name (mags)"),
            ("is_representative", "True for the cluster's representative"),
            ("cluster_size", "MAGs in the cluster (1: a genome binned in one assembly only)"),
            ("ani_pct", "the ANI (%) galah clustered at (95 ~ species, 99 ~ strain)"),
        ],
    },
    "mag_cluster_abundance": {
        "title": "Run-level MAG clusters per sample",
        "description": "CoverM on the clusters' representatives with each sample's read pairs (reads at >= 97 % "
                       "identity), every representative in every sample of the run. A read counts once, on the "
                       "representative it maps best to. Unlike mag_abundance (each MAG against its own assembly), "
                       "these values compare one set of genomes across the run's samples.",
        "columns": [
            ("cluster", "the cluster's representative, <assembly>_<bin> (mag_clusters)"),
            ("batch", "the results directory (batch)"),
            ("assembly", "the representative's assembly"),
            ("bin", "the representative's MAG name (mags)"),
            ("sample", "sample whose reads were mapped"),
            ("<metadata>", "columns of the sample metadata table"),
            ("relative_abundance_pct", "CoverM relative abundance: % of the sample's reads on the representative "
                                       "(the reads on no representative are the rest)"),
            ("mean_depth_x", "CoverM mean read depth over the representative's bases"),
            ("trimmed_mean_x", "CoverM mean depth without the 5 % highest- and lowest-covered positions"),
            ("covered_fraction", "share of the representative's bases covered by at least one read (0-1)"),
        ],
    },
    "arg_contig_long": {
        "title": "Contig ARGs with their taxon and bin",
        "description": "One row per DeepARG hit on an assembled contig, with the contig's Metabuli taxon[[binning|, "
                       "bin]][[genomad|, geNomad class]]. The ARG and the taxon are on one contig, which is "
                       "evidence of linkage. Counts are genes on contigs, not read abundances; ARGs of low-coverage "
                       "or unassembled genomes are missing. DeepARG calls are predictions: many have < 80 % "
                       "identity to their reference.",
        "columns": ASSEMBLY_KEY + [
            ("contig, contig_length_bp", "contig name and length"),
            ("contig_depth_x", "mean read depth of the contig (raw[[coassembly|; under co-assembly pooled over all "
                               "samples]])"),
            ("arg_gene, arg_class", "DeepARG ARG and its predicted class"),
            ("deeparg_probability, identity_pct", "DeepARG probability and % identity to the best SARG-DeepARG hit"),
            ("host_rank, host_taxon", "lowest of the seven ranks Metabuli reached for the contig and its name "
                                      "(unclassified when none)"),
            ("phylum, genus, species", "Metabuli's phylum, genus and species of the contig (NCBI names)"),
            ("taxonomy_score", "Metabuli's score of the call"),
            ("bin, mag_tier, bin_gtdb_species", "MAG the contig is binned in, its MIMAG tier (mags) and GTDB species; "
                                                "blank for unbinned contigs"),
            ("mobile_class", "[[genomad|geNomad: ]]chromosome, plasmid or virus (blank when the contigs were not "
                             "classified)"),
        ],
    },
    "arg_contig_hosts": {
        "title": "Contig ARGs per host taxon",
        "description": "ARG genes on contigs per assembly, ARG class and host: the contig's genus, or the lowest rank "
                       "above it that Metabuli reached (unclassified when none). Gene counts, not abundances.",
        "columns": ASSEMBLY_KEY + [
            ("arg_class", "DeepARG predicted ARG class"),
            ("host_rank, host_taxon", "rank (genus or above) and name of the host"),
            ("arg_genes, arg_contigs", "ARG genes of the class on contigs of the host, and those contigs"),
            ("on_mag", "of the genes, those on a binned contig"),
            ("on_mobile", "of the genes, those on a plasmid or virus contig[[genomad| (geNomad)]]"),
        ],
    },
    "arg_contig_abundance": {
        "title": "Contig ARG genes per sample",
        "description": "Each DeepARG gene's read abundance in each sample, from the reads on its predicted "
                       "gene.[[coassembly| Under co-assembly, one row per gene and sample.]]",
        "columns": SAMPLE_KEY + [
            ("assembly", "the assembly the gene was predicted on: a sample name[[coassembly|, coassembly, or a "
                         "co-assembly group's label]]"),
            ("gene_id, contig", "Pyrodigal gene and its contig"),
            ("arg_gene, arg_class", "DeepARG ARG and its predicted class"),
            ("count", "reads assigned to the gene (mates counted separately)"),
            ("tpm", "transcripts-per-million style share of the sample's reads on predicted genes (TPM in the "
                    "units list)"),
            ("cpge", "CPGE: reads per kb per genome equivalent (see the units list); blank without a MicrobeCensus "
                     "estimate"),
        ],
    },
    "arg_deeparg_card": {
        "title": "DeepARG contig hits mapped to CARD (argNorm)",
        "description": "One row per DeepARG hit on an assembly's genes (contig- and bin-level ARGs come from the "
                       "same hits), with the CARD ARO argNorm maps its best hit to, the CARD gene and tier. A bin "
                       "hit is a row whose bin is set.",
        "columns": ASSEMBLY_KEY + [
            ("contig, gene_id", "contig and Pyrodigal gene"),
            ("arg_gene, arg_class", "DeepARG ARG and its predicted class, as in arg_contig_long"),
            ("best_hit", "DeepARG's best database hit, the sequence argNorm maps"),
            ("aro_id, aro_name", "the CARD ARO argNorm maps the hit to, and its name"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed) and AMR gene family"),
            ("cut_off", "cut-off of argNorm's mapping: Perfect, Strict, Loose (often a homolog: no tier) or Manual "
                        "(argNorm's curation)"),
            ("tier, category", "reporting tier and category of the CARD gene; an NA_ code says why there is none"),
            ("drug_classes", "CARD drug classes the ARO confers resistance to (argNorm), ';'-separated"),
            ("bin", "the contig's MAG; blank when the contig is in none"),
        ],
    },
    "arg_contig_amrfinderplus": {
        "title": "Contig ARGs found by AMRFinderPlus, mapped to CARD (argNorm)",
        "description": "One row per ARG gene AMRFinderPlus calls on an assembly's contigs, with the CARD ARO "
                       "argNorm maps it to, the CARD gene and tier, and whether DeepARG calls the same gene. Allele "
                       "names (e.g. blaMUN-1) come from the nucleotide search.",
        "columns": ASSEMBLY_KEY + [
            ("contig, gene_id", "contig and Pyrodigal gene; gene_id is blank for a call on no predicted gene"),
            ("element_symbol, element_name", "AMRFinderPlus gene or allele symbol and its name"),
            ("amr_class, amr_subclass", "AMRFinderPlus drug class and subclass (its own vocabulary, upper case)"),
            ("method", "how AMRFinderPlus called it: ALLELEX / EXACTX / EXACTP (an exact or allele match), "
                       "BLASTX / BLASTP, PARTIAL*, HMM"),
            ("identity_pct, coverage_pct", "identity to and coverage of the closest reference (%)"),
            ("accession", "the closest reference protein"),
            ("aro_id, aro_name", "the CARD ARO argNorm maps the hit to, and its name"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed) and AMR gene family"),
            ("cut_off", "cut-off of argNorm's mapping: Perfect, Strict, Loose (often a homolog: no tier) or Manual "
                        "(argNorm's curation)"),
            ("tier, category", "reporting tier and category of the CARD gene (an NA_ code says why there is none); "
                               "a gene another method also finds keeps that method's tier"),
            ("drug_classes", "CARD drug classes the ARO confers resistance to (argNorm), ';'-separated"),
            ("found_by_deeparg", "DeepARG calls the same gene"),
            ("found_by_rgi", "RGI calls the same gene[[merge|; blank for a batch where it did not run on the "
                             "contigs]]"),
            ("mobile_class", "geNomad's class of the contig"),
            ("integron_id, integron_type", "the integron the gene lies in, and its type"),
            ("is_nearest_family, is_distance_bp", "the nearest IS element on the contig and its distance in bp, 0 "
                                                  "when they overlap"),
            ("bin", "the contig's MAG; blank when the contig is in none"),
        ],
    },
    "arg_contig_rgi": {
        "title": "Contig ARGs found by RGI (CARD)",
        "description": "One row per gene RGI calls on an assembly's contigs (Perfect and Strict hits), with its "
                       "CARD ARO, gene and tier, and whether the other contig ARG tools call the same gene. A "
                       "Strict hit passes the model's curated bit-score cutoff, which says nothing about identity: "
                       "check identity_pct before reading a hit as the named gene.",
        "columns": ASSEMBLY_KEY + [
            ("contig, gene_id", "contig and Pyrodigal gene"),
            ("aro_id, aro_name", "the CARD ARO of RGI's best hit and its name (the allele, e.g. CTX-M-15)"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed, as in arg_long) and AMR gene family"),
            ("cut_off", "Perfect (identical to the CARD reference over its whole length) or Strict (bit score at "
                        "or above the model's cutoff)"),
            ("identity_pct, coverage_pct", "identity to the CARD reference (%) and the protein's length as a "
                                           "percentage of the reference's"),
            ("model_type", "CARD detection model (protein homolog, protein variant, protein overexpression model)"),
            ("snps", "the resistance mutations RGI found in the protein (variant and overexpression models); blank "
                     "otherwise"),
            ("resistance_mechanism", "CARD resistance mechanism, ';'-separated"),
            ("drug_classes", "CARD drug classes, ';'-separated"),
            ("tier, category", "reporting tier and category; a gene another method also finds keeps that method's "
                               "tier"),
            ("found_by_deeparg", "DeepARG calls the same gene"),
            ("found_by_amrfinderplus", "AMRFinderPlus calls the same gene[[merge|; blank for a batch where it did "
                                       "not run]]"),
            ("mobile_class", "geNomad's class of the contig"),
            ("integron_id, integron_type", "the integron the gene lies in, and its type"),
            ("bin", "the contig's MAG; blank when the contig is in none"),
        ],
    },
    "arg_contig_method_overlap": {
        "title": "Contig ARG genes by the tools that find them",
        "description": "Per assembly, the ARG genes of the contig table by the contig ARG tools that call them (the "
                       "same Pyrodigal gene), with each tool's class. The tools' classes are different vocabularies "
                       "and are kept apart.[[merge| Batches with DeepARG alone are left out.]]",
        "columns": ASSEMBLY_KEY + [
            ("found_by", "[[!rgi_contig|both, deeparg_only or amrfinderplus_only]][[rgi_contig|the tools that call "
                         "the gene, joined by '+'[[merge|; both, deeparg_only or amrfinderplus_only for a batch "
                         "without RGI on the contigs]]]]"),
            ("deeparg_class", "DeepARG's predicted class (blank when DeepARG does not call the gene)"),
            ("amrfinderplus_class", "AMRFinderPlus' class (blank when it does not call the gene)"),
            ("rgi_drug_class", "RGI's CARD drug classes, ';'-separated (blank when RGI does not call the gene)"),
            ("arg_genes", "ARG genes"),
        ],
    },
    "arg_mag_long": {
        "title": "ARG genes of MAGs and their clusters",
        "description": "One row per DeepARG gene on a contig of a MAG, and its MMseqs2 cluster at 90, 95, 99 and "
                       "100 % identity. A cluster is named after its representative gene; genes of one cluster "
                       "share that sequence identity.",
        "columns": ASSEMBLY_KEY + [
            ("bin", "MAG (mags)"),
            ("gene_id", "Pyrodigal gene"),
            ("arg_gene, arg_class", "DeepARG ARG and its predicted class"),
            ("cluster_90, cluster_95, cluster_99, cluster_100", "cluster at each identity, as "
                                                                "<assembly>:<bin>:<representative_gene>"),
        ],
    },
    "arg_cluster_sharing": {
        "title": "ARG clusters shared by MAGs",
        "description": "Clusters at 90 % identity found in more than one MAG. The same ARG sequence in MAGs of "
                       "different samples or taxa is consistent with transfer but not evidence of it on its own. Only "
                       "ARGs on binned contigs are here.",
        "columns": [
            ("cluster", "cluster (arg_mag_long cluster_90)"),
            ("batch", "results directory (clusters are made within one run)"),
            ("arg_gene, arg_class", "DeepARG ARGs and classes of the members"),
            ("n_mags, n_assemblies", "MAGs and assemblies holding the cluster"),
            ("mags", "the MAGs, as <assembly>:<bin>"),
        ],
    },
    "function_contig_long": {
        "title": "Contig-level functional profile, long format",
        "description": "Functional profile of the assemblies' predicted genes, one row per sample and term. A gene "
                       "with two terms of an ontology counts fully for each, so an ontology's terms add up to more "
                       "than the genes.[[read_functional| Never merged with the read-level profile "
                       "(function_read_*).]]",
        "columns": SAMPLE_KEY + [
            ("backend", "the tool the term comes from"),
            ("ontology", "ko, cog (COG category letters), ec, pfam (Pfam names), cazy (from eggNOG), cazy_dbcan "
                         "(from dbCAN)"),
            ("accession, term_description", "term and its name: KO from KEGG (the KofamKOALA list of " + KO_LIST_DATE + "; "
                                             "blank for a KO the list lacks), COG categories from NCBI COG, eggNOG "
                                             "CAZy families from eggNOG; blank for EC, Pfam and dbCAN"),
            ("abundance_tpm", "TPM: RPK_i = count_i / (length_i / 1000); TPM_i = RPK_i / (sum over all j of RPK_j) * "
                              "1e6, summed over the term's genes. The share of the sample's functional pool, relative "
                              "to reads on predicted genes (pct_reads_on_genes); compositional"),
            ("abundance_cpge", "CPGE: reads per kb per genome equivalent, CPGE_i = RPK_i / genome_equivalents (CPGE "
                               "in the units list). Not compositional; blank without a MicrobeCensus estimate"),
        ],
    },
    "function_contig_<ontology>": {
        "title": "Contig-level functional profile per ontology, wide",
        "description": "One row per term, one column per sample, in the unit named in the table's title. Rows "
                       "sorted by mean abundance.[[read_functional| Not comparable row by row with "
                       "function_read_<ontology>: other genes, other reads, other units.]]",
        "columns": [("accession", "term"), ("description", "term name (KO, from KEGG's list of " + KO_LIST_DATE + "; COG "
                                                            "categories; eggNOG CAZy families; blank for EC, Pfam "
                                                            "and dbCAN, and for a KO the list lacks)"),
                    ("<sample>", "abundance; 0 = term not found; NA_no_ags = no genome-equivalent estimate for the "
                                 "sample, so no CPGE; NA_low_depth / NA_not_run as in the other wide tables")],
    },
}


# The further profilers of this summary (--taxonomic_profiler as a list; roadmap Phase 34c), set by
# results_summary.py before any table is documented: [(profiler, database label)]. Empty with one profiler, so
# its documents are those of before the option took a list.
FURTHER_PROFILERS = []
_PROFILER_TABLE = re.compile(r"(taxonomy|watchlist)_(kraken2|sourmash|sylph|motus)(?:_(.+))?")
# mOTUs in this summary (roadmap Phase 34d), set by results_summary.py before any table is documented: its
# columns and wording are documented only when it ran, so the documents of a summary without it do not change
MOTUS = {"ran": False, "primary": False}
MOTUS_CLASSIFIED = ("share of the marker-gene inserts mOTUs assigned to a mOTU (1 minus the share of its "
                    "unassigned row). Not a share of reads, and not comparable with another profiler's "
                    "classified fraction")
MOTUS_COLUMNS = {
    "inserts": ("motus_marker_inserts", "mOTUs: marker-gene inserts the sample's profile rests on. mOTUs uses only "
                                        "reads on its marker genes, a small share of a sample's reads: a profile on "
                                        "few inserts is low-confidence, so compare this count between samples "
                                        "before comparing their profiles"),
    "count": ("motus_count", "mOTUs: the mOTU's own count (scaled marker-gene inserts unless the run chose another "
                             "mode). Not read pairs; the unassigned row is not a taxon and is left out"),
}


# samples_qc's class totals and status of --metal_biocide_reads (roadmap Phase 36c, 36d) and the mags counts of
# --metal_biocide_mags (36d): documented only when the stage ran, so the data dictionary of a run without the
# flags is as before
METAL_BIOCIDE = {"reads": False, "mags": False}
METAL_BIOCIDE_READ_COLUMNS = [
    ("metal_copies_per_cell, biocide_copies_per_cell", "summed copies per cell of the metal and of the biocide "
                                                       "resistance genes found in the reads "
                                                       "(metal_biocide_read_long; a gene of class metal+biocide "
                                                       "counts in both); 0 when none was found, blank when the "
                                                       "stage did not run on the sample or ARGs-OAP had no 16S or "
                                                       "cell estimate"),
    ("metal_copies_per_16S, biocide_copies_per_16S", "the same totals per 16S rRNA gene copy"),
    ("metal_biocide_read_status", "the outcome of the search for metal and biocide resistance genes in the sample's "
                                  "reads: ok, no_hit (no read matched: the totals are 0) or not_normalised "
                                  "(ARGs-OAP had no 16S or no cell estimate: the totals are blank); blank when the "
                                  "stage did not run on the sample"),
]
METAL_BIOCIDE_MAG_COLUMNS = [
    ("n_metal_genes, n_biocide_genes", "the MAG's metal and biocide resistance genes (metal_biocide_mags; a gene of "
                                       "class metal+biocide counts in both); 0 for a MAG without one, [[merge|blank "
                                       "for the MAGs of a batch where they were not searched]][[!merge|blank when "
                                       "not searched]]"),
]


def set_metal_biocide(reads, mags):
    METAL_BIOCIDE.update(reads=bool(reads), mags=bool(mags))


def set_further_profilers(profilers):
    FURTHER_PROFILERS[:] = list(profilers)


def set_motus(ran, primary):
    MOTUS.update(ran=bool(ran), primary=bool(primary))


def _with_motus_count(doc):
    """A taxonomy long table's doc with mOTUs' count column and what its rows are."""
    cols = list(doc["columns"])
    at = next(i for i, (spec, _) in enumerate(cols) if spec == "est_read_pairs") + 1
    return dict(doc, columns=cols[:at] + [MOTUS_COLUMNS["count"]] + cols[at:],
                description=doc["description"] + " mOTUs: one row per mOTU (taxon_id is the mOTU id; two mOTUs can "
                                                 "share a species name), GTDB lineage of its database, abundance "
                                                 "among the assigned mOTUs.")


def further_profiler_columns():
    """samples_qc's columns of each further profiler."""
    out = []
    for p, label in FURTHER_PROFILERS:
        out += [(f"taxonomy_db_{p}", f"{p} (not the primary profiler): profiler and database label of the "
                                     f"taxonomy_{p}_* tables ({label})"),
                (f"n_species_{p}, shannon_{p}", f"{p}: named species detected and Shannon index, computed as "
                                                 "n_species and shannon are for the primary profiler. Not "
                                                 "comparable with another profiler's values"),
                (f"classified_fraction_{p}", f"{p}: " + MOTUS_CLASSIFIED if p == "motus" else
                 f"{p}: fraction of reads it classified"
                 # with mOTUs as the primary profiler classified_fraction is not a share of reads
                 + ("" if MOTUS["primary"] else ", as classified_fraction is for the primary profiler")
                 + ". Not comparable between profilers")]
    return out


def table_doc(name, group_by=None, columns=None):
    """The documentation of a table for this summary: _raw_table_doc() with its clauses resolved. columns: the names
    the table has; a documented column it lacks is then left out (a token such as <sample> stays; <metadata> only
    when the summary has sample metadata)."""
    doc = _raw_table_doc(name, group_by)
    if doc is None:
        return None
    cols = []
    for spec, meaning in doc["columns"]:
        if spec == "<metadata>" and not holds("metadata"):
            continue
        if columns is not None and not spec.startswith("re:"):
            spec = ", ".join(n for n in _names(spec) if n.startswith("<") or n in columns)
        if spec:
            cols.append((spec, resolve(meaning)))
    return dict(doc, title=resolve(doc["title"]), description=resolve(doc["description"]), columns=cols)


def _raw_table_doc(name, group_by=None):
    """The TABLE_DOCS entry of a table name, families (<rank>, <ontology>, a further profiler's
    taxonomy_<profiler>_* and watchlist_<profiler>) resolved."""
    m = _PROFILER_TABLE.fullmatch(name)
    if m and (m.group(1) == "taxonomy") == bool(m.group(3)):
        # a further profiler's table: the primary table's columns, with the profiler named
        profiler = m.group(2)
        base = _raw_table_doc(f"taxonomy_{m.group(3)}" if m.group(3) else "watchlist", group_by)
        if base is None:
            return None
        primary = f"taxonomy_{m.group(3)}" if m.group(3) else "watchlist"
        if re.fullmatch(r"taxonomy_\w+_wide", primary):
            primary = "taxonomy_<rank>_wide"
        if m.group(3) == "long":
            # the long table's doc follows this table's own profiler, not the primary's (motus,sylph:
            # taxonomy_long has motus_count, taxonomy_sylph_long has not)
            base = _with_motus_count(TABLE_DOCS["taxonomy_long"]) if profiler == "motus" else TABLE_DOCS["taxonomy_long"]
        return dict(base, title=f"{base['title']} ({profiler})",
                    description=f"Profiler {profiler}: the same table as {primary}, which is the primary profiler's. "
                                "Profilers are never combined. "
                                + base["description"])
    if name == "samples_qc" and (FURTHER_PROFILERS or MOTUS["ran"] or METAL_BIOCIDE["reads"]):
        doc = TABLE_DOCS[name]
        cols = list(doc["columns"])
        at = next(i for i, (spec, _) in enumerate(cols) if spec == "n_species, shannon") + 1
        cols = cols[:at] + further_profiler_columns() + ([MOTUS_COLUMNS["inserts"]] if MOTUS["ran"] else []) + cols[at:]
        if MOTUS["primary"]:
            cols = [(spec, "mOTUs (the primary profiler): " + MOTUS_CLASSIFIED) if spec == "classified_fraction"
                    else (spec, meaning) for spec, meaning in cols]
        if METAL_BIOCIDE["reads"]:
            at = next(i for i, (spec, _) in enumerate(cols) if spec.startswith("mc_avg_genome_size_bp"))
            cols = cols[:at] + METAL_BIOCIDE_READ_COLUMNS + cols[at:]
        doc = dict(doc, columns=cols)
    elif name == "mags" and METAL_BIOCIDE["mags"]:
        doc = dict(TABLE_DOCS[name], columns=list(TABLE_DOCS[name]["columns"]) + METAL_BIOCIDE_MAG_COLUMNS)
    elif name == "taxonomy_long" and MOTUS["primary"]:
        doc = _with_motus_count(TABLE_DOCS[name])
    elif name in TABLE_DOCS:
        doc = TABLE_DOCS[name]
    elif re.fullmatch(r"taxonomy_\w+_wide", name):
        doc = TABLE_DOCS["taxonomy_<rank>_wide"]
    elif name.startswith("function_read_") and name != "function_read_long":
        doc = TABLE_DOCS["function_read_<ontology>"]
    elif name.startswith("function_contig_") and name != "function_contig_long":
        doc = TABLE_DOCS["function_contig_<ontology>"]
    else:
        return None
    if name == "group_arg_detection":
        doc = dict(doc, columns=[
            (group_by or "<group>", f"the {group_by or 'group'} of the samples"),
            ("gene, tier, category", "gene and its annotation"),
            ("n_detected, n_evaluable, n_samples", "samples of the group with the gene; samples where absence is "
                                                   "informative (or the gene was found); all samples of the group"),
            ("first_detected, last_detected", "first and last sample, in the samples' order, with the gene"),
            ("pattern", "detection per sample, in the samples' order (+ detected, - not detected, NA unknown)")])
    return doc


RANKS = {"Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "Strain",
         "domain", "kingdom", "phylum", "class", "order", "family", "genus", "species", "strain"}


def _names(spec):
    return [n.strip() for n in spec.split(",")] if not spec.startswith("re:") else [spec]


def column_meaning(name, column, meta_cols, samples, group_by=None):
    """The documented meaning of a table column, or None when it is not documented."""
    doc = table_doc(name, group_by)
    if doc is None:
        return None
    for spec, meaning in doc["columns"]:
        for n in _names(spec):
            if n == column:
                return meaning
            if n == "<metadata>" and column in meta_cols:
                return meaning
            if n == "<sample>" and column in samples:
                return meaning
            if n == "<rank>" and column in RANKS:
                return meaning
            if n.startswith("re:") and re.fullmatch(n[3:], column):
                return meaning
    return None


def table_columns(df, index):
    """The column names a table is written with (the index's first when it is written)."""
    return [str(c) for c in (list(df.index.names) if index else []) + list(df.columns) if c is not None]


def undocumented_columns(tables, meta_cols, samples, group_by=None):
    """[(table, column)] of emitted columns (index included) that TABLE_DOCS does not document."""
    out = []
    for name, (df, index) in tables.items():
        cols = list(df.index.names) + list(df.columns) if index else list(df.columns)
        for c in cols:
            if c is None:
                continue
            if column_meaning(name, str(c), set(meta_cols), set(samples), group_by) is None:
                out.append((name, str(c)))
    return out


def unused_doc_columns(tables, group_by=None):
    """[(table, documented name)] of TABLE_DOCS column names (tokens excepted) that no emitted column of the table
    matches: stale entries, or columns this run did not produce."""
    out = []
    for name, (df, index) in tables.items():
        doc = table_doc(name, group_by)
        if doc is None:
            continue
        cols = set(table_columns(df, index))
        for spec, _ in doc["columns"]:
            for n in _names(spec):
                if n.startswith("<") or n.startswith("re:"):
                    continue
                if n not in cols:
                    out.append((name, n))
    return out


# ---------------------------------------------------------------------------------------------------------------
# ARG tiers (shared by the HTML reading guide and the README)
# ---------------------------------------------------------------------------------------------------------------

TIER_MEANING = {
    1: ("High-concern acquired", "acquired resistance to carbapenems, vancomycin (VRE), methicillin (mecA/mecC), the "
                                 "last-resort drugs colistin, tigecycline and linezolid, or all aminoglycosides, usually "
                                 "on mobile elements; the pipeline's own rules, with a basis per rule"),
    2: ("Other acquired", "acquired genes of common resistance (ESBL, AmpC, aminoglycoside-modifying enzymes, "
                          "tetracycline, macrolide, sulfonamide/trimethoprim genes, ...)"),
    3: ("Intrinsic, efflux or regulator", "chromosomal or housekeeping genes that most strains of a species carry; "
                                          "they say little about acquired resistance"),
    4: ("Mutation dependent", "genes that confer resistance only with a specific mutation (gyrA, parC, rpoB, ...)"),
}


def tier_basis(rules_path):
    """{tier: ['category: basis', ...]} from the tier rule file's optional basis column, in rule order (a category's
    rules with the same basis once)."""
    try:
        rules = pd.read_csv(rules_path, sep="\t", comment="#", dtype=str, keep_default_na=False)
    except (OSError, ValueError):
        return {}
    out = {}
    for tier, cat, basis in zip(rules.get("tier", []), rules.get("category", []),
                                rules.get("basis", [""] * len(rules))):
        item = f"{cat}: {basis}"
        if basis and item not in out.setdefault(int(tier), []):
            out[int(tier)].append(item)
    return out


def tier_categories(rules_path):
    """{tier: ['category (note)', ...]} from the tier rule file, in rule order, plus the built-in rules."""
    out = {1: [], 2: [], 3: [], 4: ["mutation_dependent (CARD variant models and AROs with CARD SNP definitions)"]}
    try:
        rules = pd.read_csv(rules_path, sep="\t", comment="#", dtype=str, keep_default_na=False)
    except (OSError, ValueError):
        rules = pd.DataFrame(columns=["tier", "category", "note"])
    if "note" not in rules.columns:  # optional, as in load_rules
        rules["note"] = ""
    seen = set()
    for tier, cat, note in zip(rules.get("tier", []), rules.get("category", []), rules["note"]):
        key = (int(tier), cat)
        if key in seen:
            continue
        seen.add(key)
        out.setdefault(int(tier), []).append(f"{cat} ({note})" if note else cat)
    out[3].append("efflux_permeability (efflux pumps, porins and overexpression models without a rule)")
    out[2].append("acquired_unreviewed (no rule matched)")
    return out


# ---------------------------------------------------------------------------------------------------------------
# Document model: [("h", level, text) | ("p", text) | ("ul", [text]) | ("table", [header], [[cell]]) |
# ("code", text)], rendered to Markdown
# ---------------------------------------------------------------------------------------------------------------

def _md_cell(text):
    return str(text).replace("|", "\\|").replace("\n", " ")


# a name with a <placeholder>; it does not end on '.' or '-' (a sentence's full stop stays outside the code span)
_PLACEHOLDER = re.compile(r"[\w.\-]*<[A-Za-z_]+>(?:[\w<>]|[.\-](?=[\w<]))*")


def _md_inline(text):
    """Names with a <placeholder> (taxonomy_<rank>_wide, function_read_<ontology>) in backticks outside code spans:
    a Markdown viewer takes a bare <rank> for an HTML tag and shows nothing (R5-12)."""
    parts = str(text).split("`")
    for i in range(0, len(parts), 2):  # even parts are outside code spans
        parts[i] = _PLACEHOLDER.sub(lambda m: f"`{m.group(0)}`", parts[i])
    return "`".join(parts)


def render_markdown(blocks):
    out = []
    for b in blocks:
        kind = b[0]
        if kind == "h":
            out.append("#" * b[1] + " " + _md_inline(b[2]))
        elif kind == "p":
            out.append(_md_inline(b[1]))
        elif kind == "ul":
            out.append("\n".join(f"- {_md_inline(item)}" for item in b[1]))
        elif kind == "table":
            head, rows = b[1], b[2]
            cell = lambda c: _md_inline(_md_cell(c))  # noqa: E731
            lines = ["| " + " | ".join(cell(h) for h in head) + " |", "|" + "---|" * len(head)]
            lines += ["| " + " | ".join(cell(c) for c in r) + " |" for r in rows]
            out.append("\n".join(lines))
        elif kind == "code":
            out.append("```\n" + b[1].rstrip("\n") + "\n```")
    return "\n\n".join(out) + "\n"


# ---------------------------------------------------------------------------------------------------------------
# README and LLM guide
# ---------------------------------------------------------------------------------------------------------------

# What the summary counts that is not read pairs, each with the tool whose column it is (a condition of holds()): the
# one list the units are built from (roadmap Phase 38a, RW6; review W5-02). A column added in another unit goes here
SINGLE_READ_COLUMNS = [("args_oap", "ARGs-OAP's read_count and ppm"), ("args_oap_compared", "args_oap_read_hits"),
                       ("args_oap&argnorm", "read_hits (arg_sarg_card)"),
                       ("metal_biocide_reads", "hits (metal_biocide_read_long)"), ("rgi", "rgi_mapped_reads"),
                       ("read_functional", "func_reads_assigned"),
                       ("woltka,superfocus", "abundance_native (function_read_long)"),
                       ("contig_functional&deeparg", "arg_contig_abundance count"),
                       ("contig_functional", "pct_reads_on_*")]
SINGLE_READ_SCALE = [("rgi", "arg_detection_reads_rgi"), ("args_oap&argnorm", "arg_detection_reads_args_oap")]
NOT_READ_COUNTS = [("motus", "motus_count (mOTUs' scaled marker-gene inserts)"),
                   ("humann", "abundance_native (HUMAnN's RPK)")]
# the same in words, for the report's Methods: a condition of the lists above needs its words here
SINGLE_READ_WORDS = [("args_oap", "ARGs-OAP's reads"), ("rgi", "RGI's mapped reads"),
                     ("metal_biocide_reads", "the reads on metal and biocide resistance genes"),
                     ("read_functional", "the reads assigned in the read functional profile"),
                     ("contig_functional", "the reads on contigs and genes")]
NOT_READ_WORDS = [("motus", "mOTUs' counts are scaled marker-gene inserts"),
                  ("humann", "HUMAnN's own abundance is reads per kb of gene")]


NOT_READ_PAIRS = "{not_read_pairs}"  # placeholder in UNITS, filled when a document is written


def not_read_pairs():
    """The columns of this summary that are not read pairs, in one phrase."""
    parts = [(SINGLE_READ_COLUMNS, "these count single reads (mates separately)"),
             (SINGLE_READ_SCALE, "these are on that single-read scale"), (NOT_READ_COUNTS, "these are not reads at all")]
    out = [f"{what}: {', '.join(names)}" for cols, what in parts
           for names in [[c for cond, c in cols if holds(cond)]] if names]
    return "; ".join(out) if out else "none does in this summary"


def with_units(text):
    """text with NOT_READ_PAIRS filled in for this summary."""
    return text.replace(NOT_READ_PAIRS, not_read_pairs())


# (condition, term, meaning): the units and codes of the README and LLM_GUIDE.md. condition as in CLAUSE
UNITS = [
    ("", "read pairs", "the counts of the summary tables (clean_pairs, supporting_reads, est_read_pairs, ...) except "
                       f"where a column says otherwise: {NOT_READ_PAIRS}. The pipeline's own Reads_report.csv counts "
                       "single reads"),
    ("kmarvel,rgi", "RPM, RPKM", "<<kmarvel_rgi>>: supporting read pairs per million clean read pairs; RPM per kb of "
                                 "reference gene. Comparable between samples of different depth; not copies per cell"),
    ("cpge", "CPGE", "functional profiles: reads (mates counted separately) per kb of gene per genome equivalent, the "
                     "genome equivalents estimated with MicrobeCensus. CPGE_i = RPK_i / genome_equivalents, with "
                     "RPK_i = count_i / (length_i / 1000) and genome_equivalents = total_bases / "
                     "average_genome_size_bp. Proportional to copies per genome, not an estimate of them: a "
                     "single-copy gene recovered in full is about 1000 / read length (about 7 for 140 bp reads), and "
                     "less where part of the community is missing from the assembly or the reference. Compare samples "
                     "and terms with it; not compositional"),
    ("contig_functional", "TPM", "contig-level functional profile: RPK_i = count_i / (length_i / 1000); TPM_i = RPK_i "
                                 "/ (sum over all j of RPK_j) * 1e6. The share of the sample's functional pool "
                                 "attributable to that gene; compositional, and relative to the reads on predicted "
                                 "genes only (assembly_read_use pct_reads_on_genes)"),
    ("rpkg", "RPKG", "arg_*_rpkg: <<kmarvel_rgi>> supporting read pairs per kb of gene per genome equivalent "
                     "(RPKM x clean read pairs / 1e6 / genome equivalents). A single-copy gene found in full is about "
                     "500 / read length"),
    ("taxonomy", "relative abundance", "taxonomy: % of the profiled (classified) community; each sample sums to 100. "
                                       "[[kraken2|Kraken2 and Bracken: estimated reads. ]]"
                                       "[[sourmash|sourmash: abundance-weighted k-mer share of the matched genomes. ]]"
                                       "[[sylph|sylph: taxonomic abundance. ]]"
                                       "[[motus|mOTUs: share among the assigned mOTUs. ]]Classified fractions are not "
                                       "comparable between profilers"),
    ("binning", "MIMAG tier", "mags quality_tier: high / medium / low (Bowers et al. 2017); tier_basis says whether "
                              "rRNA and tRNA genes were checked (without them a MAG is at most medium)"),
    ("args_oap", "copies per cell", "ARGs-OAP: SARG copies (reads weighted by the share of the reference they cover) "
                                    "/ ARGs-OAP's cell estimate"),
    ("", "NA_low_depth", "not detected in a sample below <<min_pairs>> clean read pairs: unknown, not absent"),
    ("", "NA_not_run", "the method did not run on the sample (its output is missing)"),
    ("cpge,rpkg", "NA_no_ags", "the sample has no MicrobeCensus estimate, so no value per genome equivalent"),
    ("taxonomy", "NA_not_evaluated", "watchlist: the taxonomy profile stops above the taxon's rank: unknown, not "
                                     "absent"),
]

# {key: (condition, text)}: the caveats of the README and LLM_GUIDE.md. The report's Methods takes some of them by
# key (summary_report.caveats()). No column names or options here: they are in the tables' descriptions
PITFALLS = {
    "pairs": ("", "Counts are read pairs unless the column's description says single reads. Halve a single-read count "
                  "before comparing it with read pairs."),
    "low_depth": ("", "A gene or taxon not found in a low-depth sample is reported as unknown (NA_low_depth), not as "
                      "0."),
    "abundance": ("taxonomy", "Taxonomic abundance is relative to the classified community, not to all reads."),
    "watchlist": ("watchlist", "Detection of a watchlist taxon is not culture: low abundance can be index hopping or a "
                               "related strain."),
    "arg_units": ("(kmarvel,rgi)&args_oap",
                  "ARG units are not interchangeable: RPKM (<<kmarvel_rgi>>) and copies per cell (ARGs-OAP) measure "
                  "different things, and SARG types are not CARD drug classes. Compare samples within one unit."),
    "alleles": ("kmarvel,rgi", "Close alleles (TEM-1 and TEM-117) share reads, so an allele call from reads is "
                               "unstable. Genes are summarised with the allele number removed, allele rows must not "
                               "be summed, and the ESBL status of TEM and SHV is not called."),
    "tier4": ("kmarvel,rgi", "A tier 4 hit is a gene that confers resistance only when mutated. It counts as "
                             "resistance only with a mutation CARD lists, and CARD also lists some common "
                             "polymorphisms."),
    "rgi_cutoff": ("rgi", "RGI lists every gene with at least one mapped read. The summary counts a gene only when "
                          "reads cover at least <<rgi_cov>> % of its best-covered reference sequence; RGI's own tables "
                          "are not filtered."),
    "wildcard": ("rgi", "RGI's references include resistance genes of gut commensals, so a tier 1 gene can be a "
                        "commensal's relative of the clinical gene. Check the species RGI's k-mer analysis assigns "
                        "the reads to."),
    "sarg_card": ("args_oap_compared",
                  "SARG and CARD name genes differently, so ARGs-OAP's hits are matched to CARD genes through argNorm, "
                  "for detection only. Loose mappings, often a homolog, are left out. ARGs-OAP counts any read with a "
                  "hit, so it lists genes the CARD-based methods miss at their cutoffs."),
    "cell_estimates": ("args_oap&microbecensus",
                       "ARGs-OAP and MicrobeCensus estimate the number of cells from different marker genes and differ "
                       "by tens of percent: do not use one in place of the other."),
    "terms": ("read_functional,contig_functional",
              "A gene with several terms of one functional ontology counts fully for each, so the terms add up to "
              "more than the annotated reads or genes."),
    "tpm_cpge": ("contig_functional",
                 "TPM is a share of the reads on predicted genes, which can be well under half of a sample's reads."
                 "[[cpge| CPGE is reads per kb per genome equivalent and is not a share: the two are not "
                 "interchangeable.]]"),
    "read_contig": ("read_functional&contig_functional",
                    "The read-level and contig-level functional profiles come from different genes, reads and units: "
                    "never merge them or compare them row by row."),
    "contig_args": ("contig_arg",
                    "Contig ARG tables count genes on assembled contigs, not read abundance: ARGs of low-coverage or "
                    "unassembled genomes are missing, and DeepARG calls below 80 % identity are common."
                    "[[coassembly| Under co-assembly the contig depth is pooled over all samples.]]"),
    "plasmid": ("genomad&contig_arg",
                "geNomad has no class for integrative conjugative elements and transposon cargo and calls them "
                "plasmid: an ARG 'on a plasmid' is on a mobile-element contig, not necessarily on a plasmid."),
    "mag_tier": ("binning", "The MAG quality tier is MIMAG's. The High / Mid / Low classes in the plots of the run's "
                            "binning folder use CheckM2 alone, so High there is not the high MIMAG tier."),
    "mag_repeats": ("binning", "One species can appear as several MAGs, one per assembly.[[dereplication| The MAG "
                               "clusters group them.]]"),
    "mag_depth": ("binning", "Compare MAGs between samples by their share of the sample's bases, not by raw depth."),
    "sharing": ("bin_arg", "An ARG cluster shared by MAGs of different samples or taxa is the same sequence at the "
                           "stated identity. It is consistent with transfer, not evidence of it by itself."),
}


# Caveats of optional stages, listed only when the stage ran in some batch (stage key in summary_catalog.STAGES)
STAGE_PITFALLS = {
    "rgi_contig": "RGI on the contigs accepts Strict hits by each model's bit-score cutoff, not by identity. Genes "
                  "that only RGI calls are often distant homologs (efflux, van and regulator families). Read the "
                  "identity before naming such a gene, and prefer the genes two tools agree on for counts.",
    "metal_biocide_contigs": "Metal and biocide resistance genes on the contigs are found by similarity to known "
                             "genes at high identity, so a community far from the reference organisms has few or "
                             "none: that is no evidence of absence. Homologs of Escherichia coli K-12 genes are "
                             "usually chromosomal housekeeping genes, not acquired resistance.",
    "metal_biocide_mags": "Plasmids, integrons and other mobile elements are often left unbinned, so a MAG without a "
                          "metal or biocide resistance gene may still carry one. Do not add MAG counts across "
                          "assemblies: one genome can be binned in several.",
    "metal_biocide_reads": "A low read-level abundance of metal and biocide resistance genes is no evidence of "
                           "absence: genes below 80 % identity to the reference proteins are missed. Biocide totals "
                           "are mostly multidrug efflux pumps and housekeeping transporters. Do not add these copies "
                           "to ARG abundances or compare them with contig-level gene counts.",
    "isescan": "ISEScan ran on the contigs that carry an ARG gene[[metal_biocide_contigs| or a metal or biocide "
               "resistance gene]], so its IS elements are no census of the assembly. Elements near its E-value "
               "cutoff, and its complete or partial call, can change with the set of contigs searched.[[deeparg| Some "
               "DeepARG 'vanS' calls lie inside IS200/IS605 elements and look like their transposases: they make up "
               "many of the genes at distance 0.]]",
    "integronfinder": "An integron call of type CALIN is a cluster of attC sites without an integrase. With only two "
                      "weak attC sites it is a candidate, and such calls can change from one assembly of the same "
                      "reads to another.",
    "nonpareil": "Nonpareil coverage is the share of the sample's community its reads already cover. It depends on "
                 "the sample alone, so it is comparable across batches. The depth for 95 % coverage is an "
                 "extrapolation: below a coverage of about 0.1, read it as an order of magnitude. Values move "
                 "slightly from run to run.",
    "gunc": "GUNC finds chimeras of distant lineages that CheckM2 can miss. It does not change the MIMAG tier, and "
            "its call is unreliable for a MAG whose lineage its reference lacks (a low reference representation "
            "score).",
    "dereplication": "MAG clusters cover the samples of one run.[[merge| Each batch has its own clusters, whose names "
                     "do not match across batches.]] The abundance of a cluster (a share of every sample's reads) "
                     "and the depth of a MAG (on its own assembly) are different measures: do not mix them.",
    "multisample": "Multi-sample binning changed which contigs MetaBAT2 put together, not the MAG depths: those come "
                   "from each sample's own alignment.",
    "checkv": "CheckV's tiers say how complete a virus or provirus is. Low-quality and Not-determined mean too short "
              "or too novel to judge, not 'not a virus'.",
}


def arg_depth_pitfall(methods):
    """The caveat of the ARG depth tables, naming only the read-level methods of this summary."""
    cov = [name for name, m in (("K-MARVEL", "kmarvel"), ("RGI", "rgi")) if m in methods]
    return ("The ARG half-depth ratio says how many of the genes a method reports now it would still report with half "
            "the reads. It does not estimate how many genes the sample holds: a ratio near 1 does not rule out rare "
            "genes below the method's detection limit, and a stricter cutoff lowers it."
            + (f" For {' and '.join(cov)} it is a rough model estimate"
               + (", which reads low for RGI" if "rgi" in methods else "")
               + (", and is not listed under Attention" if "args_oap" in methods else
                  ", so no sample is listed under Attention for it") + "." if cov else ""))


# the stages whose section of the report states their caveat itself: the report's Methods does not repeat it
IN_SECTION = {"rgi_contig", "metal_biocide_contigs", "metal_biocide_reads", "multisample", "dereplication", "checkv",
              "integronfinder", "arg_depth", "nonpareil", "gunc"}


def stage_pitfalls(ctx, skip=()):
    """The caveats of the optional stages that ran in some batch (README, LLM guide and, without IN_SECTION, the
    report)."""
    out = [resolve(text) for key, text in STAGE_PITFALLS.items() if holds(key) and key not in skip]
    ad = ctx.get("summary", {}).get("arg_depth") if "arg_depth" not in skip else None
    return out + ([arg_depth_pitfall(ad["methods"])] if ad else [])


def pitfall(key):
    """One caveat of PITFALLS for this summary, or None when the tools it is about did not run."""
    cond, text = PITFALLS[key]
    return resolve(text) if holds(cond) else None


def pitfalls(ctx):
    """PITFALLS plus the caveats of the optional stages that ran."""
    return [p for p in map(pitfall, PITFALLS) if p] + stage_pitfalls(ctx)


def units():
    """[(term, meaning)] of UNITS for this summary."""
    return [(t, with_units(resolve(m))) for cond, t, m in UNITS if holds(cond)]


def stage_rows(stage_status_by_batch):
    """(batch labels, [[stage, status per batch ..., what the summary takes]] of the stages that ran in some batch,
    [titles of those that ran in none])."""
    labels = list(stage_status_by_batch)
    rows, absent = [], []
    for i, st in enumerate(STAGES):
        statuses = [stage_status_by_batch[b][i][1] for b in labels]
        if any(x.startswith("ran") for x in statuses):
            rows.append([st["title"]] + statuses + [resolve(st["summary"])])
        else:
            absent.append(st["title"])
    return labels, rows, absent


def not_run_sentence(absent):
    """The one sentence that names the stages without results; '' when every stage ran."""
    # without what a title has in brackets: the tools of a stage that did not run
    return f"Did not run: {'; '.join(re.sub(r' [(].*[)]$', '', t) for t in absent)}." if absent else ""


def readme_blocks(ctx):
    """README.md content."""
    s = ctx["summary"]
    tables, figs = ctx["tables"], ctx["figures"]
    blocks = [("h", 1, ctx["title"]),
              ("p", f"BugBuster run-level summary generated on {generated_date()}: "
                    f"{plural(s['n_samples'], 'sample')} from "
                    f"{plural(s['n_batches'], 'results directory', 'results directories')}. Open `report/index.html` "
                    "(or `results_summary.html`) for the report with interactive figures and tables" + (", or `results_summary.pdf` for the typeset version" if ctx.get("pdf_written") else "")
                    + ". The HTML report also has one page per sample (`report/samples.html` lists them, the pages "
                    "are in `report/samples/`), which gathers that sample's values from the tables"
                    + ("; the PDF has no per-sample part" if ctx.get("pdf_written") else "")
                    + ". The tables are in `tables/` (TSV) and in "
                    "`results_summary.xlsx` (one sheet each, plus a README sheet with every column). "
                    "`LLM_GUIDE.md` describes this folder for a language model or a script.")]
    labels, rows, absent = stage_rows(ctx["stage_status"])
    blocks += [("h", 2, "What ran"),
               ("p", "What this summary takes from each stage of the pipeline that ran. 'ran, no table found' means "
                     "the stage ran but its table was not in the results directory."),
               ("table", ["Stage"] + labels + ["In this summary"], rows)]
    if absent:
        blocks.append(("p", not_run_sentence(absent)))
    blocks += [("h", 2, "Samples"),
               ("ul", [f"{plural(s['n_samples'], 'sample')}; {s['n_low_depth']} below {ctx['min_pairs']:,} clean "
                       "read pairs (low depth: a gene or taxon not found there is unknown, not absent)"]
                + [f"{plural(n, 'sample')} with >= {m:,} clean read pairs" for m, n in s.get("depth_marks", [])])]
    if s.get("arg_methods"):
        m = [f"CARD-based ARG methods: {', '.join(s['arg_methods'])}; the ARG matrices and figures use "
             f"**{s.get('arg_primary', '')}**."]
        if s.get("n_tier1") is not None:
            m.append(f"{s['n_tier1']} samples with a tier 1 (high-concern acquired) gene of {s.get('arg_primary', '')}; "
                     f"{s.get('n_tier1_genes', 0)} distinct tier 1 genes.")
        if s.get("n_tier1_genes_all_methods") is not None:
            m.append(f"{s['n_tier1_genes_all_methods']} tier 1 genes found by both CARD-based methods.")
        blocks += [("h", 2, "Antimicrobial resistance genes"), ("ul", m)]
    mb = metal_biocide_lines(tables)
    if mb:
        blocks += [("h", 2, "Metal and biocide resistance"), ("ul", mb)]
    if s.get("attention"):
        blocks += [("h", 2, "Attention"), ("ul", [text for _, text, _ in s["attention"]])]
    blocks += [("h", 2, "Tables")]
    trows = []
    for name, (df, _) in tables.items():
        doc = table_doc(name, ctx.get("group_by")) or {"title": name, "description": ""}
        unit = ctx.get("table_units", {}).get(name)
        trows.append([f"`tables/{name}.tsv`", doc["title"] + (f" ({unit_label(unit)})" if unit else ""), f"{len(df):,}",
                      doc["description"]])
    blocks.append(("table", ["File", "Content", "Rows", "Description"], trows))
    blocks.append(("p", "Every column is described in the README sheet of `results_summary.xlsx` and in "
                        "`LLM_GUIDE.md`."))
    if figs.records:
        blocks += [("h", 2, "Figures"),
                   ("p", "Each figure is in `figures/` as PDF, SVG and PNG (600 dpi), with its plotted values as CSV."),
                   ("table", ["File", "Figure", "How to read it"],
                    [[f"`figures/{r['key']}.*`", r["title"], r["caption"]] for r in figs.records])]
    blocks += [("h", 2, "Units and missing values"), ("table", ["Term", "Meaning"], [[t, m] for t, m in units()])]
    # tiers exist for the CARD methods and for argNorm's CARD mapping of the ARGs-OAP and DeepARG hits (Phase 27b);
    # an ARGs-OAP-only run without that mapping has none (R5-06)
    tabs = ctx.get("tables", {})
    if s.get("arg_methods") or "arg_sarg_card" in tabs or "arg_deeparg_card" in tabs:
        tier_rows = []
        bases = tier_basis(ctx.get("arg_priority", ""))
        for tier, cats in tier_categories(ctx.get("arg_priority", "")).items():
            label, meaning = TIER_MEANING[tier]
            tier_rows.append([f"Tier {tier}: {label}", meaning, "; ".join(cats), "; ".join(bases.get(tier, []))])
        blocks += [("h", 2, "ARG reporting tiers"),
                   ("p", "The tiers are the pipeline's own reporting tiers, not a published ranking. Rules match "
                         "CARD gene names or families, top to bottom, and the first match wins "
                         f"(`{ctx.get('arg_priority_name', 'arg_priority_tiers.tsv')}`). The basis of a tier 1 rule "
                         "is a resistance of the WHO Bacterial Priority Pathogens List 2024, or the pipeline's "
                         "judgement (a last-resort drug, usually on mobile elements)."
                         + (" Hits mapped to CARD through argNorm get the tier of their CARD gene; a Loose mapping "
                            "gets none." if holds("argnorm") else "")),
                   ("table", ["Tier", "Meaning", "Categories (rule notes)", "Basis"], tier_rows)]
    methods = ctx.get("method_notes", [])
    if methods:
        blocks += [("h", 2, "Methods"), ("ul", methods)]
    blocks += [("h", 2, "Caveats"), ("ul", pitfalls(ctx))]
    if ctx.get("versions_table"):
        blocks += [("h", 2, "Software versions"),
                   ("table", ["Process", "Tool", "Version"], ctx["versions_table"])]
    blocks += [("h", 2, "Settings"), ("code", "\n".join(ctx["inputs"]))]
    return blocks


def llm_guide(ctx):
    """LLM_GUIDE.md: this summary folder (tables, figures, methods), for a language model or a script. The
    folder is what gets shared, so every path is relative to it and no local path is written."""
    s = ctx["summary"]
    tables = ctx["tables"]
    meta_cols, samples = set(ctx["meta_cols"]), set(ctx["order"])
    out = ["# BugBuster results summary: guide for a language model", "",
           "This file describes the BugBuster metagenomics summary in this folder (one run, or several runs merged "
           "as batches) so that a model or a script can read its tables and figures without guessing. Every path "
           "below is relative to this folder.", "",
           "## Run facts", "", "```yaml",
           f"generated: {generated_date()}",
           f"n_samples: {s['n_samples']}",
           f"n_batches: {s['n_batches']}",
           "batches:"]
    for b in ctx["batches"]:
        out.append(f"  - label: {b['label']}")
        out.append(f"    samples: [{', '.join(sorted(b['samples'], key=str))}]")
    out += [f"min_clean_pairs: {ctx['min_pairs']}",
            f"low_depth_samples: [{', '.join(s['low_depth_samples'])}]"]
    if s.get("nonpareil"):
        out += [f"min_nonpareil_coverage: {s['min_nonpareil_coverage']:g}",
                f"low_coverage_samples: [{', '.join(s['low_coverage_samples'])}]"]
    if s.get("arg_depth"):
        ad = s["arg_depth"]
        # only the methods of flag_methods (ARGs-OAP) are checked against the cutoff: without one, nothing was
        flag_ran = [m for m in ad.get("flag_methods", ad["methods"]) if m in ad["methods"]]
        out += [f"min_arg_saturation: {ad['threshold']:g}",
                "low_arg_saturation_samples: "
                + ("{" + ", ".join(f"{m}: [{', '.join(ad['low'].get(m, []))}]" for m in flag_ran) + "}"
                   if flag_ran else "not evaluated ("
                   + ("no sample has an ARGs-OAP gene count)" if s.get("args_oap_ran")
                      else "no ARG method of this summary is checked)"))]
    elif s.get("args_oap_ran"):
        # ARGs-OAP is the only read-level ARG method and no sample has an argNorm count (roadmap Phase 38a, RW2)
        out.append("low_arg_saturation_samples: not evaluated (no sample has an ARGs-OAP gene count)")
    if s.get("taxonomy_profilers"):
        out += [f"taxonomic_profilers: [{', '.join(e['profiler'] for e in s['taxonomy_profilers'])}]",
                f"primary_taxonomic_profiler: {s['taxonomy_profilers'][0]['profiler']}"]
    out += [f"arg_primary_method: {s.get('arg_primary', 'none')}",
            f"arg_methods_card: [{', '.join(s.get('arg_methods', []))}]",
            *([f"rgi_min_coverage_percent: {ctx['rgi_min_coverage']:g}"] if "RGI" in s.get("arg_methods", []) else []),
            f"metadata_columns: [{', '.join(ctx['meta_cols'])}]",
            f"group_by: {ctx.get('group_by') or 'none'}",
            "```", "",
            "## How to use this folder", "",
            "Contents: `tables/` (one TSV per table), `figures/` (each figure as PDF, SVG and PNG, with its plotted "
            "values as `<figure>.csv`), `results_summary.xlsx` (the same tables, one sheet each, plus a README sheet), "
            "`report/` (the HTML report, one page per section, opened at `report/index.html`; "
            "`results_summary.html` links to it; `report/samples/` holds one page per sample, a view of that "
            "sample's rows of the tables with nothing that is not in `tables/`), "
            + ("`results_summary.pdf` (the same report typeset, without the per-sample pages), "
               if ctx.get("pdf_written") else "") + "`README.md` (the "
            "folder's contents for people) and this guide.", "",
            "1. Start from `tables/samples_qc.tsv` (one row per sample): depth, low-depth flag "
            "(`low_depth`) and per-method counts. Treat low-depth samples as uninformative for absence.",
            "2. Long tables (`*_long.tsv`) hold one row per sample and feature with every annotation column; wide "
            "tables hold one column per sample. Join on `sample` (summary tables) and, for metadata, on the columns "
            "listed in run facts.",
            "3. Wide-table cells are numbers or the codes that start with NA_ (see Units). Convert "
            "them to missing, not to 0, before statistics.",
            "4. The per-sample tool outputs (raw hits, tool reports) are not in this folder; they stay in the "
            "pipeline's results directory of each batch.", "",
            "## Units and codes", ""]
    out += [f"- **{t}**: {m}" for t, m in units()]
    out += ["", "## Pitfalls", ""] + [f"- {p}" for p in pitfalls(ctx)]
    labels, _, absent = stage_rows(ctx["stage_status"])
    out += ["", "## Stages that ran", "",
            "`ran, no table found` means the stage ran but its table was not found.", ""]
    for i, st in enumerate(STAGES):
        if st["title"] in absent:
            continue
        status = "; ".join(f"{b}: {ctx['stage_status'][b][i][1]}" for b in labels)
        out += [f"### {st['title']}", "", f"- Status: {status}", f"- Turned on by: {st['params']}",
                f"- In this folder: {resolve(st['summary'])}", ""]
    if absent:
        out += [not_run_sentence(absent) + " There are no tables or figures of these stages here.", ""]
    methods = ctx.get("method_notes", [])
    if methods:
        out += ["## Methods", ""] + [f"- {m}" for m in methods] + [""]
    out += ["## Tables (tables/)", "",
            "Each table is also a sheet of `results_summary.xlsx`. Columns are listed in file order.", ""]
    for name, (df, index) in tables.items():
        doc = table_doc(name, ctx.get("group_by")) or {"title": name, "description": ""}
        unit = ctx.get("table_units", {}).get(name)
        out += [f"### {name}.tsv", "", f"{doc['title']}{f' ({unit_label(unit)})' if unit else ''}: {doc['description']} "
                f"{len(df):,} rows.", "", "| Column | Meaning |", "|---|---|"]
        cols = (list(df.index.names) if index else []) + list(df.columns)
        sample_cols = [c for c in cols if c in samples]
        seen_sample = False
        for c in cols:
            if c in samples:
                if seen_sample:
                    continue
                seen_sample = True
                label = f"{sample_cols[0]} ... {sample_cols[-1]}" if len(sample_cols) > 1 else sample_cols[0]
                out.append(f"| {_md_cell(label)} (one per sample) | "
                           f"{_md_cell(column_meaning(name, c, meta_cols, samples, ctx.get('group_by')) or '')} |")
                continue
            meaning = column_meaning(name, str(c), meta_cols, samples, ctx.get("group_by")) or ""
            out.append(f"| `{_md_cell(c)}` | {_md_cell(meaning)} |")
        out.append("")
    if ctx["figures"].records:
        out += ["## Figures (figures/)", ""]
        out += [f"- `figures/{r['key']}.png` (.pdf, .svg; values in .csv): {r['title']}. {r['caption']}"
                for r in ctx["figures"].records]
        out.append("")
    # a recipe is printed when the tables it reads are here
    arg_cols = [c for c in ("acquired_rpkm", "sarg_copies_per_cell") if c in tables["samples_qc"][0].columns]
    func = [(level, n) for level in ("read", "contig") for n in [f"function_{level}_long"] if n in tables]
    linkage = [c for c in ("host_taxon", "bin", "mobile_class")
               if "arg_contig_long" in tables and c in tables["arg_contig_long"][0].columns]
    out += ["## Recipes", "",
            "- Which samples are reliable? `tables/samples_qc.tsv`: `low_depth == False`; `depth_class` for depth strata.",
            *(["- Most abundant species of a sample: `tables/taxonomy_long.tsv`, filter `sample`, sort "
               "`relative_abundance`."] if "taxonomy_long" in tables else []),
            *(["- Several taxonomic profilers ran. `taxonomy_*` and the `samples_qc` columns `n_species`, `shannon`, "
               "`classified_fraction`, `taxonomy_db` are the primary profiler's ("
               + s["taxonomy_profilers"][0]["profiler"] + "); each further profiler has `taxonomy_<profiler>_*`, "
               "`watchlist_<profiler>` and the same four sample columns ending in `_<profiler>`. Never sum, average "
               "or join abundances across profilers: their databases, taxonomies and abundance definitions differ."]
              if s.get("taxonomy_profilers") else []),
            *(["- High-concern ARGs (tier 1, a pipeline-defined tier): `tables/arg_long.tsv` with `tier == 1` and "
               "`gene_representative == True`"
               + ("; `tables/arg_method_comparison.tsv` (`detected_by`) says which methods agree"
                  if "arg_method_comparison" in tables else "")
               + ("; `rgi_host_check` gives the likely host" if "RGI" in s.get("arg_methods", []) else "") + "."]
              if "arg_long" in tables else []),
            *(["- Was a sample sequenced deeply enough for its resistance genes? `tables/sequencing_depth.tsv`: "
               "`arg_saturation_<method>` (half-depth ratio; near 1 = few genes lost at half the reads) and "
               "`arg_detection_reads_<method>` (reads a gene needs to be reported); the curves are in "
               "`tables/arg_rarefaction.tsv`. Read each method on its own."
               + (resolve(" For <<kmarvel_rgi>> the ratio is approximate.") if holds("kmarvel,rgi") else "")]
              if s.get("arg_depth") else []),
            *(["- Alpha diversity of a sample: `tables/diversity.tsv`, one row per `method`; compare samples within one "
               "method and at similar depth."] if "diversity" in tables else []),
            *(["- ARG load per sample in one unit: `tables/samples_qc.tsv` "
               + " or ".join(f"`{c}`" for c in arg_cols) + ("; never add the two" if len(arg_cols) > 1 else "") + "."]
              if arg_cols else []),
            *(["- A functional term across samples: "
               + "; ".join(f"{level} level, `tables/function_{level}_<ontology>.tsv`, or `tables/{n}.tsv` filtered by "
                           "`ontology` and `accession`" for level, n in func)
               + (". Never mix the two levels; EC numbers are `ec:1.1.1.1` in the contig tables and `1.1.1.1` in the "
                  "read tables" if len(func) > 1 else "") + "."] if func else []),
            *(["- Good-quality genomes: `tables/mags.tsv` with `quality_tier == 'high'` (or 'medium'), lineage in "
               "`phylum` ... `species`" + ("; their depth per sample in `tables/mag_abundance.tsv` "
                                            "(`pct_sample_bases`)" if "mag_abundance" in tables else "") + "."]
              if "mags" in tables else []),
            *(["- One genome per species across a run's samples: `tables/mag_clusters.tsv` rows with "
               "`is_representative == True`; their share of each sample's reads in "
               "`tables/mag_cluster_abundance.tsv` (`relative_abundance_pct`)."]
              if "mag_cluster_abundance" in tables else []),
            *(["- Which organisms carry an ARG (linkage, assembled contigs): `tables/arg_contig_long.tsv` ("
               + ", ".join(f"`{c}`" for c in linkage) + "), summarised in `tables/arg_contig_hosts.tsv`."]
              if linkage else []),
            *(["- ARGs shared between MAGs: `tables/arg_cluster_sharing.tsv`."]
              if "arg_cluster_sharing" in tables else []),
            *metal_biocide_recipes(tables),
            "- Software versions: `README.md`, section Software versions (per batch when several were merged).", ""]
    # placeholders (<sample>, taxonomy_<rank>_wide) in backticks outside the fenced run facts, as in README (R5-12)
    fenced = False
    for i, line in enumerate(out):
        if line.startswith("```"):
            fenced = not fenced
        elif not fenced:
            out[i] = _md_inline(line)
    return "\n".join(out)


def plural(n, one, many=None):
    """'1 gene' / '3 genes'."""
    return f"{n:,} {one if n == 1 else (many or one + 's')}"


def metal_biocide_lines(tables):
    """README lines of the metal / biocide levels that ran (roadmap Phase 36d); [] when none did."""
    out = []
    if "metal_biocide_read_long" in tables:
        long = tables["metal_biocide_read_long"][0]
        out.append(f"Reads: {long['panres_id'].nunique():,} PanRes metal / biocide proteins with reads in "
                   f"{plural(long['sample'].nunique(), 'sample')} (`tables/metal_biocide_read_long.tsv`; class totals and "
                   "`metal_biocide_read_status` per sample in `tables/samples_qc.tsv`).")
    if "metal_biocide_contig" in tables:
        contig = tables["metal_biocide_contig"][0]
        out.append(f"Contigs: {plural(len(contig), 'gene')} in "
                   f"{plural(len(contig[['batch', 'assembly']].drop_duplicates()), 'assembly', 'assemblies')} (`tables/metal_biocide_contig.tsv`, with `metal_biocide_cooccurrence` and "
                   "`metal_biocide_contig_identity`).")
    if "metal_biocide_mags" in tables:
        mags = tables["metal_biocide_mags"][0]
        out.append(f"MAGs: {plural(len(mags), 'gene')} in "
                   f"{plural(len(mags[['batch', 'assembly', 'bin']].drop_duplicates()), 'MAG')} (`tables/metal_biocide_mags.tsv`; counts per MAG in `tables/mags.tsv`).")
    if out:
        out.append("These genes are reported apart from the antimicrobial resistance genes (the report's section "
                   "Metal and biocide resistance): they are in no ARG table, tier or count, and the read-level and "
                   "contig-level results are never merged.")
    return out


def metal_biocide_recipes(tables):
    """LLM_GUIDE recipes of the metal / biocide levels that ran; [] when none did."""
    out = []
    if "metal_biocide_read_long" in tables:
        out.append("- Metal / biocide resistance genes of a sample (reads): `tables/metal_biocide_read_long.tsv`, "
                   "filter `sample`, sort `copies_per_cell`; the class totals are in `tables/samples_qc.tsv`. "
                   "`metal_biocide_read_status` blank = not run on the sample; `not_normalised` = run, abundances "
                   "blank; `no_hit` = run, none found (0). Never add the metal and biocide totals (a "
                   "`metal+biocide` gene is in both), and never add them to ARG abundances.")
    if "metal_biocide_contig" in tables:
        out.append("- Metal / biocide genes on mobile elements or next to ARGs: `tables/metal_biocide_contig.tsv` "
                   "(`mobile_class`, `integron_id`, `is_distance_bp`, `bin`; a column that is absent means its tool "
                   "did not run, not that there is none[[merge|, and a blank can mean the same for that row's "
                   "batch]]) and `tables/metal_biocide_cooccurrence.tsv` (`cooccurs_with_arg == 1`). Prefer "
                   "`found_by` both or amrfinderplus, and read `panres_ecoli_homolog == 1` as a likely housekeeping "
                   "gene.")
    if "metal_biocide_mags" in tables:
        out.append("- Which genomes carry metal / biocide genes: `tables/metal_biocide_mags.tsv` (`mag_tier`, "
                   "`mag_species`), counts per MAG in `tables/mags.tsv` (`n_metal_genes`, `n_biocide_genes`). Genes "
                   "on unbinned contigs are in `metal_biocide_contig` only.")
    if out:
        out.append("- Metal / biocide genes by compound: split `compound` on `;`; a gene counts under each of its "
                   "compounds. An element name is a metal; antimicrobial drug class names come from multidrug pumps "
                   "PanRes also types as biocide (`also_drug == 1`) and are not biocide compounds; `Acid` marks "
                   "acid-resistance genes (gad, hde, ydeP, eefA) that PanRes classes as biocide. The figures follow "
                   "these rules.")
    return [resolve(x) for x in out]


def write_docs(outdir, ctx):
    blocks = readme_blocks(ctx)
    (outdir / "README.md").write_text(render_markdown(blocks))
    (outdir / "LLM_GUIDE.md").write_text(llm_guide(ctx))
