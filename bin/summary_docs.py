"""Documentation of bin/results_summary.py's outputs: the column dictionary (one source for the Excel README
sheet, README.md, LLM_GUIDE.md and the report's data dictionary), the tier explanations, and the README / guide
writers (Markdown).
"""

import re

import pandas as pd

from summary_catalog import STAGES
from summary_common import IS_NEAR_KB, generated_date


# The generated documents name the pipeline's parameters (--summary_min_clean_pairs, ...), the ones a pipeline
# user set; the script's own flags (--min-clean-pairs, ...) appear only where the standalone script is described:
# the README's Inputs block (the command it was given) and the batch label of a standalone merge (R5-18).
BATCH_FLAG = "--summary_batch_label; in a standalone merge, the script's --batch-labels"

# ---------------------------------------------------------------------------------------------------------------
# Column dictionary. Per table: a description and its columns as (names, meaning). A name is a column name or a
# token: <metadata> (columns from --metadata), <sample> (one column per sample, in wide tables), <rank> (a
# taxonomic rank column), or re:<regex>. Tables named with <rank> / <ontology> cover a family of tables.
# tests/bin/test_results_summary.sh fails when an emitted column is not documented here.
# ---------------------------------------------------------------------------------------------------------------

SAMPLE_KEY = [("sample", "sample name (the samplesheet's sample column)"),
              ("batch", f"results directory the sample came from ({BATCH_FLAG})"),
              ("<metadata>", "columns of the --sample_metadata table (renamed meta_<name> when they clash with a summary "
                             "column)")]

WIDE_CELL = ("<sample>", "one column per sample. 0 = not detected in a sample of adequate depth; NA_low_depth = "
                         "not detected in a low-depth sample (unknown, not absent); NA_not_run = the method did not "
                         "run on the sample")

WIDE_RPKG = ("<sample>", "one column per sample: RPKM x clean read pairs / 1e6 / genome equivalents. 0 = "
                             "not detected; blank = a call without an RPKM; NA_no_ags = no MicrobeCensus estimate for "
                             "the sample; NA_low_depth / NA_not_run as in the other wide tables")

ASSEMBLY_KEY = [("assembly", "the assembly: a sample name (--assembly_mode assembly), coassembly, or a co-assembly "
                             "group's label (--coassembly_group_by)"),
                ("batch", f"results directory the assembly came from ({BATCH_FLAG}); with the "
                          "assembly, the key: every ungrouped co-assembly is called coassembly, and two batches can "
                          "have groups of the same name")]

TABLE_DOCS = {
    "samples_qc": {
        "title": "Per-sample summary",
        "description": "One row per sample: read pairs per step, depth flags, taxonomy and ARG counts, and the "
                       "functional and cell-count estimates of the stages that ran.",
        "columns": SAMPLE_KEY + [
            ("raw_pairs", "read pairs before QC (Reads_report.csv counts single reads; this is reads / 2, as in the "
                          "next two columns)"),
            ("qc_pass_pairs", "read pairs after fastp; equal to raw_pairs with --quality_control false"),
            ("clean_pairs", "read pairs after host/contaminant removal; equal to raw_pairs with --quality_control "
                            "false. Blank for a sample --min_read_sample dropped after fastp"),
            ("classified_fraction", "fraction of reads the taxonomic profiler classified (sylph: skewed upward when "
                                    "--sylph_read_seq_id is not set and many reads come from genomes absent from "
                                    "the database)"),
            ("pct_removed_qc", "% of raw read pairs removed by fastp (0 with --quality_control false: not checked)"),
            ("pct_removed_decontam", "% of raw read pairs removed by host/contaminant filtering (0 with "
                                     "--quality_control false: not checked)"),
            ("pct_clean", "% of raw read pairs kept"),
            ("low_depth", "clean_pairs below --summary_min_clean_pairs: absence calls in this sample are not "
                          "informative. Blank when the sample has no read count (it is in other tables of its "
                          "results directory but not in Reads_report.csv), so its depth is unknown"),
            ("depth_class", "clean read pairs binned at --summary_min_clean_pairs and --summary_depth_marks (<1M, "
                            "1M-10M, ...)"),
            ("mean_read_length", "mean read length after fastp (mean of R1 and R2), bp"),
            ("nonpareil_coverage", "Nonpareil (--nonpareil): estimated average coverage (0-1) of the sample's "
                                   "community at its sequenced depth, from the redundancy of the k-mers of its R1 "
                                   "reads; below --summary_min_nonpareil_coverage the sample is listed under Attention"),
            ("nonpareil_diversity", "Nonpareil's sequence diversity index Nd (the fitted curve's location on a log "
                                    "scale of sequencing effort; higher = more diverse); blank when the curve could "
                                    "not be fitted"),
            ("nonpareil_depth_95pct", "read pairs Nonpareil's model projects for 95 % coverage (LR* in read "
                                      "pairs); blank when the curve could not be fitted. Above clean_pairs: more "
                                      "sequencing would still find new sequence diversity"),
            ("taxonomy_db", "taxonomic profiler and database label of the taxonomy tables"),
            ("n_species, shannon", "named species detected and Shannon index (natural log) of their relative "
                                    "abundance, renormalised over them; taxa without a species name are left out. "
                                    "Blank when the profile stops above species (Bracken at --bracken_tax_level G or "
                                    "higher)"),
            ("arg_status", "ok, NA_low_depth or NA_not_run (no output of the primary ARG method for the sample)"),
            ("n_arg_calls_tier1, n_arg_calls_tier2, n_arg_calls_tier3, n_arg_calls_tier4",
             "calls of the primary ARG method per tier (allele rows; tier 4 = mutation dependent, only "
             "resistance_snp_status card_snp_present rows carry a known resistance mutation)"),
            ("acquired_genes, acquired_rpkm", "distinct tier 1-2 genes of the primary ARG method and their summed "
                                              "gene RPKM"),
            ("n_genes_kmarvel, n_genes_rgi, n_genes_all_methods", "distinct genes per CARD-based ARG method (K-MARVEL, "
                                                                  "RGI at the coverage cutoff) and found by both"),
            ("n_genes_args_oap", "distinct CARD genes ARGs-OAP detected (argNorm's mapping of its SARG hits, at "
                                 "least --summary_args_oap_min_hits strong hits; arg_method_comparison); blank where "
                                 "ARGs-OAP or a CARD method did not run"),
            ("args_oap_n16S, args_oap_ncell", "ARGs-OAP stage one estimates of 16S copies and of cells (from "
                                              "essential single-copy genes), pairs and singletons summed; nCell is "
                                              "the copies_per_cell denominator of the SARG tables"),
            ("sarg_n_subtypes, sarg_copies_per_cell", "ARGs-OAP: distinct SARG subtypes found and their summed copies "
                                                      "per cell; blank when ARGs-OAP did not run or had no 16S or cell "
                                                      "estimate"),
            ("mc_avg_genome_size_bp, mc_genome_equivalents", "MicrobeCensus average genome size (bp) and genome "
                                                             "equivalents (total bases / AGS), the CPGE denominator; "
                                                             "an estimate of cells, like args_oap_ncell but from "
                                                             "other marker genes, so the two differ"),
            ("func_reads_assigned, func_fraction_annotated", "read functional profile: reads the backend assigned "
                                                             "(Woltka: to WoL ORFs; HUMAnN: every read given to it; "
                                                             "mates counted separately) and the share of them with "
                                                             "any functional term (HUMAnN: the reads it did not leave "
                                                             "unmapped, 1 - READS_UNMAPPED / reads given)"),
            ("pct_reads_on_genes", "% of the sample's reads (mates counted separately) featureCounts placed on "
                                   "predicted genes of its assembly (--contig_level_functional; assembly_read_use): "
                                   "the reads the contig-level TPM describes"),
            ("func_contig_genes_annotated_pct, func_contig_annotated_by_abundance_pct",
             "contig-level functional profile: % of the predicted genes with any eggNOG / dbCAN term, and their share "
             "of the sample's TPM"),
        ],
    },
    "diversity": {
        "title": "Alpha diversity per sample",
        "description": "One row per sample and method: each taxonomic profiler's species, and each read-level ARG "
                       "method's genes after the summary's cutoffs. Methods are never combined, and their values "
                       "are not comparable with each other (each has its own unit and cutoff). Richness grows with "
                       "sequencing depth: compare samples of similar depth. A sample with no count for the method has "
                       "no row (the method did not run on it; for ARGs-OAP also a sample it could not normalise or "
                       "one without an argNorm table, as sequencing_depth arg_richness_args_oap).",
        "columns": SAMPLE_KEY + [
            ("method_kind", "taxonomy or arg"),
            ("method", "the taxonomic profiler's name (as in --taxonomic_profiler) or the read-level ARG method "
                       "(kmarvel, rgi, args_oap)"),
            ("counted_unit", "what is counted: species (named species of the profile, as samples_qc n_species) or gene "
                     "(K-MARVEL: a gene of its published calls, alleles collapsed; RGI: an ARO term; ARGs-OAP: a SARG "
                             "subtype)"),
            ("counting_rule", "the rule an entry passes to be counted, with the cutoff used"),
            ("richness", "entries counted (a profiler: samples_qc n_species; an ARG method: sequencing_depth "
                         "arg_richness_<method>). 0 = the method ran and counted nothing; the other columns are "
                         "then blank"),
            ("shannon", "Shannon index, -sum(p ln p), natural logarithm; p = an entry's share of the abundance: "
                        "relative abundance for species (samples_qc shannon), reads per reference length for "
                        "K-MARVEL and RGI genes, SARG copies for ARGs-OAP subtypes"),
            ("simpson", "Gini-Simpson index, 1 - sum(p^2): the chance that two draws are different entries"),
            ("hill_q1, hill_q2", "Hill numbers (effective number of entries) of order 1, exp(shannon), and order 2, "
                                 "1 / sum(p^2); richness is the Hill number of order 0"),
            ("pielou", "Pielou's evenness, shannon / ln(richness); blank with one entry"),
        ],
    },
    "sequencing_depth": {
        "title": "Sequencing depth per sample",
        "description": "One row per sample: how far its depth goes for the community (Nonpareil) and for the "
                       "resistance genes each read-level ARG method reports. The ARG columns of a method exist "
                       "when it ran; they are blank for a sample it gave no result for. ARG load is not repeated "
                       "here; when the methods ran it is in samples_qc acquired_rpkm (K-MARVEL / RGI) and "
                       "sarg_copies_per_cell (ARGs-OAP), and in the arg_*_rpkg tables (with MicrobeCensus).",
        "columns": SAMPLE_KEY + [
            ("clean_pairs", "read pairs after host/contaminant removal (as samples_qc)"),
            ("nonpareil_coverage, nonpareil_diversity, nonpareil_depth_95pct", "Nonpareil's values, as in "
                                                                               "samples_qc (when --nonpareil ran)"),
            ("arg_richness_kmarvel, arg_richness_rgi, arg_richness_args_oap",
             "genes the method reports in the sample after the summary's cutoff: K-MARVEL genes (alleles of one gene "
             "count once, as samples_qc n_genes_kmarvel); RGI ARO terms "
             "covered over at least --rgi_summary_min_coverage; SARG subtypes with at least "
             "--summary_args_oap_min_hits read hits, counted from argNorm's per-hit table. 0 = the method ran and "
             "counted nothing. Blank where the method did not run; ARGs-OAP's is also blank where it ran with no "
             "count: the sample was not normalised (samples_qc sarg_copies_per_cell blank), or its results "
             "directory has no argNorm table (no SARG hit in any of its samples, or a directory made before "
             "argNorm). samples_qc args_oap_n16S is blank only where ARGs-OAP did not run"),
            ("arg_saturation_kmarvel, arg_saturation_rgi, arg_saturation_args_oap",
             "half-depth ratio: genes expected with half the sample's reads / genes at full depth (arg_rarefaction "
             "at read_fraction 0.5 over read_fraction 1). Near 1: halving the reads would lose few genes. Blank when the "
             "method reports no gene. An ARGs-OAP ratio below --summary_min_arg_saturation lists the sample under "
             "Attention; the K-MARVEL and RGI ratios raise no item. "
             "ARGs-OAP: from thinning its read hits, close to what real subsamples give; K-MARVEL and RGI: from "
             "a coverage model, a rougher approximation checked on a single sample, which reads low for RGI"),
            ("arg_detection_reads_kmarvel, arg_detection_reads_rgi, arg_detection_reads_args_oap",
             "detection limit: the reads a gene needs to pass the method's rule, on the scale of the method's own "
             "read count (K-MARVEL: supporting read pairs, which the model takes as its reads; RGI: mapped reads). "
             "K-MARVEL and RGI: the count on a 1 kb gene whose expected coverage of it reaches the cutoff "
             "(--kmarvel_min_coverage; --rgi_summary_min_coverage; a cutoff above 99.9 % is taken as 99.9 %), at "
             "the sample's mean read length (150 without a fastp report). ARGs-OAP: expected read hits of a subtype for at least "
             "--summary_args_oap_min_hits of them with 95 % probability, whatever its length"),
        ],
    },
    "arg_rarefaction": {
        "title": "ARG richness rarefaction",
        "description": "One row per sample, read-level ARG method and share of the reads: the genes the method "
                       "would be expected to report with that share (the curves of figure arg_rarefaction_curves). "
                       "ARGs-OAP: binomial thinning of each SARG subtype's read hits. K-MARVEL and RGI: each "
                       "gene's coverage of its reference scaled with the reads (Lander-Waterman), counted when it "
                       "still reaches the cutoff, so their curves move in whole genes.",
        "columns": SAMPLE_KEY + [
            ("method", "kmarvel, rgi or args_oap"),
            ("read_fraction", "share of the sample's reads kept (0.05 to 1)"),
            ("read_pairs_kept", "clean_pairs x read_fraction"),
            ("expected_richness", "genes expected at that share; at read_fraction 1 the number counted now "
                                  "(sequencing_depth arg_richness_<method>; for K-MARVEL the calls whose reported "
                                  "coverage reaches --kmarvel_min_coverage)"),
        ],
    },
    "taxonomy_long": {
        "title": "Taxonomy, long format",
        "description": "One row per sample and taxon (genome for sylph) with abundance > 0.",
        "columns": SAMPLE_KEY + [
            ("taxon_id", "taxon identifier of the profiler (sylph: GTDB genome accession)"),
            ("<rank>", "lineage of the taxon (GTDB names keep their suffixes, e.g. Enterococcus_B)"),
            ("relative_abundance", "% of the profiled (classified) community; sylph: taxonomic abundance"),
            ("est_read_pairs", "read pairs assigned to the taxon (sylph: sequence_abundance / 100 x clean read "
                               "pairs)"),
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
            ("re:^n_.+_detected$", "groups (--summary_group_by) with at least one detection"),
            ("pct_samples_detected", "n_samples_detected / n_samples_evaluable x 100"),
            ("mean_abundance", "mean relative abundance % over the evaluable samples"),
            ("median_abundance_when_detected, max_abundance", "median over the samples where detected, and maximum, "
                                                              "relative abundance %"),
        ],
    },
    "watchlist": {
        "title": "Watchlist taxa",
        "description": "Relative abundance (%) of each watchlist taxon (assets/summary_watchlist.tsv or "
                       "--summary_watchlist): species rows match the species, genus rows every species of the genus, GTDB "
                       "suffixes removed.",
        "columns": [("taxon, rank, note", "the watchlist entry and its source"),
                    ("matched_names", "profiler names that matched (GTDB names with suffixes)"),
                    ("n_samples_detected", "samples where the taxon is detected (blank when not evaluated)"),
                    ("<sample>", "relative abundance %; 0 = not detected; NA_low_depth = not detected in a low-depth "
                                 "sample; NA_not_evaluated = the profile stops above the taxon's rank (Bracken at "
                                 "--bracken_tax_level G or higher). A sample with no taxon detected has no column")],
    },
    "arg_long": {
        "title": "ARG calls of the CARD-based methods, long format",
        "description": "Every K-MARVEL call and every RGI ARO at or above the coverage cutoff, one row per sample "
                       "and ARO (allele). The primary method's rows come first.",
        "columns": SAMPLE_KEY + [
            ("method", "kmarvel or rgi; the ARG matrices use the primary method only"),
            ("tier, category, tier_note", "pipeline-defined reporting tier from the tier rule table (1 high-concern "
                                          "acquired, 2 other acquired, 3 intrinsic/efflux/regulator, 4 mutation dependent), the rule's "
                                          "category and note"),
            ("gene", "allele numbers collapsed (KPC-2 -> KPC; OXA alleles -> their CARD OXA subgroup)"),
            ("aro_full_name, aro_id, gene_family, drug_class, resistance_mechanism, model",
             "CARD annotation of the ARO: name, accession, AMR gene family, drug classes (';' separated), resistance "
             "mechanism and CARD model type"),
            ("identity, median_kmer_depth", "K-MARVEL: identity of the assembled gene to the CARD reference (%) and "
                                            "the median k-mer depth; blank for RGI"),
            ("assembly_coverage", "K-MARVEL: % of the reference covered by the assembled gene; RGI: % of the ARO's "
                                  "best-covered reference sequence covered by reads"),
            ("supporting_reads", "read pairs: K-MARVEL supporting read pairs; RGI: mapped reads / 2, summed over the "
                                 "ARO's reference sequences (fractional when the reads are odd)"),
            ("gene_length_nt", "reference length in nt: K-MARVEL: CARD reference protein x 3; RGI: Reference Length "
                               "of the best-covered sequence"),
            ("rpm, rpkm", "supporting read pairs per million clean read pairs; RPM per kb of gene_length_nt"),
            ("gene_rpkm", "RPKM of the gene in the sample, on its gene_representative row (K-MARVEL: the "
                          "best-supported allele; RGI: summed over all the gene's AROs with reads, those below the "
                          "coverage cutoff included, see rgi_gene_read_pairs)"),
            ("resistance_snp_status", "tier 4 only: card_snp_present (a CARD snps.txt resistance mutation is among "
                                      "K-MARVEL's mutation_data), no_card_snp, no_snp_definition, not_checked (no "
                                      "K-MARVEL database given), not_checked_rgi (RGI bwt does not report "
                                      "mutations). CARD lists some common polymorphisms (E. coli MarR Y137H), so "
                                      "card_snp_present is necessary, not sufficient, evidence of resistance"),
            ("resistance_snps_found", "the CARD resistance mutation(s) found"),
            ("kmer_blast_discordant", "K-MARVEL: its k-mer assignment and its BLAST best hit name different AROs "
                                      "(blank for RGI)"),
            ("blast_predicted_aro_name", "K-MARVEL: the ARO of the BLAST best hit"),
            ("gene_representative", "True for the row that represents the gene in the sample (K-MARVEL: the "
                                    "best-supported allele, as alleles of one gene share their reads; RGI: the "
                                    "detected, best-covered ARO); matrices and figures use these rows only"),
            ("card_plasmid_associated", "CARD prevalence lists this ARO on NCBI plasmids (with --card_prevalence)"),
            ("candidate_hosts", "species detected in the same sample that CARD prevalence lists as carriers of this "
                                "ARO, with their abundance. Co-occurrence only: reads are not linked to a host"),
            ("rgi_mapped_reads", "RGI: mapped reads (mates counted separately) summed over the ARO's sequences"),
            ("rgi_best_ref", "RGI: source of the best-covered reference sequence (CARD, or WildCARD and the species "
                             "it came from)"),
            ("rgi_gene_coverage", "RGI: best coverage of any ARO of the gene"),
            ("rgi_gene_read_pairs", "RGI: read pairs of the gene, summed over all its AROs with reads (the read "
                                    "count behind gene_rpkm and arg_method_comparison's rgi_read_pairs)"),
            ("rgi_kmer_hosts, rgi_host_check", "RGI k-mer pathogen of origin (top hosts, reads) and whether the top "
                                               "host is a watchlist taxon (watchlist_host, non_watchlist_host, "
                                               "genus_level_host, no_kmer_host, no_kmer_data)"),
            ("mutation_data", "K-MARVEL: every amino-acid difference from the reference (not only resistance "
                              "mutations)"),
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
        "description": "Primary ARG method: the tier 1 (high-concern acquired) rows of arg_gene_rpkm. Header only when the "
                       "primary method found no tier 1 gene; tier 1 genes found only by another method are in "
                       "arg_method_comparison.",
        "columns": [("gene", "gene"), ("category", "tier 1 category"), WIDE_CELL],
    },
    "group_arg_detection": {
        "title": "Tier 1-2 genes per group",
        "description": "Per --summary_group_by group and tier 1-2 gene of the primary method: detections and the pattern in "
                       "--summary_order_by order.",
        "columns": [("re:.*", "")],  # replaced at run time: the first column is the --group-by column
    },
    "arg_method_comparison": {
        "title": "Read-level ARG methods, per sample and gene",
        "description": "Genes (alleles collapsed) detected by any read-level method on the samples the CARD-based "
                       "methods (K-MARVEL, RGI) ran on. ARGs-OAP is compared through argNorm's mapping of its SARG "
                       "hits to CARD AROs (detection only: its copies per cell are not comparable with read pairs).",
        "columns": SAMPLE_KEY + [
            ("gene, tier, category, gene_family", "gene and its annotation"),
            ("detected_by", "the methods that detected the gene, e.g. K-MARVEL + RGI, RGI + ARGs-OAP, K-MARVEL only"),
            ("detected_kmarvel, detected_rgi", "True when the method detected the gene (RGI: >= the coverage cutoff)"),
            ("detected_args_oap", "True when at least --summary_args_oap_min_hits ARGs-OAP read hits map to the gene "
                                  "with a Perfect, Strict or Manual argNorm mapping (Loose mappings never count); "
                                  "NA_not_run where ARGs-OAP did not run"),
            ("args_oap_read_hits", "ARGs-OAP filtered read hits (single reads) with a strong mapping to the gene"),
            ("kmarvel_read_pairs", "K-MARVEL supporting read pairs of the gene's best-supported allele"),
            ("rgi_read_pairs", "RGI read pairs of the gene, summed over its AROs (rgi_gene_read_pairs)"),
            ("rgi_gene_coverage", "best coverage of any RGI ARO of the gene (0 = RGI mapped no read to it)"),
            ("rgi_below_cutoff", "a K-MARVEL gene RGI saw with reads below the coverage cutoff: partial coverage, "
                                 "not absence"),
            ("rgi_best_ref, rgi_kmer_hosts, rgi_host_check", "as in arg_long (blank when RGI mapped no read)"),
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
        "description": "ARGS_OAP_REPORT's SARG subtypes, one row per sample and subtype found. A sample's singletons "
                       "are added to its pairs. Gene-level rows are in the run's "
                       "args_oap_summary/args_oap_long.tsv.",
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
                       "that mapping (argNorm mapped every SARG sequence with RGI; one subtype's sequences can reach "
                       "an ARO by different cut-offs). Detection only: the abundance units are in arg_sarg_long.",
        "columns": SAMPLE_KEY + [
            ("sarg_type, sarg_subtype", "SARG type and subtype, as in arg_sarg_long"),
            ("aro_id, aro_name", "the CARD ARO and its name in the K-MARVEL database's CARD release (argNorm's "
                                 "name when that release lacks the ARO)"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed, as in arg_long) and AMR gene family"),
            ("cut_off", "RGI cut-off of argNorm's mapping: Perfect, Strict, Loose (often a homolog: no tier, never "
                        "a detection) or Manual (argNorm's curation)"),
            ("read_hits", "ARGs-OAP filtered read hits of the subtype mapped to the ARO (single reads)"),
            ("tier, category", "reporting tier and category of the CARD gene, by the same rule table as arg_long; "
                               "NA_loose_mapping for a Loose mapping, NA_aro_not_in_card_metadata for an ARO the "
                               "CARD release lacks, NA_no_card_metadata without the K-MARVEL database, "
                               "NA_no_aro_mapping for a hit argNorm maps to no ARO"),
            ("drug_classes", "CARD drug classes the ARO confers resistance to (argNorm), ';'-separated"),
            ("in_comparison", "True when the sample x gene counts as an ARGs-OAP detection in "
                              "arg_method_comparison (>= --summary_args_oap_min_hits strong hits)"),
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
        "title": "Contig ARGs on plasmids, viruses and proviruses (geNomad)",
        "description": "DeepARG genes on the assembled contigs (--contig_tax_and_arg) counted by where geNomad "
                       "(--genomad_prediction) places them, per assembly and ARG class. geNomad's plasmid class "
                       "also takes integrative conjugative elements and transposon cargo (e.g. tetM, ermG-mefA, "
                       "cfxA2), which it has no class for: 'on plasmid' means mobile-element contig, not "
                       "necessarily a plasmid. The per-contig calls are in the run's "
                       "contig_level/summary/Contig_tax_and_arg_prediction.tsv (mobile_class, plasmid_score, "
                       "virus_score, provirus). With IntegronFinder (--integronfinder_prediction) the genes inside an "
                       "integron are counted too; each tool's columns appear only when it ran, and are blank for a "
                       "batch without it.",
        "columns": [
            ("assembly", "the assembly the contigs come from: a sample name, coassembly, or a co-assembly group's "
                         "label"),
            ("batch", f"results directory the assembly came from ({BATCH_FLAG}); with "
                      "the assembly, the key: every ungrouped co-assembly is called coassembly, and two batches can "
                      "have groups of the same name"),
            ("arg_class", "DeepARG predicted ARG class"),
            ("arg_genes", "ARG genes of the class on the assembly's contigs"),
            ("arg_genes_on_plasmid", "of those, genes on contigs geNomad calls plasmid"),
            ("arg_genes_on_virus", "genes on contigs geNomad calls virus (whole contig)"),
            ("arg_genes_in_provirus", "genes overlapping a provirus region geNomad found inside a contig"),
            ("pct_mobile", "% of arg_genes on a plasmid or virus contig or in a provirus (each gene counted once)"),
            ("arg_genes_viral_checkv_high", "CheckV (--checkv_prediction): of the genes on virus contigs or in "
                                            "proviruses, those whose virus CheckV rates Complete or High-quality "
                                            "(>= 90 % complete); a gene in several proviruses counts once, at its "
                                            "best tier; blank for a batch without CheckV"),
            ("arg_genes_viral_checkv_medium", "those whose virus CheckV rates Medium-quality (50-90 % complete)"),
            ("arg_genes_viral_checkv_low", "those whose virus CheckV rates Low-quality (< 50 % complete)"),
            ("arg_genes_viral_checkv_not_determined", "those CheckV could not rate (Not-determined: no reference "
                                                      "match or viral HMM to estimate completeness from), or with no "
                                                      "CheckV row; the four columns sum to arg_genes_on_virus + "
                                                      "arg_genes_in_provirus"),
            ("arg_genes_in_integron", "IntegronFinder (--integronfinder_prediction): genes with at least half "
                                      "their length inside an integron (complete, In0 or CALIN); blank for a batch "
                                      "without IntegronFinder"),
            ("arg_genes_near_is", f"ISEScan (--isescan_prediction): genes within {IS_NEAR_KB} of an IS element on "
                                  "the same contig, overlapping ones included; blank for a batch without ISEScan"),
        ],
    },
    "arg_contig_is_elements": {
        "title": "IS elements on the ARG-bearing contigs (ISEScan)",
        "description": "ISEScan (--isescan_prediction) on the contigs of each assembly that carry an ARG gene (a "
                       "DeepARG hit or an AMRFinderPlus AMR row), not on the whole assembly: its IS elements per "
                       "family. The elements with their coordinates are in 06_contig_taxonomy/isescan/; each ARG "
                       "gene's nearest element is in the contig table (is_nearest_family, is_nearest_type, "
                       "is_distance_bp).",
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
        "description": "--metal_biocide_contigs: one row per gene of each assembly that AMRFinderPlus reports as a "
                       "stress gene of subtype METAL or BIOCIDE (its own cutoffs) or whose best hit among the "
                       "metal / biocide proteins of PanRes (DIAMOND blastp, best bit score) passes the run's "
                       "identity and coverage cutoffs. The two sources are joined by Pyrodigal gene id. Metals and "
                       "biocides are two classes: filter on class to read one alone. These genes are in no ARG "
                       "table, tier or count. The columns bin, mobile_class to provirus, integron_* and is_* are "
                       "present only when binning, geNomad, IntegronFinder or ISEScan ran in some results "
                       "directory, and blank for one where the tool did not run. In a single results directory "
                       "an empty integron_id with the column present means the gene is in no integron; in a "
                       "merged summary it can also mean that IntegronFinder did not run for that row's batch (the "
                       "report's metal and biocide section names those directories; the same holds for the other "
                       "context columns).",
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
                                     "gene: usually a chromosomal housekeeping gene of Enterobacteriaceae. A hint, "
                                     "not a filter"),
            ("panres_source", "the databases PanRes took the gene from"),
            ("amrfinderplus_symbol, amrfinderplus_name, amrfinderplus_subtype, amrfinderplus_class, "
             "amrfinderplus_subclass", "AMRFinderPlus's gene symbol and name, METAL or BIOCIDE, and its class and "
                                       "subclass (for example ARSENIC / ARSENITE)"),
            ("amrfinderplus_method, amrfinderplus_identity, amrfinderplus_coverage",
             "how AMRFinderPlus found it (EXACTP, BLASTP, HMM, ...), % identity to and % coverage of its reference"),
            ("bin", "the refined bin of the contig (binning); blank for an unbinned contig"),
            ("mobile_class, plasmid_score, virus_score, provirus",
             "geNomad (--genomad_prediction): plasmid, virus or chromosome call of the contig, its scores, and the "
             "provirus regions the gene overlaps"),
            ("integron_id, integron_type", "IntegronFinder (--integronfinder_prediction): the integrons that hold at "
                                           "least half the gene, and their type (complete, In0, CALIN)"),
            ("is_nearest_family, is_nearest_type, is_distance_bp",
             "ISEScan (--isescan_prediction): the nearest IS element on the contig, complete or partial, and its "
             "distance in bp (0 = overlapping); blank when the contig has none"),
            ("is_arg, arg_called_by", "1 when an ARG tool calls this same gene an ARG, and the tools that do"),
            ("contig_other_arg_genes, contig_other_args", "the other genes of the contig an ARG tool calls: their "
                                                          "number and names"),
            ("arg_tools", "the contig ARG tools whose calls were read (deeparg, amrfinderplus, rgi), so that 'no "
                          "ARG' can be told from a tool that did not run"),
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
        "description": "One row per refined MAG and metal / biocide resistance gene (--metal_biocide_mags): the "
                       "genes of metal_biocide_contig whose contig is in a bin. No search of its own. A gene on "
                       "an unbinned contig is not here, and binners often leave plasmids and other mobile "
                       "elements out of a bin, so a MAG's list is a lower bound. Join mags on batch, assembly and "
                       "bin for the MAG's other columns. These genes are in no ARG table, tier or count.",
        "columns": ASSEMBLY_KEY + [
            ("bin", "the refined bin (MAG), as in mags"),
            ("mag_tier", "the MAG's MIMAG quality tier (mags quality_tier)"),
            ("mag_phylum, mag_family, mag_genus, mag_species", "the MAG's GTDB-Tk classification at those ranks "
                                                               "(mags); blank when GTDB-Tk gave none"),
            ("cluster", "the MAG's dereplication cluster (mag_clusters), present only when some results directory "
                        "ran --dereplicate_mags; blank for a MAG that was not clustered"),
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
                       "count every such hit whatever the identity cutoff: the genes reported in "
                       "metal_biocide_contig are those at the run's --metal_biocide_min_identity (min_identity; "
                       "90 % by default, where they are the band >=90). Below the cutoff, the bands show how many "
                       "more distant homologs exist; those were not verified: in the evaluation most were "
                       "housekeeping transporters and regulators.",
        "columns": ASSEMBLY_KEY + [
            ("class", "metal or biocide (a metal+biocide protein counts in both)"),
            ("identity_band", "50-70, 70-90 or >=90 (% identity of the best hit)"),
            ("genes", "genes in the band"),
            ("min_coverage", "the coverage cutoff of the run (% of the PanRes protein)"),
            ("min_identity", "the run's identity cutoff (--metal_biocide_min_identity, %) for the genes of "
                             "metal_biocide_contig; blank for a results directory made before it was recorded"),
        ],
    },
    "metal_biocide_read_long": {
        "title": "Metal and biocide resistance genes in the reads",
        "description": "One row per sample and PanRes metal / biocide protein with reads (--metal_biocide_reads): "
                       "ARGs-OAP with those proteins as its database, at its defaults (a read counts at identity "
                       ">= 80 %, >= 25 amino acids, e-value <= 1e-7), normalised as it normalises SARG. Totals per "
                       "class or compound are sums of these rows: a gene of class metal+biocide counts in both "
                       "classes, and a gene with several compounds in each of them, so compound totals do not add "
                       "up to the class total. The class totals per sample are in samples_qc. A sample without a "
                       "row had no read on these proteins, or the stage did not run on it, or it could not be "
                       "normalised: in samples_qc the totals are 0 for the first and blank for the other two, which the "
                       "stage's metal_biocide_read_cells.tsv (status) tells apart. The table carries no metadata "
                       "column: join samples_qc on sample. Never merged with the SARG tables, the ARG tables or the "
                       "contig-level metal / biocide tables.",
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
        "description": "IntegronFinder (--integronfinder_prediction, default mode) on each assembly's contigs: complete "
                       "integrons (an integrase and attC sites), In0 (an integrase without attC sites) and CALIN "
                       "(clusters of attC sites without an integrase). A CALIN with two weak attC sites is a "
                       "candidate, not a confirmed integron remnant. The integrons with their elements are in "
                       "06_contig_taxonomy/integronfinder/; the ARG genes inside one are counted in "
                       "arg_contig_mobile.",
        "columns": ASSEMBLY_KEY + [
            ("integrons_complete", "complete integrons"),
            ("integrons_in0", "In0: an integron integrase without attC sites"),
            ("integrons_calin", "CALIN: clusters of attC sites without an integrase"),
            ("contigs_with_integron", "contigs with at least one of them"),
        ],
    },
    "function_read_long": {
        "title": "Read-level functional profile, long format",
        "description": "AGGREGATE_READ_FUNCTIONS' read_function_abundance.tsv of every batch: one row per sample and "
                       "term. The terms of one ontology do not add up to the annotated reads (an ORF can carry "
                       "several terms).",
        "columns": SAMPLE_KEY + [
            ("backend", "woltka, superfocus or humann"),
            ("ontology", "ko, ec, cog (COG functional category letters), pfam, metacyc (Woltka); seed_level1-3 "
                         "(SUPER-FOCUS); ko, ec, metacyc (HUMAnN)"),
            ("accession, term_description", "term and its name (blank where the backend gives none; COG "
                                             "categories named from NCBI COG)"),
            ("abundance_cpge", "CPGE: reads per kb per genome equivalent (RPK / genome equivalents; "
                               "see CPGE in the units list). Blank without MicrobeCensus, or for SUPER-FOCUS"),
            ("abundance_native, native_unit", "abundance in the backend's unit (Woltka, SUPER-FOCUS: reads, mates "
                                              "counted separately and fractional for multi-hit reads; HUMAnN: RPK, "
                                              "mates counted separately)"),
        ],
    },
    "function_read_<ontology>": {
        "title": "Read-level functional profile per ontology, wide",
        "description": "One row per term, one column per sample, in CPGE (reads per kb per genome equivalent) "
                       "when the backend computes it, else in its native unit (the README and the sheet's unit say which). "
                       "Rows sorted by mean abundance.",
        "columns": [("accession", "term"), ("description", "term name (COG categories named from NCBI COG)"),
                    ("<sample>", "abundance; 0 = term not found; NA_no_ags = no MicrobeCensus estimate for the "
                                 "sample, so no CPGE; NA_low_depth / NA_not_run as in the other wide tables")],
    },
    "arg_gene_rpkg": {
        "title": "ARG genes x samples (RPKG)",
        "description": "arg_gene_rpkm per genome equivalent: supporting read pairs per kb of gene per "
                       "genome equivalent (an estimate of cells), so samples of different average genome size compare. "
                       "Written when MicrobeCensus ran.",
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
        "description": "One row per assembly (MEGAHIT): BBMap statistics of all its contigs, and how many passed the "
                       "length filter that every contig-based step uses (binning, contig taxonomy, ARGs, functions). "
                       "MEGAHIT is not reproducible run to run: the same reads give slightly different contigs.",
        "columns": ASSEMBLY_KEY + [
            ("assembly_mode", "assembly (one per sample) or coassembly (all samples, or one --coassembly_group_by "
                              "group, pooled)"),
            ("contigs, assembly_length_mb", "contigs MEGAHIT wrote and their total length (Mb)"),
            ("n50_kb, l50", "N50 (kb): half of the assembly is in contigs at least this long; L50: how many contigs "
                            "that takes (BBMap prints them the other way round, as N/L50 = count/length)"),
            ("max_contig_kb", "longest contig (kb)"),
            ("gc_pct", "GC content of the contigs (%)"),
            ("min_contig_length_bp, contigs_kept, pct_contigs_kept", "length filter (--bbmap_length) and the contigs "
                                                                     "it kept, as a number and % of contigs"),
        ],
    },
    "assembly_read_use": {
        "title": "Reads on the assembly",
        "description": "Per sample, the share of its reads featureCounts placed on the contigs of its assembly (a "
                       "co-assembly under --assembly_mode coassembly, its group's with --coassembly_group_by) and on "
                       "their predicted genes. "
                       "Reads not on contigs are outside every contig-based table. NA_not_run without "
                       "--contig_level_functional (featureCounts is part of it).",
        "columns": SAMPLE_KEY + [
            ("assembly", "the assembly the sample's reads were aligned to: the sample itself, coassembly, or its "
                         "co-assembly group's label"),
            ("pct_reads_on_contigs", "% of the sample's reads (mates counted separately) aligned to a filtered contig"),
            ("pct_reads_on_genes", "% of its reads (mates counted separately) assigned to a predicted gene: the "
                                   "reads the contig-level TPM describes"),
        ],
    },
    "mags": {
        "title": "MAGs (refined bins)",
        "description": "One row per refined MAG (Binette, or the single binner's bins): CheckM2 quality, MIMAG tier, "
                       "GTDB-Tk lineage and, with --mag_level_functional, Bakta's rRNA, tRNA and gene counts. A MAG "
                       "here is a refined bin, whatever its quality tier; the column naming it is bin, in this and "
                       "every other table. MAGs of different per-sample assemblies are not dereplicated here: one "
                       "species can appear once per sample (see mag_clusters when --dereplicate_mags ran).",
        "columns": ASSEMBLY_KEY + [
            ("bin", "MAG name in its assembly (binette_binN)"),
            ("binner", "binette (refinement of >= 2 binners) or the single binner"),
            ("completeness_pct, contamination_pct", "CheckM2 estimates (%)"),
            ("checkm2_model", "CheckM2 model behind the completeness (specific neural network or general gradient "
                              "boost)"),
            ("genome_size_mb, contigs, contig_n50_kb, gc_pct, coding_density", "CheckM2: MAG size (Mb), contigs, "
                                                                               "contig N50 (kb), GC (%), coding "
                                                                               "density"),
            ("quality_tier", "MIMAG (Bowers et al. 2017): high = completeness > 90, contamination < 5, 23S + 16S + 5S "
                             "rRNA and >= 18 tRNA amino acids; medium = completeness >= 50, contamination < 10; low = "
                             "the rest. Stricter on rRNA/tRNA than the High/Mid/Low of the run's 04_binning plots"),
            ("tier_basis", "checkm2_rrna_trna: Bakta's rRNA / tRNA checked; checkm2_only: no Bakta, so at most medium"),
            ("gunc_pass", "GUNC (--gunc_prediction): true, or false for a likely chimera (clade_separation_score > "
                          "0.45 at the level where the MAG's genes split the most); blank when GUNC could not score "
                          "it (fewer than 11 genes mapped to its reference). A flag only: quality_tier does not use it"),
            ("clade_separation_score", "GUNC's CSS (0-1) at that level: how cleanly the MAG's genes separate into "
                                       "clades by contig; high = genes of different lineages on different contigs"),
            ("contamination_portion", "GUNC: share of the mapped genes outside the MAG's main clade at that level"),
            ("reference_representation_score", "GUNC's RRS (0-1): how close the MAG is to GUNC's reference genomes; "
                                               "low values (a lineage the reference lacks) make the score unreliable"),
            ("domain, phylum, class, order, family, genus, species", "GTDB-Tk classification (GTDB names; blank where "
                                                                    "it stops)"),
            ("gtdb_closest_reference", "GTDB-Tk's closest reference genome (blank when there is none)"),
            ("rrna_16s, rrna_23s, rrna_5s", "Bakta found the rRNA gene (truncated genes at a contig end count); blank "
                                            "without Bakta"),
            ("trna_aa_types", "standard amino acids with a Bakta tRNA (pseudo tRNAs not counted)"),
            ("cds, pct_hypothetical, crispr_arrays", "Bakta: coding sequences, % of them hypothetical proteins, CRISPR "
                                                     "arrays"),
        ],
    },
    "mag_abundance": {
        "title": "MAG depth per sample",
        "description": "Read depth of each MAG in each sample and the share of the sample's sequenced bases it holds. "
                       "The depth is the mean of its contigs' depths weighted by contig length, from the depths "
                       "MetaBAT2 bins on (jgi_summarize_bam_contig_depths: alignments at >= 97 % identity, contig "
                       "ends trimmed), in both assembly modes. Under co-assembly every MAG has a row per sample of "
                       "its co-assembly (all samples, or its --coassembly_group_by group's); under per-sample "
                       "assembly a MAG has a row for its own sample only.",
        "columns": [
            ("assembly", "the assembly the MAG comes from: a sample name, coassembly, or a co-assembly group's "
                         "label"),
            ("batch", f"results directory ({BATCH_FLAG})"),
            ("bin", "MAG name (mags)"),
            ("sample", "sample whose reads give the depth"),
            ("<metadata>", "columns of the --sample_metadata table"),
            ("mean_depth_x", "mean read depth on the MAG's contigs (raw, not normalised)"),
            ("pct_sample_bases", "depth x MAG size / bases sequenced in the sample (MicrobeCensus total bases, all "
                                 "reads; else clean pairs x 2 x mean read length, without singletons) x 100: "
                                 "comparable between samples, unlike raw depth"),
        ],
    },
    "mag_clusters": {
        "title": "Run-level MAG clusters",
        "description": "--dereplicate_mags: galah's clusters of the run's refined MAGs at ani_pct average nucleotide "
                       "identity (skani), one row per clustered MAG. The representative of a cluster is its MAG with "
                       "the highest completeness - 5 x contamination (Binette's CheckM2); MAGs below "
                       "--bin_min_completeness or above --bin_max_contamination are in no cluster. The clusters cover "
                       "this run's samples only: merged batches keep their own clusters, and the same species has "
                       "different cluster names in two batches.",
        "columns": [
            ("batch", f"results directory ({BATCH_FLAG}); clusters never span batches"),
            ("cluster", "the cluster's representative, <assembly>_<bin> (the name of its FASTA in "
                        "04_binning/dereplicated/representatives/)"),
            ("assembly", "the assembly the MAG comes from: a sample name, coassembly, or a co-assembly group's "
                         "label"),
            ("bin", "MAG name (mags)"),
            ("is_representative", "True for the cluster's representative"),
            ("cluster_size", "MAGs in the cluster (1: a genome binned in one assembly only)"),
            ("ani_pct", "the ANI (%) galah clustered at (--dereplicate_ani; 95 ~ species, 99 ~ strain)"),
        ],
    },
    "mag_cluster_abundance": {
        "title": "Run-level MAG clusters per sample",
        "description": "--dereplicate_mags: CoverM genome on the clusters' representatives with each sample's read "
                       "pairs (strobealign; reads at >= 97 % identity), every representative in every sample of the "
                       "run. A read counts once, on the representative it maps best to, so a genome assembled in "
                       "several samples is counted once. Unlike mag_abundance (each MAG against its own assembly's "
                       "alignments), these values compare one set of genomes across all the run's samples; they do "
                       "not extend to other batches.",
        "columns": [
            ("cluster", "the cluster's representative, <assembly>_<bin> (mag_clusters)"),
            ("batch", f"results directory ({BATCH_FLAG})"),
            ("assembly", "the representative's assembly"),
            ("bin", "the representative's MAG name (mags)"),
            ("sample", "sample whose reads were mapped"),
            ("<metadata>", "columns of the --sample_metadata table"),
            ("relative_abundance_pct", "CoverM relative abundance: % of the sample's reads on the representative "
                                       "(the reads on no representative are the rest)"),
            ("mean_depth_x", "CoverM mean read depth over the representative's bases"),
            ("trimmed_mean_x", "CoverM mean depth without the 5 % highest- and lowest-covered positions"),
            ("covered_fraction", "share of the representative's bases covered by at least one read (0-1)"),
        ],
    },
    "arg_contig_long": {
        "title": "Contig ARGs with their taxon and bin",
        "description": "One row per DeepARG hit on an assembled contig (--contig_tax_and_arg), with the contig's "
                       "Metabuli taxon, bin and geNomad class. This is linkage (the ARG and the taxon are on one "
                       "contig), unlike read-level candidate hosts. Counts are genes on contigs, not read abundances; "
                       "ARGs of low-coverage or unassembled genomes are missing. DeepARG calls are predictions: many "
                       "have < 80 % identity to their reference.",
        "columns": ASSEMBLY_KEY + [
            ("contig, contig_length_bp", "contig name and length"),
            ("contig_depth_x", "BlobTools mean read depth of the contig (raw; under co-assembly pooled over all "
                               "samples)"),
            ("arg_gene, arg_class", "DeepARG ARG and its predicted class"),
            ("deeparg_probability, identity_pct", "DeepARG probability and % identity to the best SARG-DeepARG hit"),
            ("host_rank, host_taxon", "lowest of the seven ranks Metabuli reached for the contig and its name "
                                      "(unclassified when none)"),
            ("phylum, genus, species", "Metabuli's phylum, genus and species of the contig (NCBI names)"),
            ("taxonomy_score", "Metabuli's score of the call"),
            ("bin, mag_tier, bin_gtdb_species", "MAG the contig is binned in, its MIMAG tier (mags) and GTDB species; "
                                                "blank for unbinned contigs"),
            ("mobile_class", "geNomad: chromosome, plasmid or virus (blank without --genomad_prediction)"),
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
            ("on_mobile", "of the genes, those on a geNomad plasmid or virus contig"),
        ],
    },
    "arg_contig_abundance": {
        "title": "Contig ARG genes per sample",
        "description": "Each DeepARG gene's read abundance in each sample, from featureCounts on its predicted gene "
                       "(--contig_level_functional): under co-assembly one row per gene and sample, under per-sample "
                       "assembly the gene's own sample only. TPM and CPGE as in the contig-level functional tables.",
        "columns": SAMPLE_KEY + [
            ("assembly", "the assembly the gene was predicted on: a sample name, coassembly, or a co-assembly "
                         "group's label"),
            ("gene_id, contig", "Pyrodigal gene and its contig"),
            ("arg_gene, arg_class", "DeepARG ARG and its predicted class"),
            ("count", "reads featureCounts assigned to the gene (mates counted separately)"),
            ("tpm", "transcripts-per-million style share of the sample's reads on predicted genes (TPM in the "
                    "units list)"),
            ("cpge", "CPGE: reads per kb per genome equivalent (CPGE in the units list; blank "
                     "without MicrobeCensus)"),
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
            ("aro_id, aro_name", "the CARD ARO and its name, as in arg_sarg_card"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed) and AMR gene family"),
            ("cut_off", "RGI cut-off of argNorm's mapping, as in arg_sarg_card"),
            ("tier, category", "reporting tier and category, as in arg_sarg_card"),
            ("drug_classes", "CARD drug classes the ARO confers resistance to (argNorm), ';'-separated"),
            ("bin", "the contig's MAG when the assembly was binned (arg_contig_long, arg_mag_long); blank otherwise"),
        ],
    },
    "arg_contig_amrfinderplus": {
        "title": "Contig ARGs found by AMRFinderPlus, mapped to CARD (argNorm)",
        "description": "One row per ARG gene AMRFinderPlus calls on an assembly's contigs (--amrfinderplus_prediction, "
                       "combined mode with --plus: its AMR rows; stress and virulence rows stay in its own table), "
                       "placed on the Pyrodigal gene, with the CARD ARO argNorm maps it to, the CARD gene and tier, "
                       "and whether DeepARG calls the same gene. Allele names (e.g. blaMUN-1) come from the "
                       "nucleotide search.",
        "columns": ASSEMBLY_KEY + [
            ("contig, gene_id", "contig and Pyrodigal gene; gene_id is blank for a call on no predicted gene"),
            ("element_symbol, element_name", "AMRFinderPlus gene or allele symbol and its name"),
            ("amr_class, amr_subclass", "AMRFinderPlus drug class and subclass (its own vocabulary, upper case)"),
            ("method", "how AMRFinderPlus called it: ALLELEX / EXACTX / EXACTP (an exact or allele match), "
                       "BLASTX / BLASTP, PARTIAL*, HMM"),
            ("identity_pct, coverage_pct", "identity to and coverage of the closest reference (%)"),
            ("accession", "the closest reference protein"),
            ("aro_id, aro_name", "the CARD ARO and its name, as in arg_sarg_card"),
            ("gene, gene_family", "the CARD gene (allele numbers collapsed) and AMR gene family"),
            ("cut_off", "RGI cut-off of argNorm's mapping, as in arg_sarg_card"),
            ("tier, category", "reporting tier and category, as in arg_sarg_card: the gene's tier in K-MARVEL / RGI "
                               "or in ARGs-OAP / DeepARG when they have the gene (AMRFinderPlus never changes theirs), "
                               "else its lowest tier among AMRFinderPlus' hits"),
            ("drug_classes", "CARD drug classes the ARO confers resistance to (argNorm), ';'-separated"),
            ("found_by_deeparg", "DeepARG calls the same Pyrodigal gene"),
            ("found_by_rgi", "RGI calls the same Pyrodigal gene (--rgi_contig_prediction); absent unless it ran in "
                             "a results directory that has rows in this table, blank for a results directory "
                             "where it did not run"),
            ("mobile_class", "geNomad's class of the contig (--genomad_prediction); absent otherwise"),
            ("integron_id, integron_type", "the integron the gene lies in (--integronfinder_prediction), as in the "
                                           "contig table; absent otherwise"),
            ("is_nearest_family, is_distance_bp", "the nearest IS element on the contig and its distance in bp, 0 "
                                                  "when they overlap (--isescan_prediction); absent otherwise"),
            ("bin", "the contig's MAG when the assembly was binned; absent otherwise"),
        ],
    },
    "arg_contig_rgi": {
        "title": "Contig ARGs found by RGI (CARD)",
        "description": "One row per gene RGI calls on an assembly's contigs (--rgi_contig_prediction: rgi main in "
                       "protein mode on the Pyrodigal proteins, BLAST; Perfect and Strict hits, no Loose hits), with "
                       "its CARD ARO, the gene and tier of the read-level calls, and whether the other contig ARG "
                       "tools call the same gene. A Strict hit passes the model's curated bit-score cutoff, which "
                       "says nothing about identity: check identity_pct before reading a hit as the named gene.",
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
            ("tier, category", "reporting tier and category, as in arg_long: the gene's tier in K-MARVEL / RGI on "
                               "the reads, else in ARGs-OAP / DeepARG / AMRFinderPlus when they have the gene (RGI "
                               "on the contigs never changes theirs), else its lowest tier among these hits"),
            ("found_by_deeparg", "DeepARG calls the same Pyrodigal gene"),
            ("found_by_amrfinderplus", "AMRFinderPlus calls the same Pyrodigal gene (--amrfinderplus_prediction); "
                                       "absent unless it ran in a results directory that has rows in this table, blank "
                                       "for a results directory where it did not run"),
            ("mobile_class", "geNomad's class of the contig (--genomad_prediction); absent otherwise"),
            ("integron_id, integron_type", "the integron the gene lies in (--integronfinder_prediction), as in the "
                                           "contig table; absent otherwise"),
            ("bin", "the contig's MAG when the assembly was binned; absent otherwise"),
        ],
    },
    "arg_contig_method_overlap": {
        "title": "Contig ARG genes by the tools that find them",
        "description": "Per assembly, the ARG genes of the contig table by the contig ARG tools that call them (the "
                       "same Pyrodigal gene), with each tool's class. The tools' classes are different vocabularies "
                       "and are kept apart. Results directories with DeepARG alone are left out.",
        "columns": ASSEMBLY_KEY + [
            ("found_by", "without RGI on the contigs: both, deeparg_only or amrfinderplus_only. Where RGI ran "
                         "(--rgi_contig_prediction): the tools that call the gene joined by '+', in the order "
                         "deeparg, amrfinderplus, rgi (deeparg+amrfinderplus+rgi, deeparg+rgi, rgi, ...)"),
            ("deeparg_class", "DeepARG's predicted class (blank when DeepARG does not call the gene)"),
            ("amrfinderplus_class", "AMRFinderPlus' class (blank when it does not call the gene); absent when "
                                    "AMRFinderPlus ran in no results directory"),
            ("rgi_drug_class", "RGI's CARD drug classes, ';'-separated (blank when RGI does not call the gene); "
                               "absent when RGI ran on the contigs in no results directory"),
            ("arg_genes", "ARG genes"),
        ],
    },
    "arg_mag_long": {
        "title": "ARG genes of MAGs and their clusters",
        "description": "One row per ARG gene on a MAG (--arg_bin_clustering: DeepARG hits of the assembly split by "
                       "bin) and its MMseqs2 cluster at 90, 95, 99 and 100 % identity. A cluster is named after its "
                       "representative gene; genes of one cluster share that sequence identity.",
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
        "description": "AGGREGATE_FUNCTIONS' function_abundance.tsv (eggNOG-mapper and dbCAN on the predicted genes of "
                       "the assemblies, --contig_level_functional): one row per sample and term. A gene with two "
                       "terms of an ontology counts fully for each, so an ontology's terms add up to more than the "
                       "genes. Reported apart from the read-level profile (function_read_*), never merged with it.",
        "columns": SAMPLE_KEY + [
            ("backend", "eggnog-mapper or run_dbcan"),
            ("ontology", "ko, cog (COG category letters), ec, pfam (Pfam names), cazy (eggNOG), cazy_dbcan (dbCAN "
                         "families and eCAMI subfamilies)"),
            ("accession, term_description", "term and its name: COG categories from NCBI COG, eggNOG CAZy families "
                                             "from eggNOG; blank for KO, EC, Pfam and dbCAN"),
            ("abundance_tpm", "TPM: RPK_i = count_i / (length_i / 1000); TPM_i = RPK_i / (sum over all j of RPK_j) * "
                              "1e6, summed over the term's genes. The share of the sample's functional pool, relative "
                              "to reads on predicted genes (pct_reads_on_genes); compositional"),
            ("abundance_cpge", "CPGE: reads per kb per genome equivalent, CPGE_i = RPK_i / "
                               "genome_equivalents (CPGE in the units list). Not compositional; blank without "
                               "MicrobeCensus"),
        ],
    },
    "function_contig_<ontology>": {
        "title": "Contig-level functional profile per ontology, wide",
        "description": "One row per term, one column per sample, in CPGE (reads per kb per genome equivalent) "
                       "when MicrobeCensus ran, else in TPM (the README and the sheet's unit say which). Rows sorted by "
                       "mean abundance. Not comparable row by row with function_read_<ontology>: other genes, other "
                       "reads, other units.",
        "columns": [("accession", "term"), ("description", "term name (COG categories, eggNOG CAZy families; blank "
                                                            "for KO, EC, Pfam and dbCAN)"),
                    ("<sample>", "abundance; 0 = term not found; NA_no_ags = no MicrobeCensus estimate for the "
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
    "inserts": ("motus_marker_inserts", "mOTUs: marker-gene inserts the sample's profile rests on (rounded sum of INSERT_RAW "
                                        "over the marker gene clusters of 02_taxonomy/motus/<sample>*.motus.mgc). "
                                        "mOTUs uses only reads on its marker genes, a small share of a sample's "
                                        "reads: a profile on few inserts is low-confidence, so compare this "
                                        "count between samples before comparing their profiles"),
    "count": ("motus_count", "mOTUs: the mOTU's count in the unit of --motus_count_mode (default INSERT_SCALED: "
                             "scaled marker-gene inserts, whole numbers). Not read pairs; the unassigned row is "
                             "not a taxon and is left out"),
}


# samples_qc's class totals and status of --metal_biocide_reads (roadmap Phase 36c, 36d) and the mags counts of
# --metal_biocide_mags (36d): documented only when the stage ran, so the data dictionary of a run without the
# flags is as before
METAL_BIOCIDE = {"reads": False, "mags": False}
METAL_BIOCIDE_READ_COLUMNS = [
    ("metal_copies_per_cell, biocide_copies_per_cell", "--metal_biocide_reads: summed copies per cell of the "
                                                       "metal and of the biocide resistance genes found in "
                                                       "the reads (metal_biocide_read_long; a gene of class "
                                                       "metal+biocide counts in both); 0 when none was "
                                                       "found, blank when the stage did not run on the "
                                                       "sample or ARGs-OAP had no 16S or cell estimate"),
    ("metal_copies_per_16S, biocide_copies_per_16S", "the same totals per 16S rRNA gene copy"),
    ("metal_biocide_read_status", "--metal_biocide_reads, the stage's outcome for the sample: ok, no_hit (no read "
                                  "matched: the totals are 0) or not_normalised (ARGs-OAP had no 16S or no cell "
                                  "estimate: the totals are blank); blank when the stage did not run on the sample"),
]
METAL_BIOCIDE_MAG_COLUMNS = [
    ("n_metal_genes, n_biocide_genes", "--metal_biocide_mags: the MAG's metal and biocide resistance genes "
                                       "(metal_biocide_mags; a gene of class metal+biocide counts in both); 0 for "
                                       "a MAG without one, blank for the MAGs of a results directory the stage "
                                       "did not run in"),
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
        out += [(f"taxonomy_db_{p}", f"{p} (a further profiler of --taxonomic_profiler; not the primary one): "
                                     f"profiler and database label of the taxonomy_{p}_* tables ({label})"),
                (f"n_species_{p}, shannon_{p}", f"{p}: named species detected and Shannon index, computed as "
                                                 "n_species and shannon are for the primary profiler. Not "
                                                 "comparable with another profiler's values"),
                (f"classified_fraction_{p}", f"{p}: " + MOTUS_CLASSIFIED if p == "motus" else
                 f"{p}: fraction of reads it classified"
                 # with mOTUs as the primary profiler classified_fraction is not a share of reads
                 + ("" if MOTUS["primary"] else ", as classified_fraction is for the primary profiler")
                 + ". Not comparable between profilers")]
    return out


def table_doc(name, group_by=None):
    """The TABLE_DOCS entry of a table name, families (<rank>, <ontology>, a further profiler's
    taxonomy_<profiler>_* and watchlist_<profiler>) resolved."""
    m = _PROFILER_TABLE.fullmatch(name)
    if m and (m.group(1) == "taxonomy") == bool(m.group(3)):
        # a further profiler's table: the primary table's columns, with the profiler named
        profiler = m.group(2)
        base = table_doc(f"taxonomy_{m.group(3)}" if m.group(3) else "watchlist", group_by)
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
                    description=f"Profiler {profiler}, a further profiler of --taxonomic_profiler: the same table "
                                f"as {primary}, which is the primary profiler's. Profilers are never combined. "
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
            (group_by or "<group>", "the --summary_group_by group"), ("gene, tier, category", "gene and its annotation"),
            ("n_detected, n_evaluable, n_samples", "samples of the group with the gene; samples where absence is "
                                                   "informative (or the gene was found); all samples of the group"),
            ("first_detected, last_detected", "first and last sample (by --summary_order_by) with the gene"),
            ("pattern", "detection per sample in --summary_order_by order (+ detected, - not detected, NA unknown)")])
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
        cols = {str(c) for c in (list(df.index.names) if index else []) + list(df.columns) if c is not None}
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

# What the summary counts that is not read pairs: the one list every "counts are read pairs, except ..." sentence is
# built from (README / LLM guide units and pitfalls, the report's methods and caveats; roadmap Phase 38a, RW6;
# review W5-02). A column added in another unit goes here
SINGLE_READ_COLUMNS = ["ARGs-OAP's read_count and ppm", "args_oap_read_hits", "read_hits (arg_sarg_card)",
                       "hits (metal_biocide_read_long)", "rgi_mapped_reads", "func_reads_assigned",
                       "the abundance_native of Woltka and SUPER-FOCUS", "arg_contig_abundance count",
                       "pct_reads_on_*"]
SINGLE_READ_SCALE = ["arg_detection_reads_rgi", "arg_detection_reads_args_oap"]
NOT_READ_COUNTS = ["motus_count (mOTUs' scaled marker-gene inserts)", "HUMAnN's abundance_native (RPK)"]


NOT_READ_PAIRS = "{not_read_pairs}"  # placeholder in UNITS and PITFALLS, filled when a document is written


def not_read_pairs():
    """The columns that are not read pairs, in one phrase. The metal / biocide and mOTUs columns are named only when
    their stage ran (set_metal_biocide(), set_motus()), as every text of those stages."""
    single = [c for c in SINGLE_READ_COLUMNS if METAL_BIOCIDE["reads"] or "metal_biocide" not in c]
    other = [c for c in NOT_READ_COUNTS if MOTUS["ran"] or "mOTUs" not in c]
    return (f"these count single reads (mates separately): {', '.join(single)}; these are on that "
            f"single-read scale: {', '.join(SINGLE_READ_SCALE)}; and these are not reads at all: {', '.join(other)}")


def with_units(text):
    """text with NOT_READ_PAIRS filled in for this summary."""
    return text.replace(NOT_READ_PAIRS, not_read_pairs())


UNITS = [
    ("read pairs", "the counts of the summary tables (clean_pairs, supporting_reads, est_read_pairs, ...) except "
                   f"where a column says otherwise: {NOT_READ_PAIRS}. Reads_report.csv and ARGs-OAP nRead count "
                   "single reads too"),
    ("RPM, RPKM", "K-MARVEL / RGI: supporting read pairs per million clean read pairs; RPM per kb of reference gene. "
                  "Comparable between samples of different depth; not copies per cell"),
    ("CPGE", "functional profiles: reads (mates counted separately) per kb of gene per genome equivalent, "
             "the genome equivalents estimated with MicrobeCensus. CPGE_i = RPK_i / genome_equivalents, with RPK_i = count_i / (length_i / 1000) and "
             "genome_equivalents = total_bases / average_genome_size_bp (every base of the clean reads over "
             "MicrobeCensus' average genome size). Proportional to copies per genome, not an estimate of them: a "
             "single-copy gene recovered in full is about 1000 / read length (about 7 for 140 bp reads), and less "
             "where only part of the community is assembled (contig level) or in the reference (read level). "
             "Compare samples and terms with it; not compositional. (The name, copies per genome equivalent, is "
             "kept for the column names.)"),
    ("TPM", "contig-level functional profile: RPK_i = count_i / (length_i / 1000); TPM_i = RPK_i / (sum over all j of "
            "RPK_j) * 1e6. The share of the sample's functional pool attributable to that gene; compositional, and "
            "relative to the reads on predicted genes only (assembly_read_use pct_reads_on_genes)"),
    ("RPKG", "arg_*_rpkg: K-MARVEL / RGI supporting read pairs per kb of gene per genome equivalent "
             "(RPKM x clean read pairs / 1e6 / genome equivalents): the CPGE scale with read pairs, so a single-copy "
             "gene found in full is about 500 / read length"),
    ("relative abundance", "taxonomy: % of the profiled (classified) community; each sample sums to 100. What is "
                           "profiled differs by profiler: Kraken2 + Bracken read estimates (species, unless "
                           "--bracken_tax_level says otherwise), sourmash's "
                           "abundance-weighted k-mer share of the matched genomes, sylph's taxonomic abundance; their "
                           "classified fractions (samples_qc) are not comparable between profilers"),
    ("MIMAG tier", "mags quality_tier: high / medium / low (Bowers et al. 2017); tier_basis says whether Bakta's "
                   "rRNA / tRNA genes were checked (without them a MAG is at most medium)"),
    ("copies per cell", "ARGs-OAP: SARG copies (reads weighted by the share of the reference they cover) / "
                        "ARGs-OAP cell estimate (nCell)"),
    ("NA_low_depth", "not detected in a sample below --summary_min_clean_pairs: unknown, not absent"),
    ("NA_not_run", "the method did not run on the sample (its output is missing)"),
    ("NA_no_ags", "CPGE table: the sample has no MicrobeCensus estimate"),
    ("NA_not_evaluated", "watchlist: the taxonomy profile stops above the taxon's rank (Bracken at "
                         "--bracken_tax_level G or higher): unknown, not absent"),
]

PITFALLS = [
    "geNomad's plasmid class includes integrative conjugative elements and transposon cargo (arg_contig_mobile): "
    "an ARG 'on a plasmid' sits on a mobile-element contig, not necessarily a plasmid.",
    f"Single reads vs pairs: the summary's counts are read pairs (reads / 2), except where the units list says "
    f"otherwise ({NOT_READ_PAIRS}); Reads_report.csv and ARGs-OAP nRead count single reads too.",
    "ARG units are not interchangeable: K-MARVEL / RGI RPKM (read pairs) and ARGs-OAP copies per cell (SARG copies "
    "over the ARGs-OAP cell estimate) measure different things. Compare samples within one unit only.",
    "Two cell estimates: ARGs-OAP nCell and MicrobeCensus genome equivalents (CPGE) come from different marker genes "
    "and differ by tens of percent; they are not interchangeable denominators.",
    "SARG (ARGs-OAP) and CARD (K-MARVEL/RGI) name genes differently: ARGs-OAP's hits are matched to CARD genes "
    "through argNorm's mapping of their SARG sequences (arg_sarg_card; Loose mappings, often a homolog, left out), "
    "for detection only (arg_method_comparison): its copies per cell are not comparable with read pairs. ARGs-OAP "
    "counts any read with a hit, so it lists genes the CARD methods miss at their thresholds.",
    "Alleles share reads (K-MARVEL): a gene is represented by one allele (gene_representative); never sum allele "
    "rows.",
    "RGI bwt lists every reference with at least one mapped read: the summary counts an RGI gene only at >= "
    "--rgi_summary_min_coverage of its best reference; the raw RGI tables are not filtered.",
    "Absence in a low-depth sample is NA_low_depth (unknown), not 0.",
    "Functional terms of one ontology overlap (an ORF carries several terms): the tables are not compositional and a "
    "column does not sum to the annotated reads.",
    "Taxonomic relative abundance is relative to the classified community; the classified fraction is in "
    "samples_qc.",
    "Tier 1 calls of RGI from WildCARD sequences may come from commensal relatives of the clinical gene: check "
    "rgi_kmer_hosts / rgi_host_check.",
    "TPM and CPGE are not interchangeable (the most common error with these tables): TPM is a share of the reads on "
    "predicted genes (compositional), CPGE is reads per kb per genome equivalent (not compositional). Contig-level TPM "
    "describes only the reads on predicted genes, which can be well under half of a sample's reads (assembly_read_use).",
    "A gene with two terms of one ontology counts fully for each (intended): an ontology's terms add up to more than "
    "the gene total.",
    "Read-level (function_read_*) and contig-level (function_contig_*) functional tables come from different genes, "
    "reads and units: never merge or compare them row by row.",
    "Contig ARG tables count genes on assembled contigs, not read abundance: ARGs of low-coverage or unassembled "
    "genomes are missing, and DeepARG calls below 80 % identity are common. Under co-assembly the contig depth is "
    "pooled over all samples; arg_contig_abundance gives each sample's reads on the gene.",
    "MAG quality: the mags quality_tier is MIMAG; the High/Mid/Low classes of the run's 04_binning plots and tables "
    "come from CheckM2 alone, so High there is not the MIMAG high tier. MAGs of different per-sample assemblies are not dereplicated unless --dereplicate_mags ran "
    "(mag_clusters).",
    "MAG depth (mag_abundance) is MetaBAT2's contig depth (alignments at >= 97 % identity) averaged over the MAG's "
    "contigs weighted by their length, the same in both assembly modes; compare samples with pct_sample_bases "
    "rather than raw depth.",
    "An ARG cluster shared by MAGs of different samples or taxa (arg_cluster_sharing) is the same sequence at the "
    "stated identity; it is consistent with transfer, not evidence of it by itself.",
]


# Caveats of optional stages, listed only when the stage ran in some batch (stage key in summary_catalog.STAGES)
STAGE_PITFALLS = {
    "rgi_contig": "RGI on the contigs (arg_contig_rgi, the rgi value of arg_contig_method_overlap found_by) reports "
                  "Strict hits by each model's bit-score cutoff, not by identity. Most genes only RGI calls are "
                  "Strict hits at low identity (median about 40 % on the reference assemblies, against about 98 % "
                  "for genes another tool also calls): distant homologs of efflux, van and regulator families. "
                  "Read identity_pct and cut_off before naming such a gene, and prefer the genes two tools agree "
                  "on for counts.",
    "metal_biocide_contigs": "Metal and biocide resistance genes (metal_biocide_contig) are found by similarity to "
                             "reference genes at high identity, so a community far from the reference organisms "
                             "has few or none: that is no evidence of absence (metal_biocide_contig_identity "
                             "counts the more distant hits). A PanRes hit with panres_ecoli_homolog = 1 is "
                             "usually a chromosomal housekeeping gene (transport, regulation, stress response) "
                             "and not an acquired resistance gene; genes found_by both or by amrfinderplus are "
                             "the better supported ones. With --metal_biocide_contigs ISEScan also reads the "
                             "contigs of these genes; arg_contig_is_elements still counts the ARG-bearing "
                             "contigs only.",
    "metal_biocide_mags": "Metal and biocide genes per MAG (metal_biocide_mags, mags n_metal_genes and "
                          "n_biocide_genes) are the contig-level genes whose contig a binner placed in a bin: no "
                          "search of its own. Plasmids, integrons and other mobile elements are often left "
                          "unbinned, so a MAG without a gene may still carry one on an unbinned contig "
                          "(metal_biocide_contig, bin blank). A co-assembly's MAGs repeat genomes of its samples' "
                          "own assemblies: do not add counts across assemblies.",
    "metal_biocide_reads": "Read-level metal and biocide genes (metal_biocide_read_long, the samples_qc totals) "
                           "are reads at >= 80 % identity to a PanRes metal / biocide protein: genes of organisms "
                           "far from the reference ones are missed, so a low value is no evidence of absence. "
                           "Biocide totals are mostly multidrug efflux pumps (also_drug = 1) and housekeeping "
                           "transporters of Enterobacteriaceae; the database holds only the metal / biocide "
                           "proteins, so reads of a related pump outside the set can be counted for one. Compare "
                           "samples per cell (copies_per_cell); do not add these copies to the SARG or CARD "
                           "figures, and do not compare them with the contig-level gene counts.",
    "isescan": "ISEScan (arg_contig_is_elements, arg_contig_mobile arg_genes_near_is, the contig table's is_* columns) "
               "runs on the contigs that carry an ARG gene (with --metal_biocide_contigs, also a metal or biocide "
               "resistance gene), and arg_contig_is_elements lists those of the ARG-bearing contigs only, so it is no "
               "census of the assembly's IS elements. Its E-value cutoffs depend on how much sequence it searches: elements near "
               "the cutoff, and its complete / partial call (is_nearest_type), can change with the set of contigs, "
               "which depends on the ARG tools that ran. Some DeepARG 'vanS' calls (best hit AY082011.1.gene2.p1) "
               "lie inside IS200/IS605 elements and look like their transposases: they make up many of the genes "
               "at distance 0.",
    "integronfinder": "IntegronFinder's CALIN calls (contig_integrons integrons_calin) are attC clusters without an "
                      "integrase; one of two weak attC sites is a candidate, not a confirmed integron remnant, and "
                      "such calls can change from one assembly of the same reads to another.",
    "nonpareil": "Nonpareil coverage (samples_qc nonpareil_coverage, 0-1) is the share of the sample's community "
                 "its reads already cover: the chance that a new read would match sequence seen before, estimated "
                 "per sample from the redundancy of the k-mers of its R1 reads (R2 and singletons are not used). It "
                 "depends on the sample alone, so it is valid in any batch and comparable across batches. "
                 "nonpareil_depth_95pct is the read pairs the fitted model projects for 95 % coverage, and "
                 "nonpareil_diversity (Nd) the curve's position on the log effort axis; both are blank when Nonpareil "
                 "could not fit the curve (too few reads). The 95 % depth is an extrapolation: below a coverage of about "
                 "0.1 it can change several-fold with the depth it is projected from (billions of read pairs from a "
                 "few million), so read it as an order of magnitude. Nonpareil's k-mer mode has no "
                 "random seed: values move slightly from run to run.",
    "gunc": "GUNC (mags gunc_pass and scores) finds chimeras across distant lineages that CheckM2's completeness and "
            "contamination can miss; a false gunc_pass flags a likely chimera and does not change the MIMAG "
            "quality_tier. Its reference (proGenomes 2.1, 2020; or GTDB r214) is older than GTDB r232: a MAG of a "
            "lineage the reference lacks has a low reference_representation_score and an unreliable call.",
    "dereplication": "MAG clusters (mag_clusters, mag_cluster_abundance) are galah's clusters of one run's MAGs: "
                     "they cover that run's samples only. A study processed in several runs (batches) has one set of "
                     "clusters per batch, whose names do not match across batches; dereplicate the merged MAGs "
                     "downstream for study-wide clusters. Two MAG abundances: mag_abundance is each MAG's depth "
                     "against its own assembly's alignments (BIN_DEPTH), mag_cluster_abundance each representative's "
                     "share of every sample's reads (CoverM); do not mix them.",
    "multisample": "Multi-sample binning (--multisample_binning) gave MetaBAT2 one depth column per sample of the "
                   "assembly's group, from each sample's alignment to the concatenation of the group's assemblies. "
                   "Those depths are competitive (a read of a genome assembled in several samples counts on one copy "
                   "only) and fed MetaBAT2 alone: the MAG depth (mag_abundance) is still each sample's own alignment. "
                   "Bins differ from those of a run without the option.",
    "checkv": "CheckV's quality tiers (arg_contig_mobile arg_genes_viral_checkv_*, and the contig table's "
              "checkv_quality) estimate how complete geNomad's virus or provirus is: completeness from amino-acid "
              "identity to CheckV's genomes, else from its HMMs. Low-quality and Not-determined mean too short or too "
              "novel to judge, not 'not a virus'; Complete needs terminal repeats or flanking host regions. A "
              "provirus's tier is that of the region geNomad cut out, and CheckV may trim host genes from it "
              "(checkv_provirus).",
}


def arg_depth_pitfall(methods):
    """The caveat of the ARG depth tables, naming only the read-level methods of this summary."""
    cov = [m for m in ("K-MARVEL", "RGI") if {"K-MARVEL": "kmarvel", "RGI": "rgi"}[m] in methods]
    checked = []
    if "args_oap" in methods:
        checked.append("the ARGs-OAP curve (thinning of read hits) follows them closely")
    if cov:
        # no measured error on unnamed samples (roadmap Phase 38a, RW6; review W5-07)
        checked.append(f"the {' and '.join(cov)} curve{'s' if len(cov) > 1 else ''} (a coverage model) "
                       f"{'are' if len(cov) > 1 else 'is'} a rougher approximation, checked on a single sample"
                       + (", and the RGI ratio reads low" if "rgi" in methods else ""))
    return ("ARG sequencing depth (sequencing_depth, arg_rarefaction): the half-depth ratio arg_saturation_<method> "
            "says how much of what a method reports now it would still report with half the reads; it does not "
            "estimate how many genes the sample holds, and a ratio near 1 does not rule out rare genes below the "
            "method's detection limit (arg_detection_reads_<method>). It describes the genes that pass the summary's "
            "cutoffs, so a stricter cutoff lowers it. Against real subsamples " + "; ".join(checked) + ". The "
            "Attention item (--summary_min_arg_saturation) is raised from the ARGs-OAP ratio only, so a run "
            "without ARGs-OAP has no ARG depth flag. Diversity values (diversity) of "
            "different methods are not comparable, and richness depends on depth.")


def stage_pitfalls(ctx):
    """The caveats of the optional stages that ran in some batch (README, LLM guide and the report)."""
    ran = {st["key"] for statuses in ctx.get("stage_status", {}).values() for st, status in statuses
           if status.startswith("ran")}
    out = [text for key, text in STAGE_PITFALLS.items() if key in ran]
    ad = ctx.get("summary", {}).get("arg_depth")
    return out + ([arg_depth_pitfall(ad["methods"])] if ad else [])


def pitfalls(ctx):
    """PITFALLS plus the caveats of the optional stages that ran."""
    return [with_units(p) for p in PITFALLS] + stage_pitfalls(ctx)

def stage_rows(stage_status_by_batch):
    """[[stage, status per batch ..., what the summary takes]] for the README / guide stage table."""
    labels = list(stage_status_by_batch)
    rows = []
    for i, st in enumerate(STAGES):
        statuses = [stage_status_by_batch[b][i][1] for b in labels]
        rows.append([st["title"]] + statuses + [st["summary"]])
    return labels, rows


def readme_blocks(ctx):
    """README.md content."""
    s = ctx["summary"]
    tables, figs = ctx["tables"], ctx["figures"]
    blocks = [("h", 1, ctx["title"]),
              ("p", f"BugBuster run-level summary generated on {generated_date()}: {s['n_samples']} samples "
                    f"from {s['n_batches']} results director{'y' if s['n_batches'] == 1 else 'ies'}. Open "
                    "`report/index.html` (or `results_summary.html`) for the report with interactive figures and "
                    "tables" + (", or `results_summary.pdf` for the typeset version" if ctx.get("pdf_written") else "")
                    + ". The HTML report also has one page per sample (`report/samples.html` lists them, the pages "
                    "are in `report/samples/`), which gathers that sample's values from the tables"
                    + ("; the PDF has no per-sample part" if ctx.get("pdf_written") else "")
                    + ". The tables are in `tables/` (TSV) and in "
                    "`results_summary.xlsx` (one sheet each, plus a README sheet with every column). "
                    "`LLM_GUIDE.md` describes this folder for a language model or a script.")]
    labels, rows = stage_rows(ctx["stage_status"])
    blocks += [("h", 2, "What ran"),
               ("p", "Pipeline stages per results directory, and what this summary takes from each. 'not run' stages "
                     "have no output; 'ran, no table found' means the stage ran but its table was not in the results "
                     "directory."),
               ("table", ["Stage"] + labels + ["In this summary"], rows)]
    blocks += [("h", 2, "Samples"),
               ("ul", [f"{s['n_samples']} samples; {s['n_low_depth']} below {ctx['min_pairs']:,} clean read pairs "
                       "(low depth: absence there is unknown, NA_low_depth)"]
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
        trows.append([f"`tables/{name}.tsv`", doc["title"] + (f" ({unit})" if unit else ""), f"{len(df):,}",
                      doc["description"]])
    blocks.append(("table", ["File", "Content", "Rows", "Description"], trows))
    blocks.append(("p", "Every column is described in the README sheet of `results_summary.xlsx` and in "
                        "`LLM_GUIDE.md`."))
    if figs.records:
        blocks += [("h", 2, "Figures"),
                   ("p", "Each figure is in `figures/` as PDF, SVG and PNG (600 dpi), with its plotted values as CSV."),
                   ("table", ["File", "Figure", "How to read it"],
                    [[f"`figures/{r['key']}.*`", r["title"], r["caption"]] for r in figs.records])]
    blocks += [("h", 2, "Units and missing values"), ("table", ["Term", "Meaning"], [[t, with_units(m)] for t, m in UNITS])]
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
                   ("p", "The tiers are pipeline-defined reporting tiers, not a published ranking. Each tier 1 rule "
                         "says its basis: consistent with a resistance of the WHO Bacterial Priority Pathogens List "
                         "2024 (BPPL), or the pipeline's judgement (a last-resort drug, usually on mobile elements). "
                         "The omics-based risk rank of Zhang et al. 2021 (Rank I-IV) is a different scheme and is not "
                         "used. CARD-based calls (K-MARVEL, RGI) get a tier from an editable rule table "
                         f"(`{ctx.get('arg_priority_name', 'arg_priority_tiers.tsv')}`): rules match CARD gene names or "
                         "families, top to bottom, first match wins. ARGs-OAP and DeepARG hits get the tier of the "
                         "CARD gene argNorm maps them to (arg_sarg_card, arg_deeparg_card; none for a Loose "
                         "mapping)."),
                   ("table", ["Tier", "Meaning", "Categories (rule notes)", "Basis"], tier_rows)]
    methods = ctx.get("method_notes", [])
    if methods:
        blocks += [("h", 2, "Methods"), ("ul", methods)]
    blocks += [("h", 2, "Caveats"), ("ul", pitfalls(ctx))]
    if ctx.get("versions_table"):
        blocks += [("h", 2, "Software versions"),
                   ("table", ["Process", "Tool", "Version"], ctx["versions_table"])]
    blocks += [("h", 2, "Inputs"), ("code", "\n".join(ctx["inputs"]))]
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
                   if flag_ran else "not evaluated (only the ARGs-OAP ratio is checked, and "
                   + ("no sample has an ARGs-OAP gene count: no argNorm table)" if s.get("args_oap_ran")
                      else "ARGs-OAP did not run)"))]
    elif s.get("args_oap_ran"):
        # ARGs-OAP is the only read-level ARG method and no sample has an argNorm count (roadmap Phase 38a, RW2)
        out.append("low_arg_saturation_samples: not evaluated (ARGs-OAP ran, but no sample has an ARGs-OAP gene "
                   "count: no argNorm table)")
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
            "3. Wide-table cells are numbers or the codes NA_low_depth, NA_not_run, NA_no_ags, NA_not_evaluated (see Units). Convert "
            "them to missing, not to 0, before statistics.",
            "4. The per-sample tool outputs (raw hits, tool reports) are not in this folder; they stay in the "
            "pipeline's results directory of each batch.", "",
            "## Units and codes", ""]
    out += [f"- **{t}**: {with_units(m)}" for t, m in UNITS]
    out += ["", "## Pitfalls", ""] + [f"- {p}" for p in pitfalls(ctx)]
    labels, rows = stage_rows(ctx["stage_status"])
    out += ["", "## Pipeline stages", "",
            "Status per batch: `ran`, `not run`, or `ran, no table found` (the stage ran but its table was not "
            "found). A stage that did not run has no tables or figures here.", ""]
    for i, st in enumerate(STAGES):
        status = "; ".join(f"{b}: {ctx['stage_status'][b][i][1]}" for b in labels)
        out += [f"### {st['title']}", "", f"- Status: {status}", f"- Turned on by: {st['params']}",
                f"- In this folder: {st['summary']}", ""]
    methods = ctx.get("method_notes", [])
    if methods:
        out += ["## Methods", ""] + [f"- {m}" for m in methods] + [""]
    out += ["## Tables (tables/)", "",
            "Each table is also a sheet of `results_summary.xlsx`. Columns are listed in file order.", ""]
    for name, (df, index) in tables.items():
        doc = table_doc(name, ctx.get("group_by")) or {"title": name, "description": ""}
        unit = ctx.get("table_units", {}).get(name)
        out += [f"### {name}.tsv", "", f"{doc['title']}{f' ({unit})' if unit else ''}: {doc['description']} "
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
    out += ["## Recipes", "",
            "- Which samples are reliable? `tables/samples_qc.tsv`: `low_depth == False`; `depth_class` for depth strata.",
            "- Most abundant species of a sample: `tables/taxonomy_long.tsv`, filter `sample`, sort `relative_abundance`.",
            *(["- Several taxonomic profilers ran. `taxonomy_*` and the `samples_qc` columns `n_species`, `shannon`, "
               "`classified_fraction`, `taxonomy_db` are the primary profiler's ("
               + s["taxonomy_profilers"][0]["profiler"] + "); each further profiler has `taxonomy_<profiler>_*`, "
               "`watchlist_<profiler>` and the same four sample columns ending in `_<profiler>`. Never sum, average "
               "or join abundances across profilers: their databases, taxonomies and abundance definitions differ."]
              if s.get("taxonomy_profilers") else []),
            "- High-concern ARGs (tier 1, a pipeline-defined tier): `tables/arg_long.tsv` with `tier == 1` and `gene_representative == True`; check "
            "`tables/arg_method_comparison.tsv` (`detected_by`) for agreement between K-MARVEL and RGI, and "
            "`rgi_host_check` for the likely host.",
            *(["- Was a sample sequenced deeply enough for its resistance genes? `tables/sequencing_depth.tsv`: "
               "`arg_saturation_<method>` (half-depth ratio; near 1 = few genes lost at half the reads) and "
               "`arg_detection_reads_<method>` (reads a gene needs to be reported); the curves are in "
               "`tables/arg_rarefaction.tsv`. Read each method on its own, and treat the K-MARVEL and RGI ratios as "
               "approximate: only the ARGs-OAP ratio is flagged (`low_arg_saturation_samples`)."] if s.get("arg_depth") else []),
            *(["- Alpha diversity of a sample: `tables/diversity.tsv`, one row per `method` (a profiler's species "
               "or an ARG method's genes); compare samples within one method and at similar depth."]
              if "diversity" in tables else []),
            "- ARG load per sample in one unit: `tables/samples_qc.tsv` `acquired_rpkm` (CARD methods) or "
            "`sarg_copies_per_cell` (ARGs-OAP, SARG); never add the two.",
            "- A functional term across samples: `tables/function_read_<ontology>.tsv` (CPGE when available), or "
            "`tables/function_read_long.tsv` filtered by `ontology` and `accession`; the contig-level profile is "
            "`tables/function_contig_<ontology>.tsv` / `function_contig_long.tsv` (never mix the two; EC numbers are "
            "`ec:1.1.1.1` in the contig tables and `1.1.1.1` in the read tables).",
            "- Good-quality genomes: `tables/mags.tsv` with `quality_tier == 'high'` (or 'medium'), lineage in "
            "`phylum` ... `species`; their depth per sample in `tables/mag_abundance.tsv` (`pct_sample_bases`).",
            "- One genome per species across the run's samples (--dereplicate_mags): `tables/mag_clusters.tsv` rows "
            "with `is_representative == True`; their share of each sample's reads in "
            "`tables/mag_cluster_abundance.tsv` (`relative_abundance_pct`), this run's samples only.",
            "- Which organisms carry an ARG (linkage, assembled contigs): `tables/arg_contig_long.tsv` (`host_taxon`, "
            "`bin`, `mobile_class`), summarised in `tables/arg_contig_hosts.tsv`; ARGs shared between MAGs in "
            "`tables/arg_cluster_sharing.tsv`.",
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
                   "`metal_biocide_read_status` blank = the stage did not run on the sample; `not_normalised` = it "
                   "ran and the abundances are blank; `no_hit` = it ran and found none (0). Never add the metal "
                   "and biocide totals (a `metal+biocide` gene is in both), and never add them to ARG abundances.")
    if "metal_biocide_contig" in tables:
        out.append("- Metal / biocide genes on plasmids, in integrons or next to ARGs: "
                   "`tables/metal_biocide_contig.tsv` (`mobile_class`, `integron_id`, `is_distance_bp`, `bin`) and "
                   "`tables/metal_biocide_cooccurrence.tsv` (`cooccurs_with_arg == 1`). A context column that is "
                   "absent means its tool did not run, not that there is none; in a merged summary (several "
                   "`batch` values) a blank in a present column can also mean the tool did not run for that "
                   "batch, so check the batch in the report's metal and biocide section before counting a blank as "
                   "none found. Prefer `found_by` both or "
                   "amrfinderplus, and read `panres_ecoli_homolog == 1` as a likely housekeeping gene.")
    if "metal_biocide_mags" in tables:
        out.append("- Which genomes carry metal / biocide genes: `tables/metal_biocide_mags.tsv` (`mag_tier`, "
                   "`mag_species`), counts per MAG in `tables/mags.tsv` (`n_metal_genes`, `n_biocide_genes`; blank "
                   "= the stage did not run for that results directory). Genes on unbinned contigs are in "
                   "`metal_biocide_contig` only.")
    if out:
        out.append("- Metal / biocide genes by compound: split `compound` on `;`; a gene counts under each of its "
                   "compounds. An element name is a metal; antimicrobial drug class names come from multidrug "
                   "pumps PanRes also types as biocide (`also_drug == 1`) and are not biocide compounds; `Acid` "
                   "marks acid-resistance genes (gad, hde, ydeP, eefA) that PanRes classes as biocide. The figures "
                   "`metal_biocide_read_heatmap` and `metal_biocide_contig_heatmap` follow these rules.")
    return out


def write_docs(outdir, ctx):
    blocks = readme_blocks(ctx)
    (outdir / "README.md").write_text(render_markdown(blocks))
    (outdir / "LLM_GUIDE.md").write_text(llm_guide(ctx))
