# Reporting roadmap

Planned improvements to how BugBuster presents its results. The first round (October 2026) was driven by a real
32-sample run with QC, sylph and K-MARVEL. It produced the run-level summary (`00_summary/`,
`bin/results_summary.py`) and fixed the QC, taxonomy and classification plots (CHANGELOG, 2.0.0).

Items that come from reading the code, not from real output, are marked **unverified** until example data confirm
them. In November 2026 (roadmap Phases 11a and 11b) the taxonomy, contig, binning, bin ARG and functional sections
were checked against reference runs of every branch (a per-sample assembly and a co-assembly of the same subsampled
real reads, and Kraken2 and sourmash runs on a 3-sample, 2 M-pair fixture); each item now says verified, fixed,
deferred or dropped, with the evidence. The tools added by roadmap Phases 15-18 (co-assembly groups, GUNC, CheckV, Nonpareil,
multi-sample binning, dereplication) have their own sections below (Phase 19, November 2026), and so do the stages
added in Phases 32b to 36d. When a module gets example data:

1. Confirm or drop each item.
2. Fix what is confirmed.
3. Add the module to `results_summary.py`.
4. Update this file.

## Lessons from the first round (apply to every module)

These problems were found on real data in the Sylph and K-MARVEL outputs. They are the checklist for each module below.

- **Depth normalisation.** Clean depth varied ~550x between samples, so raw counts are not comparable. Normalise to clean read pairs (RPM, plus RPKM for genes), or per genome equivalent when MicrobeCensus ran.
- **State the units.** `Reads_report.csv` counts single reads (both mates), while K-MARVEL and sylph count read pairs.
- **Low-depth flag.** "Not detected" in a shallow sample is unknown, not absent (`NA_low_depth` in the summary).
- **Names, not IDs.** Name the rows of a table by taxon or gene, not by accession or taxid.
- **"Other" in bar plots.** Picking the global top N by mean abundance hides taxa that dominate a few samples. Use the union of each sample's top-k, and use heatmaps for detail.
- **Figure layout.** Use natural sample order (V2 before V10), height that scales with the sample count, and the legend outside the plot. Since Phase 11d every figure follows `bin/figure_style.py` (journal widths, Inter, one set of palettes (Phase 45d), 600 dpi PNG, a CSV of the plotted values, samples as rows above 60).
- **Mutation-dependent ARG hits.** Detecting the gene is not detecting resistance. Check the mutations against CARD `snps.txt` (or the database's equivalent).
- **Alleles share reads.** Close alleles of one gene take the same reads, so represent the gene by its best-supported allele and never sum them.
- **Cross-batch merge.** Large studies run in batches: a summary must outer-join taxa and genes across results directories.
- **Join keys.** Modules spell the sample key differently (`Id`, `sample`, `Sample`, `sample_id`). The summary should accept all of them.

## Taxonomy: Kraken2/Bracken and sourmash (verified 2026-11-01)

These paths share `bin/taxonomy_phyloseq.py` and `bin/taxonomy_report.py` with sylph. They already get the
plot fixes (top-k union, natural order, scaled labels), and `results_summary.py` reads their `*_otu_table.tsv` /
`*_tax_table.tsv` without changes.

- **Kraken2 OTU values are Bracken species estimates: verified.** Each sample's OTU column equals the sum of
  Bracken's `new_est_reads` (the `S` rows; Bracken writes no other level by default).
  - The tables follow `--bracken_tax_level` (roadmap Phase 41a). Above `S` the summary leaves the species values
    blank and marks the watchlist's species rows `NA_not_evaluated`.
  - Reads assigned above species are outside the denominator: verified, small (the OTU table holds 97.4-97.7 % of
    the classified reads). Stated in the summary's methods notes.
- **Sourmash OTU values are abundance-weighted hashes: verified** (`unique_intersect_bp / scaled * average_abund`
  for every row). Open (not testable: every sample matched): samples with zero matches are dropped, not zero-filled.
- **`Classified` units differ by profiler: verified in the stage file** (Kraken2 0-100, sourmash and sylph 0-1).
  Handled downstream: `samples_qc.classified_fraction` is a fraction for every profiler, and `taxonomy_report.py`
  chooses the scale by profiler; the `max() > 1` item is **dropped** (fixed earlier). Making the stage column a
  fraction stays optional.
- **Different denominators: verified.** Kraken2's `Classified` is pre-Bracken, the OTU table post-Bracken.
- **Duplicate accessions: dropped.** Neither profiler writes one (Bracken one row per taxid, gather each genome once).
- **Summary work: fixed.** The unclassified fraction is in `samples_qc`, and the README methods notes and the units
  table say what "relative abundance" means per profiler and that the classified fractions are not comparable between
  profilers (30 % vs 9 % on the same reads).
- **Fixed (roadmap Phase 11b): a custom database was labelled as the registry default.** With `--custom_kraken_db`
  or `--custom_sourmash_db` the labels are now the database's own name.

## Read-level ARGs: ARGs-OAP (verified on a 3-sample, 2 M-pair fixture, 2026-10-27)

ARGS_OAP runs ARGs-OAP 4.0.0 stages one and two; `bin/args_oap_report.py` (ARGS_OAP_REPORT) publishes
`05_arg_prediction/read_level/args_oap_summary/args_oap_long.tsv` and `args_oap_cells.tsv`, and
`results_summary.py` reads them (`bin/summary_sarg.py`). KARGA and KARGVA were removed the same day (roadmap Phase
8), with `bin/arg_norm_report.py` and the summary's MEGARes tables.

- **Units: SARG copies.** A copy is a read weighted by aligned length / reference length (and 1/2 or 1/3 on a two-
  or three-component reference); copies per cell divides by ARGs-OAP's nCell. The summary reports copies per cell as
  the primary unit, plus copies per 16S and ppm (single reads) in `arg_sarg_long`, apart from the read-pair RPKM of
  K-MARVEL and RGI.
- **Singletons are added to the pairs.** ARGs-OAP treats `<id>_tmp_reads_S` as a separate sample; the report sums a
  sample's rows and recomputes stage two's formulas. On a sample without singletons the report equals stage two's
  own `normalized_cell`, `normalized_16S` and `ppm` tables at every level (checked).
- **Nothing to normalise is not a failure.** ARGS_OAP skips stage two when no metadata row has reads, 16S and cells,
  and accepts stage two's exit 2 when no read survives the SARG search; it writes the outcome to
  `stage_two_status.txt` (`ok`, `no_sarg_hit`, `not_normalised`), which the report carries, and the summary leaves a
  not-normalised sample blank rather than 0. A file stage one drops after an error (logged only as a warning) fails
  the task (retried with more memory when a process was killed for memory); an empty singleton file is skipped.
- **Compared with the CARD methods through argNorm** (roadmap Phase 27b; was: its own section without tiers).
  SARG names differ from CARD's: ARGNORM_SARG maps each hit's SARG sequence to a CARD ARO, so the summary gives the
  hits a CARD gene and tier (`arg_sarg_card`) and adds ARGs-OAP to `arg_method_comparison` by detection (at least
  `--summary_args_oap_min_hits` hits with a Perfect, Strict or Manual mapping; Loose mappings never count). The SARG
  tables keep their units and stay in SARG's terms. Verified on a three-sample fixture run (Phase 27a):
  ARGs-OAP shares 29 / 6 / 46 of the 41 / 7 / 75 genes K-MARVEL or RGI detect.
- **Fixture numbers.** 14-17 SARG types and 64-74 subtypes per sample, 0.21-0.31 copies per cell in total; cell and
  16S estimates identical to the stage-one-only runs before Phase 8.
- **Open: `extracted.fa` and `blastout.txt`** (the stage-one candidate reads and the raw BLASTX hits, ~90 MB per
  full-depth sample) are published but only the filtered files are read.

## Read functional (Woltka) and MicrobeCensus (verified on a real sample set, 2026-10-17)

`results_summary.py` reads AGGREGATE_READ_FUNCTIONS' tables and MicrobeCensus (`bin/summary_functional.py`); the
tables match the pipeline's own CPGE matrices exactly.

- **Open: MetaCyc mixes reactions with pathways.** WoLr2's `function/metacyc/reaction-to-pathway.map` has 159 targets
  that are reaction IDs (`1.1.1.39-RXN`, ...), not pathways, and absent from `pathway_name.txt`.
  `bin/woltka_function_profile.py` follows the map, so 135 such IDs appear as MetaCyc "pathways" in one of its samples.
  Fix: keep only targets listed in `pathway_name.txt` (changes WOLTKA_CLASSIFY's output; ask first).
- The per-sample ORF table's sample column is `<sample>.wol` (the SAM name), unlike every other table.
- ARGs-OAP's cell estimate (`nCell`) and MicrobeCensus genome equivalents differ by 16-22% on the same samples; the
  summary reports both and labels them as different estimates.

## Software versions (found 2026-10-17)

- **Fixed: RGI_BWT / RGI_KMER** wrote multi-line junk (`rgi:` with no version, `kma --version` is not a KMA option);
  both now record `rgi main --version`, and RGI_BWT also the aligner in use (`kma -v`, bwa or bowtie2).

## Read-level ARGs: RGI bwt / kmer (verified on a 32-sample batch, 2026-10-16)

`RGI_REPORT` (`bin/rgi_report.py`) publishes `RGI_summary_report.csv` and four PNGs;
`RESULTS_SUMMARY` reads the RGI allele and k-mer gene tables.

Done:

- **RGI in the summary.** Genes count at `--rgi_summary_min_coverage` (80) % coverage of their best reference
  sequence (`rgi bwt` lists every gene with any mapped read: 38-548 per sample of that batch, 0-140 at 80%). Rows go into
  `arg_long.tsv` with a `method` column; RGI is the primary method when K-MARVEL did not run.
- **Pathogen of origin is parsed** from `<sample>_rgi_kmer_61mer_analysis.gene.txt` (`CARD*kmer Prediction`):
  `rgi_kmer_hosts` and `rgi_host_check` (top host a watchlist pathogen or not). On that batch it separated real
  priority genes (KPC, NDM -> *K. pneumoniae*; vanB -> *E. faecium*) from WildCARD sequences of gut commensals
  (poxtA -> *Blautia producta*, *Enterocloster*; vanD in one sample -> *Enterocloster clostridioformis*).
- **K-MARVEL vs RGI.** Gene-level comparison (alleles collapsed): 212 genes found by both in that batch, 47 K-MARVEL only
  (24 of them seen by RGI below the cutoff, 16 mutation-dependent genes RGI bwt does not test), 43 RGI only.
- **`RGI_REPORT` counts at the cutoff.** `*_cov<N>` columns beside the unfiltered ones; the plots use them.

Still open:

- **Fallback table headers (confirmed).** Zero-hit samples are reported with 0 genes, but the headers of
  `bin/rgi_bwt_lowcov_fallback.sh` are those of `rgi main` (16 and 27 columns), not RGI's `rgi bwt` tables
  (26 and 24). RGI_REPORT and the summary treat a table without hits as "no hits" whatever its header; anything else
  reading them would not.
- **vanG is tier 1 and RGI finds it in 26 of the batch's 32 samples**, mostly from WildCARD sequences of Clostridia
  (*Ruthenibacterium*, *Faecalibacterium*); K-MARVEL calls none. The host check flags them; decide whether vanG
  belongs in tier 1 at all for gut metagenomes.
- **Tier 4 for RGI.** `rgi bwt` reports homolog matches; mutation-dependent genes get `not_checked_rgi`.
- **RGI_REPORT plots pool all samples.** `value_counts()` counts sample x gene rows, and the per-sample bar is in
  alphabetical order. The summary's figures cover the per-sample view; consider dropping these plots. Left as they
  are in Phase 11d (owner): they are not on the shared figure style. Phase 41a
  moved the code to `bin/rgi_report.py` and trimmed the drug-class and mechanism names (`a; b` and `a;b` gave two
  bars for `b`); the figures are otherwise unchanged.
- **No MAPQ filter.** Reads mapping equally well to several WildCARD sequences are counted for one of them by KMA.

## Contig-level ARG and taxonomy: DeepARG + Metabuli/BlobTools (verified 2026-11-01)

`bin/arg_contig_level_report.py` writes `Contig_tax_and_arg_prediction.tsv` (Metabuli replaced BLASTN in roadmap
Phase 9b). `bin/arg_blobplot.py` and `bin/blobplot.py` draw the blob plots.

- **Fixed and verified on real runs:** the table is tab-separated, and `ARG_blob_plot.png` shows only the
  ARG-carrying contigs.
- **A contig with several ARGs is plotted once per ARG: verified, fixed (roadmap Phase 11d).** The ARG blob plot
  draws each contig once; a contig with hits in several classes is "multiple classes".
- **Blob plots pool all samples: verified, fixed (Phase 11d).** One phylum and one ARG blob plot per assembly
  (`<assembly>_Phylum_blob_plot.*`, `<assembly>_ARG_blob_plot.*`), with:
  - `blobplot.py`: the 8 phyla with the most contig length plus "other"; `no-hit` is grey and takes no colour slot.
  - `arg_blobplot.py`: the 8 ARG classes with the most contigs (was by summed length); class names as DeepARG writes
    them (`MLS`).
  - The bars say what they count: the phylum plot's share of the contig length, the ARG plot's share of the
    ARG-carrying contigs.
- **Coverage is raw: verified** (BlobTools `bam0`; under co-assembly pooled over all samples). The summary's
  `arg_contig_long` says so, and `arg_contig_abundance` gives each sample's reads on the gene (featureCounts).
- **Fragile contig names: dropped** (fixed earlier: everything before the last `_` of the gene id).
- **Summary work: fixed (Phase 11b).** `arg_contig_long` (each hit with its contig's taxon at the lowest rank
  Metabuli reached, bin, MIMAG tier and geNomad class), `arg_contig_hosts` (genes per host genus) and
  `arg_contig_abundance`, presented as linkage, apart from the read-level candidate hosts. Found on the way: the
  `counts` column is always 1, `taxonomy_rank` takes 14 values (the summary collapses them), and 65 % of DeepARG hits
  are below 80 % identity (stated in the caveats).

## Binning (verified 2026-11-01)

The binning reports are `bin/bin_quality_report.py`, `bin/bin_tax_report.py` and, for co-assembly, `bin/bin_summary.py`.

- **Quality classes are not MIMAG: verified.** Of the 27 MAGs called High in the per-sample assembly reference
  run (45 MAGs), 3 are MIMAG high (most lack a complete rRNA set); its 4 "Low" MAGs are MIMAG medium
  (contamination 5-10 %).
  - **Fixed (Phase 11b):** the summary's `mags` table gives MIMAG tiers, with rRNA and tRNA genes from Bakta
    (`tier_basis`; without Bakta at most medium). The stage classes come from CheckM2 alone; since Phase 41a
    Mid has the medium tier's limits (contamination below 10 %, owner decision), so those 4 MAGs are Mid.
  - **Fixed:** the plot legend said "Completeness <50%, Contamination >5%" for Low while the code applies OR; it now
    says "or".
- **Missing dimensions: verified, superseded.** `Mag_quality_summary.csv` has no sample and `Bin_summary.csv` no
  quality class; the summary's `mags` table has both, in both assembly modes.
- **Taxonomy plot drops bins: verified in code, fixed (Phase 11d).** A bin without a GTDB phylum is counted as
  "unclassified" in `MAGs_tax_plot` (the table was already complete).
- **Coverage is an unweighted mean of per-contig mean depths: verified**, and only under co-assembly. The summary
  keeps it as published, says so, and adds `pct_sample_bases`; under per-sample assembly `mag_abundance` uses the
  length-weighted contig coverage of the contig table. The bowtie2 cross-bin item is not testable on the bwa-mem3
  reference. **Fixed:** the depth file's fields were padded with spaces.
  **Replaced (roadmap Phase 15, B1):** the bin depth is now the length-weighted mean of MetaBAT2's jgi contig depths
  (alignments at >= 97 % identity), in both assembly modes (`BIN_DEPTH`).

## Bin-level ARG clustering (verified 2026-11-01)

- **Little is published: dropped as worded.** The per-bin DeepARG hits and proteins are published, and the ARG FASTAs
  were published too, but to a stray top-level `arg/` folder. **Fixed (Phase 11b):** they are in
  `05_arg_prediction/bin_level/arg_fasta/<sample>/`.
- **Headers: verified and documented** (`<gene id>_from_<sample>_<bin name>_gene_<ARG>_ARG_class_<class>`, e.g.
  `k141_92578_35_from_S1_binette_bin10_gene_ROSA_ARG_class_fosmidomycin`; ARG names contain `_`, so the summary
  splits on `_from_`, `_gene_` and `_ARG_class_`).
- **ID collisions: verified, harmless.** Two per-sample assemblies shared 85,711 contig names, but the headers carry
  the sample and bin, so every clustered sequence stays distinct.
- **Summary work: fixed (Phase 11b).** `arg_mag_long` (each ARG gene of a MAG and its cluster at 90-100 %) and
  `arg_cluster_sharing` (clusters found in more than one MAG, at 90 %). Within one co-assembly the identity levels
  add little (193 genes, 189 clusters at 90 %); between per-sample assemblies 21-28 clusters span samples.

## Functional annotation, contig and read branches (verified 2026-11-01)

The tables in `07_functional_annotation/summary/` follow the design doc. There are no figures.

- **Contig-branch descriptions are blank: verified.** **Fixed in the summary:** COG categories and eggNOG CAZy
  families are named (`AA10|Auxiliary Activities 10.` is split into family and name). KOs are named from KEGG's list
  as KofamKOALA gives it (`assets/report/ko_names.tsv.gz`, source and terms in `ko_names.NOTICE.md` beside it; roadmap
  Phase 45c); a KO the list lacks stays blank. EC and Pfam stay without names (owner decision). dbCAN's calls are a separate `cazy_dbcan` table.
- **TPM is relative to assembled genes only: verified, and large** (14-84 % of a sample's reads were on predicted
  genes). **Fixed:** the summary reports `pct_reads_on_genes` (`assembly_read_use`, `samples_qc`) and states the
  TPM and CPGE definitions.
- **Mates may be counted separately: dropped (intended).** featureCounts counts reads (design doc 5.2), and the
  genome equivalents count both mates too.
- **Summary work: fixed (Phase 11b)** as tables: `function_contig_long` and `function_contig_<ontology>` (CPGE when
  MicrobeCensus ran, else TPM), the annotated fraction in `samples_qc`, never merged with the read branch; and
  read-level ARGs per genome equivalent (`arg_*_rpkg`). **Fixed (Phase 11d):** `function_contig_cog_heatmap`, with
  `mag_quality`, `mag_abundance_heatmap` and `arg_contig_hosts`.

## Co-assembly per metadata group (roadmap Phase 15, verified 2026-11-06)

With `--coassembly_group_by`, every co-assembly-side stage has one assembly per group, published under
`<stage>/coassembly/<group>/`; `pipeline_info/coassembly_groups.tsv` maps each sample to its group.

- **Taken:** the group label is the `assembly` key of every assembly-side table (`assembly_stats` one row per group,
  `assembly_read_use` each sample's group, `mags`, `mag_abundance` over the group's samples, the contig and MAG ARG
  tables, the contig functional tables). A merge of batches keeps same-named groups apart by `batch`.
- **Verified** on a 5-sample co-assembly split into a 3-sample and a 2-sample group: one `assembly_stats` row per group,
  `mag_abundance` 34 × 2 + 6 × 3 rows, the HTML report and PDF written. The low-depth samples kept fewer of their
  reads on contigs than in the pooled co-assembly (27-66 % vs 39-79 %): they lose the contigs only the deep samples
  assemble.
- **Report (roadmap Phase 19):** the Assembly page and the Methods line say when the assemblies are one per group and
  how many groups there are.

## MAG and virus quality: GUNC and CheckV (roadmap Phase 16, verified 2026-11-07)

`GUNC_RUN` checks each assembly's refined MAGs for chimerism (`quality/gunc/<assembly>_gunc_maxCSS_level.tsv`);
`CHECKV_ENDTOEND` rates geNomad's viruses and proviruses (`06_contig_taxonomy/checkv/<assembly>/`), joined into the
contig table as `checkv_*` columns.

- **Taken:** `mags` gains `gunc_pass`, `clade_separation_score`, `contamination_portion` and
  `reference_representation_score`; `arg_contig_mobile` gains `arg_genes_viral_checkv_*` (ARG genes on virus contigs
  or in proviruses by CheckV tier). Both only when the tool ran; every other table is unchanged.
- **Left out on purpose:** a GUNC fail is a flag and does not change the MIMAG `quality_tier` (owner, 2026-11-06). The
  stage-level binning reports (`bin_quality_report.py`, `bin_summary.py`) do not show GUNC, and the summary has no
  CheckV figure (owner, 2026-11-12).
- **Verified** on a 4-sample per-sample assembly run (the GUNC fail counts are in the manual, section 7.5); 3 ARG genes on viruses or in proviruses, all CheckV medium
  quality. GUNC's reference (proGenomes 2.1, or GTDB r214) is older than GTDB r232, which the caveat states.
- **Report (roadmap Phase 19):** Methods names and cites GUNC, CheckV, HMMER and Prodigal (before, it listed their
  raw version keys without a reference); the MAGs page counts the MAGs that pass, fail and were not scored, the PDF
  `mags` table shows `gunc_pass`, and the `mag_quality` figure circles the GUNC fails (only when GUNC ran); the
  contig ARG page counts the ARG genes on plasmids, viruses and proviruses, and with CheckV their virus quality.

## Sequencing coverage: Nonpareil (roadmap Phase 17, verified 2026-11-08)

`NONPAREIL` runs in k-mer mode on R1 of each sample's clean reads; `bin/nonpareil_fit.R` fits the curve.

- **Taken:** `samples_qc` `nonpareil_coverage`, `nonpareil_diversity` and `nonpareil_depth_95pct` (read pairs), the
  `nonpareil_curves` figure (static and interactive; in the report's Sequencing depth section since roadmap
  Phase 34e) and an Attention item for samples below `--summary_min_nonpareil_coverage` (0.6).
- **Verified** on a 3-sample, 2 M-pair fixture: coverage 0.09-0.18, every sample noted. A second run moved coverage by
  at most 0.003 and the 95 % depth by 9-20 % (k-mer mode has no seed), and 10 M pairs of one sample projected about
  4 times the 95 % depth of its 2 M-pair subsample: the depth is an order of magnitude, which the caveat says.
- **Report (roadmap Phase 19):** a Methods line.

## Per-sample pages (roadmap Phase 34f)

One page per sample in the HTML report (`report/samples/<sample>.html`, index `report/samples.html`), built by
`bin/summary_samples.py` from the report model; no process, no table and no figure file.

- **Shown:** the sample's `samples_qc` read counts, its `sequencing_depth` row and `arg_rarefaction` curve, its
  `diversity` rows, the ten most abundant taxa and the watchlist taxa of each profiler, its `arg_long` calls
  (tier 1 first, then by RPKM, 40 rows unless there are more tier 1 calls), its 15 most abundant SARG subtypes, and
  the run-level Attention items that name it. Each block links to the section that shows every sample.
- **Rules:** nothing is computed for the page; a method or profiler that did not run on the sample says so, where
  one that ran and found nothing says "No rows"; the two graphics are inline SVG (a figure file per sample was
  about 190 KB); a sample name in a column `sample` of any report table links to the page.
- **Not shown:** assembly, MAG, contig-level ARG and functional values (they are keyed by assembly or bin, and are
  in their sections); nothing in the PDF.

## Interpretation: boxes, takeaways and tier key (roadmap Phase 45c)

All the text is in `bin/summary_interpret.py`; the HTML and PDF templates only place it.

- **Boxes:** `BOXES` has one entry per section (three in Sequencing depth), each with three texts: what it means, high
  or low, do not conclude. `[[condition|text]]` clauses keep out tools that did not run, as in the table descriptions;
  a key that starts with `here_` is set by the section. `{@key}` cites an entry of `assets/report/references.yml`; the
  references are numbered in the order of the sections, before the tools'.
- **Said once:** a sentence a box takes over is removed from the section, its captions and the Methods page.
  `tests/bin/report_interpret.py` fails when a box sentence is also in the prose. `README.md` and `LLM_GUIDE.md` have
  no boxes and keep their caveats.
- **Takeaways:** at most one sentence per section, each from a function that takes the table's values and returns ""
  when they are missing. A limit is always one the summary already uses. Low-depth samples are left out of ranges,
  except the share of reads on the contigs, which covers every sample with an assembly.
- **Not written:** reference ranges of a habitat, and any statement on health, cause or treatment (owner decision).

## Diversity and ARG sequencing depth (roadmap Phase 34e)

Computed by the summary itself (`bin/summary_depth.py`) from tables it already reads; no process.

- **Taken:** `diversity` (alpha diversity per sample and source: a profiler's species, a read-level ARG method's
  genes), `sequencing_depth` (per sample: Nonpareil's values and, per method, genes counted, half-depth ratio and
  detection limit), `arg_rarefaction` and the figure `arg_rarefaction_curves`; an Attention item for an ARGs-OAP ratio below
  `--summary_min_arg_saturation` (0.8).
- **Counted as a gene:** a K-MARVEL gene (alleles of one gene count once); an RGI ARO term covered over `--rgi_summary_min_coverage`; a SARG subtype
  with at least `--summary_args_oap_min_hits` read hits (hits counted from the per-hit argNorm table, because
  `args_oap_long`'s read count is fractional).
- **Not taken:** richness estimators (Chao1, iChao1), a share of genes observed, read pairs to a target, Good's
  coverage: on real subsamples they did not hold for genes counted under a cutoff.
- **Limits:** the ARGs-OAP curve was within about 8 % of real subsamples; the K-MARVEL / RGI coverage model was off
  by up to 23 % on the one sample tested and reads low for RGI, so only the ARGs-OAP ratio raises the Attention item.

## Contig ARG and mobile-element tools: AMRFinderPlus, IntegronFinder, ISEScan (roadmap Phase 32b)

- **Taken:** `arg_contig_amrfinderplus` (every AMRFinderPlus ARG gene with its argNorm CARD mapping and whether DeepARG
  calls it too), `arg_contig_method_overlap` (genes per tool and class), `contig_integrons` (complete integrons, In0
  and CALIN per assembly), `arg_contig_is_elements` (IS elements on the ARG-bearing contigs per family), and in
  `arg_contig_mobile` the counts `arg_genes_in_integron` and `arg_genes_near_is` (within 5 kb).
- **Needs:** the AMRFinderPlus tables and the two counts also need `--contig_tax_and_arg`, because they are read from
  the combined contig table.
- **Not taken:** AMRFinderPlus's stress and virulence rows, which stay in its own table (the metal and biocide ones
  have their own stage, below).
- **Limits:** ISEScan reads the ARG-bearing contigs only, so its counts describe those contigs and not the assembly.

## RGI on the contigs (roadmap Phase 34b)

- **Taken:** `arg_contig_rgi` (every Perfect or Strict hit with its CARD ARO, identity and tier, and whether DeepARG and
  AMRFinderPlus call the gene) and the RGI values of `arg_contig_method_overlap`, whose `found_by` then names the
  tools joined by `+`. Needs `--contig_tax_and_arg`.
- **Limits:** most genes only RGI calls are Strict hits at low identity (distant homologs), and the report says so.

## Several taxonomic profilers (roadmap Phase 34c)

- **Taken:** the first listed profiler keeps `taxonomy_*`, `watchlist` and the `samples_qc` columns; each further one has
  `taxonomy_<profiler>_*`, `watchlist_<profiler>`, the same columns ending in `_<profiler>` and its own report section.
- **Rules:** nothing is combined across profilers. A merge of batches stops when the primary profiler or its database
  differs; a further profiler with differing databases is left out, with an Attention item.

## mOTUs (roadmap Phase 34d)

- **Taken:** mOTUs' own counts (`motus_count` in `taxonomy_long`) in place of estimated read pairs, and
  `motus_marker_inserts` in `samples_qc`, the number of inserts behind each profile.
- **Limits:** `classified_fraction` is a share of marker-gene inserts, not of reads, so the read-fate figure has no
  classified panel when mOTUs is the primary profiler. No threshold marks a profile on few inserts; the number and a
  sentence do.

## Metal and biocide resistance (roadmap Phases 36b-36d)

Three levels, each behind its own flag and each with its own tables; one report section, "Metal and biocide
resistance", built by `metal_biocide_section()` in `bin/summary_report.py` when any level ran.

- **Tables:** reads `metal_biocide_read_long` and the `samples_qc` class totals with `metal_biocide_read_status`;
  contigs `metal_biocide_contig`, `metal_biocide_cooccurrence`, `metal_biocide_contig_identity`; MAGs
  `metal_biocide_mags` and the `mags` columns `n_metal_genes` / `n_biocide_genes`. The MAG tables exist only when
  the MAG stage's own file does, never from the contig table's `bin` column.
- **Figures:** `metal_biocide_read_heatmap` (copies per cell on a log scale, compounds as rows, samples as columns; hatched
  only for a sample the stage did not run on or that could not be normalised) and
  `metal_biocide_contig_heatmap` (gene counts on a log scale, compounds as rows, assemblies as columns). Both are drawn by
  the shared `heatmap()` of `bin/summary_figures.py`, so each has its CSV and its interactive version.
- **Compound rows:** a gene counts in full under each of its compounds, so rows do not add up to the class totals
  (as a metal+biocide gene counts in both totals). A metal is one of PanRes's element names; any other compound
  is a biocide compound, except that a gene of one class keeps that class (AMRFinderPlus's class names are not
  all element names; its `Chromate` is drawn with `Chromium`). PanRes's antimicrobial drug classes, which multidrug pumps typed as biocide also carry,
  are left out of the figures by a fixed list (`DRUG_CLASSES` in `bin/summary_metal_biocide.py`); a name that is
  not in the list is shown, and the tables keep every compound. AMRFinderPlus's and PanRes's names of the
  quaternary ammonium compounds are one row. The acid-resistance genes PanRes classes as biocide (gad, hde, ydeP,
  eefA) are shown under `Acid`, with a sentence that says what they are.
- **Text rules:** every paragraph is keyed on what ran, and "the tool did not run" is never written as "none
  found": a context column absent from `metal_biocide_contig` means geNomad, IntegronFinder or ISEScan did not
  run; present and empty means none of the genes is on a plasmid, in an integron or near an IS element. The read
  part repeats what Phase 36c measured (reads are assigned among the metal / biocide proteins only; many biocide
  genes are multidrug pumps). No Attention item, no tier, no entry in any ARG table or count.
- **Sample pages:** two blocks, the class totals with the status (cells of `samples_qc`) and the sample's genes
  (rows of `metal_biocide_read_long`); "not run" comes from the blank status.
- **Not shown:** a comparison of read-level abundance with contig-level counts (different units and references),
  and any statement about exposure: a multidrug pump or a chromosomal transporter is not evidence of selection
  by a metal or a biocide.

## Multi-sample binning and run-level dereplication (roadmap Phase 18b, verified 2026-11-09)

`--multisample_binning` gives MetaBAT2 one depth column per sample of the assembly's group (each sample aligned to the
concatenation of the group's assemblies); `--dereplicate_mags` clusters the run's refined MAGs with galah and
measures each representative in every sample with CoverM (`04_binning/dereplicated/`).

- **Taken:** `mag_clusters` (each MAG's cluster and representative) and `mag_cluster_abundance` (each
  representative's share of every sample's reads), covering this run's samples only (caveat). Multi-sample binning
  has no table of its own: it changes MetaBAT2's bins, so the `mags` table; `mag_abundance` still uses each sample's
  own alignment.
- **Left out on purpose:** a heatmap of the cluster abundance (owner, 2026-11-12); study-wide dereplication stays
  outside the pipeline (owner, 2026-11-05).
- **Verified** on a 4-sample per-sample assembly run with both options: 45 refined MAGs in 31 clusters at 95 % ANI
  (as the benchmark), `mag_cluster_abundance` 31 × 4 rows, the MAGs page's "Run-level clusters" section written.
- **Report (roadmap Phase 19):** the MAGs page says when MetaBAT2 used the group's depth columns, and Methods lines
  describe multi-sample binning and the dereplication.

## Out of scope

MultiQC is deliberately not part of the pipeline (see CLAUDE.md). The run-level summary does not replace it, and
should not grow per-tool QC panels that MultiQC would provide.
