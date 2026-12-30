# HUMAnN: mates that share a read ID

Measured 2026-12-01 (roadmap Phase 31, RF4). It asks whether HUMAnN counts the mates of a pair
as two reads or as one, and what the pipeline's annotated fraction measures.

The HUMANN module concatenates R1, R2 and the singleton file into one FASTQ, so every mate is
searched on its own. HUMAnN keys its read store by read ID, though, and Illumina names both
mates of a pair `@<id>`. Up to 2.0.0dev the module passed the IDs unchanged. HUMAnN then
merged each pair into one read after the search, while the module counted mates for the
annotated fraction (`func_fraction_annotated` = 1 - `READS_UNMAPPED` / reads given):
numerator and denominator in different units.

**Outcome (owner decision, 2026-12-01):** the module appends `/1` and `/2` to the R1 / R2
IDs, replacing an existing `/1` or `/2`; the singleton file keeps its IDs. HUMAnN now counts
every mate, as the search already treats it and as Woltka, the CPGE definition (reads per kb
per genome equivalent, mates counted separately) and MicrobeCensus' genome equivalents
(all bases) assume.

## Run

One sample of a 2 M-pair subsample of a real metagenome after QC and host removal:
1,878,499 pairs, 3,756,998 mates.

- The HUMANN module's own command was run twice, side by side, on the same machine, with the
  pinned image, the full v4_alpha database, 16 CPUs and 72 GB.
- **A** ran it as before, with shared IDs; **B** with mate IDs `/1` and `/2`.
- Both kept HUMAnN's temporary files so the input of each step could be counted.
- A also reproduces the earlier release run's task for this sample: `READS_UNMAPPED` 1,571,528 vs
  1,571,527, gene-family totals equal to five digits, Pearson 1.0000.

| | A: shared IDs (before) | B: mate IDs (after) |
| --- | --- | --- |
| Wall time | 54 min | 53 min |
| MetaPhlAn prescreen | 1 species, 78.6 % of mapped reads | same |
| Unaligned after the nucleotide search (HUMAnN log) | 96.83 % | 96.36 % |
| Sequences given to DIAMOND | 3,620,244 (1,818,955 distinct IDs) | 3,620,244 (all distinct) |
| DIAMOND hit lines | 2,318,415 | 2,318,413 |
| Unaligned after the translated search (HUMAnN log) | 83.66 % | 86.01 % |
| `READS_UNMAPPED` | 1,571,528 (83.66 % of the **pairs**) | 3,231,387 (86.01 % of the **mates**) |
| `func_fraction_annotated` | **0.582** (mates minus unmapped pairs) | **0.140** |
| HUMAnN's own annotated share | 0.163 of the pairs | 0.140 of the mates |
| Gene-family RPK total (excluding unmapped) | 367,271 | 582,227 (× 1.585) |
| Pathway abundance total | 62,147 | 98,609 (× 1.587) |
| KO / EC / MetaCyc fraction | 0.090 / 0.820 / 0.078 | 0.091 / 0.807 / 0.062 |

The search is the same in both: DIAMOND gets every mate and finds the same hits. Only HUMAnN's
bookkeeping differs. With shared IDs, a pair counts once in `READS_UNMAPPED` and in the RPKs,
whether one mate or both align.

## Profiles

| Table | Features (shared) | Pearson | Spearman | Top 20 in common | Per-feature B / A |
| --- | --- | --- | --- | --- | --- |
| Gene families (RPK) | 39,885 (all) | 0.978 | 0.952 | 15 | median 1.60 (p10 1.0, p90 2.0) |
| Pathways | 472 (all) | 0.9986 | 0.9985 | 20 | median 1.59 (p10 1.43, p90 1.70) |
| Reactions | 4,118 (all) | 0.9979 | 0.9979 | 20 | median 1.57 (p10 1.35, p90 1.74) |

The ratios are between 1 and 2 because, with shared IDs, a pair whose two mates both reach a
family counted once (ratio 2 after the fix), while a pair with one mate aligned counted once
either way (ratio 1). The same features are found and the relative profiles hardly move. RPK,
CPGE and the pathway abundances rise by about 1.6 × in this sample. Tables from before and
after the change are not comparable in absolute terms.

## What changes for users

- `func_fraction_annotated` (summary `samples_qc`) and the `any` row of
  `<sample>.humann_summary.tsv` are now the share of mates HUMAnN did not leave unmapped, about
  a quarter of the earlier figure in this sample (0.14 vs 0.58).
- The HUMAnN tables (`_2_genefamilies`, `_3_reactions`, `_4_pathabundance`,
  `humann_functions.tsv`, the read function abundance and CPGE tables) count mates: values
  about 1.6 × higher in this sample, with the same features.
- Run time and memory are unchanged.
- Results of earlier versions should be rerun before they are compared with new ones.
