"""The help text of the run report: the "How to interpret" box of each analysis section, the ARG tier legend and the
one-sentence takeaway at the top of a section (roadmap Phase 45c). bin/summary_report.py puts them in the report model,
so the HTML and the PDF print the same words.

Rules for the texts (owner decisions):
  - a reference range only with a citable source that used the same method and unit. None was found, so the boxes have
    none: they say what a value means and compare the samples of the run.
  - a takeaway is filled in from values of the tables. It has no cutoff that the summary did not have before, and no
    word on health, cause or meaning: that is for the reader.
  - no tool that did not run: [[condition|text]] as in summary_docs.resolve(), with a section's own conditions
    (here_...) in `here`.
{@key} cites an entry of assets/report/references.yml.
"""

import re

from summary_docs import resolve

LABELS = ("What it means", "High or low", "Do not conclude")
MAX_NAMES = 12  # samples or genes named in a takeaway; the tables and Attention name them all

TIER_LEGEND = [
    ("Tier 1", "High-concern acquired: resistance to carbapenems, vancomycin, methicillin, colistin, tigecycline, "
               "linezolid or all aminoglycosides, usually on mobile elements."),
    ("Tier 2", "Other acquired: common acquired genes, such as ESBL, tetracycline, macrolide and sulfonamide genes."),
    ("Tier 3", "Intrinsic, efflux or regulator: genes that most strains of a species carry. They say little about "
               "acquired resistance."),
    ("Tier 4", "Mutation dependent: the gene gives resistance only with a specific mutation."),
]

# {key: (what it means, high or low, do not conclude)}; a part that is empty for this summary is left out
BOXES = {
    "reads": (
        "[[qc|Clean read pairs are the pairs left after quality trimming and the removal of host and phiX reads. Every "
        "later result rests on them.]]",
        "[[qc|A low share of clean reads usually comes from host DNA or from low-quality reads; the read fate figure "
        "shows which step removed them.]]",
        "[[qc|Do not judge a sample by the share of reads removed. Judge it by the clean read pairs that remain.]]"),
    "coverage": (
        "Coverage is the share of the sample's DNA that its reads already represent. Abundant organisms weigh more, so "
        "it is not a share of the species. The diversity index needs no reference database and is on a natural-log "
        "scale: a difference of 1 is a factor of about 2.7. {@rodriguezr2018}",
        "Low coverage means too few reads for the community, or a very diverse community. High coverage means deep "
        "sequencing, or a community dominated by few organisms.",
        "High coverage does not mean that every species or resistance gene was found. Below a coverage of about 0.1, "
        "read the projected depth for 95 % coverage as an order of magnitude."),
    "arg_depth": (
        "The half-depth ratio is the share of the genes reported now that would still be reported with half the reads.",
        "Near 1, more sequencing would add few genes. A low ratio means that many genes are close to the method's "
        "detection limit, and more would appear with more reads.",
        "A ratio near 1 does not rule out rare genes.[[kmarvel,rgi| The genes counted here are of all four tiers, so "
        "they can be many more than the acquired genes (tiers 1 and 2) of the resistance gene section.]]"
        "[[(kmarvel&rgi),(kmarvel&args_oap),(rgi&args_oap)| Each method counts its own unit ("
        "[[kmarvel|CARD genes for K-MARVEL]][[kmarvel&rgi|, ]][[rgi|CARD terms for RGI]]"
        "[[(kmarvel,rgi)&args_oap|, ]][[args_oap|SARG subtypes for ARGs-OAP]]).]]"),
    "diversity": (
        "Richness is the number of species[[reads_arg| or genes]]. The Shannon and Gini-Simpson indices combine that "
        "number with how evenly abundance is spread. Hill numbers give the same information as an effective number: a "
        "value of 20 is as diverse as 20 equally abundant species. {@jost2006} Pielou's evenness runs from 0 (one "
        "dominates) to 1 (all equal).",
        "A low value means few species, or one that dominates. When the Hill number of order 2 is far below that of "
        "order 1, a few species hold most of the abundance.",
        "No value is normal or abnormal by itself. Another profiler or database gives other values for the same reads, "
        "so compare samples of this run, within one method and at similar depth."),
    "taxonomy": (
        "Abundance is a share of the classified community, not of all reads.[[here_motus| The assigned share is of "
        "marker-gene inserts, not of reads.]][[!here_motus| The classified fraction is the share of reads the "
        "database could name.]]",
        "A low [[here_motus|assigned share]][[!here_motus|classified fraction]] usually means organisms that the "
        "database lacks, not poor sequencing.[[here_sylph| It reads too high when many reads come from genomes absent "
        "from the database.]]",
        "When one taxon rises, the shares of all others fall even if their numbers did not change. Classified fractions "
        "of different profilers are not comparable.[[here_watchlist| A watchlist taxon is DNA in the sample: it does "
        "not show a live, resistant or infecting organism.]]"),
    "args": (
        "RPKM corrects for sequencing depth and gene length, so it compares samples. It is not copies per cell: for "
        "the same number of copies per cell, RPKM falls when genomes are larger {@nayfach2015;yin2023unit} or when "
        "more of the reads are not bacterial.",
        "A high load often comes from a few abundant species that carry many resistance genes, or from a gene present "
        "in many copies.",
        "A gene is not a resistant organism: the reads do not show whether it is expressed or, by themselves, which "
        "species carries it. The number of acquired genes and their RPKM use tiers 1 and 2 only. The gene counts per "
        "method, the depth and diversity tables[[comparison| and the method comparison]] use all four tiers."),
    "compare": (
        "A gene that several methods find does not depend on one method's rules. A gene found by one method only is "
        "often near the other methods' cutoffs.",
        "[[args_oap_compared|ARGs-OAP usually lists the most genes because it counts reads, not genes: a read counts "
        "when three quarters of it, and at least 25 amino acids, match a reference at 80 % identity or more. A few "
        "reads on one conserved stretch of a related gene are enough.]]",
        "[[args_oap_compared|Do not report a tier 1 gene that only ARGs-OAP found before checking it.[[rgi| The RGI "
        "gene coverage in the table shows how much of the CARD gene the reads cover: near 0, no read supports that "
        "gene itself.]] ]]A gene found by one method is not false either: a real gene at low abundance can miss the "
        "other methods' cutoffs."),
    "sarg": (
        "Copies per cell is an average over the whole community. A value of 1 can be one copy in every cell, or ten "
        "copies in a tenth of the cells.",
        "A high value means the gene is in abundant organisms, or in many copies per cell, as on a plasmid.",
        "It is not the share of cells that carry the gene.[[kmarvel,rgi| It cannot be compared with RPKM.]]"),
    "functional": (
        "[[here_cpge|CPGE is reads per kb of gene per genome equivalent. A gene with one copy in every genome gives "
        "about 1000 divided by the read length, and a category sums many genes, so broad categories reach high "
        "values.]]",
        "[[here_woltka|A low annotated share means that many of the genes the reads fall on have no known function in "
        "the database.]][[!here_woltka|A low annotated share means that the database has no close relative of many of "
        "the sample's genes.]]",
        "These are genes present, not activity. A larger category is not a more important one: compare a category "
        "between samples, not categories with each other."),
    "assembly": (
        "Half of the assembled bases are on contigs at least as long as the N50.[[here_read_use| The share of reads on "
        "contigs says how much of the sample the contig-based results describe.]]",
        "[[here_read_use|A low share of reads on contigs comes from too few reads, a very diverse community, or closely "
        "related strains that do not assemble. ]]A low share of contigs kept is usual: short contigs are many but hold "
        "few bases.",
        "An organism or gene missing from the assembly can still be in the reads."),
    "mags": (
        "Completeness and contamination are CheckM2's estimates.[[mag_functional| High MIMAG quality also needs the "
        "5S, 16S and 23S rRNA genes and tRNAs for 18 amino acids. {@bowers2017} Short reads rarely assemble rRNA "
        "genes, which are conserved and repeated {@singleton2021}, so many near-complete MAGs are of medium quality "
        "only for that reason.]]",
        "[[gunc|When GUNC's reference representation score is low, its reference has no close relative of the MAG: "
        "then neither a pass nor a fail is reliable.]]",
        "A gene missing from a MAG can still be in the organism, mainly if it is on a plasmid. A MAG is a mixture of "
        "related strains, not the genome of one isolate."),
    "contig_args": (
        "[[here_several|The tools answer different questions, so their gene counts differ and must not be added. ]]"
        "[[arg_contig_amrfinderplus|AMRFinderPlus reports curated resistance genes. ]]"
        "[[arg_contig_long|DeepARG [[here_several|also ]]reports broad efflux and regulator families. ]]"
        "[[arg_contig_rgi|RGI accepts any protein above a gene model's bit-score cutoff, whatever its identity.]]",
        "More genes can simply mean more assembled sequence. A gene with low identity is a relative of the named gene, "
        "and its tier comes from the name only: check the identity before reporting a tier 1 gene.",
        "[[genomad|A gene on a mobile-element contig has not been shown to move. ]][[here_several|For counts, prefer "
        "the genes that two tools agree on. ]]A gene missing from the contigs can still be in the reads."),
    "bin_args": (
        "A cluster found in several MAGs is the same gene sequence in each of them, at the stated identity. First "
        "check whether those MAGs are the same species from different assemblies.",
        "Few genes per MAG can mean that plasmids were not binned, so the numbers are minimums.",
        "The same sequence in different species is consistent with transfer, but is not evidence of it alone."),
    "metal_biocide": (
        "[[here_reads|In the reads, values are copies per cell, averaged over the community. ]][[here_contigs|On the "
        "contigs, they are gene counts.]]",
        "Many of these genes are efflux pumps and transporters on the chromosomes of Enterobacteriaceae, so totals rise "
        "when those bacteria are abundant.",
        "A high total is not evidence of exposure to a metal or a biocide. A low total is not evidence of absence: "
        "genes far from the reference proteins are missed."),
    "contig_functional": (
        "The profile describes only the reads on predicted genes of the assembly.[[here_tpm| TPM is a share of those "
        "reads.]][[here_cpge| CPGE is reads per kb of gene per genome equivalent.[[!read_functional| A gene with one "
        "copy in every genome gives about 1000 divided by the read length.]]]]",
        "A low share of reads on predicted genes means that the profile misses much of the sample.",
        "These are genes present, not activity.[[read_functional| Do not compare it row by row with the read-level "
        "profile: the genes, reads and annotation differ.]]"),
}

_CITE = re.compile(r"\s*\{@([\w;]+)\}")


def box(key, here=()):
    """[{"label", "parts"}] of a box for this summary, parts being [{"text", "keys"}]: a stretch of text and the
    references cited after it. here: the conditions (here_...) that hold in this section. [] when nothing applies."""
    out = []
    for label, text in zip(LABELS, BOXES[key]):
        text = resolve(text, here)
        if not text:
            continue
        pieces = _CITE.split(text)  # text, keys, text, keys, ..., text
        parts = [{"text": t, "keys": k.split(";") if k else []}
                 for t, k in zip(pieces[::2], pieces[1::2] + [""]) if t or k]
        out.append({"label": label, "parts": parts})
    return out


def citations(boxes):
    """The reference keys of boxes, in the order they are cited."""
    return list(dict.fromkeys(k for b in boxes for line in b for p in line["parts"] for k in p["keys"]))
