"""Alpha diversity and ARG sequencing depth for bin/results_summary.py (roadmap Phase 34e; estimators measured in
Phase 34a). Nothing here reads a file: every value comes from frames the summary already holds, per sample, so a
merge of results directories gives each sample the values of its own directory.

- diversity: richness, Shannon, Simpson, Hill numbers of order 1 and 2 and Pielou's evenness of one abundance
  vector: each profiler's species, each read-level ARG method's genes.
- ARG richness rarefaction: the genes each method would still report with a share of the sample's reads.
  ARGs-OAP: binomial thinning of each SARG subtype's read hits. K-MARVEL and RGI report a gene from the share of
  its reference the reads cover, so their curve is a coverage model (Lander-Waterman), not a thinning.
- half-depth ratio (arg_saturation_<method>): expected richness at half the reads / richness at full depth.
- detection limit: the reads a gene needs to pass the method's rule (a 1 kb gene for a coverage rule; any gene
  for a hit rule, with 95 % probability).

What Phase 34a found against real subsamples: the thinning predicts ARGs-OAP's richness within about 8 %; the
coverage model was off by up to 23 % on the one sample where K-MARVEL and RGI found genes, and reads low for RGI.
Chao1, iChao1, the share of estimated richness observed, the read pairs to 95 % of it and Good's coverage are not
computed: after the summary's filters no method has singletons, and Chao1 failed on the unfiltered counts.
"""

import math

import numpy as np
import pandas as pd
from scipy import stats

METHODS = ("kmarvel", "rgi", "args_oap")
# the methods whose half-depth ratio raises the Attention item: the ratio held against real subsamples for the
# thinning of read hits only; the coverage model of K-MARVEL and RGI reads low (owner decision, roadmap Phase 35)
FLAG_METHODS = ("args_oap",)
FRACTIONS = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0)
HALF = FRACTIONS.index(0.5)
DEFAULT_READ_LENGTH = 150.0  # a sample without a fastp report
DETECTION_GENE_NT = 1000.0
DETECTION_PROB = 0.95
FULL_COVERAGE = 0.999  # above it the depth is taken from the read count: coverage says only "at least this"
DIVERSITY_COLUMNS = ["richness", "shannon", "simpson", "hill_q1", "hill_q2", "pielou"]
# the tables' column names: the frames here use short names, which a metadata column could also have
DIVERSITY_PUBLIC = {"kind": "method_kind", "source": "method", "unit": "counted_unit", "filter": "counting_rule"}
RAREFACTION_PUBLIC = {"fraction": "read_fraction", "read_pairs": "read_pairs_kept"}
NAN = float("nan")


# ---------------------------------------------------------------- estimators
def diversity(values):
    """Alpha diversity of one abundance vector (any non-negative unit; zeros and blanks are dropped).

    richness = entries above 0; shannon = -sum(p ln p); simpson = 1 - sum(p^2) (Gini-Simpson); hill_q1 =
    exp(shannon); hill_q2 = 1 / sum(p^2); pielou = shannon / ln(richness). No entry: richness 0, the rest blank.
    One entry: pielou blank (ln 1 = 0)."""
    v = np.asarray([x for x in values if x is not None and np.isfinite(x) and x > 0], dtype=float)
    s = len(v)
    if s == 0:
        return {"richness": 0, "shannon": NAN, "simpson": NAN, "hill_q1": NAN, "hill_q2": NAN, "pielou": NAN}
    p = v / v.sum()
    shannon = float(-(p * np.log(p)).sum()) + 0.0  # + 0.0: no "-0.0" for one entry
    d = float((p ** 2).sum())
    return {"richness": s, "shannon": shannon, "simpson": 1.0 - d, "hill_q1": math.exp(shannon), "hill_q2": 1.0 / d,
            "pielou": shannon / math.log(s) if s > 1 else NAN}


def rarefy(counts, fractions=FRACTIONS, min_hits=1):
    """Expected number of genes with at least min_hits reads when a share p of the sample's reads is kept.

    Each read is kept independently with probability p (binomial thinning of the per-gene counts). The ARG reads
    are a tiny share of the library, so this equals rarefying the whole library without replacement."""
    c = np.asarray([int(round(x)) for x in counts if x >= 1], dtype=int)
    out = []
    for p in fractions:
        if len(c) == 0:
            out.append(0.0)
        elif p >= 1:
            out.append(float((c >= min_hits).sum()))
        else:
            out.append(float(stats.binom.sf(min_hits - 1, c, p).sum()))
    return out


def rarefy_coverage(counts, lengths_nt, coverage, fractions=FRACTIONS, min_cov=0.8, read_len=DEFAULT_READ_LENGTH):
    """Expected number of genes still covered over at least min_cov (0-1) of their reference at a share p of the
    reads.

    Lander-Waterman: the covered share at depth lam is 1 - exp(-lam), and lam scales with p. lam comes from the
    observed coverage where that is below 99.9 % (lam = -ln(1 - coverage)), otherwise from the read count
    (reads x read length / gene length), never below the lam of 99.9 %. A gene counts when its predicted
    coverage reaches min_cov: a step, not a probability."""
    floor = -math.log(1.0 - FULL_COVERAGE)
    # a cutoff above 99.9 % (100 has no finite depth) is met by the genes reported as fully covered
    min_cov = min(min_cov, FULL_COVERAGE)
    lam = []
    for n, g, cv in zip(counts, lengths_nt, coverage):
        if cv < FULL_COVERAGE:
            lam.append(-math.log(1.0 - max(cv, 0.0)))
        else:
            lam.append(max(n * read_len / g if g and np.isfinite(g) and g > 0 else 0.0, floor))
    lam = np.asarray(lam, dtype=float)
    need = -math.log(1.0 - min_cov)
    return [float((p * lam >= need).sum()) for p in fractions]


def detection_limit_hits(min_hits=1, prob=DETECTION_PROB):
    """Expected reads of a gene (Poisson mean) for at least min_hits of them to be seen with probability prob."""
    lo, hi = 0.0, 1000.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if stats.poisson.sf(min_hits - 1, mid) >= prob:
            hi = mid
        else:
            lo = mid
    return hi


def detection_limit_coverage(min_cov, read_len=DEFAULT_READ_LENGTH, gene_nt=DETECTION_GENE_NT):
    """Reads that cover min_cov (0-1) of a gene of gene_nt bases under the same coverage model (its expected
    covered share reaches min_cov; a threshold, not a probability). A cutoff above 99.9 % is taken as 99.9 %."""
    return -math.log(1.0 - min(min_cov, FULL_COVERAGE)) * gene_nt / read_len


# ---------------------------------------------------------------- each method's gene rows
ROW_COLUMNS = ["sample", "name", "reads", "length_nt", "coverage", "abundance", "counted"]


def _rows(sample, name, reads, length, coverage, abundance, counted):
    return pd.DataFrame({"sample": sample, "name": name, "reads": reads, "length_nt": length, "coverage": coverage,
                         "abundance": abundance, "counted": counted}, columns=ROW_COLUMNS)


def rgi_rows(rgi_all, min_coverage_pct):
    """RGI bwt: one row per sample x ARO term with a mapped read (annotate_rgi's frame). reads = All Mapped Reads
    summed over the ARO's reference sequences (mates counted separately); coverage = its best-covered sequence;
    counted at the summary's cutoff, --rgi-min-coverage."""
    if rgi_all is None or rgi_all.empty:
        return _rows([], [], [], [], [], [], [])
    r = rgi_all[rgi_all["rgi_mapped_reads"] >= 1]
    cov = (r["assembly_coverage"].astype(float) / 100.0).clip(0, 1)
    length = r["gene_length_nt"].astype(float)
    reads = r["rgi_mapped_reads"].astype(float)
    return _rows(r["sample"].to_numpy(), r["aro_full_name"].to_numpy(), reads.to_numpy(), length.to_numpy(),
                 cov.to_numpy(), (reads / length).to_numpy(),
                 (r["assembly_coverage"].astype(float) >= min_coverage_pct).to_numpy())


def kmarvel_rows(calls):
    """K-MARVEL: one row per gene of its published calls (annotate_args' frame): the gene's representative call,
    because alleles of one gene mostly share their reads (as samples_qc n_genes_kmarvel counts them). Every
    published gene counts (K-MARVEL applied its own coverage cutoff, --kmarvel_min_coverage).

    reads = supporting read pairs, as Phase 34a validated the model. They enter the coverage model only for a
    fully covered gene (depth = reads x read length / gene length), so its depth is taken at half of what two
    mates per pair would give. Counting each pair as two reads was measured against the same real subsamples
    (one sample, 47 genes): the curve was 33 % high at a tenth of the reads (5 % with pairs) and the mean error
    rose from 10 % to 15 %, so the validated form is kept; the half-depth ratio is the same either way."""
    if calls is None or calls.empty:
        return _rows([], [], [], [], [], [], [])
    if "gene_representative" in calls:
        calls = calls[calls["gene_representative"].astype(bool)]
    reads = calls["supporting_reads"].astype(float).fillna(0)
    length = calls["gene_length_nt"].astype(float)
    cov = (calls["assembly_coverage"].astype(float) / 100.0).clip(0, 1).fillna(0)
    name = calls["gene"] if "gene" in calls else calls["aro_full_name"]
    return _rows(calls["sample"].to_numpy(), name.to_numpy(), reads.to_numpy(),
                 length.to_numpy(), cov.to_numpy(), (reads / length).to_numpy(), np.ones(len(calls), dtype=bool))


def args_oap_rows(hits, min_hits):
    """ARGs-OAP: one row per sample x SARG subtype from the per-hit table (load_argnorm's frame: one row per
    filtered read hit). reads = hits; abundance = SARG copies (each hit weighted by the share of the reference it
    covers); counted at --args-oap-min-hits."""
    if hits is None or hits.empty:
        return _rows([], [], [], [], [], [], [])
    h = hits.assign(_copy=pd.to_numeric(hits["copy"], errors="coerce").fillna(0.0) if "copy" in hits else 0.0)
    g = h.groupby(["sample", "sarg_subtype"], sort=True).agg(reads=("_copy", "size"), abundance=("_copy", "sum"))
    g = g.reset_index()
    reads = g["reads"].astype(float)
    return _rows(g["sample"].to_numpy(), g["sarg_subtype"].to_numpy(), reads.to_numpy(), np.full(len(g), NAN),
                 np.ones(len(g)), g["abundance"].astype(float).to_numpy(), (reads >= min_hits).to_numpy())


# ---------------------------------------------------------------- tables
def method_rule(method, rgi_min_coverage, kmarvel_min_coverage, args_oap_min_hits):
    """The rule behind a method's gene count, as the diversity table's filter column states it."""
    return {"kmarvel": f"K-MARVEL calls (coverage >= {kmarvel_min_coverage:g} %)",
            "rgi": f"ARO terms with coverage >= {rgi_min_coverage:g} %",
            "args_oap": f"SARG subtypes with >= {args_oap_min_hits} read hits"}[method]


def arg_depth(rows_by_method, ran_by_method, order, clean_pairs, read_length, rgi_min_coverage=80.0,
              kmarvel_min_coverage=90.0, args_oap_min_hits=3):
    """-> (diversity rows, per-sample depth columns, rarefaction rows) for the read-level ARG methods.

    rows_by_method: {method: gene rows}; ran_by_method: {method: samples it gave a result for} (a sample outside
    it has blanks, never 0); clean_pairs, read_length: {sample: value}. A sample with no counted gene has
    richness 0 and a blank half-depth ratio."""
    div, curves = [], []
    depth = pd.DataFrame(index=pd.Index(order, name="sample"))
    hit_limit = detection_limit_hits(args_oap_min_hits) if "args_oap" in ran_by_method else NAN
    for m in METHODS:
        if m not in ran_by_method:
            continue
        rows = rows_by_method.get(m)
        by_sample = dict(tuple(rows.groupby("sample", sort=False))) if rows is not None and len(rows) else {}
        rich, sat, det = {}, {}, {}
        rule = method_rule(m, rgi_min_coverage, kmarvel_min_coverage, args_oap_min_hits)
        for s in order:
            if s not in ran_by_method[m]:
                continue
            r = by_sample.get(s)
            rl = read_length.get(s)
            rl = float(rl) if rl is not None and np.isfinite(rl) and rl > 0 else DEFAULT_READ_LENGTH
            counted = r[r["counted"]] if r is not None else None
            d = diversity(counted["abundance"] if counted is not None else [])
            # richness is the number of counted genes even where one has no usable abundance (no length)
            d["richness"] = int(len(counted)) if counted is not None else 0
            div.append({"sample": s, "kind": "arg", "source": m, "unit": "gene", "filter": rule, **d})
            if m == "args_oap":
                cur = rarefy(counted["reads"] if counted is not None else [], FRACTIONS, args_oap_min_hits)
                det[s] = hit_limit
            else:
                min_cov = (rgi_min_coverage if m == "rgi" else kmarvel_min_coverage) / 100.0
                # RGI: over the counted genes (one under the cutoff now cannot pass it with fewer reads), so the
                # curve's full-depth value is the richness whatever the cutoff
                g = counted if m == "rgi" else r
                cur = (rarefy_coverage(g["reads"], g["length_nt"], g["coverage"], FRACTIONS, min_cov, rl)
                       if g is not None else [0.0] * len(FRACTIONS))
                det[s] = detection_limit_coverage(min_cov, rl)
            rich[s] = d["richness"]
            sat[s] = cur[HALF] / cur[-1] if cur[-1] > 0 else NAN
            pairs = clean_pairs.get(s, NAN)
            for p, e in zip(FRACTIONS, cur):
                curves.append({"sample": s, "method": m, "fraction": p,
                               "read_pairs": pairs * p if pairs is not None and np.isfinite(pairs) else NAN,
                               "expected_richness": e})
        depth[f"arg_richness_{m}"] = pd.Series(rich, dtype="Int64").reindex(order)
        depth[f"arg_saturation_{m}"] = pd.Series(sat, dtype=float).reindex(order)
        depth[f"arg_detection_reads_{m}"] = pd.Series(det, dtype=float).reindex(order)
    div = pd.DataFrame(div, columns=["sample", "kind", "source", "unit", "filter"] + DIVERSITY_COLUMNS)
    curves = pd.DataFrame(curves, columns=["sample", "method", "fraction", "read_pairs", "expected_richness"])
    return div, depth, curves


def taxonomy_diversity(profiler, shares, n_species, shannon):
    """One profiler's diversity rows. shares: species x sample matrix of the named species' shares (the matrix
    n_species and shannon were computed from); n_species, shannon: those samples_qc values, taken as they are so
    the two tables never differ in a last digit. Samples without a profile have no row."""
    rows = []
    for s in shares.columns:
        n = n_species.get(s)
        if n is None or pd.isna(n):
            continue
        d = diversity(shares[s].to_numpy(dtype=float))
        d["richness"] = int(n)
        if d["richness"]:
            d["shannon"] = float(shannon.get(s))
            d["hill_q1"] = math.exp(d["shannon"])
            d["pielou"] = d["shannon"] / math.log(d["richness"]) if d["richness"] > 1 else NAN
        rows.append({"sample": s, "kind": "taxonomy", "source": profiler, "unit": "species",
                     "filter": "named species of the profile", **d})
    return pd.DataFrame(rows, columns=["sample", "kind", "source", "unit", "filter"] + DIVERSITY_COLUMNS)


def low_saturation(depth, threshold):
    """{method: [samples whose half-depth ratio is below threshold]} for the methods of FLAG_METHODS (ARGs-OAP);
    a sample with no gene (blank ratio) is never listed, and neither is a K-MARVEL or RGI ratio."""
    out = {}
    for m in FLAG_METHODS:
        col = f"arg_saturation_{m}"
        if col not in depth:
            continue
        v = depth[col].astype(float)
        hit = [s for s in depth.index if np.isfinite(v[s]) and v[s] < threshold]
        if hit:
            out[m] = hit
    return out
