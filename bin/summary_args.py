"""ARG loading, tier assignment and ARG matrices for bin/results_summary.py."""

import functools
import re
from pathlib import Path

import numpy as np
import pandas as pd

from summary_common import NA_NO_AGS, die, fill_columns, norm_taxon, warn


KMARVEL_COLUMNS = [
    "aro_id", "aro_full_name", "gene_family", "drug_class", "resistance_mechanism",
    "model", "identity", "assembly_coverage", "supporting_reads", "median_kmer_depth",
    "blast_predicted_aro_name", "blast_predicted_aro_id", "mutation_data",
    "reference_sequence",
]


def load_kmarvel(root):
    kdir = root / "05_arg_prediction" / "read_level" / "kmarvel"
    if not kdir.is_dir():
        return None, set()
    frames, ran = [], set()
    for path in sorted(kdir.glob("*/*_kmarvel.tsv")):
        sample = path.name[: -len("_kmarvel.tsv")]
        ran.add(sample)
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        missing = [c for c in KMARVEL_COLUMNS if c not in header]
        if missing:
            die(f"{path} lacks columns: {', '.join(missing)}")
        # read_data and the assembled sequences grow with depth: read only what is used
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=KMARVEL_COLUMNS)
        if df.empty:
            continue
        df.insert(0, "sample", sample)
        frames.append(df)
    if not frames:
        return pd.DataFrame(columns=["sample"] + KMARVEL_COLUMNS), ran
    return pd.concat(frames, ignore_index=True), ran



RGI_ALLELE_COLUMNS = [
    "ARO Term", "ARO Accession", "Reference Model Type", "Reference DB",
    "Resistomes & Variants: Observed Pathogen(s)", "All Mapped Reads", "Percent Coverage",
    "Reference Length", "AMR Gene Family", "Drug Class", "Resistance Mechanism",
]
RGI_KMER_COLUMNS = ["ARO term", "CARD*kmer Prediction"]


def load_rgi(root):
    """RGI bwt allele tables and (optional) RGI k-mer gene tables
    -> (alleles, k-mer predictions, samples rgi bwt ran on, samples rgi kmer_query ran on).

    The allele table lists every reference sequence with at least one mapped read; there is no
    detection call, so the coverage cutoff is applied later (annotate_rgi). A sample where rgi bwt
    found nothing has the low-coverage fallback table (bin/rgi_bwt_lowcov_fallback.sh), whose NA
    row and different header mean "no hits".
    """
    rdir = root / "05_arg_prediction" / "read_level" / "rgi"
    if not rdir.is_dir():
        return None, None, set(), set()
    suffix = "_rgi_bwt.allele_mapping_data.txt"
    frames, ran = [], set()
    for path in sorted(rdir.glob(f"*/*{suffix}")):
        sample = path.name[: -len(suffix)]
        ran.add(sample)
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        # a sample without hits: an empty table, a table without an ARO accession, or RGI's one-row placeholder
        # (another header, every field NA); checked on one column or one row, not by stripping the whole table
        if df.empty:
            continue
        if "ARO Accession" in df.columns:
            if not df["ARO Accession"].str.strip().str.fullmatch(r"\d+").any():
                continue
        elif len(df) == 1 and df.iloc[0].str.strip().isin(["", "NA"]).all():
            continue
        missing = [c for c in RGI_ALLELE_COLUMNS if c not in df.columns]
        if missing:
            die(f"{path} lacks columns: {', '.join(missing)}")
        df = df[RGI_ALLELE_COLUMNS]
        df = df[df["ARO Accession"].str.fullmatch(r"\d+")]
        df.insert(0, "sample", sample)
        frames.append(df)
    alleles = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["sample"] + RGI_ALLELE_COLUMNS)
    kdir = root / "05_arg_prediction" / "read_level" / "rgi_kmer"
    kframes, kran = [], set()
    for path in sorted(kdir.glob("*/*_rgi_kmer_*mer_analysis.gene.txt")) if kdir.is_dir() else []:
        sample = re.sub(r"_rgi_kmer_\d+mer_analysis\.gene\.txt$", "", path.name)
        kran.add(sample)
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if df.empty:
            continue
        missing = [c for c in RGI_KMER_COLUMNS if c not in df.columns]
        if missing:
            die(f"{path} lacks columns: {', '.join(missing)}")
        df = df[RGI_KMER_COLUMNS].copy()
        df.insert(0, "sample", sample)
        kframes.append(df)
    kmer = pd.concat(kframes, ignore_index=True) if kframes else pd.DataFrame(columns=["sample"] + RGI_KMER_COLUMNS)
    return alleles, kmer, ran, kran


def parse_kmer_prediction(text):
    """'Klebsiella pneumoniae (chromosome or plasmid): 83; Escherichia coli (plasmid): 2; ' -> {taxon: reads}."""
    out = {}
    for part in str(text or "").split(";"):
        m = re.match(r"\s*(.+?)\s*\([^)]*\)\s*:\s*(\d+)\s*$", part)
        if m:
            out[m.group(1)] = out.get(m.group(1), 0) + int(m.group(2))
    return out

@functools.lru_cache(maxsize=None)
def load_snps(kmarvel_db):
    """CARD snps.txt -> {aro_number: [set of required mutations, ...]} (single, multiple, co-dependent variants).
    Read once per run (the read-level, argNorm and contig RGI sections share it, never change it)."""
    if not kmarvel_db:
        return None
    path = Path(kmarvel_db) / "snps.txt"
    if not path.exists():
        warn(f"{path} not found: tier 4 calls get resistance_snp_status 'not_checked'")
        return None
    snps = pd.read_csv(path, sep="\t", dtype=str)
    rules = {}
    for acc, ptype, muts in snps[["Accession", "Parameter Type", "Mutations"]].itertuples(index=False):
        key = str(acc).strip()
        rules.setdefault(key, [])
        if "variant" not in str(ptype) and "nonsense" not in str(ptype):
            continue  # frameshifts cannot be checked from K-MARVEL's substitution list
        required = {normalise_mutation(m) for m in str(muts).split(",") if m.strip()}
        if required:
            rules[key].append(required)
    return rules


def normalise_mutation(token):
    return token.strip().replace("Ter", "*")


def load_prevalence(path):
    """WildCARD card_prevalence.txt -> {ARO: (set of normalised host species, plasmid-associated bool)}."""
    if not path:
        return None
    df = pd.read_csv(path, sep="\t", dtype=str)
    need = {"ARO Accession", "Pathogen", "NCBI Plasmid"}
    if not need <= set(df.columns):
        die(f"{path} is not a CARD prevalence table (needs {sorted(need)})")
    df["plasmid"] = pd.to_numeric(df["NCBI Plasmid"], errors="coerce").fillna(0) > 0
    out = {}
    for aro, grp in df.groupby("ARO Accession"):
        out[aro] = ({norm_taxon(p) for p in grp["Pathogen"]}, bool(grp["plasmid"].any()))
    return out


def load_rules(path):
    rules = pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False)
    need = {"match", "pattern", "tier", "category"}
    if not need <= set(rules.columns):
        die(f"{path} needs columns {sorted(need)}")
    if "note" not in rules.columns:
        rules["note"] = ""
    compiled = []
    for r in rules.itertuples(index=False):
        if r.match not in ("name", "family"):
            die(f"{path}: match must be 'name' or 'family', got '{r.match}'")
        if str(r.tier).strip() not in ("1", "2", "3", "4"):
            die(f"{path}: tier must be 1, 2, 3 or 4, got '{r.tier}' (rule {r.match} {r.pattern})")
        compiled.append((r.match, re.compile(r.pattern), int(r.tier), r.category, r.note))
    return compiled


def gene_name(aro, family, families=None):
    """Collapse allele numbers, which are unstable in read-level calls (KPC-2 -> KPC). families ({ARO name:
    gene family}) keeps an ARO's own name when the collapsed name is another gene: CRP-1 (a CRP beta-lactamase)
    must not become CRP (an RND efflux regulator)."""
    gene = _collapse(aro, family)
    if families and gene != aro and gene in families and norm_list(families[gene]) != norm_list(family):
        return aro
    return gene


def card_families(kmarvel_db, *frames):
    """{ARO name: AMR gene family} from the CARD metadata of the K-MARVEL database (every ARO) and the calls."""
    out = {}
    if kmarvel_db and (Path(kmarvel_db) / "metadata.tsv").exists():
        meta = pd.read_csv(Path(kmarvel_db) / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
        if {"ARO Name", "AMR Gene Family"} <= set(meta.columns):
            out.update(zip(meta["ARO Name"], meta["AMR Gene Family"]))
    for df, name_col, fam_col in frames:
        if df is not None and not df.empty:
            for n, f in zip(df[name_col], df[fam_col]):
                out.setdefault(n, f)
    return out


def _collapse(aro, family):
    if aro.startswith("OXA-"):
        m = re.search(r"(OXA-\d+-like)", family)
        return m.group(1) if m else aro
    # case-insensitive: CARD 4.0.1 names one allele mcr-10.1 (MCR-10.2 to 10.5 upper case)
    m = re.match(r"^MCR-(\d+)", aro, re.IGNORECASE)
    if m:
        return f"MCR-{m.group(1)}"
    m = re.match(r"^(AAC\(6'\)-Ib-cr)\d*$", aro)
    if m:
        return m.group(1)
    m = re.match(r"^(Cfx[A-Z]|Qnr[A-Z]{1,2})\d+$", aro)
    if m:
        return m.group(1)
    m = re.match(r"^([A-Za-z]{2,6}(?:-[A-Z])?)-\d+[a-z]?(?:\.\d+)?$", aro)
    if m:
        return m.group(1)
    return aro


def norm_list(text):
    """CARD ';'-separated lists without the spaces some tools add ("a; b" -> "a;b")."""
    return ";".join(p.strip() for p in str(text or "").split(";") if p.strip())


def snp_status(aro_id, mutation_data, snps):
    if snps is None:
        return "not_checked", ""
    key = aro_id.replace("ARO:", "")
    defs = snps.get(key)
    if not defs:
        return "no_snp_definition", ""
    seen = {normalise_mutation(m) for m in re.split(r"[;,]", mutation_data or "") if m.strip()}
    found = [",".join(sorted(req)) for req in defs if req <= seen]
    if found:
        return "card_snp_present", ";".join(sorted(set(found)))
    return "no_card_snp", ""


def assign_tier(row, rules, snps):
    name, family = row["aro_full_name"], row["gene_family"]
    key = row["aro_id"].replace("ARO:", "")
    mutation_model = (
        row["model"] == "protein variant model"
        or (snps is not None and bool(snps.get(key)))
        or re.search(r"mutant|mutation", name, re.I) is not None
    )
    if mutation_model:
        return 4, "mutation_dependent", "resistance needs a known mutation (see resistance_snp_status)"
    for match, pattern, tier, category, note in rules:
        target = name if match == "name" else family
        if pattern.search(target):
            return tier, category, note
    mech = row["resistance_mechanism"].lower()
    if "efflux" in mech or "permeability" in mech or row["model"] == "protein overexpression model":
        return 3, "efflux_permeability", "efflux pump, porin or regulator (often chromosomal)"
    return 2, "acquired_unreviewed", "no tier rule matched; review and add a rule to the tier table"


TIER_KEYS = ["aro_id", "aro_full_name", "gene_family", "model", "resistance_mechanism"]


def tiers_for(arg, rules, snps):
    """tier, category and tier_note of each row, from assign_tier run once per distinct ARO annotation (the
    tier depends on nothing else): an RGI run lists thousands of ARO rows per sample, a few hundred distinct."""
    keys = arg[TIER_KEYS].drop_duplicates()
    tiers = [assign_tier(r, rules, snps) for r in keys.to_dict("records")]
    keys = keys.assign(tier=[t[0] for t in tiers], category=[t[1] for t in tiers],
                       tier_note=[t[2] for t in tiers])
    out = arg[TIER_KEYS].merge(keys, on=TIER_KEYS, how="left")[["tier", "category", "tier_note"]]
    out.index = arg.index
    return out.astype({"tier": int})


def annotate_args(arg, samples, rules, snps, prevalence, species_by_sample, families=None):
    if arg.empty:
        return arg
    arg = arg.copy()
    for col in ("gene_family", "drug_class"):
        arg[col] = arg[col].map(norm_list)
    for col in ("identity", "assembly_coverage", "supporting_reads", "median_kmer_depth"):
        arg[col] = pd.to_numeric(arg[col], errors="coerce")
    arg["gene_length_nt"] = arg["reference_sequence"].str.replace(r"[^A-Za-z]", "", regex=True).str.len() * 3
    arg.loc[arg["gene_length_nt"] == 0, "gene_length_nt"] = np.nan
    clean = arg["sample"].map(samples["clean_pairs"]) if "clean_pairs" in samples else np.nan
    arg["rpm"] = arg["supporting_reads"] / clean * 1e6
    arg["rpkm"] = arg["rpm"] / (arg["gene_length_nt"] / 1000)
    arg[["tier", "category", "tier_note"]] = tiers_for(arg, rules, snps)
    arg["gene"] = [gene_name(a, f, families) for a, f in zip(arg["aro_full_name"], arg["gene_family"])]
    status = [
        snp_status(a, m, snps) if t == 4 else ("", "")
        for a, m, t in zip(arg["aro_id"], arg["mutation_data"], arg["tier"])
    ]
    arg["resistance_snp_status"] = [s[0] for s in status]
    arg["resistance_snps_found"] = [s[1] for s in status]
    blast = arg["blast_predicted_aro_id"].fillna("")
    arg["kmer_blast_discordant"] = (blast != "") & (blast != arg["aro_id"])
    # alleles of one gene in one sample mostly share their reads (TEM-1 and TEM-256 with 16032 and 16029
    # pairs): the gene is represented by its best-supported allele, never by the sum
    arg = arg.sort_values(["sample", "gene", "supporting_reads"], ascending=[True, True, False])
    arg["gene_representative"] = ~arg.duplicated(["sample", "gene"])
    arg["gene_rpkm"] = arg["rpkm"].where(arg["gene_representative"])
    arg.insert(1, "method", "kmarvel")
    add_candidate_hosts(arg, prevalence, species_by_sample)
    return arg


def add_candidate_hosts(arg, prevalence, species_by_sample):
    """card_plasmid_associated and candidate_hosts (co-occurring CARD carrier species) columns, in place."""
    if prevalence is None:
        return
    hosts_col, plasmid_col = [], []
    for s, aro in zip(arg["sample"], arg["aro_id"]):
        hosts, plasmid = prevalence.get(aro, (set(), None))
        plasmid_col.append("" if plasmid is None else plasmid)
        detected = species_by_sample.get(s, {})
        hits = sorted(
            ((ab, disp) for norm, (disp, ab) in detected.items() if norm in hosts),
            reverse=True,
        )
        hosts_col.append("; ".join(f"{d} ({ab:.2g}%)" for ab, d in hits[:5]))
    arg["card_plasmid_associated"] = plasmid_col
    arg["candidate_hosts"] = hosts_col


def watchlist_matcher(watch):
    """Watchlist table -> function(taxon name) -> True when the taxon is a watchlist species or in a watchlist genus."""
    if watch is None or watch.empty:
        return lambda name: False
    species = {norm_taxon(t) for t, r in zip(watch["taxon"], watch["rank"]) if r.lower() == "species"}
    genera = {norm_taxon(t) for t, r in zip(watch["taxon"], watch["rank"]) if r.lower() == "genus"}

    def match(name):
        n = norm_taxon(name)
        return n in species or (n.split(" ")[0] in genera if n else False)
    return match


def host_check(hosts, is_watch, has_kmer):
    """Classify RGI k-mer hosts {taxon: reads} by the top host: watchlist_host, non_watchlist_host,
    genus_level_host (the top prediction names a genus only), no_kmer_host, or no_kmer_data."""
    if not has_kmer:
        return "no_kmer_data"
    if not hosts:
        return "no_kmer_host"
    # the same order rgi_kmer_hosts lists them in: most reads, then name
    top = sorted(hosts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
    if is_watch(top):
        return "watchlist_host"
    return "genus_level_host" if len(top.split(" ")) == 1 else "non_watchlist_host"


def annotate_rgi(alleles, kmer, kmer_ran, samples, rules, prevalence, species_by_sample, watch, min_coverage,
                 snps=None, families=None):
    """RGI bwt alleles -> one row per sample x ARO in the arg_long layout, plus RGI columns.

    coverage (assembly_coverage) = Percent Coverage of the ARO's best-covered reference sequence;
    reads = All Mapped Reads summed over its sequences (KMA assigns each read to one sequence, so,
    unlike K-MARVEL alleles, they do not share reads); read pairs = reads / 2, since RGI counts
    mates separately. detected = coverage >= min_coverage. Genes (alleles collapsed) are detected
    when any of their AROs is; gene_rpkm sums the RPKM of all the gene's AROs, detected or not.
    """
    if alleles is None or alleles.empty:
        return pd.DataFrame()
    a = alleles.copy()
    a["reads"] = pd.to_numeric(a["All Mapped Reads"], errors="coerce").fillna(0)
    a["cov"] = pd.to_numeric(a["Percent Coverage"], errors="coerce").fillna(0)
    a["length"] = pd.to_numeric(a["Reference Length"], errors="coerce")
    a = a.sort_values(["sample", "ARO Accession", "cov", "reads"], ascending=[True, True, False, False])
    best = a.drop_duplicates(["sample", "ARO Accession"]).set_index(["sample", "ARO Accession"])
    reads = a.groupby(["sample", "ARO Accession"])["reads"].sum()
    best = best.assign(reads=reads).reset_index()
    source = best["Reference DB"].where(best["Reference DB"] == "CARD",
                                         "WildCARD: " + best["Resistomes & Variants: Observed Pathogen(s)"])
    arg = pd.DataFrame({
        "sample": best["sample"], "method": "rgi",
        "aro_id": "ARO:" + best["ARO Accession"], "aro_full_name": best["ARO Term"],
        "gene_family": best["AMR Gene Family"].map(norm_list), "drug_class": best["Drug Class"].map(norm_list),
        "resistance_mechanism": best["Resistance Mechanism"], "model": best["Reference Model Type"],
        "identity": np.nan, "assembly_coverage": best["cov"], "supporting_reads": best["reads"] / 2,
        "median_kmer_depth": np.nan, "gene_length_nt": best["length"],
        "blast_predicted_aro_name": "", "blast_predicted_aro_id": "", "mutation_data": "",
        "rgi_mapped_reads": best["reads"].astype("int64"), "rgi_best_ref": source,
    })
    arg.loc[arg["gene_length_nt"] == 0, "gene_length_nt"] = np.nan
    clean = arg["sample"].map(samples["clean_pairs"]) if "clean_pairs" in samples else np.nan
    arg["rpm"] = arg["supporting_reads"] / clean * 1e6
    arg["rpkm"] = arg["rpm"] / (arg["gene_length_nt"] / 1000)
    # the same tier input as K-MARVEL (CARD snps.txt when given), so a gene gets one tier from both methods
    arg[["tier", "category", "tier_note"]] = tiers_for(arg, rules, snps)
    arg["gene"] = [gene_name(n, f, families) for n, f in zip(arg["aro_full_name"], arg["gene_family"])]
    arg["resistance_snp_status"] = np.where(arg["tier"] == 4, "not_checked_rgi", "")
    arg["resistance_snps_found"] = ""
    arg["kmer_blast_discordant"] = ""
    arg["rgi_detected"] = arg["assembly_coverage"] >= min_coverage
    gene_cov = arg.groupby(["sample", "gene"])["assembly_coverage"].transform("max")
    arg["rgi_gene_coverage"] = gene_cov
    gene_rpkm = arg.groupby(["sample", "gene"])["rpkm"].transform("sum")
    gene_pairs = arg.groupby(["sample", "gene"])["supporting_reads"].transform("sum")
    # the representative ARO of a gene: detected first, then best covered, then most reads
    arg = arg.sort_values(["sample", "gene", "rgi_detected", "assembly_coverage", "supporting_reads"],
                          ascending=[True, True, False, False, False])
    arg["gene_representative"] = ~arg.duplicated(["sample", "gene"])
    arg["gene_rpkm"] = gene_rpkm.reindex(arg.index).where(arg["gene_representative"])
    arg["rgi_gene_read_pairs"] = gene_pairs.reindex(arg.index)
    # pathogen of origin: RGI k-mer predictions per ARO term, summed over the gene's AROs
    hosts_by = {}
    if not kmer.empty:
        name_gene = dict(zip(zip(arg["sample"], arg["aro_full_name"]), arg["gene"]))
        for s, term, pred in zip(kmer["sample"], kmer["ARO term"], kmer["CARD*kmer Prediction"]):
            g = name_gene.get((s, term))
            if g is None:
                continue
            acc = hosts_by.setdefault((s, g), {})
            for taxon, n in parse_kmer_prediction(pred).items():
                acc[taxon] = acc.get(taxon, 0) + n
    is_watch = watchlist_matcher(watch)
    hosts_txt, checks = [], []
    for s, g in zip(arg["sample"], arg["gene"]):
        h = hosts_by.get((s, g), {})
        top = sorted(h.items(), key=lambda kv: (-kv[1], kv[0]))[:3]
        hosts_txt.append("; ".join(f"{t} ({n})" for t, n in top))
        checks.append(host_check(h, is_watch, s in kmer_ran))
    arg["rgi_kmer_hosts"], arg["rgi_host_check"] = hosts_txt, checks
    add_candidate_hosts(arg, prevalence, species_by_sample)
    return arg


def unify_gene_tiers(frames, order, snps=None):
    """One tier per gene across the ARG methods, in place: a gene takes its tier, category and note from the
    first method in `order` that has it (its lowest-tier row). A K-MARVEL row raised to tier 4 gets its CARD
    SNP check (snps) there. Returns the genes whose tiers differed."""
    ref = {}
    for m in order:
        d = frames.get(m)
        if d is None or d.empty:
            continue
        best = d.sort_values("tier", kind="stable").drop_duplicates("gene")
        for g, t, c, n in zip(best["gene"], best["tier"], best["category"], best["tier_note"]):
            ref.setdefault(g, (t, c, n))
    conflicts = set()
    for m in order:
        d = frames.get(m)
        if d is None or d.empty:
            continue
        want = d["gene"].map(ref)
        tier = want.map(lambda x: x[0])
        differs = tier != d["tier"]
        conflicts |= set(d.loc[differs, "gene"])
        d["tier"] = tier.astype(int)
        d["category"] = want.map(lambda x: x[1])
        d["tier_note"] = want.map(lambda x: x[2])
        if m == "rgi" and "resistance_snp_status" in d:
            d["resistance_snp_status"] = np.where(d["tier"] == 4, "not_checked_rgi", "")
        elif "resistance_snp_status" in d:
            d.loc[(d["tier"] != 4), ["resistance_snp_status", "resistance_snps_found"]] = ""
            # rows that were not tier 4 had no SNP check (annotate_args checks tier 4 rows only)
            new4 = (d["tier"] == 4) & (d["resistance_snp_status"] == "")
            if new4.any():
                checked = [snp_status(a, mu, snps) for a, mu in
                           zip(d.loc[new4, "aro_id"], d.loc[new4, "mutation_data"].fillna(""))]
                d.loc[new4, "resistance_snp_status"] = [c[0] for c in checked]
                d.loc[new4, "resistance_snps_found"] = [c[1] for c in checked]
    return sorted(conflicts)


def arg_tables(arg, samples, order, status, group_by, order_by):
    """Wide ARG matrices; a cell for a gene not found is 0, NA_low_depth or NA_not_run, and a gene found
    without an RPKM (no Reads_report.csv, or no reference length) is blank, never 0 (= not detected)."""
    out = {}
    arg = arg[arg["gene_representative"]]
    cols = [s for s in order]

    fills = {s: 0 if status[s] == "ok" else status[s] for s in cols}

    def wide(frame, keys):
        """-> (RPKM summed per keys x sample, keeping a missing RPKM missing; True where a call exists)."""
        g = frame.groupby(keys + ["sample"])["gene_rpkm"]
        mat = g.sum(min_count=1).unstack("sample")  # pivot_table's sum would turn a missing RPKM into 0
        called = g.size().unstack("sample").notna().reindex(index=mat.index, columns=cols, fill_value=False)
        return mat, called

    def fill_missing(mat, called):
        mat = mat.reindex(columns=cols)
        return fill_columns(mat, fills).mask(called.loc[mat.index] & mat.isna(), "")

    gene_meta = arg.groupby("gene").agg(tier=("tier", "min"), category=("category", "first"),
                                        gene_family=("gene_family", "first"))
    rpkm, gene_called = wide(arg, ["gene"])
    gene_rpkm = fill_missing(rpkm, gene_called)
    gene_rpkm.insert(0, "category", gene_meta.loc[gene_rpkm.index, "category"])
    gene_rpkm.insert(0, "tier", gene_meta.loc[gene_rpkm.index, "tier"])
    gene_rpkm = gene_rpkm.sort_values(["tier"], kind="stable")
    out["arg_gene_rpkm"] = gene_rpkm

    out["arg_family_rpkm"] = fill_missing(*wide(arg, ["gene_family"]))

    pres = gene_called.astype(int)  # a call, whether or not it has an RPKM
    # a 0 stays 0 in a sample of adequate depth; elsewhere it becomes the sample's status
    ok = pd.DataFrame({s: [status[s] == "ok"] * len(pres) for s in cols}, index=pres.index, columns=cols)
    pres = fill_columns(pres, fills, keep=(pres == 1) | ok)
    pres.insert(0, "tier", gene_meta.loc[pres.index, "tier"])
    out["arg_presence"] = pres.sort_values("tier", kind="stable")

    counted = arg[(arg["tier"] < 4) | (arg["resistance_snp_status"] == "card_snp_present")].copy()
    counted["tier_group"] = np.where(counted["tier"] <= 2, "acquired (tiers 1-2)",
                                     np.where(counted["tier"] == 3, "intrinsic/efflux (tier 3)",
                                              "CARD mutation present (tier 4)"))
    counted["drug_class"] = counted["drug_class"].str.split(";")
    counted = counted.explode("drug_class")
    counted["drug_class"] = counted["drug_class"].str.strip()
    counted = counted[counted["drug_class"] != ""]
    if counted.empty:
        # no counted call with a drug class: an empty table that keeps its header (R5-09)
        out["arg_drug_class_rpkm"] = pd.DataFrame(
            columns=cols, index=pd.MultiIndex.from_arrays([[], []], names=["tier_group", "drug_class"]))
    else:
        out["arg_drug_class_rpkm"] = fill_missing(*wide(counted, ["tier_group", "drug_class"]))

    t1 = rpkm.loc[gene_meta.loc[rpkm.index, "tier"] == 1]
    panel = fill_missing(t1, gene_called)
    panel.insert(0, "category", gene_meta.loc[panel.index, "category"])
    out["arg_priority_panel"] = panel

    if group_by:
        rows = []
        sel = arg[arg["tier"] <= 2]
        for g, members in samples.loc[cols].groupby(group_by, sort=False):
            mem = [s for s in cols if s in members.index]
            labels = {s: (samples.at[s, order_by] if order_by else s) for s in mem}
            detected_genes = sel[sel["sample"].isin(mem)]["gene"].unique()
            for gene in sorted(detected_genes, key=lambda x: (gene_meta.at[x, "tier"], x.lower())):
                hit = set(sel[(sel["gene"] == gene) & sel["sample"].isin(mem)]["sample"])
                pattern, evaluable = [], 0
                for s in mem:
                    if s in hit:
                        mark = "+"
                    elif status[s] != "ok":
                        mark = "NA"
                    else:
                        mark = "-"
                    evaluable += status[s] == "ok" or s in hit
                    pattern.append(f"{labels[s]}:{mark}")
                det = [labels[s] for s in mem if s in hit]
                rows.append({
                    group_by: g, "gene": gene, "tier": gene_meta.at[gene, "tier"],
                    "category": gene_meta.at[gene, "category"],
                    "n_detected": len(hit), "n_evaluable": evaluable, "n_samples": len(mem),
                    "first_detected": det[0] if det else "", "last_detected": det[-1] if det else "",
                    "pattern": " ".join(pattern),
                })
        # typed columns even when no group has a tier 1-2 gene
        out["group_arg_detection"] = pd.DataFrame(rows, columns=[
            group_by, "gene", "tier", "category", "n_detected", "n_evaluable", "n_samples",
            "first_detected", "last_detected", "pattern"])
    return out


METHOD_LABELS = {"kmarvel": "K-MARVEL", "rgi": "RGI", "args_oap": "ARGs-OAP"}
# ARGs-OAP (SARG hits mapped to CARD by argNorm) is compared with the CARD methods but is not one of them: the
# samples compared are those the CARD methods ran on, and its count is filtered read hits, not read pairs
CARD_METHODS = ("kmarvel", "rgi")


def count_column(method):
    """The comparison's per-method read count column: read pairs for K-MARVEL and RGI, filtered BLAST hits
    (single reads) for ARGs-OAP."""
    return "args_oap_read_hits" if method == "args_oap" else f"{method}_read_pairs"


def method_combo(methods):
    labels = [METHOD_LABELS.get(m, m) for m in methods]
    return " + ".join(labels) if len(labels) > 1 else f"{labels[0]} only"


def compare_methods(calls, rgi_all, ran_by_method):
    """Read-level ARG methods side by side, per sample x gene (alleles collapsed), on the samples every
    CARD method ran on (K-MARVEL, RGI; every method when none of them is compared). ARGs-OAP's calls (argNorm's
    CARD mapping of its SARG hits) count as not detected on a compared sample it did not run on; the caller marks
    those NA_not_run.

    calls: {method: annotated calls}, each method's detections only; rgi_all: every RGI ARO with reads
    (detected or not), so a gene RGI saw below the coverage cutoff is told apart from one it did not see.
    Returns (per sample x gene table, overlap counts table, {gene: methods} for the UpSet plot).
    """
    methods = [m for m in ("kmarvel", "rgi") if m in calls] + sorted(m for m in calls if m not in ("kmarvel", "rgi"))
    card = [m for m in methods if m in CARD_METHODS] or methods
    common = set.intersection(*[set(ran_by_method[m]) for m in card])
    found = {}
    for m in methods:
        d = calls[m]
        if d.empty:
            continue
        d = d[d["gene_representative"] & d["sample"].isin(common)]
        for r in d.to_dict("records"):
            found.setdefault((r["sample"], r["gene"]), {})[m] = r
    rgi_gene = {}
    if rgi_all is not None and not rgi_all.empty:
        rep = rgi_all[rgi_all["gene_representative"] & rgi_all["sample"].isin(common)]
        rgi_gene = {(r["sample"], r["gene"]): r for r in rep.to_dict("records")}
    rows = []
    for (s, g), hits in found.items():
        first = hits[methods[0]] if methods[0] in hits else next(iter(hits.values()))
        row = {"sample": s, "gene": g, "tier": first["tier"], "category": first["category"],
               "gene_family": first["gene_family"], "detected_by": method_combo([m for m in methods if m in hits])}
        for m in methods:
            row[f"detected_{m}"] = m in hits
            pairs = None
            if m in hits:
                pairs = hits[m]["rgi_gene_read_pairs"] if m == "rgi" else hits[m]["supporting_reads"]
            row[count_column(m)] = pairs
        rg = rgi_gene.get((s, g))
        if "rgi" in methods:
            row["rgi_gene_coverage"] = rg["rgi_gene_coverage"] if rg else 0.0
            row["rgi_below_cutoff"] = bool(rg) and "rgi" not in hits
            row["rgi_best_ref"] = rg["rgi_best_ref"] if rg else ""
            row["rgi_kmer_hosts"] = rg["rgi_kmer_hosts"] if rg else ""
            row["rgi_host_check"] = rg["rgi_host_check"] if rg else ""
        rows.append(row)
    comp = pd.DataFrame(rows)
    if comp.empty:
        return comp, pd.DataFrame(), {}
    comp = comp.sort_values(["sample", "tier", "gene"]).reset_index(drop=True)

    genes = {}
    for g, sub in comp.groupby("gene"):
        genes[g] = tuple(m for m in methods if sub[f"detected_{m}"].any())
    gene_meta = comp.drop_duplicates("gene").set_index("gene")[["tier", "category"]]
    below = comp["rgi_below_cutoff"].astype(bool) if "rgi_below_cutoff" in comp else pd.Series(False, comp.index)
    below_det = set(zip(comp.loc[below, "sample"], comp.loc[below, "gene"]))
    below_gene = set(comp.loc[below, "gene"])
    combos = [method_combo(c) for c in _combos(methods)]
    split_below = "rgi" in methods and "kmarvel" in methods
    out = []

    def count(unit, level, members, below_keys):
        groups = {}
        for key, group, combo in members:
            groups.setdefault(group, []).append((key, combo))
        for group in sorted(groups, key=lambda x: (x != "all", x)):
            rec = {"unit": unit, "level": level, "group": group}
            rec.update({c: 0 for c in combos})
            for _, combo in groups[group]:
                rec[combo] += 1
            if split_below:
                only = method_combo(["kmarvel"])
                rec[f"{only}, RGI below cutoff"] = sum(1 for k, c in groups[group] if c == only and k in below_keys)
            rec["total"] = len(groups[group])
            out.append(rec)

    tier = lambda g: f"tier {gene_meta.at[g, 'tier']}"  # noqa: E731
    cat = lambda g: f"T{gene_meta.at[g, 'tier']} {gene_meta.at[g, 'category']}"  # noqa: E731
    for level, keyf in (("all", lambda g: "all"), ("tier", tier), ("category", cat)):
        count("genes", level, [(g, keyf(g), method_combo(ms)) for g, ms in genes.items()], below_gene)
    det = list(zip(zip(comp["sample"], comp["gene"]), comp["detected_by"]))
    for level, keyf in (("all", lambda g: "all"), ("tier", tier)):
        count("detections (sample x gene)", level, [(k, keyf(k[1]), c) for k, c in det], below_det)
    return comp, pd.DataFrame(out), genes


def _combos(methods):
    """Every non-empty subset of the methods, largest first (the column order of the overlap table)."""
    from itertools import combinations
    subsets = []
    for k in range(len(methods), 0, -1):
        subsets += [list(c) for c in combinations(methods, k)]
    return subsets


def rpkg_tables(rpkm_tables, clean_pairs, genome_equivalents, order):
    """arg_<x>_rpkg from arg_<x>_rpkm (gene, family, drug class): RPKM x clean read pairs / 1e6 / MicrobeCensus
    genome equivalents = supporting read pairs per kb of gene per genome equivalent. 0, blank (a call without an
    RPKM) and the NA codes stay as they are; a sample without a MicrobeCensus estimate is NA_no_ags in every cell
    but its NA codes (as the CPGE tables do).
    rpkm_tables: {name: wide table}; clean_pairs, genome_equivalents: Series by sample."""
    out = {}
    for name, mat in rpkm_tables.items():
        new = name.replace("_rpkm", "_rpkg")
        if mat is None or mat.empty:
            out[new] = pd.DataFrame() if mat is None else mat.copy()  # an empty table keeps its header
            continue
        mat = mat.copy()
        for s in [c for c in order if c in mat.columns]:
            ge, pairs = genome_equivalents.get(s), clean_pairs.get(s)
            factor = pairs / 1e6 / ge if ge and pairs and not pd.isna(ge) and not pd.isna(pairs) else None
            col = mat[s].astype(object)
            num = pd.to_numeric(col, errors="coerce")
            coded = col.map(lambda v: isinstance(v, str))
            if factor is None:
                mat[s] = col.where(coded & (col != ""), NA_NO_AGS)
            else:
                mat[s] = col.where(num.isna(), num * factor)
        out[new] = mat
    return out
