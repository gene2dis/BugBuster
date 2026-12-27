#!/usr/bin/env python3
"""
ARG Contig Level Report Generator
Joins, per contig, the BlobTools table (length, GC, coverage), Metabuli's
classification (seven ranks from its lineage, the rank it called at and its
score) and the DeepARG predictions: one row per contig and ARG gene, keyed by
gene_id (the Pyrodigal gene <contig>_<n>, DeepARG's read_id); a contig without
an ARG gene keeps one row with gene_id and the ARG columns empty. With binning, the contig's refined bin
(<sample>_contig_bins.tsv) and that bin's GTDB-Tk classification
(<sample>_gtdbtk_{bac120,ar53}.tsv) come as two more columns, next to the NCBI ranks and never filling them. With geNomad
(--genomad_prediction), each contig gets its mobile class (plasmid or virus
call of geNomad's summaries, else chromosome), its aggregated plasmid and
virus scores, virus taxonomy and plasmid conjugation genes, and each ARG gene
the provirus regions it overlaps (gene coordinates from the Pyrodigal GFF).
With CheckV too (--checkv_prediction, on geNomad's virus FASTA), the virus
contigs and the ARG genes inside proviruses get CheckV's quality tier,
completeness, contamination and its own provirus call. With AMRFinderPlus
(--amrfinderplus_prediction, combined mode), its AMR rows are placed on the
Pyrodigal genes and add the amrfinderplus_* columns: a gene both tools call is
one row, a gene only AMRFinderPlus calls adds a row with the DeepARG columns
empty. With RGI on the contigs (--rgi_contig_prediction, rgi main in protein
mode), its Perfect and Strict hits join by the Pyrodigal gene id (the first
word of ORF_ID) and add the rgi_* columns the same way; a gene only RGI calls
gets the provirus and integron columns but no IS columns, because its contig
is not in the set ISEScan reads. With IntegronFinder (--integronfinder_prediction), each ARG gene with at
least half its length inside an integron (the span of the integron's elements)
gets the integron's id and type (complete, In0 or CALIN). With ISEScan
(--isescan_prediction, on the ARG-bearing contigs), each ARG gene on a contig
with an IS element gets the nearest element's family and type (complete or
partial) and its distance in bp (0 when they overlap).
Python migration of Contig_arg_unify.R
"""

import pandas as pd
import functools
import glob
import gzip
import io
import re
import sys
from pathlib import Path

# write no __pycache__ into the pipeline's bin/
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from id_columns import read_table  # noqa: E402

RANKS = ['superkingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species']
# Metabuli lineage prefixes (--lineage 1); 'd' is NCBI's 'domain' (the
# superkingdom before 2025) or GTDB's domain
LINEAGE_PREFIX = {'d': 'superkingdom', 'p': 'phylum', 'c': 'class', 'o': 'order',
                  'f': 'family', 'g': 'genus', 's': 'species'}


def read_metabuli(path, sample):
    """Metabuli classify --lineage 1 output -> one row per contig.

    Parsed by position: lines end with a tab (the taxID:match_count field is
    empty above species), which a header-driven reader would turn into an
    extra column.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            row = {'Sample': sample, 'contig_name': f[1]}
            if f[0] == '1':
                for node in f[7].split(';'):
                    prefix, _, name = node.partition('_')
                    if prefix in LINEAGE_PREFIX:
                        row[LINEAGE_PREFIX[prefix]] = name
                    # NCBI's Viruses (10239) is an 'acellular root' since 2025,
                    # with no 'd_' node: it is the viruses' superkingdom
                    if name == 'Viruses':
                        row.setdefault('superkingdom', 'Viruses')
                row['taxonomy_rank'] = f[6]
                row['taxonomy_score'] = float(f[4])
            else:
                row['taxonomy_rank'] = 'unclassified'
                row['taxonomy_score'] = 0.0
            rows.append(row)
    return pd.DataFrame(rows, columns=['Sample', 'contig_name'] + RANKS + ['taxonomy_rank', 'taxonomy_score'])


GENOMAD_COLS = ['mobile_class', 'plasmid_score', 'virus_score', 'provirus', 'virus_taxonomy',
                'plasmid_conjugation_genes']
# geNomad names its outputs after the contigs file, <sample>_filtered_contigs
GENOMAD_SUFFIX = '_filtered_contigs_'


CHECKV_COLS = ['checkv_quality', 'checkv_completeness', 'checkv_contamination', 'checkv_provirus']
CHECKV_SUFFIX = '_checkv_quality_summary.tsv'

# AMRFinderPlus (NFCORE_AMRFINDERPLUS_RUN, ext.prefix <sample>.amrfinderplus)
AMRFINDERPLUS_SUFFIX = '.amrfinderplus.tsv'
AMRFINDERPLUS_COLS = ['amrfinderplus_symbol', 'amrfinderplus_name', 'amrfinderplus_class', 'amrfinderplus_subclass',
                      'amrfinderplus_method', 'amrfinderplus_identity', 'amrfinderplus_coverage',
                      'amrfinderplus_accession', 'amrfinderplus_start', 'amrfinderplus_stop']
AMRFINDERPLUS_SOURCE = {'Element symbol': 'amrfinderplus_symbol', 'Element name': 'amrfinderplus_name',
                        'Class': 'amrfinderplus_class', 'Subclass': 'amrfinderplus_subclass',
                        'Method': 'amrfinderplus_method', '% Identity to reference': 'amrfinderplus_identity',
                        '% Coverage of reference': 'amrfinderplus_coverage',
                        'Closest reference accession': 'amrfinderplus_accession',
                        'Start': 'amrfinderplus_start', 'Stop': 'amrfinderplus_stop'}

# RGI on the contig proteins (RGI_MAIN, ext.prefix <sample>.rgi_main): rgi
# main's table in protein mode, where ORF_ID is the protein's FASTA header
# (the Pyrodigal gene id, then Pyrodigal's description) and Contig, Start and
# Stop are empty
RGI_SUFFIX = '.rgi_main.txt'
RGI_COLS = ['rgi_aro_name', 'rgi_aro_id', 'rgi_cut_off', 'rgi_identity', 'rgi_coverage', 'rgi_model_type',
            'rgi_snps', 'rgi_drug_class', 'rgi_resistance_mechanism', 'rgi_gene_family']
RGI_SOURCE = {'Best_Hit_ARO': 'rgi_aro_name', 'ARO': 'rgi_aro_id', 'Cut_Off': 'rgi_cut_off',
              'Best_Identities': 'rgi_identity', 'Percentage Length of Reference Sequence': 'rgi_coverage',
              'Model_type': 'rgi_model_type', 'SNPs_in_Best_Hit_ARO': 'rgi_snps', 'Drug Class': 'rgi_drug_class',
              'Resistance Mechanism': 'rgi_resistance_mechanism', 'AMR Gene Family': 'rgi_gene_family'}


def read_tsv(path):
    """A TSV as strings; a missing file (geNomad's aggregated classification is an optional output) or an empty
    one (a stub, or a table without rows) gives an empty frame."""
    try:
        return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def genomad_tables():
    """{sample: (contig-level frame, {contig: [(start, end, taxonomy)] of its proviruses})}."""
    out = {}
    for path in sorted(glob.glob(f'*{GENOMAD_SUFFIX}plasmid_summary.tsv')):
        sample = path[:-len(f'{GENOMAD_SUFFIX}plasmid_summary.tsv')]
        plasmids = read_tsv(path)
        viruses = read_tsv(f'{sample}{GENOMAD_SUFFIX}virus_summary.tsv')
        scores = read_tsv(f'{sample}{GENOMAD_SUFFIX}aggregated_classification.tsv')
        contig = pd.DataFrame(columns=['contig_name'])
        if not scores.empty:
            contig = scores[['seq_name', 'plasmid_score', 'virus_score']].rename(columns={'seq_name': 'contig_name'})
        proviruses = {}
        whole_viruses = pd.DataFrame(columns=['contig_name', 'virus_taxonomy'])
        if not viruses.empty:
            is_provirus = viruses['seq_name'].str.contains('|provirus_', regex=False)
            for name, taxonomy in viruses.loc[is_provirus, ['seq_name', 'taxonomy']].itertuples(index=False):
                host, region = name.split('|', 1)
                _, start, end = region.split('_')
                proviruses.setdefault(host, []).append((int(start), int(end), taxonomy))
            whole_viruses = viruses.loc[~is_provirus, ['seq_name', 'taxonomy']].rename(
                columns={'seq_name': 'contig_name', 'taxonomy': 'virus_taxonomy'})
        plasmid_names = set(plasmids['seq_name']) if not plasmids.empty else set()
        contig = contig.merge(whole_viruses, on='contig_name', how='outer')
        if not plasmids.empty:
            contig = contig.merge(plasmids[['seq_name', 'conjugation_genes']].rename(
                columns={'seq_name': 'contig_name', 'conjugation_genes': 'plasmid_conjugation_genes'}),
                on='contig_name', how='outer')
        out[sample] = (contig, proviruses, plasmid_names, set(whole_viruses['contig_name']))
    return out


def checkv_tables():
    """{sample: {sequence id: [CHECKV_COLS values]}} from CheckV's quality summaries (<sample>_checkv_quality_summary.tsv);
    a provirus region is <contig>|provirus_<start>_<end>, as geNomad names it."""
    out = {}
    for path in sorted(glob.glob(f'*{CHECKV_SUFFIX}')):
        df = read_tsv(path)
        rows = {}
        if not df.empty:
            missing = {'contig_id', 'checkv_quality', 'completeness', 'contamination', 'provirus'} - set(df.columns)
            if missing:
                sys.exit(f"ERROR: {path} is not a CheckV quality summary (no {', '.join(sorted(missing))})")
            for r in df.itertuples(index=False):
                rows[r.contig_id] = [r.checkv_quality, r.completeness, r.contamination, r.provirus]
        out[path[:-len(CHECKV_SUFFIX)]] = rows
    return out


# IntegronFinder (NFCORE_INTEGRONFINDER): <sample>_filtered_contigs.integrons
# (the stub's <prefix>.integrons has the same name: ext.prefix is <sample>_filtered_contigs)
INTEGRON_SUFFIX = '_filtered_contigs.integrons'
INTEGRON_COLS = ['integron_id', 'integron_type']


def integron_tables():
    """{sample: {contig: [(integron id, type, start, end)]}}: each integron's span is the min-max of its elements
    (integrase, attC sites, cassette proteins) in IntegronFinder's .integrons table. A file without rows (no
    integron, or a stub) gives an empty dict."""
    out = {}
    for path in sorted(glob.glob(f'*{INTEGRON_SUFFIX}')):
        sample = path[:-len(INTEGRON_SUFFIX)]
        with open(path) as fh:
            lines = [l for l in fh if not l.startswith('#') and l.strip()]
        spans = {}
        if lines:
            df = pd.read_csv(io.StringIO(''.join(lines)), sep='\t', dtype=str, keep_default_na=False)
            missing = {'ID_integron', 'ID_replicon', 'pos_beg', 'pos_end', 'type'} - set(df.columns)
            if missing:
                sys.exit(f"ERROR: {path} is not an IntegronFinder .integrons table (no {', '.join(sorted(missing))})")
            for r in df.itertuples(index=False):
                key = (r.ID_replicon, r.ID_integron)
                a, b = sorted((int(r.pos_beg), int(r.pos_end)))
                old = spans.get(key)
                spans[key] = (r.type, min(a, old[1]) if old else a, max(b, old[2]) if old else b)
        by_contig = {}
        for (contig, integron), (kind, a, b) in sorted(spans.items()):
            by_contig.setdefault(contig, []).append((integron, kind, a, b))
        out[sample] = by_contig
    return out


# ISEScan (NFCORE_ISESCAN, ext.prefix <sample>.isescan); a zero-byte table is
# ISEScan having found no element on the sample's ARG-bearing contigs
IS_SUFFIX = '.isescan.tsv'
IS_COLS = ['is_nearest_family', 'is_nearest_type', 'is_distance_bp']
IS_TYPES = {'c': 'complete', 'p': 'partial'}


def is_tables():
    """{sample: {contig: [(family, type, start, end)]}} from ISEScan's tables."""
    out = {}
    for path in sorted(glob.glob(f'*{IS_SUFFIX}')):
        df = read_tsv(path)
        by_contig = {}
        if not df.empty:
            missing = {'seqID', 'family', 'isBegin', 'isEnd', 'type'} - set(df.columns)
            if missing:
                sys.exit(f"ERROR: {path} is not an ISEScan table (no {', '.join(sorted(missing))})")
            for r in df.itertuples(index=False):
                a, b = sorted((int(r.isBegin), int(r.isEnd)))
                by_contig.setdefault(r.seqID, []).append((r.family, IS_TYPES.get(r.type, r.type), a, b))
        out[path[:-len(IS_SUFFIX)]] = by_contig
    return out


def gap(gs, ge, a, b):
    """bp between a gene (gs-ge) and an element (a-b) on the same contig; 0 when they overlap."""
    if min(ge, b) >= max(gs, a):
        return 0
    return a - ge if a > ge else gs - b


def gene_spans(all_data, rows, coords, amrfinderplus_cols):
    """{row: (start, end)} of the ARG gene of each row: its Pyrodigal gene's coordinates, else (an AMRFinderPlus
    call on no predicted gene) the call's own."""
    out = {}
    for i in rows:
        gene = coords.get(all_data.at[i, 'gene_id'])
        if gene is None and amrfinderplus_cols and pd.notna(all_data.at[i, 'amrfinderplus_start']):
            gene = tuple(sorted((int(all_data.at[i, 'amrfinderplus_start']),
                                 int(all_data.at[i, 'amrfinderplus_stop']))))
        if gene is not None:
            out[i] = gene
    return out


@functools.lru_cache(maxsize=None)
def _gff_coordinates(sample):
    """{gene id: (start, end)} from the sample's Pyrodigal GFF, or None without one; parsed once per sample,
    however many of the geNomad, AMRFinderPlus, IntegronFinder and ISEScan groups need it (read-only)."""
    coords = {}
    try:
        with gzip.open(f'{sample}.gff.gz', 'rt') as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if line.startswith('#') or len(f) < 9 or f[2] != 'CDS':
                    continue
                gene = re.search(r'ID=([^;]+)', f[8])
                if gene:
                    # <contig>_<n> from column 1 and the gene number, as in
                    # gff2saf.sh and aggregate_functions.py: Pyrodigal's ID is
                    # already that, Prodigal's is <seqnum>_<n>
                    coords[f"{f[0]}_{gene.group(1).rsplit('_', 1)[-1]}"] = (int(f[3]), int(f[4]))
    except FileNotFoundError:
        return None
    return coords


def gene_coordinates(sample, why='geNomad tables'):
    """{gene id: (start, end)} from the sample's Pyrodigal GFF (<sample>.gff.gz)."""
    coords = _gff_coordinates(sample)
    if coords is None:
        sys.exit(f"ERROR: {why} for {sample} but no Pyrodigal GFF ({sample}.gff.gz) for the ARG gene coordinates")
    return coords


def method_rank(method):
    """AMRFinderPlus methods, best first: exact and allele matches, then BLAST, partial, HMM."""
    for rank, prefixes in enumerate((('ALLELE', 'EXACT'), ('BLAST',), ('PARTIAL', 'INTERNAL_STOP'), ('HMM',))):
        if method.startswith(prefixes):
            return rank
    return 4


def to_float(value):
    try:
        return float(value)
    except ValueError:
        return 0.0


def amrfinderplus_tables(select=None, extra=None):
    """{sample: frame of its AMRFinderPlus AMR rows, one per gene: Sample, contig_name, gene_id and
    AMRFINDERPLUS_COLS}. select(frame) -> row mask takes other rows than the AMR ones, and extra
    ({source column: output column}) adds columns (bin/metal_biocide_genes.py: the STRESS rows and their Subtype). A row is placed on the Pyrodigal gene by its Protein id; a row called from the contig
    sequence (Protein id NA: an allele or exact match found by the nucleotide search) on the gene of the same
    contig that overlaps at least half the shorter of the two; with no such gene its gene_id stays empty. Several
    rows on one gene keep the best: exact or allele matches first, then the higher coverage and identity."""
    out = {}
    for path in sorted(glob.glob(f'*{AMRFINDERPLUS_SUFFIX}')):
        sample = path[:-len(AMRFINDERPLUS_SUFFIX)]
        df = read_tsv(path)
        source = dict(AMRFINDERPLUS_SOURCE, **(extra or {}))
        frame = pd.DataFrame(columns=['Sample', 'contig_name', 'gene_id'] + list(source.values()))
        if not df.empty:
            missing = ({'Protein id', 'Contig id', 'Type'} | set(source)) - set(df.columns)
            if missing:
                sys.exit(f"ERROR: {path} is not an AMRFinderPlus table (no {', '.join(sorted(missing))})")
            df = df[df['Type'] == 'AMR'] if select is None else df[select(df)]
        if not df.empty:
            coords = gene_coordinates(sample, 'AMRFinderPlus table')
            by_contig = {}
            for gene, (a, b) in coords.items():
                by_contig.setdefault(gene.rsplit('_', 1)[0], []).append((gene, a, b))
            rows = []
            for r in df.to_dict('records'):
                protein, contig = r['Protein id'], r['Contig id']
                if protein not in ('', 'NA'):
                    gene = protein
                    if contig in ('', 'NA'):
                        contig = protein.rsplit('_', 1)[0]
                else:
                    gene = ''
                    start, stop = sorted((int(r['Start']), int(r['Stop'])))
                    best = 0
                    for g, a, b in by_contig.get(contig, []):
                        overlap = min(b, stop) - max(a, start) + 1
                        if overlap >= 0.5 * min(b - a + 1, stop - start + 1) and overlap > best:
                            gene, best = g, overlap
                row = {'Sample': sample, 'contig_name': contig, 'gene_id': gene}
                row.update({col: r[src] for src, col in source.items()})
                rows.append(row)
            frame = pd.DataFrame(rows, columns=frame.columns)
            frame['_rank'] = frame['amrfinderplus_method'].map(method_rank)
            frame['_cov'] = frame['amrfinderplus_coverage'].map(to_float)
            frame['_id'] = frame['amrfinderplus_identity'].map(to_float)
            frame = frame.sort_values(['_rank', '_cov', '_id'], ascending=[True, False, False], kind='stable')
            placed = frame[frame['gene_id'] != ''].drop_duplicates(['Sample', 'gene_id'])
            frame = pd.concat([placed, frame[frame['gene_id'] == '']]).drop(columns=['_rank', '_cov', '_id'])
        out[sample] = frame
    return out


def rgi_tables():
    """{sample: frame of its rgi main hits, one per Pyrodigal gene: Sample, contig_name, gene_id and RGI_COLS}.
    The gene id is the first word of ORF_ID and the contig the gene id without its gene number; rgi_aro_id is
    written as ARO:<accession>; rgi_snps holds the resistance mutations RGI found (variant models), blank for
    its 'n/a'. Two hits on one gene keep the one with the higher bit score."""
    out = {}
    for path in sorted(glob.glob(f'*{RGI_SUFFIX}')):
        sample = path[:-len(RGI_SUFFIX)]
        df = read_tsv(path)
        frame = pd.DataFrame(columns=['Sample', 'contig_name', 'gene_id'] + RGI_COLS)
        if not df.empty:
            missing = ({'ORF_ID', 'Best_Hit_Bitscore'} | set(RGI_SOURCE)) - set(df.columns)
            if missing:
                sys.exit(f"ERROR: {path} is not an rgi main table (no {', '.join(sorted(missing))})")
            genes = df['ORF_ID'].str.split().str[0].fillna('')
            if (genes == '').any() or not genes.str.contains('_').all():
                sys.exit(f"ERROR: {path} has ORF_ID values that are not Pyrodigal gene ids (<contig>_<n>): "
                         "the contig report reads rgi main's protein-mode table")
            frame = df.rename(columns=RGI_SOURCE)[RGI_COLS].copy()
            frame.insert(0, 'gene_id', genes)
            frame.insert(0, 'contig_name', genes.str.rsplit('_', n=1).str[0])
            frame.insert(0, 'Sample', sample)
            frame['rgi_aro_id'] = frame['rgi_aro_id'].map(lambda a: a if not a or a.startswith('ARO:') else f'ARO:{a}')
            frame['rgi_snps'] = frame['rgi_snps'].map(lambda v: '' if v.strip().lower() == 'n/a' else v.strip())
            frame['_score'] = df['Best_Hit_Bitscore'].map(to_float)
            frame = (frame.sort_values('_score', ascending=False, kind='stable')
                     .drop_duplicates(['Sample', 'gene_id']).sort_index().drop(columns='_score'))
        out[sample] = frame
    return out


def main():
    """Main function to generate contig-level ARG and taxonomy report."""

    # Read blob table files
    blob_files = sorted(glob.glob('*Blob_table*'))
    if not blob_files:
        print("ERROR: No blob table files found (*Blob_table*)", file=sys.stderr)
        sys.exit(1)

    blob_dfs = []
    for file in blob_files:
        sample_name = file.split('_Blob_table')[0]
        # Skip first 10 lines (blobtools header)
        # contig names as text, like the other tables merged on them
        df = read_table(file, ['# name'], sep='\t', skiprows=10)
        df['Sample'] = sample_name
        blob_dfs.append(df)

    all_blob_reports = pd.concat(blob_dfs, ignore_index=True)

    # Contig length, GC and coverage from BlobTools; the ranks come from
    # Metabuli (BlobTools has no class rank)
    all_blob_reports = all_blob_reports[[
        'Sample', '# name', 'length', 'GC', 'bam0'
    ]].rename(columns={
        '# name': 'contig_name',
        'length': 'contig_length',
        'bam0': 'coverage'
    })

    metabuli_files = sorted(glob.glob('*_classifications.tsv'))
    if not metabuli_files:
        print("ERROR: No Metabuli files found (*_classifications.tsv)", file=sys.stderr)
        sys.exit(1)
    all_tax = pd.concat(
        [read_metabuli(f, f[:-len('_classifications.tsv')]) for f in metabuli_files],
        ignore_index=True)
    all_blob_reports = all_blob_reports.merge(all_tax, on=['Sample', 'contig_name'], how='left')

    # Bin membership (BIN_CONTIG_LABELS) and the bin's GTDB-Tk classification
    # from the sample's <sample>_gtdbtk_{bac120,ar53}.tsv (binning on)
    bin_files = sorted(glob.glob('*_contig_bins.tsv'))
    bin_cols = []
    if bin_files:
        gtdb = {}
        for f in sorted(glob.glob('*_gtdbtk_bac120.tsv')) + sorted(glob.glob('*_gtdbtk_ar53.tsv')):
            t = read_tsv(f)
            if not t.empty:
                gtdb.setdefault(f.rsplit('_gtdbtk_', 1)[0], {}).update(zip(t['user_genome'], t['classification']))
        parts = []
        for f in bin_files:
            sample = f[:-len('_contig_bins.tsv')]
            t = pd.read_csv(f, sep='\t', dtype=str, keep_default_na=False)
            t['bin_gtdb_classification'] = t['bin'].map(gtdb.get(sample, {})).fillna('')
            parts.append(t.assign(Sample=sample))
        bins = pd.concat(parts, ignore_index=True).rename(columns={'contig': 'contig_name'})
        all_blob_reports = all_blob_reports.merge(
            bins[['Sample', 'contig_name', 'bin', 'bin_gtdb_classification']],
            on=['Sample', 'contig_name'], how='left')
        bin_cols = ['bin', 'bin_gtdb_classification']

    # geNomad: contig-level calls and scores (--genomad_prediction)
    genomad = genomad_tables()
    genomad_cols = []
    if genomad:
        per_sample = []
        for sample, (contig, _proviruses, plasmid_names, virus_names) in genomad.items():
            part = all_blob_reports.loc[all_blob_reports['Sample'] == sample, ['Sample', 'contig_name']].merge(
                contig, on='contig_name', how='left')
            part['mobile_class'] = 'chromosome'
            part.loc[part['contig_name'].isin(plasmid_names), 'mobile_class'] = 'plasmid'
            part.loc[part['contig_name'].isin(virus_names), 'mobile_class'] = 'virus'
            per_sample.append(part)
        all_blob_reports = all_blob_reports.merge(
            pd.concat(per_sample, ignore_index=True).reindex(
                columns=['Sample', 'contig_name', 'mobile_class', 'plasmid_score', 'virus_score',
                         'virus_taxonomy', 'plasmid_conjugation_genes']),
            on=['Sample', 'contig_name'], how='left')
        genomad_cols = GENOMAD_COLS

    # Read DeepARG files
    deeparg_files = sorted(glob.glob('*_contigs_deep_arg.out.mapping.ARG'))
    if not deeparg_files:
        print("ERROR: No DeepARG files found (*_contigs_deep_arg.out.mapping.ARG)", file=sys.stderr)
        sys.exit(1)

    arg_dfs = []
    for file in deeparg_files:
        sample_name = file.split('_contigs_deep_arg')[0]
        # names as text: an ARG or class pandas reads as a number or a missing
        # value (NA) would change or go blank
        df = read_table(file, ['#ARG', 'read_id', 'predicted_ARG-class', 'best-hit'], sep='\t')
        df['Sample'] = sample_name
        arg_dfs.append(df)

    all_arg_reports = pd.concat(arg_dfs, ignore_index=True)

    # read_id is the Pyrodigal gene id, <contig>_<gene number>
    all_arg_reports['contig_name'] = all_arg_reports['read_id'].str.rsplit('_', n=1).str[0]

    # Select and rename columns; the gene id is DeepARG's read_id, the
    # Pyrodigal gene <contig>_<n> (empty for a contig without an ARG gene)
    all_arg_reports = all_arg_reports[[
        'Sample', 'contig_name', 'read_id', '#ARG', 'predicted_ARG-class',
        'best-hit', 'probability', 'identity', 'alignment-evalue', 'counts'
    ]].rename(columns={
        'read_id': 'gene_id',
        '#ARG': 'ARG_gene',
        'predicted_ARG-class': 'predicted_ARG_class',
        'best-hit': 'best_hit',
        'alignment-evalue': 'alignment_evalue'
    })

    # AMRFinderPlus: its genes join DeepARG's by gene id (a gene both call is
    # one row); its rows without a gene keep their own row on the contig
    amrfinderplus = amrfinderplus_tables()
    amrfinderplus_cols = []
    if amrfinderplus:
        amr = pd.concat(list(amrfinderplus.values()), ignore_index=True)
        all_arg_reports = all_arg_reports.merge(amr, on=['Sample', 'contig_name', 'gene_id'], how='outer')
        amrfinderplus_cols = AMRFINDERPLUS_COLS

    # RGI on the contig proteins: its genes join the others' by gene id
    rgi = rgi_tables()
    rgi_cols = []
    if rgi:
        all_arg_reports = all_arg_reports.merge(pd.concat(list(rgi.values()), ignore_index=True),
                                                on=['Sample', 'contig_name', 'gene_id'], how='outer')
        rgi_cols = RGI_COLS

    # Left join blob reports with ARG reports
    all_data = all_blob_reports.merge(
        all_arg_reports,
        on=['Sample', 'contig_name'],
        how='left'
    )

    # geNomad proviruses overlapping each ARG gene: their coordinates, and
    # their taxonomy when the contig itself is not a virus call
    checkv = checkv_tables()
    if checkv and not genomad:
        sys.exit("ERROR: CheckV quality summaries but no geNomad tables (CheckV runs on geNomad's virus calls)")
    regions = {}  # row -> the provirus regions (start, end) its ARG gene overlaps
    if genomad:
        all_data['provirus'] = ''
        for sample, (_contig, proviruses, _plasmids, _viruses) in genomad.items():
            coords = gene_coordinates(sample)
            has_gene = all_data['gene_id'].notna() & (all_data['gene_id'] != '')
            if amrfinderplus_cols:
                has_gene |= all_data['amrfinderplus_start'].notna()
            rows = all_data.index[(all_data['Sample'] == sample) & has_gene
                                  & all_data['contig_name'].isin(list(proviruses))]
            missing = []
            for i in rows:
                gene = coords.get(all_data.at[i, 'gene_id'])
                if gene is None and amrfinderplus_cols and pd.notna(all_data.at[i, 'amrfinderplus_start']):
                    # an AMRFinderPlus row on no Pyrodigal gene: its own coordinates
                    gene = tuple(sorted((int(all_data.at[i, 'amrfinderplus_start']),
                                         int(all_data.at[i, 'amrfinderplus_stop']))))
                if gene is None:
                    # an ARG gene on a provirus contig without a GFF row: its
                    # provirus overlap is unknown and left empty. The GFF key
                    # is the same <contig>_<n> as DeepARG's gene id, so this
                    # is not expected (review R6-07)
                    missing.append(str(all_data.at[i, 'gene_id']))
                    continue
                hits = [(a, b, tax) for a, b, tax in proviruses[all_data.at[i, 'contig_name']]
                        if gene[0] <= b and gene[1] >= a]
                if hits:
                    regions[i] = [(a, b) for a, b, _ in hits]
                    all_data.at[i, 'provirus'] = ';'.join(f'{a}-{b}' for a, b, _ in hits)
                    current = all_data.at[i, 'virus_taxonomy']
                    if pd.isna(current) or current == '':
                        all_data.at[i, 'virus_taxonomy'] = ' | '.join(tax for _, _, tax in hits)
            if missing:
                print(f"WARNING: {sample}: {len(set(missing))} ARG gene(s) on provirus contigs have no row in "
                      f"{sample}.gff.gz, so their provirus overlap is left empty: {', '.join(sorted(set(missing)))}",
                      file=sys.stderr)

    # CheckV: a virus contig's own row, or the rows of the provirus regions an
    # ARG gene overlaps (';'-joined in the order of the provirus column)
    checkv_cols = []
    if checkv:
        for c in CHECKV_COLS:
            all_data[c] = ''
        for sample, rows in checkv.items():
            in_sample = all_data['Sample'] == sample
            for i in all_data.index[in_sample & (all_data['mobile_class'] == 'virus')]:
                values = rows.get(all_data.at[i, 'contig_name'])
                if values is not None:
                    all_data.loc[i, CHECKV_COLS] = values
            for i in all_data.index[in_sample & all_data.index.isin(list(regions))]:
                contig = all_data.at[i, 'contig_name']
                found = [rows.get(f'{contig}|provirus_{a}_{b}') for a, b in regions[i]]
                if any(v is not None for v in found):
                    found = [v if v is not None else [''] * len(CHECKV_COLS) for v in found]
                    all_data.loc[i, CHECKV_COLS] = [';'.join(v[k] for v in found) for k in range(len(CHECKV_COLS))]
        checkv_cols = CHECKV_COLS

    # IntegronFinder: the integrons each ARG gene lies in (at least half the
    # gene inside the integron's span)
    integrons = integron_tables()
    integron_cols = []
    if integrons:
        for c in INTEGRON_COLS:
            all_data[c] = ''
        is_arg = all_data['ARG_gene'].notna()
        if amrfinderplus_cols:
            is_arg |= all_data['amrfinderplus_symbol'].notna()
        if rgi_cols:
            is_arg |= all_data['rgi_aro_name'].notna()
        for sample, by_contig in integrons.items():
            rows = all_data.index[(all_data['Sample'] == sample) & is_arg & all_data['contig_name'].isin(list(by_contig))]
            if not len(rows):
                continue
            spans = gene_spans(all_data, rows, gene_coordinates(sample, 'IntegronFinder tables'), amrfinderplus_cols)
            for i, (gs, ge) in spans.items():
                hits = [(iid, kind) for iid, kind, a, b in by_contig[all_data.at[i, 'contig_name']]
                        if min(ge, b) - max(gs, a) + 1 >= 0.5 * (ge - gs + 1)]
                if hits:
                    all_data.at[i, 'integron_id'] = ';'.join(h[0] for h in hits)
                    all_data.at[i, 'integron_type'] = ';'.join(h[1] for h in hits)
        integron_cols = INTEGRON_COLS

    # ISEScan: the nearest IS element on the same contig of each ARG gene (0
    # when they overlap; the first in contig order on a tie). DeepARG and
    # AMRFinderPlus genes only: ISEScan runs on the contigs those two select,
    # so a gene only RGI calls has no IS columns (its contig may not have been
    # scanned)
    is_elements = is_tables()
    is_cols = []
    if is_elements:
        for c in IS_COLS:
            all_data[c] = ''
        is_arg = all_data['ARG_gene'].notna()
        if amrfinderplus_cols:
            is_arg |= all_data['amrfinderplus_symbol'].notna()
        for sample, by_contig in is_elements.items():
            rows = all_data.index[(all_data['Sample'] == sample) & is_arg & all_data['contig_name'].isin(list(by_contig))]
            if not len(rows):
                continue
            spans = gene_spans(all_data, rows, gene_coordinates(sample, 'ISEScan tables'), amrfinderplus_cols)
            for i, (gs, ge) in spans.items():
                elements = sorted(by_contig[all_data.at[i, 'contig_name']], key=lambda e: e[2])
                dists = [gap(gs, ge, a, b) for _f, _k, a, b in elements]
                best = min(range(len(elements)), key=lambda n: (dists[n], n))
                all_data.at[i, 'is_nearest_family'] = elements[best][0]
                all_data.at[i, 'is_nearest_type'] = elements[best][1]
                all_data.at[i, 'is_distance_bp'] = str(dists[best])
        is_cols = IS_COLS

    # Reorder columns
    all_data = all_data[[
        'Sample', 'contig_name', 'gene_id', 'contig_length', 'GC', 'coverage'
    ] + RANKS + [
        'taxonomy_rank', 'taxonomy_score'
    ] + bin_cols + genomad_cols + checkv_cols + [
        'ARG_gene', 'predicted_ARG_class', 'best_hit', 'probability',
        'identity', 'alignment_evalue', 'counts'
    ] + amrfinderplus_cols + rgi_cols + integron_cols + is_cols]

    # Write output (tab-separated, as the file name says)
    all_data.to_csv('Contig_tax_and_arg_prediction.tsv', sep='\t', index=False)

    print(f"Successfully generated Contig_tax_and_arg_prediction.tsv with {len(all_data)} contigs")
    print(f"  - Contigs with ARG predictions: {all_data['ARG_gene'].notna().sum()}")
    if amrfinderplus_cols:
        print(f"  - Rows with an AMRFinderPlus AMR call: {all_data['amrfinderplus_symbol'].notna().sum()}")
    if rgi_cols:
        print(f"  - Rows with an RGI hit: {all_data['rgi_aro_name'].notna().sum()}")


if __name__ == '__main__':
    main()
