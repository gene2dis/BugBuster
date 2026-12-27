#!/usr/bin/env python3
"""
RGI summary report (RGI_REPORT).

usage: rgi_report.py <minimum gene coverage, %>

Reads every sample's rgi bwt tables in the current directory
(<sample>_rgi_bwt.{allele,gene}_mapping_data.txt) and writes
  RGI_summary_report.csv   one row per sample: genes, mapped reads, drug classes
                           and gene families, for every gene rgi bwt lists and
                           (*_cov<N>) for the genes at or above the cutoff
  RGI_*.png                gene families, drug classes, resistance mechanisms and
                           genes per sample, of the genes at or above the cutoff
A gene counts at the cutoff when reads cover at least that % of its best-covered
reference sequence (rgi bwt itself lists every gene with a mapped read).
A table that cannot be read stops the script: skipping it dropped the sample
from the report with exit 0 (roadmap Phase 41a, RX9).
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

ALLELE_SUFFIX = '_rgi_bwt.allele_mapping_data.txt'
GENE_SUFFIX = '_rgi_bwt.gene_mapping_data.txt'


def aro_key(value):
    # ARO accessions as text; a table with NA rows reads them as floats (3000191.0)
    try:
        return str(int(float(value)))
    except (TypeError, ValueError):
        return ''


def read_rgi_table(path, columns):
    """The table without its all-NA rows. It must have the columns unless no row is left: the placeholder of a sample
    without a hit (rgi_bwt_lowcov_fallback.sh) has other headers."""
    try:
        df = pd.read_csv(path, sep='\t').dropna(how='all')
    except Exception as e:
        sys.exit(f"ERROR: {path} cannot be read as an rgi bwt table: {e}")
    if len(df) and not set(columns) <= set(df.columns):
        sys.exit(f"ERROR: {path} lacks {sorted(set(columns) - set(df.columns))} (not an rgi bwt table?)")
    return df


def categories(values):
    """Counts of the ';'-separated names in a column. CARD writes both 'a;b' and
    'a; b': without the trim one name was two categories."""
    names = values.dropna().astype(str).str.split(';').explode().str.strip()
    return names[names != ''].value_counts()


def barh(counts, figsize, ylabel, title, out, **style):
    plt.figure(figsize=figsize)
    counts.plot(kind='barh', **style)
    plt.xlabel('Number of Occurrences')
    plt.ylabel(ylabel)
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out, dpi=300)
    plt.close()


def n_unique(df, column):
    return df[column].nunique() if column in df.columns else 0


def mapped_reads(df):
    return int(df['All Mapped Reads'].sum()) if 'All Mapped Reads' in df.columns else 0


def plots(genes, samples, cut):
    sns.set_style("whitegrid")
    plt.rcParams['figure.figsize'] = (12, 8)

    def has(column):
        return column in genes.columns and genes[column].notna().any()

    if has('AMR Gene Family'):
        barh(genes['AMR Gene Family'].value_counts().head(15), (14, 8), 'AMR Gene Family',
             'Top 15 AMR Gene Families Detected' + cut, 'RGI_amr_gene_family_distribution.png')
    if has('Drug Class'):
        counts = categories(genes['Drug Class'])
        print("Drug classes: " + ", ".join(f"{name} ({n})" for name, n in counts.items()))
        barh(counts.head(15), (14, 8), 'Drug Class', 'Top 15 Drug Classes with Resistance' + cut,
             'RGI_drug_class_profile.png', color='coral')
    if has('Resistance Mechanism'):
        counts = categories(genes['Resistance Mechanism'])
        print("Resistance mechanisms: " + ", ".join(f"{name} ({n})" for name, n in counts.items()))
        barh(counts.head(10), (12, 8), 'Resistance Mechanism', 'Top 10 Resistance Mechanisms' + cut,
             'RGI_resistance_mechanisms.png', color='steelblue')

    # Per-sample AMR gene count (zero-hit samples shown as 0)
    plt.figure(figsize=(12, 6))
    sample_counts = genes.groupby('Sample').size().reindex(samples, fill_value=0)
    sample_counts.plot(kind='bar', color='mediumseagreen')
    plt.xlabel('Sample')
    plt.ylabel('Number of AMR Genes')
    plt.title('AMR Genes Detected per Sample' + cut)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig('RGI_sample_amr_counts.png', dpi=300)
    plt.close()


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    min_cov = float(sys.argv[1])
    cov_tag = f"cov{min_cov:g}"

    allele_files = sorted(Path('.').glob('*.allele_mapping_data.txt'))
    gene_files = sorted(Path('.').glob('*.gene_mapping_data.txt'))
    # RGI_KMER's k-mer JSON (rgi kmer_query --bwt writes no *mer_analysis.txt);
    # counted for the log only, the summary and plots use the gene tables
    kmer_files = sorted(Path('.').glob('*mer_analysis.json'))
    print(f"Found {len(allele_files)} allele files")
    print(f"Found {len(gene_files)} gene files")
    print(f"Found {len(kmer_files)} k-mer files")

    # Best coverage of each ARO per sample, from the allele tables
    detected = {}
    for path in allele_files:
        a = read_rgi_table(path, ['ARO Accession', 'Percent Coverage'])
        if len(a):
            cov = pd.to_numeric(a['Percent Coverage'], errors='coerce')
            best = cov.groupby(a['ARO Accession'].map(aro_key)).max()
            detected[path.name.replace(ALLELE_SUFFIX, '')] = set(best.index[best >= min_cov])

    # Gene tables. A sample where rgi bwt mapped too few reads gets a
    # placeholder table with one all-NA row (rgi_bwt_lowcov_fallback.sh); that
    # row is dropped, so the sample is reported with zero genes
    samples, tables = [], []
    for path in gene_files:
        df = read_rgi_table(path, ['ARO Term', 'ARO Accession'])
        if 'ARO Term' in df.columns:
            df = df[df['ARO Term'].notna()].copy()
        sample = path.name.replace(GENE_SUFFIX, '')
        df['Sample'] = sample
        samples.append(sample)
        tables.append(df)
    samples = sorted(samples)

    columns = ['Sample', 'Total_AMR_Genes', 'Total_Mapped_Reads', 'Unique_Drug_Classes', 'Unique_AMR_Families',
               f'AMR_Genes_{cov_tag}', f'Mapped_Reads_{cov_tag}', f'Unique_Drug_Classes_{cov_tag}',
               f'Unique_AMR_Families_{cov_tag}']
    if not tables:
        pd.DataFrame(columns=columns).to_csv('RGI_summary_report.csv', index=False)
        print("RGI report generation completed")
        return

    genes = pd.concat(tables, ignore_index=True)
    if 'ARO Accession' in genes.columns:
        keep = [aro_key(aro) in detected.get(s, set()) for s, aro in zip(genes['Sample'], genes['ARO Accession'])]
    else:
        keep = [False] * len(genes)
    filtered = genes[pd.Series(keep, index=genes.index, dtype=bool)]

    # One row per sample, zero-hit samples included
    rows = []
    for sample in samples:
        row = [sample]
        for df in (genes, filtered):
            df = df[df['Sample'] == sample]
            row += [len(df), mapped_reads(df), n_unique(df, 'Drug Class'), n_unique(df, 'AMR Gene Family')]
        rows.append(row)
    pd.DataFrame(rows, columns=columns).to_csv('RGI_summary_report.csv', index=False)

    plots(filtered, samples, f" (>= {min_cov:g}% gene coverage)")
    print("RGI report generation completed")


if __name__ == '__main__':
    main()
