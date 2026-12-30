#!/usr/bin/env python3
"""
Unified Taxonomy Report Generator for BugBuster Pipeline

Generates classification reports and plots for the Kraken2, Sourmash, Sylph and mOTUs taxonomic profilers.
Replaces Tax_unify_report.R and SM_unify_report.R with improved performance and maintainability.

Author: BugBuster Development Team
License: MIT
"""

import argparse
import re
import sys
from pathlib import Path
from typing import List, Tuple
import pandas as pd

# natural_key is shared with bin/results_summary.py (bin/summary_common.py); the figure style with every
# BugBuster figure (bin/figure_style.py)
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.dont_write_bytecode = True
from summary_common import natural_key  # noqa: E402
import figure_style as fs  # noqa: E402
from id_columns import read_table  # noqa: E402
from motus_tables import is_unassigned, read_motus_table  # noqa: E402

fs.setup()
import matplotlib.pyplot as plt  # noqa: E402

# Per profiler: plot title label, database column in Reads_report.csv, plot file
PROFILERS = {
    'kraken2': ('Kraken2', 'Kraken DB', 'Kraken_plot.png'),
    'sourmash': ('Sourmash', 'Sourmash DB', 'sourmash_tax_classified_reads.png'),
    'sylph': ('Sylph', 'Sylph DB', 'sylph_tax_classified_reads.png'),
    # mOTUs' Classified is a share of marker-gene inserts, not of reads: its
    # plot says so in its name, axis and legend
    'motus': ('mOTUs', 'mOTUs DB', 'motus_assigned_marker_inserts.png'),
}


class TaxonomyReportGenerator:
    """Generate unified taxonomy classification reports and visualizations."""
    
    def __init__(self, profiler: str, db_name: str, output_dir: Path):
        """
        Initialize the report generator.
        
        Args:
            profiler: Taxonomic profiler used ('kraken2', 'sourmash', 'sylph' or 'motus')
            db_name: Database name for labeling
            output_dir: Output directory for reports and plots
        """
        self.profiler = profiler.lower()
        self.db_name = db_name
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        if self.profiler not in PROFILERS:
            raise ValueError(f"Profiler must be one of {', '.join(PROFILERS)}, got '{profiler}'")
    
    def parse_kraken2_reports(self, report_files: List[Path]) -> pd.DataFrame:
        """
        Parse standard kraken2 report files (nf-core KRAKEN2 output).

        Each report is a headerless 6-column TSV: percent of reads, clade
        reads, taxon reads, rank code, taxid, name. The sample id comes from
        the filename (``<id>.kraken2.report.txt``); the unclassified fraction
        is the percent of the ``U`` row (0 when every read was classified).

        Args:
            report_files: List of raw kraken2 report files

        Returns:
            DataFrame with columns Id, Kraken DB, Unclassified, Classified
        """
        rows = []

        for report_file in report_files:
            try:
                df = pd.read_csv(
                    report_file,
                    sep='\t',
                    header=None,
                    names=['percent', 'clade_reads', 'taxon_reads', 'rank', 'taxid', 'name'],
                )
            except Exception as e:
                raise ValueError(f"Failed to parse kraken2 report {report_file}: {e}")

            if df.empty or df[['rank', 'taxid', 'name']].isna().any().any():
                raise ValueError(
                    f"{report_file} does not look like a kraken2 report "
                    "(expected 6 tab-separated columns: percent, clade reads, "
                    "taxon reads, rank code, taxid, name)"
                )

            percent = pd.to_numeric(df['percent'], errors='coerce')
            if percent.isna().any():
                raise ValueError(f"Non-numeric percent column in kraken2 report {report_file}")

            unclassified_rows = percent[df['rank'] == 'U']
            unclassified = float(unclassified_rows.iloc[0]) if len(unclassified_rows) else 0.0

            sample_id = re.sub(r'(\.kraken2)?(\.report)?\.txt$', '', report_file.name)

            rows.append({
                'Id': sample_id,
                'Kraken DB': self.db_name,
                'Unclassified': unclassified,
                'Classified': 100.0 - unclassified,
            })

        if not rows:
            raise ValueError("No valid Kraken2 reports found")

        return pd.DataFrame(rows, columns=['Id', 'Kraken DB', 'Unclassified', 'Classified'])
    
    def parse_per_sample_reports(self, report_files: List[Path]) -> pd.DataFrame:
        """
        Parse the per-sample report TSV files written by the SOURMASH and
        SYLPH_PROFILE modules.
        
        Expected format: Id, <Tool> DB, Unclassified, Classified (fractions);
        any further column (SYLPH_PROFILE's 'Read pairs', used by
        taxonomy_phyloseq.py) is dropped so it does not reach Reads_report.csv.
        A report missing one of the four columns raises: skipping it would
        leave that sample's classification blank in Reads_report.csv
        
        Args:
            report_files: List of per-sample report TSV files
            
        Returns:
            DataFrame with combined reports
        """
        label, db_col, _plot_name = PROFILERS[self.profiler]
        columns = ['Id', db_col, 'Unclassified', 'Classified']
        all_reports = []
        
        for report_file in report_files:
            try:
                # Id and the database label as text (NA, None or a digit-only
                # label would otherwise become a missing value or a number)
                df = read_table(report_file, ['Id', db_col], sep='\t')
                df = df.astype({c: float for c in ('Unclassified', 'Classified') if c in df.columns})
            except Exception as e:
                # raise, as for a missing column below: skipping it left that
                # sample's classification blank in Reads_report.csv with exit 0
                # (roadmap Phase 21, RV12; review R6-11)
                raise ValueError(f"{report_file} cannot be parsed as a {label} report: {e}") from e
            missing = [c for c in columns if c not in df.columns]
            if missing:
                raise ValueError(f"{report_file} is missing report columns {missing} (expected {columns})")
            all_reports.append(df[columns])
        
        if not all_reports:
            raise ValueError(f"No valid {label} reports found")
        
        combined = pd.concat(all_reports, ignore_index=True)
        return combined
    
    def parse_motus_profiles(self, report_files: List[Path]) -> pd.DataFrame:
        """
        Parse the MOTUS_PROFILE tables of every sample:
        <id>_motus_<db>.motus.relab (relative abundances, the unassigned row
        included) and <id>_motus_<db>.motus.mgc (one row per marker gene
        cluster). <db> = --db-name, stripped as an exact suffix.

        Unclassified is the unassigned row's share and Classified 1 minus it:
        shares of the marker-gene inserts, not of the reads (a sample with no
        mOTU has Classified 0). Marker inserts is the sum of INSERT_RAW over
        the marker gene clusters: the number of inserts the profile rests on.

        Returns:
            DataFrame with columns Id, mOTUs DB, Unclassified, Classified,
            Marker inserts
        """
        relab_suffix = f"_motus_{self.db_name}.motus.relab"
        mgc_suffix = f"_motus_{self.db_name}.motus.mgc"
        relabs = sorted(f for f in report_files if f.name.endswith('.motus.relab'))
        mgcs = {}
        for f in report_files:
            if f.name.endswith('.motus.mgc'):
                if not f.name.endswith(mgc_suffix) or f.name == mgc_suffix:
                    raise ValueError(f"{f} is not named <sample>{mgc_suffix}")
                mgcs[f.name[:-len(mgc_suffix)]] = f
        if not relabs:
            raise ValueError("No .motus.relab files among the mOTUs inputs")
        rows = []
        for relab in relabs:
            if not relab.name.endswith(relab_suffix) or relab.name == relab_suffix:
                raise ValueError(f"{relab} is not named <sample>{relab_suffix}")
            sample = relab.name[:-len(relab_suffix)]
            df = read_motus_table(relab)
            total = df['value'].sum()
            unassigned = df.loc[is_unassigned(df['motu']), 'value'].sum()
            unclassified = unassigned / total if total > 0 else 1.0
            if sample not in mgcs:
                raise ValueError(f"No marker gene cluster table (<sample>{mgc_suffix}) for sample {sample}")
            mgc = pd.read_csv(mgcs[sample], sep='\t', comment='#')
            if 'INSERT_RAW' not in mgc.columns:
                raise ValueError(f"{mgcs[sample]} has no INSERT_RAW column")
            rows.append({
                'Id': sample,
                'mOTUs DB': self.db_name,
                'Unclassified': round(float(unclassified), 6),
                'Classified': round(1.0 - float(unclassified), 6),
                'Marker inserts': int(round(float(mgc['INSERT_RAW'].sum()))),
            })
        return pd.DataFrame(rows, columns=['Id', 'mOTUs DB', 'Unclassified', 'Classified', 'Marker inserts'])

    def merge_with_reads_report(
        self,
        taxonomy_data: pd.DataFrame,
        reads_report_path: Path
    ) -> pd.DataFrame:
        """
        Merge taxonomy data with existing reads report.
        
        Args:
            taxonomy_data: DataFrame with taxonomy classification data
            reads_report_path: Path to existing Reads_report.csv
            
        Returns:
            Merged DataFrame
        """
        try:
            # Id (and any earlier '... DB' label) as text: READS_REPORT wrote
            # them as text, and pandas would read 001 back as 1
            header = pd.read_csv(reads_report_path, nrows=0).columns
            reads_report = read_table(reads_report_path, ['Id'] + [c for c in header if c.endswith(' DB')])
        except Exception as e:
            raise ValueError(
                f"Required reads report {reads_report_path} is missing or "
                f"unreadable: {e}"
            )
        # A sample dropped by --min_read_sample has blank clean reads, which
        # makes pandas read the column as floats: counts stay whole numbers
        for col in reads_report.columns:
            values = reads_report[col]
            if pd.api.types.is_float_dtype(values) and values.isna().any() and (values.dropna() % 1 == 0).all():
                reads_report[col] = values.astype('Int64')
        
        # Merge on 'Id' column
        # Use suffixes to handle any overlapping columns
        merged = pd.merge(
            reads_report,
            taxonomy_data,
            on='Id',
            how='left',
            suffixes=('', '_taxonomy')
        )
        
        # Drop duplicate columns that came from taxonomy_data (keep the ones from reads_report)
        cols_to_drop = [col for col in merged.columns if col.endswith('_taxonomy')]
        if cols_to_drop:
            merged = merged.drop(columns=cols_to_drop)
        
        return merged
    
    def create_classification_plot(
        self,
        taxonomy_data: pd.DataFrame,
        output_path: Path
    ) -> None:
        """
        Create stacked bar plot showing classified/unclassified reads.
        
        Args:
            taxonomy_data: DataFrame with classification data
            output_path: Path for output PNG file
        """
        # Prepare data for plotting
        plot_title_prefix, db_col, _plot_name = PROFILERS[self.profiler]
        
        # Convert to long format for plotting
        plot_data = taxonomy_data.copy()
        
        # Ensure we have the required columns
        if 'Unclassified' not in plot_data.columns or 'Classified' not in plot_data.columns:
            print(f"Warning: Missing classification columns, skipping plot", file=sys.stderr)
            return
        
        # kraken2's Classified/Unclassified are percentages (0-100), sylph's and
        # sourmash's fractions: decide by the profiler, not by the values (a
        # kraken2 run where every sample is <= 1% classified would otherwise
        # be drawn as up to 100%)
        if self.profiler == 'kraken2':
            plot_data['Classified'] = plot_data['Classified'] / 100.0
            plot_data['Unclassified'] = plot_data['Unclassified'] / 100.0
        
        # Samples top to bottom in natural order (V2 before V10); height and label size follow the sample count
        samples = sorted(plot_data['Id'].unique(), key=natural_key)
        n_samples = len(samples)
        lay = fs.sample_layout(n_samples)
        rows = plot_data.drop_duplicates('Id').set_index('Id').reindex(samples)
        classified = rows['Classified'].fillna(0).values * 100
        unclassified = rows['Unclassified'].fillna(0).values * 100
        width = fs.width_class(n_samples)
        fig, ax = plt.subplots(figsize=fs.figsize(width, n_samples * lay['cell_mm'] + 24), layout='constrained')
        y = range(n_samples)
        # mOTUs: shares of the marker-gene inserts, never of the reads
        motus = self.profiler == 'motus'
        ax.barh(y, classified, color=fs.CATEGORY[0], height=0.8, lw=0,
                label='assigned to a mOTU' if motus else 'classified')
        ax.barh(y, unclassified, left=classified, color=fs.NOT_DETECTED, height=0.8, lw=0,
                label='unassigned' if motus else 'unclassified')
        fs.sample_ticks(ax, samples, set(), 'y', lay['fs'])
        ax.tick_params(axis='y', length=0)
        ax.set_ylim(n_samples - 0.5, -0.5)
        ax.set_xlim(0, 100)
        ax.set_xlabel('% of marker-gene inserts' if motus else '% of reads')
        db = ''
        if db_col in plot_data.columns:
            db_names = plot_data[db_col].astype(str).unique()
            db = db_names[0] if len(db_names) == 1 else ', '.join(db_names)
        fig.legend(loc='outside lower center', ncol=2, handlelength=1.2,
                   title=f'{plot_title_prefix}{f" ({db})" if db else ""}')
        if motus:
            source = pd.DataFrame({'sample': samples, 'pct_inserts_assigned': classified,
                                   'pct_inserts_unassigned': unclassified,
                                   'marker_inserts': rows['Marker inserts'].values})
        else:
            source = pd.DataFrame({'sample': samples, 'pct_classified': classified, 'pct_unclassified': unclassified})
        if db:
            source['database'] = db
        fs.save(fig, output_path.parent, output_path.stem, source)
        print(f"Created classification plot: {output_path.stem}.pdf / .svg / .png")

    def generate_report(
        self,
        report_files: List[Path],
        reads_report_path: Path
    ) -> Tuple[pd.DataFrame, Path]:
        """
        Generate complete taxonomy report with plots.
        
        Args:
            report_files: List of taxonomy report TSV files
            reads_report_path: Path to existing reads report
            
        Returns:
            Tuple of (merged_dataframe, plot_path)
        """
        # Parse reports based on profiler type
        if self.profiler == 'kraken2':
            taxonomy_data = self.parse_kraken2_reports(report_files)
        elif self.profiler == 'motus':
            taxonomy_data = self.parse_motus_profiles(report_files)
        else:
            taxonomy_data = self.parse_per_sample_reports(report_files)
        
        print(f"Parsed {len(taxonomy_data)} records from {len(report_files)} report files")
        
        # Merge with reads report
        merged_data = self.merge_with_reads_report(taxonomy_data, reads_report_path)
        
        # Save updated reads report
        output_csv = self.output_dir / 'Reads_report.csv'
        merged_data.to_csv(output_csv, index=False)
        print(f"Saved merged report: {output_csv}")
        
        # Create classification plot
        plot_name = PROFILERS[self.profiler][2]
        
        plot_path = self.output_dir / plot_name
        
        try:
            self.create_classification_plot(taxonomy_data, plot_path)
        except Exception as e:
            print(f"Warning: Failed to create plot: {e}", file=sys.stderr)
            plot_path = None
        
        return merged_data, plot_path


def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Generate unified taxonomy classification reports',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Kraken2 reports (nf-core KRAKEN2: <id>.kraken2.report.txt)
  taxonomy_report.py --profiler kraken2 --reports *.kraken2.report.txt \\
      --reads-report Reads_report.csv --db-name k2_standard --output-dir .

  # Sourmash reports (SOURMASH *_report.tsv)
  taxonomy_report.py --profiler sourmash --reports *_report.tsv \\
      --reads-report Reads_report.csv --db-name gtdb --output-dir .

  # Sylph reports (SYLPH_PROFILE *_report.tsv)
  taxonomy_report.py --profiler sylph --reports *_report.tsv \\
      --reads-report Reads_report.csv --db-name gtdb_r232 --output-dir .

  # mOTUs (MOTUS_PROFILE <id>_motus_<db>.motus.relab and .motus.mgc): the assigned
  # share of marker-gene inserts, not of reads
  taxonomy_report.py --profiler motus --reports *.motus.relab *.motus.mgc \\
      --reads-report Reads_report.csv --db-name v4.1 --output-dir .
        """
    )
    
    parser.add_argument(
        '--profiler',
        required=True,
        choices=list(PROFILERS),
        help='Taxonomic profiler used'
    )
    
    parser.add_argument(
        '--reports',
        required=True,
        nargs='+',
        type=Path,
        help='Taxonomy report TSV files'
    )
    
    parser.add_argument(
        '--reads-report',
        required=True,
        type=Path,
        help='Path to existing Reads_report.csv'
    )
    
    parser.add_argument(
        '--db-name',
        required=True,
        help='Database name for labeling'
    )
    
    parser.add_argument(
        '--output-dir',
        required=True,
        type=Path,
        help='Output directory for reports and plots'
    )
    
    return parser.parse_args()


def main():
    """Main entry point."""
    args = parse_arguments()
    
    # Validate input files
    valid_reports = [f for f in args.reports if f.exists()]
    if not valid_reports:
        print("Error: No valid report files found", file=sys.stderr)
        sys.exit(1)
    
    if len(valid_reports) < len(args.reports):
        missing = len(args.reports) - len(valid_reports)
        print(f"Warning: {missing} report file(s) not found", file=sys.stderr)
    
    # Create report generator
    generator = TaxonomyReportGenerator(
        profiler=args.profiler,
        db_name=args.db_name,
        output_dir=args.output_dir
    )
    
    # Generate report
    try:
        merged_data, plot_path = generator.generate_report(
            report_files=valid_reports,
            reads_report_path=args.reads_report
        )
        
        print(f"\nReport generation complete!")
        print(f"  - Processed {len(merged_data)} samples")
        print(f"  - Output: {args.output_dir / 'Reads_report.csv'}")
        if plot_path:
            print(f"  - Plot: {plot_path}")
        
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
