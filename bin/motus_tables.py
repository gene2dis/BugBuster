"""Reading mOTUs 4 profile tables, shared by bin/taxonomy_report.py and bin/taxonomy_phyloseq.py."""

from pathlib import Path

import pandas as pd

# the row mOTUs adds for inserts on marker gene clusters of no mOTU
# (mOTUv4.0_unassigned); its lineage is malformed (d__;p___A;c__;...) and it
# is not a taxon
MOTUS_UNASSIGNED_SUFFIX = '_unassigned'


def read_motus_table(path: Path) -> pd.DataFrame:
    """A mOTUs counts (.motus) or relative abundance (.motus.relab) table as
    columns motu, taxonomy, value: '#' comment lines, then
    'mOTU<TAB>Taxonomy<TAB><sample>' and one row per detected mOTU (none when no
    mOTU was called)."""
    with open(path) as fh:
        skip = 0
        for line in fh:
            if not line.startswith('#'):
                break
            skip += 1
    df = pd.read_csv(path, sep='\t', skiprows=skip, dtype=str, keep_default_na=False)
    if len(df.columns) != 3 or list(df.columns[:2]) != ['mOTU', 'Taxonomy']:
        raise ValueError(
            f"{path} is not a mOTUs profile (expected columns mOTU, Taxonomy, <sample>; got {list(df.columns)})")
    df.columns = ['motu', 'taxonomy', 'value']
    df['value'] = pd.to_numeric(df['value'], errors='raise')
    return df


def is_unassigned(motu_ids: pd.Series) -> pd.Series:
    """True for the unassigned row of a mOTUs table."""
    return motu_ids.str.endswith(MOTUS_UNASSIGNED_SUFFIX)
