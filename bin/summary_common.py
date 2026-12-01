"""Shared constants and helpers of bin/results_summary.py."""

import os
import re
import sys
from datetime import datetime, timezone


NA_LOW_DEPTH = "NA_low_depth"
NA_NOT_RUN = "NA_not_run"
NA_NO_AGS = "NA_no_ags"
# the functional profiles' unit as the documents name it: the columns keep the name cpge (copies per genome
# equivalent), but the value is reads per kb per genome equivalent, proportional to copies (roadmap Phase 24, RV22)
CPGE_LABEL = "CPGE (reads per kb per genome equivalent)"
# where the genome equivalents come from, said once next to CPGE_LABEL in the methods text
CPGE_GE_SOURCE = "genome equivalents estimated with MicrobeCensus (bases sequenced / average genome size)"
GTDB_SUFFIX = re.compile(r"_[A-Z]+$")
ACCESSION = re.compile(r"(GC[AF]_\d+\.\d+)")

VERSION_PROCESS = re.compile(r'^\s*"([^"]+)":\s*$')
VERSION_TOOL = re.compile(r"^\s+([A-Za-z0-9_.+\-]+):\s*(\S.*)?$")


def unquote_yaml_scalar(value):
    """A YAML double- or single-quoted scalar's text (\\ \" and '' undone); any other value with stray
    double quotes stripped from its ends, as parse_versions always did."""
    if len(value) >= 2 and value[0] == value[-1] == '"' and re.fullmatch(r'"(?:[^"\\]|\\.)*"', value):
        return re.sub(r'\\(.)', lambda m: {"t": "\t", "n": "\n"}.get(m.group(1), m.group(1)), value[1:-1])
    if len(value) >= 2 and value[0] == value[-1] == "'" and re.fullmatch(r"'(?:[^']|'')*'", value):
        return value[1:-1].replace("''", "'")
    return value.strip('"')


def parse_versions(text):
    """software_versions.yml text -> {process: {tool: version}}, line by line.

    Not YAML parsing on purpose: published files are not always valid YAML (the removed KARGVA's
    tab-indented heredoc left its terminator in older results; RGI_BWT/RGI_KMER write multi-line junk). A process is a
    quoted key ending in ':' ("QC:FASTP": -> FASTP, the name after the last ':'); its tools are the
    indented 'tool: version' lines below it. A tool with no version, or an error message for one,
    is 'unknown'. A version SOFTWARE_VERSIONS quoted because it holds YAML syntax (roadmap Phase 31,
    RF3: "v4_alpha-full: HUMAnN ...") is unquoted, so old and new files give the same text.
    """
    out, current = {}, None
    for line in str(text or "").splitlines():
        m = VERSION_PROCESS.match(line)
        if m:
            current = out.setdefault(m.group(1).split(":")[-1], {})
            continue
        m = VERSION_TOOL.match(line)
        if m and current is not None:
            value = unquote_yaml_scalar((m.group(2) or "").strip())
            if not value or "invalid option" in value.lower() or "error" in value.lower():
                value = "unknown"
            current.setdefault(m.group(1), value)
    return out


def sample_status(order, ran, low):
    """Per sample of a method: NA_not_run (no output for it), NA_low_depth (below --min-clean-pairs, so absence is
    not informative) or ok."""
    return {s: NA_NOT_RUN if s not in ran else (NA_LOW_DEPTH if s in low else "ok") for s in order}


def fill_columns(mat, fills, keep=None):
    """mat as object, with each column's cells outside keep (default: the non-missing ones) set to
    fills[column], in one step: assigning a wide frame column by column leaves one block per sample (pandas
    PerformanceWarning on the next insert, with 100+ samples)."""
    import pandas as pd  # here: the taxonomy report scripts import this module for natural_key only
    mat = mat.astype(object)
    other = pd.DataFrame({c: [fills[c]] * len(mat) for c in mat.columns}, index=mat.index, columns=mat.columns,
                         dtype=object)
    return mat.where(mat.notna() if keep is None else keep, other)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def warn(msg):
    print(f"WARNING: {msg}", file=sys.stderr)


def load_coassembly_groups(root):
    """pipeline_info/coassembly_groups.tsv (--coassembly_group_by: one co-assembly per group) -> {sample: group
    label}; {} without it (one co-assembly called 'coassembly', or per-sample assemblies)."""
    path = root / "pipeline_info" / "coassembly_groups.tsv"
    if not path.exists():
        return {}
    groups = {}
    for i, line in enumerate(path.read_text().splitlines()):
        fields = line.split("\t")
        if i == 0:
            if fields != ["sample", "group"]:
                die(f"{path}: expected the columns sample and group, got {fields}")
            continue
        if len(fields) != 2 or not all(fields):
            die(f"{path}: line {i + 1} is not 'sample<TAB>group'")
        groups[fields[0]] = fields[1]
    return groups


def coassembly_subdir(asm, groups):
    """The folder of an assembly id under the id-keyed stage folders (deeparg/<id>, mags/<id>, ...): a co-assembly
    group's label sits under coassembly/ (coassembly/<group>), any other id is its own folder."""
    return f"coassembly/{asm}" if asm in set(groups.values()) else asm


def natural_key(value):
    """Sort key that orders V2 before V10."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(value))]


def first_value(frame, column):
    """The first non-blank value of a column as text, '' when the column is missing or blank (samples_qc's
    taxonomy_db is blank for samples of a merged results directory without a profile)."""
    if column not in frame:
        return ""
    vals = frame[column].dropna().astype(str)
    vals = vals[vals != ""]
    return vals.iloc[0] if len(vals) else ""


def sort_natural(df, by, ascending=True, natural=("assembly", "bin")):
    """df sorted by the columns in `by` (stable), with the `natural` ones in natural order (sample2 before sample10,
    binette_bin2 before binette_bin10), as the mags table sorts them (R5-14). Missing values sort last."""
    import pandas as pd  # here, as in fill_columns
    asc = [ascending] * len(by) if isinstance(ascending, bool) else list(ascending)
    df = df.reset_index(drop=True)
    idx = list(range(len(df)))
    for col, up in reversed(list(zip(by, asc))):
        vals = df[col]
        na = (1, 0) if up else (-1, 0)  # missing values last in either direction, as sort_values puts them
        conv = natural_key if col in natural else (lambda v: v)

        def key(i, na=na, conv=conv):
            v = vals.iat[i]
            return na if pd.isna(v) else (0, conv(v))
        idx = sorted(idx, key=key, reverse=not up)
    return df.loc[idx].reset_index(drop=True)


def strip_gtdb(name):
    """Remove GTDB placeholder suffixes for display and matching: Enterococcus_B faecium -> Enterococcus faecium."""
    if not isinstance(name, str):
        return name
    return " ".join(GTDB_SUFFIX.sub("", word) for word in name.split(" "))


def norm_taxon(name):
    return strip_gtdb(name).strip().lower() if isinstance(name, str) else ""


def generated_date():
    """The date the summary documents carry: SOURCE_DATE_EPOCH when set (reproducible builds), else today."""
    epoch = os.environ.get("SOURCE_DATE_EPOCH", "").strip()
    if epoch.isdigit():
        return datetime.fromtimestamp(int(epoch), tz=timezone.utc).date().isoformat()
    return datetime.now().date().isoformat()
