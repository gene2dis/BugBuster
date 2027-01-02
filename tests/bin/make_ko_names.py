#!/usr/bin/env python3
"""Make assets/report/ko_names.tsv.gz, the KEGG Orthology names of the results summary's contig function tables
(roadmap Phase 45c), from KofamKOALA's ko_list.gz:

    curl -O https://www.genome.jp/ftp/db/kofam/ko_list.gz
    tests/bin/make_ko_names.py ko_list.gz assets/report/ko_names.tsv.gz

Keeps the KO number and its definition, sorted by number. The output is byte-stable for one input. After an update,
change the date, size and md5 in assets/report/ko_names.NOTICE.md and the date in bin/summary_docs.py (KO_LIST_DATE).
"""

import csv
import gzip
import hashlib
import io
import re
import sys

src, out = sys.argv[1:]
with gzip.open(src, "rt", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
names = {r["knum"]: r["definition"].strip() for r in rows}
bad = [k for k, v in names.items() if not re.fullmatch(r"K\d{5}", k) or not v or "\t" in v]
if len(names) != len(rows) or len(names) < 20000 or bad:
    sys.exit(f"{src}: not the KofamKOALA list expected ({len(rows)} rows, {len(names)} KOs, bad: {bad[:5]})")
text = "ko\tname\n" + "".join(f"{k}\t{names[k]}\n" for k in sorted(names))
buf = io.BytesIO()
with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as fh:
    fh.write(text.encode())
with open(out, "wb") as fh:
    fh.write(buf.getvalue())
with open(src, "rb") as fh:
    print(f"source: md5 {hashlib.md5(fh.read()).hexdigest()}; {len(names):,} KOs, {len(buf.getvalue()):,} bytes: {out}")
