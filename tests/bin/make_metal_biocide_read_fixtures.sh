#!/bin/bash
#
# Generate the committed read fixtures of --metal_biocide_reads (roadmap Phase
# 36c, MR2) under tests/data/metal_biocide/, from the public class 1 integron
# of tests/data/integronfinder/ (GenBank OQ116833.1, 4,966 bp), whose 3'
# conserved segment holds qacEdelta1:
#
#   integron_reads_R{1,2}.fastq.gz  150 bp read pairs cut from it, one pair
#                                   every 25 bp (insert 300 bp, R2 reverse
#                                   complement, quality I): 187 pairs, no
#                                   sequencing error. Reads cut from a real
#                                   sequence, so ARGs-OAP finds qacEdelta1 of
#                                   panres_mini in them; they hold no 16S or
#                                   marker gene
#   s1_args_oap/metadata.txt        an ARGS_OAP folder for those reads as sample
#                                   s1, with its metadata.txt only (374 reads;
#                                   n16S and nCell set by hand to 2 and 1): the
#                                   file METAL_BIOCIDE_READS takes from the SARG
#                                   run
#
# Usage: make_metal_biocide_read_fixtures.sh    (python3 only; no network)
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"
OUT_DIR="${REPO_DIR}/tests/data/metal_biocide"

python3 - "${REPO_DIR}/tests/data/integronfinder/OQ116833.1.fa" "${OUT_DIR}" <<'PYEOF'
import gzip, os, sys
fasta, out = sys.argv[1:3]
seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">")).upper()
comp = str.maketrans("ACGTN", "TGCAN")
READ, INSERT, STEP = 150, 300, 25
pairs = []
for i, start in enumerate(range(0, len(seq) - INSERT + 1, STEP), 1):
    frag = seq[start:start + INSERT]
    pairs.append((f"integron_{i:04d}", frag[:READ], frag[-READ:].translate(comp)[::-1]))
for mate, idx in (("R1", 1), ("R2", 2)):
    # mtime 0 and no file name in the gzip header: byte-stable
    with open(f"{out}/integron_reads_{mate}.fastq.gz", "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as fh:
        for name, r1, r2 in pairs:
            read = r1 if idx == 1 else r2
            fh.write(f"@{name}/{idx}\n{read}\n+\n{'I' * READ}\n".encode())
os.makedirs(f"{out}/s1_args_oap", exist_ok=True)
with open(f"{out}/s1_args_oap/metadata.txt", "w") as fh:
    fh.write(f"sample\tnRead\tn16S\tnCell\ns1_tmp_reads\t{2 * len(pairs)}\t2.0\t1.0\n")
print(len(pairs), "pairs")
PYEOF
echo "Wrote ${OUT_DIR}"
