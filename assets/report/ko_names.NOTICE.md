# ko_names.tsv.gz

KEGG Orthology (KO) numbers and their names, used by the results summary to name the KOs of the contig function
tables. It holds two columns of a list that others made: the MIT licence of BugBuster does not cover it.

- Source: KofamKOALA's `ko_list.gz`, <https://www.genome.jp/ftp/db/kofam/ko_list.gz>, file date 2026-12-31,
  downloaded 2027-01-02, 920,312 bytes, md5 `eb20ec34c24051bb7c2e0a8bf0d71564` (28,613 KOs).
- Changes: only the KO number and the definition are kept, sorted by number (`tests/bin/make_ko_names.py`).
- Terms, from the KofamKOALA README: "KEGG Orthology (KO) definitions ("ko_list.gz") are provided by KEGG and are
  copyrighted by Kanehisa Laboratories. Academic and non-academic use of KEGG data is subject to the applicable
  KEGG licensing terms." See <https://www.kegg.jp/kegg/legal.html>.
