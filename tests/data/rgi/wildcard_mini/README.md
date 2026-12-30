Synthetic CARD + WildCARD fixture for tests/modules/rgi_load_wildcard.nf.test
and tests/modules/rgi_main.nf.test (contig_proteins.faa.gz: three proteins in
Pyrodigal's FASTA format, two of them the fixture's genes), written by
tests/bin/make_rgi_wildcard_fixture.sh (seeded, byte-stable). It follows the
layouts of CARD's card.json and a WildCARD variants download but holds no
CARD data: every name, accession, description and sequence is made up.
