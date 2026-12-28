#!/bin/sh
# Stand-in for wget in tests/modules/rgi_load.nf.test (mounted over the RGI
# image's by rgi_load_stand_in.config): packs the synthetic CARD / WildCARD
# files of tests/data/rgi/wildcard_mini as the two archives of
# card.mcmaster.ca. STAND_IN_DAMAGED=1 makes one WildCARD file a broken gzip.
set -eu

out=""
url=""
while [ $# -gt 0 ]; do
    case "$1" in
        -O) out="$2"; shift ;;
        -*) ;;
        *) url="$1" ;;
    esac
    shift
done
case "$url" in
    https://card.mcmaster.ca/latest/data)
        tar -cjf "$out" -C /card_fixture/card_unannotated ./card.json ;;
    https://card.mcmaster.ca/latest/variants)
        mkdir packed
        cp /card_fixture/wildcard/* packed/
        gzip packed/*
        if [ -n "${STAND_IN_DAMAGED:-}" ]; then
            echo "not gzip" > packed/nucleotide_fasta_protein_homolog_model_variants.fasta.gz
        fi
        tar -cjf "$out" -C packed .
        rm -r packed ;;
    *)
        echo "wget stand-in: unexpected URL $url" >&2
        exit 8 ;;
esac
