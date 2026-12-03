#!/bin/bash
# The ToxoDB downloads behind the two gene-level features built by
# `scripts/build_strain_lineage_features.py`:
#
#   1. between-strain sequence variance -- protein and coding sequences of the three reference
#      strains ME49 (type II), GT1 (type I) and VEG (type III);
#   2. lineage breadth -- the ortholog table of ME49 against every organism ToxoDB carries, which
#      is the OrthoMCL OG6 assignment ParaScape already stores in `orthogroup`, projected onto
#      organisms.
#
# Since VEuPathDB release 71 the public `common/downloads/Current_Release` paths answer 404 and the
# service answers 401 to an anonymous client, so these are WDK service calls made with a logged-in
# session cookie read from ~/.config/toxodb_cookie (the file holds `Authorization=...;
# JSESSIONID=...`; it is never printed and never committed). Without that file the script stops and
# says so rather than fetching something weaker.
#
# Usage: fetch_strain_lineage_sources.sh <output directory>
set -eu
OUT="${1:?usage: fetch_strain_lineage_sources.sh <output directory>}"
COOKIE_FILE="${TOXODB_COOKIE:-$HOME/.config/toxodb_cookie}"
if [ ! -s "$COOKIE_FILE" ]; then
  echo "no ToxoDB session cookie at $COOKIE_FILE; the public download paths have answered 404" >&2
  echo "since release 71, so there is no anonymous route. Stopping instead of substituting." >&2
  exit 1
fi
mkdir -p "$OUT"
BASE=https://toxodb.org/toxo/service
TR="$BASE/record-types/transcript/searches/GenesByTaxon/reports/attributesTabular"
GN="$BASE/record-types/gene/searches/GenesByTaxonGene/reports/tableTabular"

# Which release the sequences came from, kept beside them as provenance.
curl -s -H "Cookie: $(cat "$COOKIE_FILE")" "$BASE/" -o "$OUT/toxodb_service.json"

for s in ME49 GT1 VEG; do
  for k in protein_sequence cds; do
    out="$OUT/${s}_${k}.tsv"
    [ -s "$out" ] && continue
    req="$OUT/.req.json"
    printf '{"searchConfig":{"parameters":{"organism":"[\\"Toxoplasma gondii %s\\"]"}},"reportConfig":{"attachmentType":"plain","attributes":["primary_key","gene_source_id","%s"],"includeHeader":true,"attributeFormat":"text"}}\n' "$s" "$k" > "$req"
    curl -s -H "Cookie: $(cat "$COOKIE_FILE")" -H "Content-Type: application/json" \
         --data-binary @"$req" "$TR" -o "$out"
    rm -f "$req"
    sleep 2
  done
done

# The ortholog table. Large (about 260 MB): one row per ME49 gene and ortholog, over every organism
# in ToxoDB, which is the whole of Coccidia.
if [ ! -s "$OUT/me49_orthologs.tsv" ]; then
  req="$OUT/.req.json"
  printf '{"searchConfig":{"parameters":{"organism":"[\\"Toxoplasma gondii ME49\\"]"}},"reportConfig":{"attachmentType":"plain","tables":["Orthologs"],"includeHeader":true}}\n' > "$req"
  curl -s -H "Cookie: $(cat "$COOKIE_FILE")" -H "Content-Type: application/json" \
       --data-binary @"$req" "$GN" -o "$OUT/me49_orthologs.tsv"
  rm -f "$req"
fi
echo "sources in $OUT"
