# Control query 3: from a RAP gene, reach its RiceNet (any of the 5
# networks: gold-standard, co-expression, PPI, phylogenetic, gene
# neighborhood) neighbors via the RAP-MSU bridge. RiceNet's own raw files
# key genes by MSU locus id directly (riceKB/riceNetV2.py: gene1/gene2 used
# as-is as the resource suffix), with each association reified as its own
# resource (obo:INO_0000231 to the association, agrold_vocabulary:
# associationTarget from the association to the other gene).
#
# Replace the literal RAP id below with any gene of interest, or drop the
# VALUES clause to list every RAP gene with at least one RiceNet neighbor
# via the bridge.
#
# The bridge is loaded into the rice species graph itself
# (http://purl.agrold.org/graph/species/39947, like RiceNet/OryzaBase/QTARO
# above it -- see RICE_DATASETS in bin/prepare_virtuoso_import.py), same
# graph RiceNet's own output lands in, so one GRAPH block covers both.
#
# Not run against Virtuoso -- nothing has been loaded for this yet.

SPARQL
PREFIX skos: <http://www.w3.org/2004/02/skos/core#>
PREFIX obo: <http://purl.obolibrary.org/obo/>
PREFIX agrold_vocabulary: <http://purl.agrold.org/vocabulary/>
SELECT ?rap_gene ?msu_locus ?neighbor_msu_locus WHERE {
  VALUES ?rap_gene { <http://purl.agrold.org/resource/Os08g0509600> }
  GRAPH <http://purl.agrold.org/graph/species/39947> {
    ?rap_gene skos:closeMatch ?msu_locus .
    ?msu_locus obo:INO_0000231 ?assoc .
    ?assoc agrold_vocabulary:associationTarget ?neighbor_msu_locus .
  }
}
;
