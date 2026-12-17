# Control query 3: from a RAP gene, reach its RiceNet neighbors via the
# RAP-MSU bridge, across all 5 RiceNet networks. RiceNet's own raw files key
# genes by MSU locus id directly (riceKB/riceNetV2.py: gene1/gene2 used as-is
# as the resource suffix), with each association reified as its own resource
# (<predicate> from the gene to the association, agrold_vocabulary:
# associationTarget from the association to the other gene) -- but the
# predicate differs PER NETWORK, confirmed directly in riceKB/riceNetV2.py
# (not a single generic one, as an earlier version of this query wrongly
# assumed): goldStandard -> obo:RO_0002434, coexpression -> obo:INO_0000231,
# ppi -> obo:RO_0002328, phylogenetic -> obo:SO_0000857,
# geneNeighborhood -> obo:RO_0002220. A query checking only one of these
# (e.g. only INO_0000231) will silently miss real neighbors from the other
# 4 networks -- confirmed empirically: Os08g0509600/LOC_Os08g39890 has 0
# coexpression neighbors but 2 geneNeighborhood ones (LOC_Os03g13200,
# LOC_Os03g51180).
#
# Replace the literal RAP id below with any gene of interest, or drop the
# VALUES clause to list every RAP gene with at least one RiceNet neighbor
# via the bridge.
#
# The bridge is loaded into the rice species graph itself
# (http://purl.agrold.org/graph/species/39947, like RiceNet/OryzaBase/QTARO
# above it -- see RICE_DATASETS in bin/prepare_virtuoso_import.py), same
# graph RiceNet's own output lands in, so one GRAPH block covers both.

SPARQL
PREFIX skos: <http://www.w3.org/2004/02/skos/core#>
PREFIX obo: <http://purl.obolibrary.org/obo/>
PREFIX agrold_vocabulary: <http://purl.agrold.org/vocabulary/>
SELECT ?rap_gene ?msu_locus ?network_predicate ?neighbor_msu_locus WHERE {
  VALUES ?rap_gene { <http://purl.agrold.org/resource/Os08g0509600> }
  VALUES ?network_predicate {
    obo:RO_0002434 obo:INO_0000231 obo:RO_0002328 obo:SO_0000857 obo:RO_0002220
  }
  GRAPH <http://purl.agrold.org/graph/species/39947> {
    ?rap_gene skos:closeMatch ?msu_locus .
    ?msu_locus ?network_predicate ?assoc .
    ?assoc agrold_vocabulary:associationTarget ?neighbor_msu_locus .
  }
}
;
