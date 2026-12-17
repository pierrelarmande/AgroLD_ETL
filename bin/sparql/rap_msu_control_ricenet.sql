# Control query 3: from a RAP gene, reach its RiceNet neighbors via the
# RAP-MSU bridge, across all 5 RiceNet networks (confirmed directly against
# the full source of riceKB/riceNetV2.py, not just the predicate assignment
# lines -- an earlier version of this query got both the predicate list and
# the triple shape wrong). RiceNet's own raw files key genes by MSU locus id
# directly (gene1/gene2 used as-is as the resource suffix). 4 of the 5
# networks reify each link as its own association resource (<predicate>
# from the gene to the association, agrold_vocabulary:associationValue +
# agrold_vocabulary:associationTarget from the association):
#   coexpression -> obo:INO_0000231, ppi -> obo:RO_0002328,
#   phylogenetic -> obo:SO_0000857, geneNeighborhood -> obo:RO_0002220.
# goldStandard is the odd one out: obo:RO_0002434, source file has only
# gene1/gene2 (no score column, confirmed in the module's own argparse help
# text: "no score"), written as a **direct, unreified** triple
# (<gene1> obo:RO_0002434 <gene2> .) -- a query assuming every network goes
# through an associationTarget hop will silently miss all RO_0002434 links.
# Confirmed empirically on Os08g0509600/LOC_Os08g39890, AFTER fixing a real
# data bug (see TODO.md's "RiceNet: coexpression/ppi/phylogenetic were loaded
# as geneNeighborhood" section): output/ricenet_{coexpression,ppi,
# phylogenetic}.ttl had been generated under the wrong predicate
# (obo:RO_0002220, geneNeighborhood's) and loaded into Virtuoso that way --
# a first pass of this query found "2 geneNeighborhood neighbors" for this
# gene that were actually mislabeled coexpression data, not real genomic
# proximity. After regenerating the 3 files correctly and cleaning the
# contaminated RO_0002220 triples out of Virtuoso, this gene has 0
# geneNeighborhood neighbors and 2 real coexpression ones (INO_0000231) --
# same 2 genes, correct predicate.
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
  ?rap_gene skos:closeMatch ?msu_locus .
  GRAPH <http://purl.agrold.org/graph/species/39947> {
    {
      BIND(obo:RO_0002434 AS ?network_predicate)
      ?msu_locus obo:RO_0002434 ?neighbor_msu_locus .
    }
    UNION
    {
      VALUES ?network_predicate {
        obo:INO_0000231 obo:RO_0002328 obo:SO_0000857 obo:RO_0002220
      }
      ?msu_locus ?network_predicate ?assoc .
      ?assoc agrold_vocabulary:associationTarget ?neighbor_msu_locus .
    }
  }
}
;
