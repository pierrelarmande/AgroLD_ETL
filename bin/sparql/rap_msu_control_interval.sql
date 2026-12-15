# Control query 1: coverage of the RAP-MSU bridge over the 29 rice genes in
# Chr01:1523625-1770814 (IRGSP-1.0, taxon 39947) -- for each gene in the
# interval, whether it has a direct skos:closeMatch to an MSU locus via the
# RAP-MSU bridge. The bridge is loaded into the rice species graph itself
# (http://purl.agrold.org/graph/species/39947, like RiceNet/OryzaBase/QTARO
# above it -- see RICE_DATASETS in bin/prepare_virtuoso_import.py), not a
# separate generic graph.
#
# CAVEAT: the exact assembly name baked into the chromosome resource's path
# (ensembl_rdf's "{taxon}/{assembly}/{chromosome}" convention,
# agrold.yaml:84) was not confirmed against a real loaded instance -- this
# filters on the chromosome URI ending in ".../39947/.../1" instead of a
# fully pinned-down URI, so it is robust to whatever the assembly segment
# turns out to be, but double-check against one real gene's faldo:reference
# value before trusting the gene list this returns.
#
# Not run against Virtuoso -- nothing has been loaded for this yet.

SPARQL
PREFIX faldo: <http://biohackathon.org/resource/faldo#>
PREFIX skos: <http://www.w3.org/2004/02/skos/core#>
PREFIX taxon: <http://identifiers.org/taxonomy/>
PREFIX obo: <http://purl.obolibrary.org/obo/>
SELECT ?gene ?bridged_to_msu WHERE {
  GRAPH <http://purl.agrold.org/graph/species/39947> {
    ?gene obo:RO_0002162 taxon:39947 ;
          faldo:location ?region .
    ?region faldo:begin ?beginPos ;
            faldo:end ?endPos .
    ?beginPos faldo:position ?begin ;
              faldo:reference ?chromosome .
    ?endPos faldo:position ?end .
    FILTER(CONTAINS(STR(?chromosome), "/39947/") && STRENDS(STR(?chromosome), "/1"))
    FILTER(?begin <= 1770814 && ?end >= 1523625)
  }
  OPTIONAL {
    GRAPH <http://purl.agrold.org/graph/species/39947> {
      ?gene skos:closeMatch ?msu .
    }
  }
  BIND(BOUND(?msu) AS ?bridged_to_msu)
}
ORDER BY ?gene
;
