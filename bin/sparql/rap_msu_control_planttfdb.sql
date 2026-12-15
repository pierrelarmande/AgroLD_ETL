# Control query 2: from a RAP gene, reach its PlantTFDB transcription
# factor(s) via the RAP-MSU bridge. Assumes PlantTFDB/PlantRegMap key their
# gene-side resource by MSU locus id (per riceKB/plantTFDB.py: the gene
# anchor is typed directly as agrold_vocabulary:Transcription_Factor, no
# intermediate gene_family hop needed for this check) -- not yet verified
# against real loaded PlantTFDB output that this id really is MSU-shaped
# for rice specifically (see TODO.md's RAP-MSU bridge task: "verify whether
# PlantTFDB/PlantRegMap actually key some data at MSU transcript level").
#
# Replace the literal RAP id below with any gene of interest, or drop the
# VALUES clause to list every RAP gene with at least one PlantTFDB hit via
# the bridge.
#
# The bridge is loaded into the rice species graph itself
# (http://purl.agrold.org/graph/species/39947, like RiceNet/OryzaBase/QTARO
# above it -- see RICE_DATASETS in bin/prepare_virtuoso_import.py), same
# graph PlantTFDB's own rice output lands in, so one GRAPH block covers both.
#
# Not run against Virtuoso -- nothing has been loaded for this yet.

SPARQL
PREFIX skos: <http://www.w3.org/2004/02/skos/core#>
PREFIX agrold_vocabulary: <http://purl.agrold.org/vocabulary/>
SELECT ?rap_gene ?msu_locus WHERE {
  VALUES ?rap_gene { <http://purl.agrold.org/resource/Os08g0509600> }
  GRAPH <http://purl.agrold.org/graph/species/39947> {
    ?rap_gene skos:closeMatch ?msu_locus .
    ?msu_locus a agrold_vocabulary:Transcription_Factor .
  }
}
;
