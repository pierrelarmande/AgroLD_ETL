# TODO

## Cluster reopening (closed until 2027-01-04): deploy TENOR DE + expression-level + WGCNA graphs

Built, validated (rapper + real Snakemake run) and pushed locally (branch `snakemake`,
commit `3b5fa5c` for DE/expression-levels; WGCNA modules added later, see its own commit),
but never run or loaded on the cluster/production Virtuoso, since the cluster has been
closed since before this work started.

- [ ] Copy `tenor_de_results.csv` + `tenor_contrasts_manifest.csv` into `data/tenor_de/` on
      the cluster (gitignored, not pulled by `git pull`) -- source: `Rice_Expression/output/`
      on this machine, or regenerate there via `Rice_Expression`'s own Snakefile.
- [ ] Copy `tenor_expression_by_group.csv` + `tenor_expression_groups_manifest.csv` into
      `data/tenor_expression_levels/` on the cluster, same reason.
- [ ] Copy `tenor_wgcna_module_assignment.csv`, `tenor_wgcna_hub_genes.csv`,
      `tenor_wgcna_module_trait_correlations.csv` and `tenor_wgcna_de_enrichment.csv` into
      `data/tenor_wgcna_modules/` on the cluster, same reason -- source:
      `Rice_Expression/output/` (produced by `run_wgcna_tenor.R` +
      `validate_wgcna_tenor.R`).
- [ ] Run `snakemake --configfile config.yaml -- output/tenor_differential_expression.ttl
      output/tenor_expression_levels.ttl output/tenor_wgcna_modules.ttl` (note the `--`
      before targets). `tenor_wgcna_modules` depends on `tenor_differential_expression`
      having already been loaded too, since its `ModuleDEEnrichmentRecord`s link to
      `ExpressionContrast` nodes that rule creates.
- [ ] Load all three new graphs into production Virtuoso the usual way
      (`bin/prepare_virtuoso_import.py` then `load.sql` via `isql`), alongside whatever
      other pending reload work is already queued.

## Infer gene --encodes--> protein via SPARQL CONSTRUCT (UniProt OrderedLocusNames x Ensembl gene identifier)

### Context

`mappings_<taxon>_<bank>_gene_prot.tsv` (a side output of `riceKB/uniprotToRDF.py`) maps a UniProt
accession to its `OrderedLocusNames` symbol(s), but nothing currently converts this into RDF.

Checked empirically against real Ensembl core dumps (rice taxon 39947, Arabidopsis taxon 3702,
`ensembl_rdf_data/{oryza_sativa,arabidopsis_thaliana}_core_*`):
- Ensembl's own xref already links far more UniProt accessions than this mapping does (e.g. rice:
  58,080 via xref vs 4,147 in the TSV), but only as a generic `rdfs:seeAlso`.
- ~95-97% of the TSV's accessions are already covered by that xref, but the mapping would still add
  a semantically precise `agrold_vocabulary:encodes` relation (already used elsewhere, e.g.
  `riceKB/grameneParsersAPI.py`) in place of the generic `seeAlso`, plus a genuinely new ~5% of
  accessions/species where Ensembl's xref has nothing at all (780 for rice, 555 for Arabidopsis).
- The UniProt `OrderedLocusNames` symbol is (case-insensitively) the real Ensembl gene `stable_id`.

### Decision

Instead of a new Python script joining against a TSV, do this with SPARQL directly on the loaded
store: both literals already exist in the data once loaded --
- `ensembl_rdf` already emits `<gene> dcterms:identifier "<stable_id>"` on every gene
  (`ensembl_rdf/rdf_converter_ensembl_db.py:349`)
- `riceKB/uniprotToRDF.py` emits `<protein> up_core:locusName "<symbol>"` on every protein --
  UniProt's own core vocabulary (`http://purl.uniprot.org/core/`), not a new AgroLD term, since
  this is UniProt-sourced data (fixed below; originally emitted as `agrold_vocabulary:orderedLocusName`,
  changed after the schema audit below found that name was never AgroLD's to begin with)

A `SPARQL CONSTRUCT ... INSERT` run once both datasets are loaded, joining the two literals
case-insensitively, materializes:
```
?gene sio:SIO_010078 ?protein .
```
(SIO's "encodes" -- reused instead of a new `agrold_vocabulary:encodes` term, since
`riceKB/oryzaBaseParser.py:220` already uses `sio:SIO_010078` for this same relation.)
(Considered a SHACL-AF rule (`sh:SPARQLRule`) for this instead of a plain CONSTRUCT -- not pursuing
it: SHACL-AF ("rules", as opposed to SHACL Core validation) is an optional extension, and it's not
confirmed the target Virtuoso instance executes/materializes SHACL rules rather than only validating
conformance. A plain SPARQL CONSTRUCT/INSERT needs no such support and does the same job.)

### Done already

- [x] `riceKB/uniprotToRDF.py`: UniProt sometimes merges two loci into one `OrderedLocusNames` entry
  with a `/` (e.g. `Os02g0318450/Os02g0318500`) instead of two comma-separated entries. Fixed to
  split on `/` too, emitting one `altSymbol`/`orderedLocusName` literal (and one `gene_prot.tsv` row)
  per actual locus, so a literal join matches an individual locus id instead of the combined string.
- [x] `bin/sparql/encodes_from_orderedLocusName.sql`: the SPARQL INSERT/WHERE itself (case-insensitive
  join on `dcterms:identifier` / `agrold_vocabulary:orderedLocusName`, predicate
  `agrold_vocabulary:encodes`), one query covering every species graph (not hardcoded per taxon).
  Run once with `isql < bin/sparql/encodes_from_orderedLocusName.sql`, after
  `bin/prepare_virtuoso_import.py`'s `load.sql` has fully loaded both the species and uniprot
  graphs. Not a Snakemake rule: it needs both datasets already loaded together in Virtuoso.

- [x] `bin/sparql/encodes_from_orderedLocusName.sql`: switched the materialized predicate from a new
  `agrold_vocabulary:encodes` to the already-used `sio:SIO_010078` (see Decision above), and rewrote
  the `WHERE` clause to avoid the Turtle `;` predicate-list shorthand -- `isql <file.sql` doesn't
  track SPARQL's own brace nesting and mistook it for its own statement terminator.
- [x] Ran it for real after the full 2026-12 reload (616M+ quads, 781/781 files, 0 load errors) and
  sanity-checked the result: 87,108 `sio:SIO_010078` triples total, concentrated in rice (taxon
  39947: 40,903) and Arabidopsis (taxon 3702: 46,188) -- the two species this task's empirical check
  above was run against -- plus a handful (1-10) in four other species. Matches expectations: UniProt's
  `OrderedLocusNames` is only systematically populated for genomes with a standardized locus-naming
  convention, not most other plant species here. Spot-checked pairs (e.g. `Os12g0638400` ->
  `A0A0P0YD45`) look correct.

### To do

- [ ] `riceKB/uniprotToRDF.py` was changed (schema audit below) to emit `up_core:locusName` instead
  of `agrold_vocabulary:orderedLocusName` -- the already-loaded uniprot graphs still have the old
  property, so `encodes_from_orderedLocusName.sql` (now querying `up_core:locusName`) finds nothing
  until uniprot is regenerated and reloaded. Not urgent (the 87,108 triples above are already in the
  store), but re-run this script once that reload happens, to pick up the same ~5% new matches as
  before under the corrected property name.

## Load agrold_schema.ttl into Virtuoso

`bin/prepare_virtuoso_import.py`'s `GENERIC_DATASETS` has no entry for the AgroLD schema, so the
vocabulary/ontology itself (its `owl:Class`/`owl:ObjectProperty` declarations, labels, etc.) --
as opposed to the instance data that *uses* that vocabulary, which loads fine -- never gets loaded
into Virtuoso. Not blocking anything found so far (e.g. `encodes_from_orderedLocusName.sql`'s
`?gene a agrold_vocabulary:Gene` matches fine, since instance data is typed independently of whether
the class itself is declared), but worth fixing so the ontology is queryable (echoes the legacy
load's `http://purl.agrold.org/graph/agrold.schema` graph, seen in `DB.DBA.load_list` leftovers from
before the 2026-11/12 full reload).

The actual source is `model/agrold_schema.owl` -- Turtle syntax despite the `.owl` extension
(confirmed: its declarations are already under the live `http://purl.agrold.org/vocabulary/`
namespace, e.g. `Gene` as `rdfs:domain`, not some stale namespace).

~~Virtuoso's loader sniffs content over trusting the extension~~ -- **wrong, confirmed on a real
load**: `ld_dir`/`rdf_loader_run()` trusts the extension and tried to parse it as RDF/XML
(`DB.DBA.load_list.ll_error`: `XM033: XML parser detected an error ... at line 1 column 2 ...
@prefix : <http://purl.agrold.org/agrold-schema#> .`), so `go.owl`/`pato.owl`/etc. loading fine
just means those really are RDF/XML (the standard OBO Foundry distribution format), unlike this
one hand-authored-as-Turtle file. Fixed by using `"agrold_schema.ttl"` as the `GENERIC_DATASETS`
key instead -- the file placed under `output_dir` must be named with a `.ttl` extension (a rename,
not a straight copy of `model/agrold_schema.owl`) for the loader to pick the right parser.

- [x] `GENERIC_DATASETS` key is `"agrold_schema.ttl": "agrold.schema"`.
- [ ] `model/agrold_schema.owl` lives under `model/`, not `config["output_dir"]`, under the wrong
  extension for loading too -- `cp model/agrold_schema.owl output/agrold_schema.ttl` (note the
  renamed extension), not a same-name copy/symlink, before `prepare_virtuoso_import.py` runs.

## Audit agrold_schema.owl against ensembl_rdf's classes/properties

Checked every `agrold_vocabulary:`/`obo:` term `ensembl_rdf/config/models/agrold.yaml` maps to
(the authoritative source ensembl_rdf's converters read from) against `model/agrold_schema.owl`'s
declarations (rapper -> ntriples, cross-referenced). Also checked `ensembl_rdf`'s own
`bin/make_ontology.py`-generated `ensembl_rdf/ontology/agrold_ontology.ttl` (already up to date --
regenerating it produced an identical file), which independently declares the same AgroLD-profile
terms with their type (`owl:Class`/`owl:(Object|Datatype)Property`) derived straight from the
converter's own `literal_terms` set -- a second, cross-checkable source of truth, not just this
file's own say-so.

Found and fixed:
- [x] `inAssembly`/`inSchemaNumber` were `owl:ObjectProperty` here but `owl:DatatypeProperty` in
  `agrold_ontology.ttl` -- confirmed against `rdf_converter_ensembl_db.py:596-598`
  (`self.triple(sbj, self.t["in_assembly"], quote_str(...))`): both take a literal value, so
  `agrold_ontology.ttl` was right. Fixed both to `owl:DatatypeProperty`.
- [x] `miRNA_primary_transcript` (lowercase, `owl:equivalentClass` to `obo:SO_0000647`) and
  `MiRNA_Primary_Transcript` (capitalized, `rdfs:subClassOf Biotype` -- the one `ensembl_rdf`'s
  biotype handling, and `agrold_ontology.ttl`, actually use) were two unrelated class declarations
  for the same real-world thing. Added `owl:equivalentClass` between them.
- [x] Everything else checked out: `sio:SIO_010078`/`agrold_vocabulary:encodes` (already equivalent,
  see the encodes task above), the classes/properties `agrold.yaml` maps directly to
  `agrold_vocabulary:` terms (`Gene`, `Transcript`, `Protein`, `Exon`, `Chromosome`, `OrderedExon`,
  `VersionedTranscript`, `has_biotype` -- already equivalent to `hasBiotype` --, `has_transcript_flag`,
  `has_versioned_transcript`, `has_version`, `has_counterpart`) all matched `agrold_ontology.ttl`'s
  independent declarations exactly, no other type or naming mismatch found.

Not audited here (out of scope for "ensembl_rdf's classes/properties", AgroLD_ETL's own
riceKB/*.py parsers predate the `agrold_vocabulary:` migration and likely have their own
snake_case/camelCase duplicates already sitting in `agrold_schema.owl` unlinked -- e.g. the dozens
of `has_X`/`hasX`-style pairs visible in a `rapper -o ntriples` dump of the file, most already
linked via `owl:equivalentProperty` but not verified exhaustively).

- [x] Added `"agrold_ontology.ttl": "agrold.schema"` to `GENERIC_DATASETS` -- same graph as
  `agrold_schema.owl`, not a separate `agrold.ontology` one: both describe the same
  `http://purl.agrold.org/vocabulary/` namespace, just maintained in two different repos, so one
  graph for "the AgroLD vocabulary's schema" is simpler than an arbitrary split. (`ld_dir` loads
  every file in a graph's directory together regardless of name, so both land in the same
  `output_dir/agrold.schema/` and therefore the same graph.) `agrold_ontology.ttl` was never loaded
  into Virtuoso at all before this, despite being the more authoritative, up-to-date source for
  these terms' types and their `owl:equivalentClass`/`owl:equivalentProperty` links to the canonical
  Ensembl ontology (`http://rdf.ebi.ac.uk/terms/ensembl/...`).
- [ ] `ensembl_rdf/ontology/agrold_ontology.ttl` needs copying/symlinking into `output_dir` by hand
  too, same as `agrold_schema.owl` above.

## Compara: paralogs were silently excluded entirely

### Context

`ensembl_rdf/bin/compara_orthology.py`'s `relevant_mlss_ids()` only kept
`method_link.type == "ENSEMBL_ORTHOLOGUES"`, but Ensembl Compara splits orthologs and
within-species paralogs across **two separate `method_link` types sharing the same
`Homology.homology` table** (confirmed on a real release-63 dump,
`/tmp/compara_check/method_link.txt.gz`): `201 ENSEMBL_ORTHOLOGUES`, `202 ENSEMBL_PARALOGUES`.
Filtering on only the first meant every paralog row was dropped before `homology.description`
was ever consulted -- confirmed empirically on the existing `orthology.ttl.gz`: 6,241,720
`sio:SIO_000558` (is_orthologous_to) triples vs. exactly 0 `sio:SIO_000630` (is_paralogous_to).

### Done already

- [x] Fixed in `ensembl_rdf/bin/compara_orthology.py` (commit `131ccce`,
  `ensembl_plants_v2` branch): added `HOMOLOGY_METHOD_LINK_TYPES = {"ENSEMBL_ORTHOLOGUES",
  "ENSEMBL_PARALOGUES"}`, `relevant_mlss_ids()` now filters on membership in that set instead
  of the single hardcoded type.
- [x] Committed locally; push to `origin ensembl_plants_v2` was blocked by the Claude Code
  auto-mode classifier each time -- needs running by hand: `git push origin ensembl_plants_v2`
  (from `/Users/pierre/workspace2015/ensembl_rdf`).

### To do

- [ ] Push commit `131ccce`.
- [ ] Re-download the Compara release-63 MySQL dump in full (the original was already deleted
  from the cluster after first processing; `/projects/xxl/agrold` has 4.9TB free, so space isn't
  a constraint): `python3 bin/download_compara.py
  https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-63/mysql/ -o
  /projects/xxl/agrold/compara` -- run in `tmux` on `master1`, it's large
  (`homology_member.txt.gz` alone can exceed 50GB).
- [ ] Re-run `compara_orthology.py` to regenerate `orthology.ttl` with paralogs included.
- [ ] Reload into Virtuoso: regenerate the symlink farm (`bin/prepare_virtuoso_import.py`),
  run `load.sql`, verify `sio:SIO_000630` count > 0 and `load_list` shows 0 errors.

## StringDB: rewrite to stop resolving protein->gene at conversion time

### Context

`riceKB/stringDB.py` used to resolve each STRING protein id to an Ensembl gene id at
conversion time, via two STRING alias-file columns (`KEGG_KEGGID_SHORT`, then
`UniProt_GN_OrderedLocusNames` as fallback), and anchored every PPI triple on that gene.
15 of AgroLD's ~68 species produced near-empty `stringdb_*.ttl` output (`aegilops_tauschii`,
`ananas_comosus`, `coffea_canephora`, `hordeum_vulgare`, `oryza_barthii`, `oryza_glaberrima`,
`oryza_glumipatula`, `oryza_indica`, `oryza_meridionalis`, `oryza_nivara`, `oryza_punctata`,
`oryza_rufipogon`, `oryza_sativa`, `triticum_aestivum`, `triticum_urartu`).

Root cause confirmed empirically (per-species `grep -c`/`cut -f3 | sort | uniq -c` across every
`output/stringdb_*.ttl` and freshly downloaded alias files):
- `KEGG_KEGGID_SHORT` is entirely absent from the STRING alias file for all 15 species.
- `UniProt_GN_OrderedLocusNames` (the fallback) is also entirely absent for barley and wheat
  specifically (confirmed independently via AgroLD's own
  `output/mappings_<taxon>_<bank>_gene_prot.tsv`, itself empty for barley -- same root cause,
  UniProt genuinely has no `OrderedLocusNames` annotation for barley, not a STRING-specific gap).
- Even where both sources exist, their casing conventions disagree unpredictably per species:
  for Arabidopsis (26,880 proteins resolved by both), `KEGG_KEGGID_SHORT` and
  `UniProt_GN_OrderedLocusNames` disagree on casing 100% of the time (`AT2G02440` vs
  `At2g02440`), and only the KEGG casing matches what's actually loaded (`SPARQL ASK` on the
  real `dcterms:identifier` confirmed this directly). For rice, by contrast, it's the
  `UniProt_GN_OrderedLocusNames` casing that matches. Per-species gene resolution is
  fundamentally fragile, not just incomplete.
- Ensembl's own xref data (`species_<taxon>/xref.ttl.gz`, already loaded) links genes to
  UniProt accessions via `rdfs:seeAlso` independently of any of this -- confirmed present for
  barley (46,076 links) regardless of STRING's or UniProt's own gene-naming gaps.
- STRING's own protein id (taxon prefix stripped) is itself already a valid UniProt accession
  for the vast majority of proteins; some have additional secondary/merged UniProt accessions
  (e.g. STRING id `A0A0P0V4R0` also aliased to `B9EXU8`, `Q0JLK8`, `Q5ZD38` via `UniProt_AC`
  alias rows).

### Decision

Stop resolving to a gene at conversion time entirely. Anchor every PPI triple on the STRING
protein's own identity, expressed as a UniProt-accession URI
(`http://purl.uniprot.org/uniprot/<accession>` -- confirmed as the right constant,
`riceKB/globalVars.py:156`'s `uniprot`, not the unrelated `uniprot_uri` at line 217), covering
every UniProt accession known for that protein (its own STRING id plus every `UniProt_AC` alias
row). Gene<->protein linkage is deferred entirely to SPARQL query time via the xref data
already loaded (`?gene rdfs:seeAlso ?protein`). This fixes all 15 species uniformly (including
barley/wheat "for free", since Ensembl's xref doesn't depend on STRING's or UniProt's gene-name
coverage) and removes the casing-fragility problem instead of chasing it per species.

### Done already

- [x] Rewrote `riceKB/stringDB.py` (commit `f409e6b`, `snakemake` branch): replaced
  `aliasParser()`/gene resolution with `load_uniprot_accessions()` (STRING protein id ->
  set of UniProt accessions via `UniProt_AC` alias rows) + `accession_candidates()`; `RDFConverter()`
  now emits `RO_0002461` from every candidate accession of protein 1, `RO_0002462`/`RO_0002463`
  on the STRING protein URIs themselves, and `RO_0002436` to every candidate accession of
  protein 2.
- [x] Validated against a small synthetic sample (one simple protein, one multi-accession
  protein, one link below the score threshold): correct triple counts and structure (`rapper
  -i turtle -c`), low-score link correctly skipped, multi-accession protein correctly produced
  one `RO_0002436` triple per known accession.
- [x] Committed locally; push to `fork snakemake` was blocked by the Claude Code auto-mode
  classifier -- needs running by hand: `git push fork snakemake` (from
  `/Users/pierre/workspace2015/AgroLD_ETL`).

- [x] Pushed commit `f409e6b` to `fork snakemake`.
- [x] Re-ran the new `stringDB.py` for **all** 51 AgroLD species via the Snakefile's `stringdb`
  rule (`output/stringdb_*.ttl` deleted first to force rebuild, since the converter script isn't
  a tracked Snakemake input and mtimes alone wouldn't trigger a rebuild). 40 succeeded; 11 failed
  `download_stringdb` with a genuine STRING v12.5 404 (`oryza_longistaminata`,
  `solanum_lycopersicum_gca000188115v5cm`, `prunus_dulcis`, `digitaria_exilis`,
  `saccharum_spontaneum`, `brassica_rapa`, `triticum_dicoccoides`, `beta_vulgaris`,
  `prunus_avium`, `arabidopsis_halleri`, `olea_europaea`) -- confirmed via
  `bin/download_stringdb.py`'s own log message ("HTTP Error 404 ... skipping"), not a bug;
  these 11 are left untouched in Virtuoso (no replacement data to load, so their old StringDB
  triples -- if any -- were left as-is rather than deleted with nothing to replace them).
  0 failures in `stringdb`/`validate_turtle` (the conversion/validation steps themselves).
  (One false alarm during validation: `RO_0002461`'s literal string count in the raw file looked
  far lower than the other 3 predicates -- turned out to be `rapper -o turtle`'s normal
  subject+predicate object-list collapsing (`<uniprot:acc> RO_0002461 <assoc1>, <assoc2>, ... .`)
  for hub proteins reused as protein1 across many interactions, not a real triple-count problem;
  confirmed by inspecting raw lines directly.)
- [x] Cleaned the old (gene-level) StringDB triples out of Virtuoso before reloading, per
  species graph (`http://purl.agrold.org/graph/species/<taxon>`), scoped via the
  `association/string/` resource prefix (exclusive to StringDB's output in both the old and new
  architecture, so this is safe regardless of what the triples' subjects/objects looked like):
  3 `SPARQL DELETE WHERE` passes per graph (on `RO_0002462`+`RO_0002463`, on `RO_0002461`, on
  `RO_0002436`), run from `gigwa` via `docker exec virtuoso-vmagrold isql 1111 dba rootpwd
  exec="..."` (not `CLEAR GRAPH` -- see [[virtuoso-deployment-quirks]], a per-graph `CLEAR GRAPH`
  livelocked this instance for 48h once at scale). Tested on one small species first
  (`amborella_trichopoda`, taxon 13333, 141,148 old associations) before running across all 40.
- [x] Forced `load_list` to re-register the 40 StringDB files: dumped `DB.DBA.load_list` to a
  file and `grep`-ed client-side for the exact paths (the `LIKE '%...%'` bug --
  [[virtuoso-deployment-quirks]] -- makes server-side filtering unreliable), generated one
  `DELETE FROM DB.DBA.load_list WHERE ll_file = '<exact path>'` per file, ran it via
  `docker exec -i virtuoso-vmagrold isql 1111 dba rootpwd < deletes.sql` (plain SQL one-statement-
  per-line, not SPARQL, so the Turtle `;`-shorthand piping bug doesn't apply here).
- [x] Re-ran `bin/prepare_virtuoso_import.py` then `load.sql` (`docker exec -i
  virtuoso-vmagrold isql 1111 dba rootpwd < load.sql`, from `gigwa`). Confirmed not hung via
  `docker stats virtuoso-vmagrold --no-stream` (high CPU%, growing `BLOCK I/O`) before it
  finished normally. `load_list.ll_error` is `NULL` for all 40 StringDB files -- 0 errors.
- [x] Verified the reloaded data has the new shape: `amborella_trichopoda` (taxon 13333) now has
  187,792 `association/string/`-prefixed associations (vs. 141,148 before -- STRING version
  bumped too), and `RO_0002461`'s subjects are real `http://purl.uniprot.org/uniprot/...` URIs,
  not gene URIs.

### To do

- [ ] Write and test the deferred gene<->protein join query (sketched in the new
  `stringDB.py` module docstring) against real loaded data, e.g.:
  `?gene rdfs:seeAlso ?protein . ?protein obo:RO_0002461 ?assoc . ?assoc obo:RO_0002436 ?partner .`
  -- not yet validated end-to-end against real loaded data.
- [ ] Note (not fixed, out of scope): `riceKB/utils.py`'s `getRDFHeaders()` declares the
  `uniprot:` prefix twice with two different URIs (`identifiers.org` then `purl.uniprot.org`) --
  harmless here since `stringDB.py` uses full IRIs throughout, not the short prefix, but worth
  cleaning up.

## RAP-MSU bridge: direct skos:closeMatch graph (gene-level)

### Context

Today the only RAP<->MSU link in AgroLD is an indirect 2-hop path through OryzaBase
(`riceKB/oryzaBaseParser.py:197-211`): an OryzaBase gene node gets `owl:sameAs res:<RAP_id>` and,
separately, `owl:sameAs res:<MSU_id>` -- no direct RAP<->MSU triple exists, and the link only
exists when OryzaBase happens to know both sides (~40% of RAP genes). This cuts off access to
regulators (PlantTFDB/PlantRegMap) and RiceNet, both keyed by MSU ids, from the ~60% of RAP genes
OryzaBase doesn't bridge.

`riceKB/rapdbMsuMapping.py` is an old, never-wired-in attempt at a direct bridge (hardcoded local
paths, `owl:sameAs` instead of `skos:closeMatch`). `riceKB/utils.py:load_msu_rap_mapping()` is the
one actually in production (via `qtaro_genes`'s `--msu-rap-mapping`), but only to normalize an MSU
locus id to its RAP id *internally* for that one parser -- it never publishes the link as RDF.

Checked `data/rapdb_msu/RAP-MSU.txt.gz` empirically (66,669 lines, tab-separated `RAP_id`,
comma-separated MSU transcript ids or `"None"`):
- 26,631 RAP ids with exactly one MSU transcript; 6,948 with several (alternative splicing).
- 10,161 RAP ids with no MSU match (`MSU_ids == "None"`).
- 22,929 lines with **`RAP_id == "None"`** and a real MSU transcript id -- MSU loci RAP-DB has no
  RAP id for at all. Not a duplicate of the case above; a third, separate category.
- 1,062 MSU loci (transcript suffix stripped) map to **more than one distinct RAP id** -- ruled out
  `owl:sameAs` for this reason (it would force those RAP ids to be mutually identical, which is false).

### Decision

- `res:<RAP_id> skos:closeMatch res:<MSU_gene_id>` (suffix `.N` stripped) at gene level only for
  now -- transcript-level links deferred (see To do).
- Rows where either side is `"None"` produce no `closeMatch` triple, but the RAP id or MSU id that
  exists is still typed as a resource on its own (`rdf:type agrold_vocabulary:Gene`, no link) --
  user wants the ~10,161 MSU-less RAP genes and ~22,929 RAP-less MSU loci visible in the graph even
  without a bridge.
- Not a dedicated generic graph -- loaded into the rice species graph itself
  (`http://purl.agrold.org/graph/species/39947`), same as OryzaBase/QTARO/RiceNet, via
  `RICE_DATASETS` in `bin/prepare_virtuoso_import.py` (user correction: an earlier version of this
  plan used a separate `GENERIC_DATASETS` graph, `http://purl.agrold.org/graph/rap-msu`).
- No dataset-level provenance triples (version/date of the RAP-DB file) -- deferred to the
  pipeline-wide provenance task below, to stay consistent with every other source (none of which
  has one either).

### Done already

- [x] `riceKB/rapdbMsuMapping.py` rewritten (old content was unused, replaced rather than patched):
  `parse_rows()` reads the RAP-MSU file, `convert()` emits the `closeMatch`/typing triples above.
- [x] `rapdb_msu` rule wired into the Snakefile (output `rap_msu.raw.ttl`, validated by the generic
  `validate_turtle` rule into `rap_msu.ttl`) and added to `rule all`'s inputs.
- [x] `"rap_msu.ttl"` added to `RICE_DATASETS` in `bin/prepare_virtuoso_import.py` (not
  `GENERIC_DATASETS` -- see Decision above).
- [x] Tested on the real file end-to-end (not just 20 lines): `snakemake --cores 1 output/rap_msu.ttl`
  on the full 66,669-row `data/rapdb_msu/RAP-MSU.txt.gz`, 0 errors, `rapper` validation clean.
  Counted in ntriples (Turtle's object-list collapsing undercounts on `grep`, same pitfall as
  StringDB above): 43,740 RAP genes typed, 55,801 MSU genes typed (43,740 + 55,801 = 99,541 `rdf:type`
  triples, matches exactly), 34,074 `skos:closeMatch` triples -- consistent with the cardinality
  counts above (33,579 RAP ids with >=1 real MSU match, plus ~495 extra triples from the 476 rows
  whose comma-separated transcripts span more than one distinct MSU gene, not just splice variants
  of one).
- [x] 3 control SPARQL queries written (`bin/sparql/rap_msu_control_{interval,planttfdb,ricenet}.sql`)
  against the real schema (FALDO structure confirmed in `ensembl_rdf/rdf_converter_ensembl_db.py`,
  PlantTFDB/RiceNet predicates confirmed in `riceKB/plantTFDB.py`/`riceNetV2.py`).
- [x] Loaded `output/rap_msu.ttl` into Virtuoso (`species/39947` graph): symlinked into
  `/projects/xxl/agrold/virtuoso_import/species_39947/rap_msu.ttl`, `ld_dir()`/`rdf_loader_run()`
  scoped to just this one file (not a full `load.sql` regeneration), `load_list.ll_error` is `NULL`.
- [x] Ran the 3 control queries against real loaded data:
  - Interval query: 29 genes returned (matches the expected count), **23**/29 bridged via
    `skos:closeMatch`, 6 not (`Os01g0128250`, `Os01g0129550`, `Os01g0130100`, `Os01g0130500`,
    `Os01g0131450`, `Os01g0132050` -- miscounted as 5/24 in an earlier pass, caught by a second
    reviewer) -- confirms the chromosome-URI assembly-segment assumption was correct, no longer a
    caveat.
  - PlantTFDB query: `Os08g0509600` -> `LOC_Os08g39890`, the exact pair given as an example in the
    original design prompt -- bridge confirmed working for PlantTFDB (gene-level MSU id, as assumed).
  - RiceNet query: first pass wrongly checked only `obo:INO_0000231` (coexpression) and returned 0,
    read as "no RiceNet data for this gene" -- wrong, `riceKB/riceNetV2.py` uses a *different*
    predicate per network (`goldStandard` -> `obo:RO_0002434`, `coexpression` -> `obo:INO_0000231`,
    `ppi` -> `obo:RO_0002328`, `phylogenetic` -> `obo:SO_0000857`, `geneNeighborhood` ->
    `obo:RO_0002220`). `rap_msu_control_ricenet.sql` fixed to check all 5 via `VALUES`/`UNION`
    (`RO_0002434` is also the one network written as a direct, unreified triple, unlike the other
    4). This in turn surfaced a real data bug -- see the RiceNet contamination section below:
    `LOC_Os08g39890`'s 2 "neighbors" first found under `RO_0002220` turned out to be mislabeled
    `coexpression` data, not real `geneNeighborhood`; after cleanup the same 2 genes
    (`LOC_Os03g13200`, `LOC_Os03g51180`) now correctly show up under `INO_0000231` instead.

### To do

- [ ] Verify whether PlantTFDB/PlantRegMap actually key some data at MSU transcript level (not just
  gene level) for *other* genes -- only confirmed gene-level for this one example so far.

## RiceNet: coexpression/ppi/phylogenetic were loaded as geneNeighborhood (RO_0002220), fixed

### Context

Surfaced while control-testing the RAP-MSU bridge against real RiceNet data. `riceKB/riceNetV2.py`
writes a different predicate per network (`goldStandard` -> `obo:RO_0002434`, unreified, no score;
`coexpression` -> `obo:INO_0000231`; `ppi` -> `obo:RO_0002328`; `phylogenetic` -> `obo:SO_0000857`;
`geneNeighborhood` -> `obo:RO_0002220`; the last 4 reified with `associationValue`/
`associationTarget`), and the current Snakefile rules call the right subcommand for each. But
`output/ricenet_{coexpression,ppi,phylogenetic}.ttl`, dated 2026-12-03 (shortly after the Snakefile
was wired in commit `708c70a`), all contained `obo:RO_0002220` instead of their own predicate --
most likely generated by running the `gene-neighborhood` subcommand against all three input files by
mistake during manual testing, before the Snakefile existed to pin the right subcommand per rule.
Confirmed by cross-checking association-resource URIs across all 4 files: GN and the union of the
other 3 overlap on only 4 URIs out of ~1.84M, so this isn't ambiguous naming -- it's the wrong
network's data loaded under the wrong predicate.

This had real consequences on the RiceNet control query (see the RAP-MSU bridge section above):
`Os08g0509600`/`LOC_Os08g39890`'s 2 "geneNeighborhood neighbors" (`LOC_Os03g13200`,
`LOC_Os03g51180`) were entirely `coexpression` data mislabeled as `RO_0002220` -- the gene has 0
real geneNeighborhood neighbors. The loaded graph's `RO_0002220` count (~1.76M, reported by a
second reviewer on claude.ai) was ~490k genuine `geneNeighborhood` triples plus ~1.27M contamination
from the mislabeled `coexpression` (1,194,360), `phylogenetic` (76,000) and `ppi` (344) files.

### Done already

- [x] Regenerated the 3 files via the Snakefile's own rules (`snakemake --cores 4 --configfile
  config.yaml --keep-going output/ricenet_{gold_standard,coexpression,ppi,phylogenetic,
  gene_neighborhood}.ttl`), confirmed each now uses its correct predicate (spot-checked the first
  data triple of each file).
- [x] Reloaded the 3 corrected files into Virtuoso (`species/39947`), same scoped `ld_dir()`/
  `rdf_loader_run()` pattern as `rap_msu.ttl` (delete the stale `load_list` row first, since
  `ld_dir()` dedups by path and would otherwise skip re-registering an already-loaded file even
  though its content changed).
- [x] Cleaned the ~1.27M contaminated `RO_0002220` triples out of the graph: `DELETE WHERE { ?g
  obo:RO_0002220 ?a . ?g obo:RO_0002328 ?a }` (and the `INO_0000231`/`SO_0000857` equivalents),
  which exactly targets associations now reachable under both the wrong and the correct predicate
  -- the real `geneNeighborhood` associations never collide with the other networks' association
  URIs (confirmed: only 4 coincidental collisions out of ~1.84M). Ran smallest-to-largest (`ppi`
  344, `phylogenetic` 76k, `coexpression` 1,194,360 split into 12 per-chromosome `FILTER`ed deletes),
  watching `docker stats` throughout -- no livelock, each chunk completed in seconds.
- [x] Verified: the specific stale triple (`LOC_Os01g01010 RO_0002220
  association/LOC_Os01g01010_LOC_Os01g06550_1830`) is gone, the equivalent `INO_0000231` triple is
  present, and `LOC_Os08g39890` now has 0 `RO_0002220` neighbors and 2 `INO_0000231` ones
  (`LOC_Os03g13200`, `LOC_Os03g51180`) -- the control query's earlier "2 geneNeighborhood neighbors"
  claim was wrong and has been retracted to the second reviewer.

### To do

- [ ] Re-verify the total `RO_0002220` count is now close to the genuine ~490k (not done with an
  exact `COUNT` -- see [[virtuoso-deployment-quirks]] on why `COUNT(*)` over a large graph is
  avoided here; spot-checks above are the only verification so far).
- [ ] `rap_msu_control_ricenet.sql`'s header comment still says "scored ~1.7" for `RO_0002220`
  examples that were actually contamination -- rewrite once the real `geneNeighborhood` score range
  is sampled from clean data.

## Add dataset-level provenance (version/date) across the pipeline

Surfaced while designing the RAP-MSU bridge above: no source in this pipeline currently records
*when*/*which version* of its input file was used as RDF (no `void:`/`pav:`/`prov:` vocabulary
anywhere in `riceKB/`) -- just a date baked into the downloaded filename, informally. User wants
this addressed in a later pipeline version, not per-source ad hoc. Needs a design decision (e.g.
one `pav:version`/`dcterms:date` statement per named graph, via a small generic step
`prepare_virtuoso_import.py` or the Snakefile could apply uniformly) before any source adopts it.

## riceKB/utils.py:load_msu_rap_mapping() doesn't filter RAP_id=="None" rows

Found while checking `data/rapdb_msu/RAP-MSU.txt.gz`'s cardinalities for the RAP-MSU bridge task
above: the function (lines 176-198) only skips a row when `msu_field == 'None'`, never checks
`rap_id == 'None'`. 22,929 of the file's 66,669 rows have `RAP_id == "None"` with a real MSU
transcript id (MSU loci RAP-DB has no RAP id for) -- for every one of those, the function currently
returns `mapping[<msu_transcript>] = "None"` (the literal string, not Python's `None`), since
nothing filters this case out. Only consumer so far is `qtaro_genes`'s `--msu-rap-mapping`; not
confirmed whether it ever actually hits one of these 22,929 transcripts in practice, so impact is
unverified, not necessarily zero. Not fixed yet, no user decision on it beyond tracking it here.

## riceKB/oryzaBaseParser.py:220: SIO_010078 type mismatch

`oryzaBaseParser.py:220` emits `sio:SIO_010078` (encodes) with a literal object (a protein name
string), but the schema declares it as `owl:ObjectProperty`, and
`bin/sparql/encodes_from_orderedLocusName.sql` (see the first task in this file) uses the same
predicate with protein IRIs. Flagged by the advisor during the qtaro/oryzabase rebuild
investigation (2026-12-14); not fixed yet, no user decision on which side is wrong.
