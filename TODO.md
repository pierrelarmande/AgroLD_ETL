# TODO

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
