#!/usr/bin/env python
'''
Created on June 8, 2020
The stringDB module is created as part of the AgroLD project.

This module contains Parsers, RDF converters and generic functions for handling StringDB data

Input (from https://string-db.org/cgi/download, per species taxon id):
    <taxon_id>.protein.aliases.v<version>.txt  (tab-separated, header row)
        #string_protein_id  alias        source
        3702.A0A0A7EPL0     AT1G08910    KEGG_KEGGID_SHORT
    <taxon_id>.protein.links.v<version>.txt    (space-separated, header row)
        protein1          protein2          combined_score
        3702.A0A0A7EPL0   3702.Q8GYL6       231

The interaction is emitted directly on STRING's own protein identity, as a
UniProt accession, NOT resolved to a gene locus id here -- an earlier
version tried to resolve to a gene via the aliases file's KEGG_KEGGID_SHORT
or UniProt_GN_OrderedLocusNames columns, but neither exists at all for
several AgroLD species (confirmed: barley, bread wheat, ...), and even
where one does, matching it to the real Ensembl gene stable id depends on
a casing convention that isn't consistent across species (confirmed:
Arabidopsis's KEGG_KEGGID_SHORT value matches, e.g. "AT2G02440", but its
UniProt_GN_OrderedLocusNames one doesn't, e.g. "At2g02440" -- the two
sources agree on content but disagree on casing for every shared protein
checked). Resolving protein->gene this way turned out fragile per species
and easy to get silently wrong.

Ensembl's own xref conversion already links every gene to its UniProt
accession(s) via rdfs:seeAlso (http://purl.uniprot.org/uniprot/<accession>),
independently of whatever this module's own alias-column lookups found --
confirmed present even for species with neither KEGG_KEGGID_SHORT nor
UniProt_GN_OrderedLocusNames (e.g. barley: 46,076 such links). So the
gene<->protein join is left to a SPARQL query against that already-loaded
data instead of being baked in here, e.g.:

    SELECT ?gene ?partner WHERE {
      ?gene rdfs:seeAlso ?protein .
      ?protein obo:RO_0002461 ?association .
      ?association obo:RO_0002436 ?partner .
    }

STRING's own protein id (the aliases/links files' id, taxon prefix
stripped, e.g. "A0A0A7EPL0") is itself a valid UniProt accession for the
vast majority of proteins (confirmed against real STRING data: rice,
barley), even where the aliases file has no UniProt_AC row naming it
explicitly. Some proteins additionally have one or more UniProt_AC alias
rows for a *different* accession (a secondary/merged UniProt accession for
the same entry, e.g. STRING id "A0A0P0V4R0" also aliased to "B9EXU8",
"Q0JLK8" and "Q5ZD38") -- which one, if any, Ensembl's own xref happens to
cite for a given gene isn't predictable from here, so every known
accession for a protein (its own id plus every UniProt_AC alias row) gets
an RO_0002462/RO_0002463 statement, not just one.

#TODO:
    1) Add documentation
    2) Fix Gramene record trailing space in the parser, now it is being handled in the RDF converter
    3) better Error handling
@author: venkatesan

'''
import argparse
import sys
from riceKB.globalVars import *
from riceKB.utils import *


def load_uniprot_accessions(infile, taxon_id):
    """{string protein id (taxon prefix stripped): set of UniProt accessions
    named for it in the aliases file's UniProt_AC rows}. A protein with no
    such row at all is simply absent here -- see accession_candidates,
    which also considers the protein's own id (see this module's docstring
    for why).
    """
    prefix = taxon_id + "."
    accessions = {}
    with open(infile, 'r', encoding='utf-8') as f:
        next(f)  # header: #string_protein_id  alias  source
        for line in f:
            protein_id, alias, alias_source = line.rstrip("\n").split("\t")
            if alias_source != "UniProt_AC":
                continue
            if not protein_id.startswith(prefix):
                continue
            accessions.setdefault(protein_id[len(prefix):], set()).add(alias)
    return accessions


def accession_candidates(uniprot_accessions, protein_id):
    """Every UniProt accession a STRING protein id could plausibly be
    cross-referenced under elsewhere (e.g. Ensembl's own xref) -- its own
    id plus any UniProt_AC alias row(s) for it. See this module's docstring.
    """
    return {protein_id} | uniprot_accessions.get(protein_id, set())


def RDFConverter(links_file, uniprot_accessions, taxon_id, output_file, min_score):
    prefix = taxon_id + "."
    rdf_writer = open(output_file, "w")
    rdf_writer.write(str(getRDFHeaders()))

    line_number = 0
    emitted = 0
    skipped_low_score = 0
    skipped_wrong_taxon = 0

    print("************* RDF conversion begins***********\n")
    with open(links_file, 'r', encoding='utf-8') as f:
        next(f)  # header: protein1 protein2 combined_score
        for line in f:
            line_number += 1
            protein1, protein2, score = line.split()

            # Checked first and cheaply (int compare, no dict lookup yet) since
            # it drops the bulk of rows -- STRING's own authors call >=800
            # ("high confidence") the threshold worth keeping; below that the
            # network is dominated by low-confidence/textmining-only edges.
            if int(score) < min_score:
                skipped_low_score += 1
                continue

            if not (protein1.startswith(prefix) and protein2.startswith(prefix)):
                skipped_wrong_taxon += 1
                continue

            id1, id2 = protein1[len(prefix):], protein2[len(prefix):]
            accessions1 = accession_candidates(uniprot_accessions, id1)
            accessions2 = accession_candidates(uniprot_accessions, id2)

            association = base_resource_uri + "association/string/" + id1 + "_" + id2 + "_" + score
            buffer = ''
            for acc in sorted(accessions1):
                buffer += "<" + uniprot + acc + ">" + "\t" + obo_ns + "RO_0002461" + "\t\t" + \
                          "<" + association + "> .\n"
            buffer += "\n<" + association + ">\n"
            buffer += "\t" + rdf_ns + "value" + "\t" + "\"" + score + "\"^^xsd:integer ;\n"
            buffer += "\t" + obo_ns + "RO_0002462" + "\t" + "<" + string_uri + protein1 + "> ;\n"
            buffer += "\t" + obo_ns + "RO_0002463" + "\t" + "<" + string_uri + protein2 + "> .\n\n"
            for acc in sorted(accessions2):
                buffer += "<" + association + ">" + "\t" + obo_ns + "RO_0002436" + "\t" + \
                          "<" + uniprot + acc + "> .\n"
            buffer += "\n"
            rdf_writer.write(buffer)
            emitted += 1

    print("*************** StringDB RDF conversion completed ************\n")
    print(f"{line_number} rows read, {emitted} interactions written, "
          f"{skipped_low_score} skipped (combined_score below --min-score {min_score}), "
          f"{skipped_wrong_taxon} skipped (taxon id in file doesn't match --taxon-id)",
          file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Convert a STRING protein-protein association network "
                    "to RDF, on STRING's own protein identity (as a UniProt "
                    "accession) -- see this module's docstring for why "
                    "gene resolution is left to a SPARQL query instead of "
                    "being done here.")
    parser.add_argument("aliases_file", help="<taxon_id>.protein.aliases.v*.txt")
    parser.add_argument("links_file", help="<taxon_id>.protein.links.v*.txt")
    parser.add_argument("output_file", help="output Turtle file")
    parser.add_argument("--taxon-id", required=True,
                        help="NCBI taxon id of the species this data is for "
                             "(e.g. 3702 for Arabidopsis thaliana) -- also "
                             "the prefix STRING puts on every protein id in "
                             "both input files")
    parser.add_argument("--min-score", type=int, default=800,
                        help="minimum combined_score to keep (0-999, default "
                             "800 -- STRING's own 'high confidence' cutoff); "
                             "lower it to include medium-confidence edges, "
                             "at the cost of a much larger output")
    args = parser.parse_args()

    uniprot_accessions = load_uniprot_accessions(args.aliases_file, args.taxon_id)
    RDFConverter(args.links_file, uniprot_accessions, args.taxon_id, args.output_file, args.min_score)


if __name__ == "__main__":
    main()
