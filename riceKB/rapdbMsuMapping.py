#!/usr/bin/env python
"""
Created on Dec, 2026
The rapdbMsuMapping module is created as part of the AgroLD/RiceKB project.

This module converts RAP-DB's RAP<->MSU gene id cross-reference
(https://rapdb.dna.affrc.go.jp/download/archive/, file "RAP-MSU_<date>.txt.gz")
to RDF: a direct skos:closeMatch bridge between a RAP (IRGSP) gene id and
the MSU (TIGR) gene id(s) it corresponds to, at gene level.

Input (tab-separated, no header):
    <RAP_id>\t<MSU_id>[,<MSU_id>...]
    e.g. Os01g0100100\tLOC_Os01g01010.1,LOC_Os01g01010.2
RAP_id or the MSU field (but never both, confirmed on a real file) can be
the literal string "None":
    Os01g0100300\tNone                     -- RAP-DB has no MSU match for this RAP gene
    None\tLOC_Os01g01090.1                 -- an MSU locus RAP-DB has no RAP id for at all

skos:closeMatch is used instead of owl:sameAs: checked empirically against
a real release of this file, 1,062 MSU genes (transcript suffix stripped)
correspond to more than one distinct RAP id, which owl:sameAs can't express
without forcing those RAP ids to be mutually identical (false). A RAP id
can likewise correspond to more than one distinct MSU gene, not just to
several transcripts of the same one (476 of 6,948 multi-transcript rows).

Every RAP/MSU gene id mentioned -- matched or not -- is also typed
agrold_vocabulary:Gene, so a "None"-sided row's id is still visible in the
graph rather than silently dropped.

No dataset-level provenance (RAP-DB file version/date) is recorded here --
deferred to a later, pipeline-wide provenance mechanism (see TODO.md),
to stay consistent with every other source, none of which has one either.
"""
import argparse
import gzip
import re
from riceKB.globalVars import *
from riceKB.utils import getRDFHeaders


def parse_rows(infile):
    """Yields (rap_id, [msu_gene_id, ...]) per line of the RAP-MSU file --
    rap_id is None for a "None"-RAP-id row; the MSU gene list has its
    transcript suffix (".N") stripped and is deduplicated, preserving the
    order transcripts first appear in.
    """
    opener = gzip.open if infile.endswith('.gz') else open
    with opener(infile, 'rt') as f:
        for line in f:
            rap_id, msu_field = line.rstrip('\n').split('\t')
            msu_genes = []
            seen = set()
            if msu_field != 'None':
                for msu_id in msu_field.split(','):
                    gene = re.sub(r'\.\d+$', '', msu_id)
                    if gene not in seen:
                        seen.add(gene)
                        msu_genes.append(gene)
            yield (None if rap_id == 'None' else rap_id), msu_genes


def convert(infile, output_file, limit=None):
    with open(output_file, 'w', encoding='utf-8') as out:
        out.write(getRDFHeaders())
        for n, (rap_id, msu_genes) in enumerate(parse_rows(infile)):
            if limit is not None and n >= limit:
                break
            if rap_id is not None and rap_pattern.match(rap_id):
                out.write(f"<{base_resource_uri}{rap_id}>\n\t{rdf_ns}type\t{base_vocab_ns}Gene .\n\n")
            for gene in msu_genes:
                if not tigr_pattern.match(gene):
                    continue
                out.write(f"<{base_resource_uri}{gene}>\n\t{rdf_ns}type\t{base_vocab_ns}Gene .\n\n")
                if rap_id is not None and rap_pattern.match(rap_id):
                    out.write(
                        f"<{base_resource_uri}{rap_id}>\n\t{skos_ns}closeMatch\t<{base_resource_uri}{gene}> .\n\n")


def main():
    parser = argparse.ArgumentParser(
        description="Convert RAP-DB's RAP<->MSU gene id cross-reference to a skos:closeMatch RDF bridge.")
    parser.add_argument("infile", help="RAP-MSU.txt(.gz), tab-separated RAP_id/MSU_ids")
    parser.add_argument("output_file", help="output Turtle file")
    parser.add_argument("--limit", type=int, default=None,
                         help="convert only the first N rows (for testing)")
    args = parser.parse_args()
    convert(args.infile, args.output_file, limit=args.limit)


if __name__ == "__main__":
    main()
