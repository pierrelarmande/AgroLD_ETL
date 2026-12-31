import argparse

import pandas as pd

from riceKB.globalVars import *
from riceKB.utils import *

'''
Created on Dec, 2026
Converts the Rice_Expression pipeline's TENOR expression-level groups
(median TPM/percentile rank per gene per (BioProject, PO-code-set,
PECO-code-set) group; see Rice_Expression/Snakefile, a separate pipeline
from AgroLD_ETL) to RDF.

This was originally meant to convert the raw per-sample normalized matrix,
but at 29,868 genes x 11,687 samples that is ~349M cells -- too large to
load as dense per-sample triples. This instead loads one median value per
gene per TENOR experimental-condition group (90 groups, ~2.7M gene x group
rows before filtering), which still answers the original "is gene A more
expressed than gene B in this condition" question via the median
percentile rank, at a manageable scale.

Group keys use the FULL set of PO/PECO codes found on a sample (some
samples carry several of each), not just one term, to avoid silently
conflating different experimental setups -- see
scripts/build_tenor_expression_groups.py in Rice_Expression.

PECO codes split into two agrold_vocabulary relations depending on their
position in PECO's own class hierarchy (verified via OLS ancestors, not
guessed): descendants of PECO_0001001 ("plant exposure", e.g. cadmium,
control) go through plantExposure; descendants of PECO_0007231 ("plant
study condition", e.g. growth chamber, greenhouse, field) go through
plantStudyCondition.

@author: larmande
'''
__author__ = "larmande"

PECO_STUDY_CONDITION_CODES = {"0007248", "0007256", "0007269"}
PECO_EXPOSURE_CODES = {
    "0001004", "0001006", "0001018", "0001038", "0001046", "0001054", "0001062",
    "0007048", "0007049", "0007067", "0007069", "0007080", "0007105", "0007172",
    "0007249", "0007257", "0007332", "0007404", "0007405",
}


def peco_predicate(code: str) -> str:
    """The agrold_vocabulary relation for a PECO code, chosen by its
    position in PECO's own class hierarchy (OLS-verified ancestors, not
    guessed): plant exposure vs. plant study condition. Raises on any code
    outside this TENOR-derived whitelist, rather than guessing a bucket.
    """
    if code in PECO_STUDY_CONDITION_CODES:
        return "plantStudyCondition"
    if code in PECO_EXPOSURE_CODES:
        return "plantExposure"
    raise ValueError(f"unrecognized PECO code {code!r}, not in either known category")


def split_codes(value: str) -> list:
    return value.split(";") if value else []


def group_label(bioproject: str, po_codes: list, peco_codes: list) -> str:
    parts = [f"PO:{code}" for code in po_codes] + [f"PECO:{code}" for code in peco_codes]
    return f"{', '.join(parts)}, {bioproject} (TENOR)"


def write_bioproject(rdf_writer, bioproject: str) -> None:
    buffer = bioproject_ns + bioproject + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + obo_ns + "NCIT_C175890" + " .\n\n"  # "BioProject Accession Number" (OLS/NCIT, verified)
    rdf_writer.write(buffer)


def write_group(
    rdf_writer, group_id: str, bioproject: str, po_codes: list, peco_codes: list, n_samples: int
) -> None:
    buffer = "<" + base_resource_uri + "expression_group/" + group_id + ">\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "ExpressionGroup" + " ;\n"
    buffer += "\t" + base_vocab_ns + "bioProject" + "\t" + bioproject_ns + bioproject + " ;\n"
    for po_code in po_codes:
        buffer += "\t" + base_vocab_ns + "tissue" + "\t" + obo_ns + "PO_" + po_code + " ;\n"
    for peco_code in peco_codes:
        buffer += "\t" + base_vocab_ns + peco_predicate(peco_code) + "\t" + obo_ns + "PECO_" + peco_code + " ;\n"
    buffer += "\t" + base_vocab_ns + "sampleCount" + "\t" + '"' + str(n_samples) + '"^^xsd:integer ;\n'
    buffer += "\t" + rdfs_ns + "label" + "\t" + '"' + group_label(bioproject, po_codes, peco_codes) + '" .\n\n'
    rdf_writer.write(buffer)


def write_gene_expressed_in_tissue(rdf_writer, gene_id: str, po_code: str) -> None:
    buffer = "<" + base_resource_uri + gene_id + ">"
    buffer += "\t" + obo_ns + "RO_0002206" + "\t"  # "expressed in" (RO, verified)
    buffer += obo_ns + "PO_" + po_code + " .\n\n"
    rdf_writer.write(buffer)


def write_expression_record(
    rdf_writer, group_id: str, gene_id: str, median_tpm: float, median_percentile_rank: float
) -> None:
    record_uri = "<" + base_resource_uri + "expression_level/" + group_id + "_" + gene_id + ">"

    buffer = "<" + base_resource_uri + gene_id + ">"
    buffer += "\t" + base_vocab_ns + "hasExpressionLevel" + "\t"
    buffer += record_uri + " .\n\n"

    buffer += record_uri + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "ExpressionLevelRecord" + " , "
    buffer += sio_ns + "SIO_001077" + " ;\n"  # "gene expression value" (OLS, verified)
    buffer += "\t" + base_vocab_ns + "expressionGroup" + "\t"
    buffer += "<" + base_resource_uri + "expression_group/" + group_id + "> ;\n"
    buffer += "\t" + base_vocab_ns + "medianTpm" + "\t" + '"' + str(median_tpm) + '"^^xsd:float ;\n'
    buffer += "\t" + base_vocab_ns + "medianPercentileRank" + "\t" + '"' + str(median_percentile_rank) + '"^^xsd:float .\n\n'
    rdf_writer.write(buffer)


def expressionLevels(
    results_csv: str,
    manifest_csv: str,
    outfile: str,
    min_median_tpm: float,
) -> None:
    manifest = pd.read_csv(manifest_csv, keep_default_na=False)
    if manifest["group_id"].duplicated().any():
        raise ValueError("duplicate group_id in manifest, expected one row per group")
    groups = {row.group_id: row for row in manifest.itertuples()}

    results = pd.read_csv(results_csv)
    significant = results[results["median_tpm"] >= min_median_tpm]

    with open(outfile, "w") as rdf_writer:
        rdf_writer.write(str(getRDFHeaders()))

        written_groups = set()
        written_bioprojects = set()
        written_gene_tissue = set()
        nb_records = 0
        for row in significant.itertuples():
            group_row = groups[row.group_id]
            po_codes = split_codes(group_row.po_codes)
            peco_codes = split_codes(group_row.peco_codes)

            if row.group_id not in written_groups:
                if group_row.bioproject not in written_bioprojects:
                    write_bioproject(rdf_writer, group_row.bioproject)
                    written_bioprojects.add(group_row.bioproject)
                write_group(rdf_writer, row.group_id, group_row.bioproject, po_codes, peco_codes, group_row.n_samples)
                written_groups.add(row.group_id)

            for po_code in po_codes:
                gene_tissue_key = (row.gene_id, po_code)
                if gene_tissue_key not in written_gene_tissue:
                    write_gene_expressed_in_tissue(rdf_writer, row.gene_id, po_code)
                    written_gene_tissue.add(gene_tissue_key)

            write_expression_record(rdf_writer, row.group_id, row.gene_id, row.median_tpm, row.median_percentile_rank)
            nb_records += 1

        print(f"{nb_records} expression-level records across {len(written_groups)} groups")


def main():
    parser = argparse.ArgumentParser(
        description="Convert the Rice_Expression TENOR per-group expression levels to RDF."
    )
    parser.add_argument("results_csv", help="tenor_expression_by_group.csv from the Rice_Expression pipeline")
    parser.add_argument(
        "manifest_csv", help="tenor_expression_groups_manifest.csv from the Rice_Expression pipeline"
    )
    parser.add_argument("output_file", help="output Turtle file")
    parser.add_argument("--min-median-tpm", type=float, default=1.0)
    args = parser.parse_args()
    expressionLevels(args.results_csv, args.manifest_csv, args.output_file, args.min_median_tpm)


if __name__ == "__main__":
    main()
