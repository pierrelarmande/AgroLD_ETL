import argparse
import re

import pandas as pd

from riceKB.globalVars import *
from riceKB.utils import *

'''
Created on Dec, 2026
Converts the Rice_Expression pipeline's TENOR differential-expression
results (limma on log2-TPM; see Rice_Expression/Snakefile, a separate
pipeline from AgroLD_ETL) to RDF.

Rice_Expression groups samples by (BioProject, tissue, PECO exposure term)
rather than by TENOR's own coarser "Dataset" label, since two different SRA
studies were found sharing one Dataset label. Real OBO terms (PO for
tissue, PECO for experimental condition) are reused as-is from the TENOR
table; the relations connecting them (gene -> DE record, DE record ->
contrast, contrast -> tissue/condition) are agrold_vocabulary terms, like
associationValue/associationTarget in riceNetV2.py, since no suitable
external ontology relation for "differentially expressed in" was found.

@author: larmande
'''
__author__ = "larmande"

CONTROL_PECO_TERM = "control exposure (PECO:0001062)"
OBO_TERM_PATTERN = re.compile(r"\((PO|PECO):(\d{7})\)$")


def obo_code(term: str) -> str:
    """"root (PO:0009005)" -> "PO_0009005", the OBO IRI local name.

    Raises ValueError on anything that doesn't match the expected
    "<label> (<ONTOLOGY>:<7 digits>)" shape, rather than silently emitting
    a malformed IRI.
    """
    match = OBO_TERM_PATTERN.search(term.strip())
    if not match:
        raise ValueError(f"unexpected PO/PECO term format: {term!r}")
    return f"{match.group(1)}_{match.group(2)}"


def term_label(term: str) -> str:
    """"root (PO:0009005)" -> "root"."""
    return term.rsplit("(", 1)[0].strip()


def contrast_local_name(contrast_id: str) -> str:
    """Sanitize a contrast_id (which contains ":" from its PO/PECO codes)
    into a safe URI path segment."""
    return contrast_id.replace(":", "_")


def write_contrast(rdf_writer, contrast_local: str, bioproject: str, tissue_term: str, treatment_term: str) -> None:
    label = (
        f"{term_label(treatment_term)} vs control, {term_label(tissue_term)}, {bioproject} (TENOR)"
    )
    buffer = "<" + base_resource_uri + "expression_contrast/" + contrast_local + ">\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "ExpressionContrast" + " , "
    buffer += obo_ns + "STATO_0000290" + " ;\n"  # "contrast" (OLS/STATO, verified)
    buffer += "\t" + base_vocab_ns + "bioProject" + "\t" + bioproject_ns + bioproject + " ;\n"
    buffer += "\t" + base_vocab_ns + "tissue" + "\t" + obo_ns + obo_code(tissue_term) + " ;\n"
    buffer += "\t" + base_vocab_ns + "treatmentCondition" + "\t" + obo_ns + obo_code(treatment_term) + " ;\n"
    buffer += "\t" + base_vocab_ns + "controlCondition" + "\t" + obo_ns + obo_code(CONTROL_PECO_TERM) + " ;\n"
    buffer += "\t" + rdfs_ns + "label" + "\t" + '"' + label.replace('"', "'") + '" .\n\n'
    rdf_writer.write(buffer)


def write_bioproject(rdf_writer, bioproject: str) -> None:
    buffer = bioproject_ns + bioproject + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + obo_ns + "NCIT_C175890" + " .\n\n"  # "BioProject Accession Number" (OLS/NCIT, verified)
    rdf_writer.write(buffer)


def write_gene_expressed_in_tissue(rdf_writer, gene_id: str, tissue_term: str) -> None:
    buffer = "<" + base_resource_uri + gene_id + ">"
    buffer += "\t" + obo_ns + "RO_0002206" + "\t"  # "expressed in" (RO, verified)
    buffer += obo_ns + obo_code(tissue_term) + " .\n\n"
    rdf_writer.write(buffer)


def write_de_record(rdf_writer, contrast_local: str, gene_id: str, log_fc: float, adj_pvalue: float) -> None:
    record_uri = "<" + base_resource_uri + "differential_expression/" + contrast_local + "_" + gene_id + ">"

    buffer = "<" + base_resource_uri + gene_id + ">"
    buffer += "\t" + base_vocab_ns + "hasDifferentialExpression" + "\t"
    buffer += record_uri + " .\n\n"

    buffer += record_uri + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "DifferentialExpressionRecord" + " , "
    buffer += sio_ns + "SIO_001078" + " ;\n"  # "differential gene expression ratio" (OLS, verified)
    buffer += "\t" + base_vocab_ns + "expressionContrast" + "\t"
    buffer += "<" + base_resource_uri + "expression_contrast/" + contrast_local + "> ;\n"
    buffer += "\t" + base_vocab_ns + "logFoldChange" + "\t" + '"' + str(log_fc) + '"^^xsd:float ;\n'
    buffer += "\t" + base_vocab_ns + "adjustedPValue" + "\t" + '"' + str(adj_pvalue) + '"^^xsd:double .\n\n'
    rdf_writer.write(buffer)


def differentialExpression(
    de_results_csv: str,
    manifest_csv: str,
    outfile: str,
    max_adj_pvalue: float,
    min_abs_logfc: float,
) -> None:
    manifest = pd.read_csv(manifest_csv)
    if manifest["contrast_id"].duplicated().any():
        raise ValueError("duplicate contrast_id in manifest, expected one row per contrast")
    contrasts = {row.contrast_id: row for row in manifest.itertuples()}

    de_results = pd.read_csv(de_results_csv).rename(columns={"adj.P.Val": "adj_p_val"})
    significant = de_results[
        (de_results["adj_p_val"] < max_adj_pvalue) & (de_results["logFC"].abs() > min_abs_logfc)
    ]

    with open(outfile, "w") as rdf_writer:
        rdf_writer.write(str(getRDFHeaders()))

        written_contrasts = set()
        written_bioprojects = set()
        written_gene_tissue = set()
        nb_records = 0
        for row in significant.itertuples():
            contrast_local = contrast_local_name(row.contrast_id)
            manifest_row = contrasts[row.contrast_id]

            if contrast_local not in written_contrasts:
                if manifest_row.bioproject not in written_bioprojects:
                    write_bioproject(rdf_writer, manifest_row.bioproject)
                    written_bioprojects.add(manifest_row.bioproject)
                write_contrast(
                    rdf_writer,
                    contrast_local,
                    manifest_row.bioproject,
                    manifest_row.tissue,
                    manifest_row.treatment_peco_term,
                )
                written_contrasts.add(contrast_local)

            gene_tissue_key = (row.gene_id, obo_code(manifest_row.tissue))
            if gene_tissue_key not in written_gene_tissue:
                write_gene_expressed_in_tissue(rdf_writer, row.gene_id, manifest_row.tissue)
                written_gene_tissue.add(gene_tissue_key)

            write_de_record(rdf_writer, contrast_local, row.gene_id, row.logFC, row.adj_p_val)
            nb_records += 1

        print(f"{nb_records} differential-expression records across {len(written_contrasts)} contrasts")


def main():
    parser = argparse.ArgumentParser(
        description="Convert the Rice_Expression TENOR differential-expression results to RDF."
    )
    parser.add_argument("de_results_csv", help="tenor_de_results.csv from the Rice_Expression pipeline")
    parser.add_argument("manifest_csv", help="tenor_contrasts_manifest.csv from the Rice_Expression pipeline")
    parser.add_argument("output_file", help="output Turtle file")
    parser.add_argument("--max-adj-pvalue", type=float, default=0.05)
    parser.add_argument("--min-abs-logfc", type=float, default=1.0)
    args = parser.parse_args()
    differentialExpression(
        args.de_results_csv, args.manifest_csv, args.output_file, args.max_adj_pvalue, args.min_abs_logfc
    )


if __name__ == "__main__":
    main()
