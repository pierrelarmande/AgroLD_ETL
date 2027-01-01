import argparse
from collections import defaultdict

import pandas as pd

from riceKB.globalVars import *
from riceKB.tenorDifferentialExpression import contrast_local_name
from riceKB.utils import *

'''
Created on Jan, 2027
Converts the Rice_Expression pipeline's TENOR WGCNA coexpression modules
(see Rice_Expression/scripts/run_wgcna_tenor.R and
validate_wgcna_tenor.R, a separate pipeline from AgroLD_ETL) to RDF.

Only records judged significant by the validation script's own
thresholds are loaded, same convention as tenorDifferentialExpression.py
and tenorExpressionLevels.py: this is a knowledge graph, not a dump of
every raw statistical test.

The grey module (label "0"/"ME0", WGCNA's catch-all for unassigned
genes) is never emitted as a CoexpressionModule: it isn't a real
coexpression module, so treating it as one would be misleading.

No SIO/STATO term was found that exactly matches "coexpression module",
"module-trait correlation record" or "differential-expression enrichment
record" (checked, not guessed), so these use plain agrold_vocabulary
classes, same fallback as tenorDifferentialExpression.py's gene->tissue
relation.

studySpecificModule/dominantBioProject flag a module whose strongest
BioProject-trait correlation (|bicor|) exceeds both its strongest
PO/PECO-trait correlation and 0.5, over ALL module-trait correlations
computed (not just the significant ones loaded as records) -- so a user
of AgroLD doesn't mistake a single-study signature for a universal rice
mechanism.

@author: larmande
'''
__author__ = "larmande"

GREY_MODULE = "0"
STUDY_SPECIFIC_MIN_BICOR = 0.5


def strip_me_prefix(module_label: str) -> str:
    """"ME13" -> "13", matching the bare numeric labels used by
    module_assignment.csv/hub_genes.csv/de_enrichment.csv."""
    return module_label[2:] if module_label.startswith("ME") else module_label


def write_module(rdf_writer, module_id: str, module_color: str, study_specific: bool, dominant_bioproject) -> None:
    module_uri = "<" + base_resource_uri + "coexpression_module/tenor_wgcna_" + module_id + ">"
    buffer = module_uri + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "CoexpressionModule" + " ;\n"
    buffer += "\t" + base_vocab_ns + "moduleColor" + "\t" + '"' + module_color + '" ;\n'
    buffer += "\t" + base_vocab_ns + "studySpecificModule" + "\t" + '"' + ("true" if study_specific else "false") + '"^^xsd:boolean ;\n'
    if dominant_bioproject is not None:
        buffer += "\t" + base_vocab_ns + "dominantBioProject" + "\t" + bioproject_ns + dominant_bioproject + " ;\n"
    buffer += "\t" + rdfs_ns + "label" + "\t" + '"' + f"TENOR WGCNA module {module_id} ({module_color})" + '" .\n\n'
    rdf_writer.write(buffer)


def write_bioproject(rdf_writer, bioproject: str) -> None:
    buffer = bioproject_ns + bioproject + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + obo_ns + "NCIT_C175890" + " .\n\n"  # "BioProject Accession Number" (OLS/NCIT, verified)
    rdf_writer.write(buffer)


def write_membership(rdf_writer, module_id: str, gene_id: str, kme: float, is_hub: bool) -> None:
    record_uri = "<" + base_resource_uri + "module_membership/tenor_wgcna_" + module_id + "_" + gene_id + ">"

    buffer = "<" + base_resource_uri + gene_id + ">"
    buffer += "\t" + base_vocab_ns + "hasModuleMembership" + "\t"
    buffer += record_uri + " .\n\n"

    buffer += record_uri + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "ModuleMembershipRecord" + " ;\n"
    buffer += "\t" + base_vocab_ns + "memberOfModule" + "\t"
    buffer += "<" + base_resource_uri + "coexpression_module/tenor_wgcna_" + module_id + "> ;\n"
    buffer += "\t" + base_vocab_ns + "kMEValue" + "\t" + '"' + str(kme) + '"^^xsd:float ;\n'
    buffer += "\t" + base_vocab_ns + "isHubGene" + "\t" + '"' + ("true" if is_hub else "false") + '"^^xsd:boolean .\n\n'
    rdf_writer.write(buffer)


def trait_object(trait_type: str, trait_id: str) -> str:
    if trait_type == "BioProject":
        return bioproject_ns + trait_id
    if trait_type in ("PO", "PECO"):
        return obo_ns + trait_type + "_" + trait_id
    raise ValueError(f"unrecognized trait_type {trait_type!r}")


def write_trait_correlation(
    rdf_writer, module_id: str, trait_type: str, trait_id: str, bicor: float, pvalue: float, fdr: float
) -> None:
    record_uri = "<" + base_resource_uri + "module_trait_correlation/tenor_wgcna_" + module_id + "_" + trait_type + "_" + trait_id + ">"

    buffer = "<" + base_resource_uri + "coexpression_module/tenor_wgcna_" + module_id + ">"
    buffer += "\t" + base_vocab_ns + "hasTraitCorrelation" + "\t"
    buffer += record_uri + " .\n\n"

    buffer += record_uri + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "ModuleTraitCorrelationRecord" + " ;\n"
    buffer += "\t" + base_vocab_ns + "correlatesWithTrait" + "\t" + trait_object(trait_type, trait_id) + " ;\n"
    buffer += "\t" + base_vocab_ns + "bicorCoefficient" + "\t" + '"' + str(bicor) + '"^^xsd:float ;\n'
    buffer += "\t" + base_vocab_ns + "pvalue" + "\t" + '"' + str(pvalue) + '"^^xsd:double ;\n'
    buffer += "\t" + base_vocab_ns + "fdr" + "\t" + '"' + str(fdr) + '"^^xsd:double .\n\n'
    rdf_writer.write(buffer)


def write_de_enrichment(
    rdf_writer,
    module_id: str,
    contrast_id: str,
    direction: str,
    overlap: int,
    odds_ratio: float,
    pvalue: float,
    fdr: float,
) -> None:
    contrast_local = contrast_local_name(contrast_id)
    record_uri = "<" + base_resource_uri + "module_de_enrichment/tenor_wgcna_" + module_id + "_" + contrast_local + "_" + direction + ">"

    buffer = "<" + base_resource_uri + "coexpression_module/tenor_wgcna_" + module_id + ">"
    buffer += "\t" + base_vocab_ns + "hasDEEnrichment" + "\t"
    buffer += record_uri + " .\n\n"

    buffer += record_uri + "\n"
    buffer += "\t" + rdf_ns + "type" + "\t" + base_vocab_ns + "ModuleDEEnrichmentRecord" + " ;\n"
    buffer += "\t" + base_vocab_ns + "expressionContrast" + "\t"
    buffer += "<" + base_resource_uri + "expression_contrast/" + contrast_local + "> ;\n"
    buffer += "\t" + base_vocab_ns + "regulationDirection" + "\t" + '"' + direction + '" ;\n'
    buffer += "\t" + base_vocab_ns + "overlapCount" + "\t" + '"' + str(overlap) + '"^^xsd:integer ;\n'
    buffer += "\t" + base_vocab_ns + "oddsRatio" + "\t" + '"' + str(odds_ratio) + '"^^xsd:float ;\n'
    buffer += "\t" + base_vocab_ns + "pvalue" + "\t" + '"' + str(pvalue) + '"^^xsd:double ;\n'
    buffer += "\t" + base_vocab_ns + "fdr" + "\t" + '"' + str(fdr) + '"^^xsd:double .\n\n'
    rdf_writer.write(buffer)


def compute_study_specificity(module_trait_correlations: pd.DataFrame) -> dict:
    """For every real module (grey excluded), compare its strongest
    |bicor| against a BioProject trait to its strongest |bicor| against a
    PO/PECO trait, over ALL computed correlations (not just the
    significant ones loaded as ModuleTraitCorrelationRecords).

    Returns {module_id: (study_specific: bool, dominant_bioproject: str | None)}.
    """
    result = {}
    df = module_trait_correlations.copy()
    df["module_id"] = df["module"].map(strip_me_prefix)
    df["abs_bicor"] = df["bicor"].abs()

    for module_id, group in df[df["module_id"] != GREY_MODULE].groupby("module_id"):
        bioproject_rows = group[group["trait_type"] == "BioProject"]
        po_peco_rows = group[group["trait_type"].isin(("PO", "PECO"))]

        max_bioproject = bioproject_rows["abs_bicor"].max() if not bioproject_rows.empty else 0.0
        max_po_peco = po_peco_rows["abs_bicor"].max() if not po_peco_rows.empty else 0.0

        study_specific = max_bioproject > max_po_peco and max_bioproject > STUDY_SPECIFIC_MIN_BICOR
        dominant_bioproject = None
        if study_specific:
            dominant_bioproject = bioproject_rows.loc[bioproject_rows["abs_bicor"].idxmax(), "trait_id"]

        result[module_id] = (study_specific, dominant_bioproject)

    return result


def wgcnaModules(
    module_assignment_csv: str,
    hub_genes_csv: str,
    module_trait_correlations_csv: str,
    de_enrichment_csv: str,
    outfile: str,
    min_abs_bicor: float,
    max_trait_fdr: float,
    max_enrichment_fdr: float,
) -> None:
    module_assignment = pd.read_csv(module_assignment_csv, dtype={"module": str})
    module_colors = dict(
        zip(module_assignment["module"], module_assignment["module_color"])
    )
    module_colors.pop(GREY_MODULE, None)

    hub_genes = pd.read_csv(hub_genes_csv, dtype={"module": str})

    module_trait_correlations = pd.read_csv(module_trait_correlations_csv, dtype={"trait_id": str})
    specificity = compute_study_specificity(module_trait_correlations)
    significant_trait = module_trait_correlations[
        (module_trait_correlations["bicor"].abs() > min_abs_bicor)
        & (module_trait_correlations["fdr"] < max_trait_fdr)
    ]

    de_enrichment = pd.read_csv(de_enrichment_csv, dtype={"module": str})
    significant_enrichment = de_enrichment[de_enrichment["fdr"] < max_enrichment_fdr]

    with open(outfile, "w") as rdf_writer:
        rdf_writer.write(str(getRDFHeaders()))

        written_bioprojects = set()
        for module_id, module_color in module_colors.items():
            study_specific, dominant_bioproject = specificity.get(module_id, (False, None))
            write_module(rdf_writer, module_id, module_color, study_specific, dominant_bioproject)
            if dominant_bioproject is not None and dominant_bioproject not in written_bioprojects:
                write_bioproject(rdf_writer, dominant_bioproject)
                written_bioprojects.add(dominant_bioproject)
        nb_modules = len(module_colors)

        nb_memberships = 0
        for row in hub_genes.itertuples():
            if row.module == GREY_MODULE:
                continue
            write_membership(rdf_writer, row.module, row.gene_id, row.kME, row.is_hub)
            nb_memberships += 1

        nb_trait_correlations = 0
        for row in significant_trait.itertuples():
            module_id = strip_me_prefix(row.module)
            if module_id == GREY_MODULE:
                continue
            write_trait_correlation(rdf_writer, module_id, row.trait_type, row.trait_id, row.bicor, row.pvalue, row.fdr)
            nb_trait_correlations += 1

        nb_de_enrichments = 0
        for row in significant_enrichment.itertuples():
            if row.module == GREY_MODULE:
                continue
            bioproject = row.contrast.split("_", 1)[0]
            if bioproject not in written_bioprojects:
                write_bioproject(rdf_writer, bioproject)
                written_bioprojects.add(bioproject)
            write_de_enrichment(
                rdf_writer, row.module, row.contrast, row.direction, row.overlap, row.odds_ratio, row.pvalue, row.fdr
            )
            nb_de_enrichments += 1

        print(
            f"{nb_modules} modules, {nb_memberships} membership records, "
            f"{nb_trait_correlations} trait-correlation records, {nb_de_enrichments} DE-enrichment records"
        )


def main():
    parser = argparse.ArgumentParser(
        description="Convert the Rice_Expression TENOR WGCNA coexpression modules to RDF."
    )
    parser.add_argument("module_assignment_csv", help="tenor_wgcna_module_assignment.csv from the Rice_Expression pipeline")
    parser.add_argument("hub_genes_csv", help="tenor_wgcna_hub_genes.csv from the Rice_Expression pipeline")
    parser.add_argument("module_trait_correlations_csv", help="tenor_wgcna_module_trait_correlations.csv from the Rice_Expression pipeline")
    parser.add_argument("de_enrichment_csv", help="tenor_wgcna_de_enrichment.csv from the Rice_Expression pipeline")
    parser.add_argument("output_file", help="output Turtle file")
    parser.add_argument("--min-abs-bicor", type=float, default=0.4)
    parser.add_argument("--max-trait-fdr", type=float, default=0.01)
    parser.add_argument("--max-enrichment-fdr", type=float, default=0.05)
    args = parser.parse_args()
    wgcnaModules(
        args.module_assignment_csv,
        args.hub_genes_csv,
        args.module_trait_correlations_csv,
        args.de_enrichment_csv,
        args.output_file,
        args.min_abs_bicor,
        args.max_trait_fdr,
        args.max_enrichment_fdr,
    )


if __name__ == "__main__":
    main()
