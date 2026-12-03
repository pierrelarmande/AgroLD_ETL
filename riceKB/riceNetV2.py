import argparse
import sys
from riceKB.globalVars import *
from riceKB.utils import *
import pprint
import re
import os
import pandas as pd

'''
Created on Dec, 2019
The Rice Net v2 module is created as part of the Rice Knowledge Base project.

This module converts RiceNet v2's downloadable network files
(https://www.inetbio.org/ricenet/downloadnetwork.php) to RDF: the gold
standard set, and each OS-* component network (co-expression, literature
curated PPI, phylogenetic profiling, gene neighborhood).

@author: larmande
'''
__author__  = "larmande"


def goldStandard(infile,outfile):
    #array = pd.read_csv(infile, sep="\t", delimiter=None , dtype='str')
    with open(infile, 'r', encoding='utf-8') as file:
        rdf_writer = open(outfile, "w")
        nb_line = 0
        rdf_writer.write(str(getRDFHeaders()))
        for line in file:
            nb_line += 1
            buffer = ''
            gene1, gene2 = line.split('\t')
            gene2 = re.sub('\s','',gene2)
            buffer += "<" + base_resource_uri  + gene1 + ">"
            buffer += "\t" + obo_ns + "RO_0002434" + "\t"
            buffer += "<" + base_resource_uri  + gene2 + "> ;\n"
            buffer = re.sub(' ;$', ' .\n', buffer)
            rdf_writer.write(buffer)
            print(buffer)
        print("nb de lignes traitees:" + str(nb_line))


def coexpression(infile,outfile):
    with open(infile, 'r', encoding='utf-8') as file:
        rdf_writer = open(outfile, "w")
        nb_line = 0
        rdf_writer.write(str(getRDFHeaders()))
        for line in file:
            nb_line += 1
            buffer = ''
            gene1, gene2, score = line.split('\t')
            score = re.sub('\s','',score)
            score = float(score)
            buffer += "<" + base_resource_uri  + gene1 + ">"
            buffer += "\t" + obo_ns + "INO_0000231" + "\t\t"
            buffer += "<" + base_resource_uri  + "association/" +gene1 + "_" + gene2 + "_" + str(round(score*1000)) +  "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(round(score*1000)) + ">\n"
            buffer +=  "\t" + base_vocab_ns + "associationValue"+  "\t"  + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer +=  "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene2 + "> .\n\n"

            buffer += "<" + base_resource_uri + gene2 + ">"
            buffer += "\t" + obo_ns + "INO_0000231" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene1 + "> ;\n"
            buffer = re.sub(' ;$', ' .\n', buffer)
            rdf_writer.write(buffer)
            print(buffer)
        print("nb de lignes traitees:" + str(nb_line))

def ppi(infile,outfile):
    with open(infile, 'r', encoding='utf-8') as file:
        rdf_writer = open(outfile, "w")
        nb_line = 0
        rdf_writer.write(str(getRDFHeaders()))
        for line in file:
            nb_line += 1
            buffer = ''
            gene1, gene2, score = line.split('\t')
            score = re.sub('\s', '', score)
            score = float(score)
            buffer += "<" + base_resource_uri + gene1 + ">"
            buffer += "\t" + obo_ns + "RO_0002328" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene2 + "> .\n\n"

            buffer += "<" + base_resource_uri + gene2 + ">"
            buffer += "\t" + obo_ns + "RO_0002328" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene1 + "> ;\n"
            buffer = re.sub(' ;$', ' .\n', buffer)
            rdf_writer.write(buffer)
            print(buffer)
        print("nb de lignes traitees:" + str(nb_line))

def phylogenetic(infile,outfile):
    with open(infile, 'r', encoding='utf-8') as file:
        rdf_writer = open(outfile, "w")
        nb_line = 0
        rdf_writer.write(str(getRDFHeaders()))
        for line in file:
            nb_line += 1
            buffer = ''
            gene1, gene2, score = line.split('\t')
            score = re.sub('\s', '', score)
            score = float(score)
            buffer += "<" + base_resource_uri + gene1 + ">"
            buffer += "\t" + obo_ns + "SO_0000857" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene2 + "> .\n\n"

            buffer += "<" + base_resource_uri + gene2 + ">"
            buffer += "\t" + obo_ns + "SO_0000857" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene1 + "> ;\n"
            buffer = re.sub(' ;$', ' .\n', buffer)
            rdf_writer.write(buffer)
            print(buffer)
        print("nb de lignes traitees:" + str(nb_line))


def geneNeighborhood(infile,outfile):
    with open(infile, 'r', encoding='utf-8') as file:
        rdf_writer = open(outfile, "w")
        nb_line = 0
        rdf_writer.write(str(getRDFHeaders()))
        for line in file:
            nb_line += 1
            buffer = ''
            gene1, gene2, score = line.split('\t')
            score = re.sub('\s', '', score)
            score = float(score)
            buffer += "<" + base_resource_uri + gene1 + ">"
            buffer += "\t" + obo_ns + "RO_0002220" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene1 + "_" + gene2 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene2 + "> .\n\n"

            buffer += "<" + base_resource_uri + gene2 + ">"
            buffer += "\t" + obo_ns + "RO_0002220" + "\t\t"
            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + "> .\n\n"

            buffer += "<" + base_resource_uri + "association/" + gene2 + "_" + gene1 + "_" + str(
                round(score * 1000)) + ">\n"
            buffer += "\t" + base_vocab_ns + "associationValue" + "\t" + "\"" + str(score) + "\"^^xsd:float ;\n"
            buffer += "\t" + base_vocab_ns + "associationTarget" + "\t" + "<" + base_resource_uri + gene1 + "> ;\n"
            buffer = re.sub(' ;$', ' .\n', buffer)
            rdf_writer.write(buffer)
            print(buffer)
        print("nb de lignes traitees:" + str(nb_line))


def main():
    parser = argparse.ArgumentParser(
        description="Convert a RiceNet v2 network file to RDF "
                     "(https://www.inetbio.org/ricenet/downloadnetwork.php).")
    sub = parser.add_subparsers(dest="command", required=True)

    gold = sub.add_parser("gold-standard", help="RiceNet_GS: positive functional gene associations "
                                                  "(gene1, gene2 -- no score)")
    gold.add_argument("input_file", help="tab-separated gene1/gene2 file")
    gold.add_argument("output_file", help="output Turtle file")

    for name, help_text in [
        ("coexpression", "OS-CX: co-expression patterns of O. sativa genes"),
        ("ppi", "OS-LC: literature-curated protein-protein interactions"),
        ("phylogenetic", "OS-PG: phylogenetic profiling (co-inheritance across organisms)"),
        ("gene-neighborhood", "OS-GN: gene neighborhood (genomic proximity between two genes)"),
    ]:
        sp = sub.add_parser(name, help=help_text)
        sp.add_argument("input_file", help="tab-separated gene1/gene2/score file")
        sp.add_argument("output_file", help="output Turtle file")

    args = parser.parse_args()
    {
        "gold-standard": goldStandard,
        "coexpression": coexpression,
        "ppi": ppi,
        "phylogenetic": phylogenetic,
        "gene-neighborhood": geneNeighborhood,
    }[args.command](args.input_file, args.output_file)


if __name__ == "__main__":
    main()