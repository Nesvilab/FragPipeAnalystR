#!/usr/bin/env python3
"""Write the curated kinase-substrate library of benchmarKIN as PTM-SEA signature files (GMT).

    python3 benchmarkin_gmt.py <output folder> [--library CSV] [--canonical FASTA.gz] [--isoforms FASTA.gz]

Files that are not given are downloaded. Two files in the formats of PTMsigDB are written:

  benchmarkin.curated.flanking.human.gmt   KSTGSVDYLALDFQP-p;u  the same as FragPipeAnalystR:::prepare_PTMSEA_library()
  benchmarkin.curated.uniprot.human.gmt    P43403;Y315-p;u      UniProt accession and position

Each site is looked up in the UniProt sequences by its sequence window, in this order: the canonical
sequence and then the isoforms of the gene at the stated position, the same proteins at another position,
and any canonical sequence if the window occurs only once (genes with another name in UniProt). Sites that
are not found are left out of the UniProt file. That file depends on the UniProt release.

Only the Python standard library is needed.
"""
import argparse
import csv
import gzip
import os
import re
import tempfile
import urllib.request
from collections import Counter, defaultdict

LIBRARY = "https://zenodo.org/records/14824013/files/curated_library.csv?download=1"
UNIPROT = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/"
CANONICAL = UNIPROT + "reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz"
ISOFORMS = UNIPROT + "complete/uniprot_sprot_varsplic.fasta.gz"
PREFIX = "KINASE-benchmarKIN_"
WINDOW = re.compile("[A-Z_]{7}[STY][A-Z_]{7}")


def read_proteins(path):
    """Reviewed human proteins as {gene: [(accession, sequence), ...]}, canonical sequences first."""
    proteins = defaultdict(list)
    header, lines = None, []

    def add():
        if header and header.startswith("sp|") and "_HUMAN " in header:
            gene = re.search(r" GN=(\S+)", header)
            if gene:
                proteins[gene.group(1).upper()].append((header.split("|")[1], "".join(lines)))

    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                add()
                header, lines = line[1:].strip(), []
            else:
                lines.append(line.strip())
    add()
    return proteins


def window(sequence, position):
    return "".join(sequence[i] if 0 <= i < len(sequence) else "_" for i in range(position - 8, position + 7))


def index_windows(proteins, windows):
    """{window: {(accession, site), ...}} for the canonical sequences."""
    index = defaultdict(set)
    for entries in proteins.values():
        for accession, sequence in entries:
            if "-" not in accession:
                for match in re.finditer("[STY]", sequence):
                    found = window(sequence, match.start() + 1)
                    if found in windows:
                        index[found].add((accession, "%s%d" % (match.group(), match.start() + 1)))
    return index


def find_site(entries, index, site, query):
    """Accession, site and how it was found."""
    position = int(site[1:])
    for accession, sequence in entries:
        if position <= len(sequence) and window(sequence, position) == query:
            return accession, site, "isoform" if "-" in accession else "canonical sequence"
    residues = query.strip("_")
    offset = 8 - (len(query) - len(query.lstrip("_")))
    for accession, sequence in entries:
        positions = [m.start() + offset for m in re.finditer("(?=%s)" % residues, sequence)]
        positions = [p for p in positions if window(sequence, p) == query]
        if len(positions) == 1:
            return accession, "%s%d" % (query[7], positions[0]), "another position"
    if len(index[query]) == 1:
        return (*next(iter(index[query])), "another gene name")
    return None, None, "not found"


def write_gmt(path, signatures):
    """signatures: {kinase: {entry: target}}"""
    with open(path, "w", newline="\n") as handle:
        for kinase in sorted(signatures):
            entries = signatures[kinase]
            description = "n=%d|%s" % (len(entries), "|".join(entries.values()))
            handle.write("\t".join([PREFIX + kinase, description, *entries]) + "\n")
    print("%s: %d kinases, %d kinase-site pairs" % (path, len(signatures), sum(map(len, signatures.values()))))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outdir")
    parser.add_argument("--library")
    parser.add_argument("--canonical")
    parser.add_argument("--isoforms")
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    with tempfile.TemporaryDirectory() as folder:
        def get(path, url, name):
            return path or urllib.request.urlretrieve(url, os.path.join(folder, name))[0]

        with open(get(args.library, LIBRARY, "library.csv"), newline="") as handle:
            library = list(csv.DictReader(handle))
        proteins = read_proteins(get(args.canonical, CANONICAL, "canonical.fasta.gz"))
        for gene, entries in read_proteins(get(args.isoforms, ISOFORMS, "isoforms.fasta.gz")).items():
            proteins[gene].extend(entries)
    for entries in proteins.values():
        entries.sort(key=lambda entry: ("-" in entry[0], entry[0]))

    index = index_windows(proteins, {row["sequence"].upper() for row in library})
    flanking, uniprot, counts = defaultdict(dict), defaultdict(dict), Counter()
    for row in library:
        query = row["sequence"].upper()
        if not WINDOW.fullmatch(query):  # no sequence, or not S, T or Y
            counts["no usable sequence"] += 1
            continue
        flanking[row["source"]].setdefault(query + "-p;u", row["target"])
        entries = proteins.get(row["target_protein"].upper(), [])
        accession, site, how = find_site(entries, index, row["position"], query)
        counts[how] += 1
        if accession:
            uniprot[row["source"]].setdefault("%s;%s-p;u" % (accession, site), row["target"])

    write_gmt(os.path.join(args.outdir, "benchmarkin.curated.flanking.human.gmt"), flanking)
    write_gmt(os.path.join(args.outdir, "benchmarkin.curated.uniprot.human.gmt"), uniprot)
    print("Sites in UniProt:", dict(counts))


if __name__ == "__main__":
    main()
