#!/usr/bin/env python3
"""Rebuild the small test fixtures in this folder from the full Zenodo dataset.

    python3 make_fixtures.py <unzipped FragPipe_Analyst_Manuscript_Datasets folder>

Rows are selected deterministically (every k-th row plus named markers) and copied
unchanged, in their original order. Annotation files are copied whole.
Source: https://zenodo.org/records/13147961 (CC BY 4.0), see README.md.
"""
import shutil
import sys
from pathlib import Path

src, out = Path(sys.argv[1]), Path(__file__).resolve().parent


def read(path):
    lines = (src / path).read_bytes().splitlines(keepends=True)
    return lines[0], lines[1:]


def field(line, i):
    return line.rstrip(b"\r\n").split(b"\t")[i].decode()


def write(path, header, rows):
    dest = out / path
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(header + b"".join(rows))
    print(f"{path}: {len(rows)} rows, {dest.stat().st_size / 1e3:.0f} kB")


def copy(path, name="experiment_annotation.tsv"):
    dest = out / Path(path).parent.name / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src / path, dest)


# AP-MS (LFQ): bait CCND1 and known partners, all contaminants, every 10th protein
header, rows = read("AP-MS/combined_protein.tsv")
markers = {"CCND1", "CDK2", "CDK4", "CDK6", "CDKN1A", "CDKN1B"}
write("AP-MS/combined_protein.tsv", header,
      [r for i, r in enumerate(rows)
       if i % 10 == 0 or field(r, 3) in markers or field(r, 0).startswith("contam_")])
copy("AP-MS/experiment_annotation.tsv")

# DIA (DIA-NN protein groups): ccRCC markers, rows without a gene, every 25th protein
header, rows = read("DIA_4plex/diann-output.pg_matrix.tsv")
markers = {"Q16790", "P12277", "P07195", "P08729"}
write("DIA_4plex/diann-output.pg_matrix.tsv", header,
      [r for i, r in enumerate(rows)
       if i % 25 == 0 or field(r, 0) in markers or field(r, 3) == ""])
copy("DIA_4plex/experiment_annotation_clean.tsv")

# LiP-MS (DIA-NN precursors): all precursors of every 40th protein, so that peptides
# measured as several precursors stay together; FKBP1A is the target of rapamycin
header, rows = read("LiP-MS_latest/report.pr_matrix.tsv")
proteins = list(dict.fromkeys(field(r, 0) for r in rows))
keep = set(proteins[::40])
write("LiP-MS_latest/report.pr_matrix.tsv", header,
      [r for r in rows if field(r, 0) in keep or field(r, 3) == "FKBP1A"])
copy("LiP-MS_latest/experiment_annotation.txt")

# TMT: the same proteins at the protein, gene and phosphosite level
header, rows = read("TMT_4plex/ratio_protein_MD.tsv")
markers = {"Q16790", "P12277", "P07195", "P08729"}
prot = [r for i, r in enumerate(rows) if i % 50 == 0 or field(r, 0) in markers]
keep = {field(r, 0) for r in prot}
write("TMT_4plex/ratio_protein_MD.tsv", header, prot)
header, rows = read("TMT_4plex/abundance_gene_MD.tsv")
write("TMT_4plex/abundance_gene_MD.tsv", header, [r for r in rows if field(r, 2) in keep])
copy("TMT_4plex/experiment_annotation.tsv")
copy("TMT_4plex/experiment_annotation_clean.tsv", "experiment_annotation_clean.tsv")

header, rows = read("TMT_phospho_4plex/ratio_single-site_MD.tsv")
write("TMT_phospho_4plex/ratio_single-site_MD.tsv", header, [r for r in rows if field(r, 2) in keep])
copy("TMT_phospho_4plex/experiment_annotation.tsv")
