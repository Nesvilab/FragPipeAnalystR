# Developer notes: data preparation

This folder is not part of the installed package.

## Curated library of benchmarKIN for PTM-SEA

The phosphosite tutorial uses `benchmarkin.curated.flanking.human.gmt` from
https://zenodo.org/records/25777172. It is made from `curated_library.csv` of the benchmarKIN record,
https://zenodo.org/records/14824013. To make it again:

``` sh
python3 data-raw/benchmarkin_gmt.py <output folder>
```

This also writes the UniProt version, `benchmarkin.curated.uniprot.human.gmt`, which depends on the UniProt
release (2026_04 for the files on Zenodo). The script needs only the Python standard library.

The flanking version can also be made in R with an internal function, with the same result:

``` r
FragPipeAnalystR:::prepare_PTMSEA_library("benchmarkin.curated.flanking.human.gmt")
```

The library contains data from PhosphoSitePlus, which are licensed for non-commercial use. Therefore, it is
not included in the package.
