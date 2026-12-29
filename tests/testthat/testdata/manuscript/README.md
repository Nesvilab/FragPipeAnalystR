# Manuscript test data

Small subsets of the FragPipe-Analyst manuscript datasets, used by `test-manuscript-data.R`.

- Source: <https://zenodo.org/records/13147961>, `FragPipe_Analyst_Manuscript_Datasets.zip`
  (md5 `a4927977e8ab5b759c7cb23190b45d8f`)
- License: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- Citation: Hsiao Y, Zhang H, Li GX, Deng Y, Yu F, Valipour Kahrood H, Steele JR, Schittenhelm RB,
  Nesvizhskii AI. *Journal of Proteome Research* (2024), doi:10.1021/acs.jproteome.4c00294
- Changes: rows were removed. The remaining rows and the annotation files are unchanged, except that
  some annotation files were renamed to `experiment_annotation.tsv`.

| Folder | Data | Rows kept |
|---|---|---|
| `AP-MS` | LFQ, `combined_protein.tsv`, CCND1 bait and controls | 318 of 3,063 proteins |
| `DIA_4plex` | DIA-NN protein groups, ccRCC tumor and normal tissue | 306 of 7,434 protein groups |
| `LiP-MS_latest` | DIA-NN precursors, DMSO and rapamycin (RPM) | 1,594 of 65,654 precursors |
| `TMT_4plex` | TMT-Integrator protein and gene reports, ccRCC | 221 of 10,845 proteins |
| `TMT_phospho_4plex` | TMT-Integrator single-site report, same proteins | 800 of 39,837 sites |

To rebuild from the unzipped download: `python3 make_fixtures.py <FragPipe_Analyst_Manuscript_Datasets>`
