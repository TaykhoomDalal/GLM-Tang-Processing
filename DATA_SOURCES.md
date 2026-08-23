# Data sources

| Use | Version / URL | Checksum or accession |
|---|---|---|
| Tang benchmark inputs | Zenodo record [11583224](https://doi.org/10.5281/zenodo.11583224), 2024-06-11, `data.tar.gz` | MD5 `d638cc27d988f2fbdb94851262e22ccd` |
| hg19 reference | [UCSC hg19.fa.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz) | MD5 `806c02398f5ac5da8ffd6da2d1d5d1a9` |
| hg38 reference | [UCSC hg38.fa.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz) | MD5 `1c9dcaddfa41027f17cd8f7a82c7293b` |
| hg19-to-hg38 liftover | [UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) | MD5 `35887f73fe5e2231656504d1f6430900` |
| lentiMPRA design | Agarwal et al. Zenodo [10558183](https://doi.org/10.5281/zenodo.10558183), Tables S3/S6 | MD5 `513cb7678f4ae31634e501c6bcd10474`, `cf9fdf589d60f1d85244e9cd06aa8ae2` |
| ChIP-seq archive | GradientCorrection Zenodo [7011631](https://doi.org/10.5281/zenodo.7011631), `gradient_correction.zip` | MD5 `dee49db53a610b52cc55d449d1bb51a9` |
| ChIP-seq source peaks | Majdandzic Supplementary Table S1 and eleven pinned ENCODE BED files | Exact accessions and MD5s in `chip-seq/source_files.json` |
| CAGI assay | GEO [GSE126550](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126550) | GSM3604135, GSM3604144, GSM3604148, GSM3604152 |
| ASCOT/MTSplice snapshot | [`gagneurlab/mtsplice` commit `8cef8d2`](https://github.com/gagneurlab/mtsplice/tree/8cef8d202cee5d864786bf5a7610ce8527c6e3cc/data) | Local MD5 `fe3ea1db87a8e1bb41cb0c19f408e68a` |
| INSERT-seq assay | GEO [GSE178230](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178230) | Normalized table MD5 `a9dc399698217d6154c9f9a6a8300f13`; source FASTA MD5 `3f6665b445e0dc4e42faf58a3b09642c` |
| eCLIP assay | [ENCODE K562 eCLIP](https://www.encodeproject.org/) | Exact historical file manifest was not published; Tang HDF5 is the archive-exact boundary |

Tang's Zenodo release is CC BY 4.0; its code is MIT. Upstream licensing and
attribution requirements differ by task and are recorded in each task README.
