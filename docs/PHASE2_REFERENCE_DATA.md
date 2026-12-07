# Phase 2 reference dataset

## Pinned initial source

The first human reference annotation is pinned to **GENCODE Human release 50**,
assembly **GRCh38.p14**, comprehensive GTF for **CHR** (reference chromosomes):

- File: `gencode.v50.annotation.gtf.gz`
- Official URL: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz
- Release page: https://www.gencodegenes.org/human/
- Scope: reference chromosomes only; this is not the ALL or PRI file.

The release page distinguishes CHR, ALL, and PRI datasets. CHR contains the
comprehensive annotation on reference chromosomes only. ALL additionally
contains scaffolds, assembly patches, and alternate loci; PRI contains the
primary assembly sequence regions. GENOME-SAGE starts with CHR to keep the
first supported reference scope explicit.

## Download and storage

Downloading is an explicit operation through
`src.annotation.download.download_gencode_human(data_root)`. It is not
performed when Streamlit starts.

The file is stored under:

```text
<data_root>/reference/gencode/GRCh38/release_50/
    gencode.v50.annotation.gtf.gz
    manifest.json
```

The downloader streams to a temporary file, validates the complete gzip
stream, computes SHA-256, optionally compares it with an independently
obtained expected SHA-256 value, then atomically publishes the data file.
The manifest records the observed digest and source metadata. When no
independent digest is supplied, the recorded digest provides local
integrity/provenance tracking but is not an independent authenticity check.

Large reference data are not committed to Git. The parser and mapping layers
must reject assembly mismatches and must not silently infer genomic coordinates
from organism/assembly labels alone.
