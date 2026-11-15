# mito-variant-calling

[![CI](https://github.com/bioinfosourabh/mito-variant-calling/actions/workflows/ci.yml/badge.svg)](https://github.com/bioinfosourabh/mito-variant-calling/actions/workflows/ci.yml)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.10.0-23aa62.svg)](https://www.nextflow.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A Nextflow (DSL2) pipeline for mitochondrial SNVs, small indels and heteroplasmy levels from whole-genome (or other) BAM/CRAM files. It implements the approach of the GATK best-practice mitochondria workflow (Laricchia et al. 2022): chrM reads are realigned both to the standard mitochondrial reference and to a copy rotated by 8 kb, so that variants across the circular control region are called on an alignment where that region is not split at the sequence ends.

## Workflow

```mermaid
flowchart TD
    A[WGS BAM/CRAM] --> B[PrintReads chrM<br/>drop pairs with a mate off chrM]
    B --> C[RevertSam + SamToFastq]
    R[genome FASTA] --> R1[extract chrM]
    R1 --> R2[standard + shifted chrM<br/>ShiftBack.chain, intervals]
    C --> D1[BWA-MEM to standard chrM]
    C --> D2[BWA-MEM to shifted chrM]
    D1 --> E1[MergeBamAlignment, MarkDuplicates]
    D2 --> E2[MergeBamAlignment, MarkDuplicates]
    E1 --> F1[Mutect2 --mitochondria-mode<br/>chrM:576-16024]
    E2 --> F2[Mutect2 --mitochondria-mode<br/>control region, shifted coordinates]
    E1 --> W[CollectWgsMetrics]
    F2 --> L[LiftoverVcf to standard]
    F1 --> M[MergeVcfs + MergeMutectStats]
    L --> M
    M --> G[FilterMutectCalls --mitochondria-mode<br/>artefact-site mask, NuMT filter,<br/>low-heteroplasmy filter, split multiallelics]
    A -.optional.-> N[median autosomal coverage<br/>mosdepth]
    N -.-> G
    G --> H[Haplogrep 3<br/>haplogroup]
    G --> P[heteroplasmy report]
    H --> P
    W --> Q[MultiQC]
    P --> Q
```

## Quick start

```bash
# simulated test data (rCRS-based, two samples with known haplogroups and heteroplasmies)
nextflow run bioinfosourabh/mito-variant-calling -profile test,docker --outdir results_test

# your data (GRCh38 / hg38 BAMs)
nextflow run bioinfosourabh/mito-variant-calling -profile docker \
    --input samples.csv --outdir results \
    --fasta Homo_sapiens_assembly38.fasta \
    --estimate_autosomal_coverage
```

Sample sheet:

```csv
sample,bam,autosomal_coverage
NA12878,/data/NA12878.bam,32.5
HG002,/data/HG002.cram,
```

`autosomal_coverage` (median nuclear coverage) is optional; it enables the NuMT filter. With `--estimate_autosomal_coverage` it is estimated with mosdepth for samples that leave it empty. For GRCh37/b37 data use `--mt_contig MT`. See [docs/usage.md](docs/usage.md).

## Shifted reference helper

`bin/make_shifted_mt_reference.py` builds everything the dual alignment needs from a chrM FASTA and can be used on its own:

```bash
bin/make_shifted_mt_reference.py --fasta chrM.fasta --outdir mt_ref \
    --artifact-positions assets/mt_artifact_positions.txt
```

It writes `standard.fasta`, `shifted.fasta` (rotated by `--shift`, default 8000), `ShiftBack.chain` for LiftoverVcf, the calling intervals for each alignment (`chrM:576-16024` and `chrM:8025-9144` for rCRS) and a BED of artefact-prone positions. For rCRS the outputs are identical to the GATK resource files.

## Output

```
results/
├── variants/<sample>/
│   ├── <sample>.filtered.vcf.gz    all calls with FILTER values (PASS, possible_numt, artifact_prone_site, ...)
│   └── <sample>.pass.vcf.gz        PASS calls; FORMAT/AF is the heteroplasmy level
├── haplogroups/<sample>.haplogrep.txt
├── report/
│   ├── mito_variants.tsv              sample, position, alleles, AF, depth, class, FILTER
│   ├── mito_heteroplasmy_matrix.tsv   PASS variants x samples (AF)
│   └── mito_summary.tsv               haplogroup, coverage, homoplasmic/heteroplasmic counts per sample
├── alignment/<sample>/                realigned standard and shifted chrM BAMs
├── qc/<sample>/                       CollectWgsMetrics on chrM, autosomal coverage estimate
├── reference/mt_ref/                  standard/shifted references, chain, intervals
├── multiqc/multiqc_report.html
└── pipeline_info/
```

Details: [docs/output.md](docs/output.md).

## Testing

- `pytest tests/` (18 tests): the shifted reference, chain and intervals are checked against the values of the GATK mitochondria resources for rCRS; coordinate round trips; the heteroplasmy report.
- CI runs `nextflow lint` and a stub run of the test profile (the reference helper runs for real in stub mode).
- The test BAMs ([tests/make_test_data.py](tests/make_test_data.py)) carry the mtDNA variant profiles of two 1000 Genomes samples (from the example data of Haplogrep 3), one heteroplasmy each (m.3243A>G at 25 %, m.8344A>G at 40 %) and an unreferenced 2 kb NuMT. A real run outside containers (GATK 4.6.1.0, BWA 0.7.18, samtools 1.21, mosdepth 0.3.10, Haplogrep 3.2.2) found all profile variants including those in the control region (73, 263, 16126, 16320), assigned haplogroups T2b4 and L3e2b1a1, reported the heteroplasmies at 22 % and 38 %, estimated the autosomal coverage at 15.0x (simulated 15x) and flagged the NuMT-derived calls as `possible_numt`.

## NuMTs

Nuclear mitochondrial DNA segments (NuMTs) are copies of mtDNA in the nuclear genome. Reads from them can align to chrM and look like low-level heteroplasmies, and they can lower the apparent level of real homoplasmic variants. The pipeline reduces this in three ways, none of which is complete:

1. read pairs with a mate mapped outside chrM are dropped before realignment;
2. with a median autosomal coverage, GATK's NuMTFilterTool flags variants whose support is within what NuMT reads could explain (`possible_numt`);
3. MTLowHeteroplasmyFilterTool flags all low-level sites in a sample with an unusual number of them.

NuMTs that are absent from the reference (polymorphic or individual-specific insertions) are not removed by alignment. Treat heteroplasmies below roughly 5-10 % with care, especially in regions with known NuMTs and in samples with low mtDNA copy number (e.g. some tissues, or exome data where chrM reads are off-target). In the test data, a homoplasmic variant inside the simulated NuMT is reported at AF 0.94 for this reason.

## Limitations

- Contamination is not estimated (the GATK workflow uses Haplocheck for this); a contaminated sample can show many heteroplasmies at similar levels.
- Haplogrep 3 downloads its phylogenetic tree from GitHub on first use. For offline nodes, point `--haplogrep_trees` at the `trees` folder of a Haplogrep 3 installation, or set `--run_haplogrep false`.
- Heteroplasmy calling assumes adequate mtDNA coverage (typically several hundred-fold from WGS). Exome or panel data usually give lower and uneven chrM coverage.
- Variants within a few bases of the shifted-alignment boundaries rely on one of the two alignments only, as in the GATK workflow.

## Tools

| Tool | Use | Reference |
|---|---|---|
| GATK 4.6.1.0 (incl. Picard) | read extraction, MergeBamAlignment, MarkDuplicates, Mutect2, LiftoverVcf, filters | Van der Auwera & O'Connor 2020; Laricchia et al. 2022, *Genome Research* 32:569 |
| BWA 0.7.18 | alignment to chrM | Li 2013, arXiv:1303.3997 |
| samtools | FASTA and BAM indexing | Danecek et al. 2021, *GigaScience* 10:giab008 |
| mosdepth 0.3.10 | autosomal coverage | Pedersen & Quinlan 2018, *Bioinformatics* 34:867 |
| Haplogrep 3.2.2 | haplogroup classification | Schönherr et al. 2023, *Nucleic Acids Research* 51:W263 |
| MultiQC 1.30 | report | Ewels et al. 2016, *Bioinformatics* 32:3047 |
| Nextflow | workflow manager | Di Tommaso et al. 2017, *Nature Biotechnology* 35:316 |

The rCRS sequence in `tests/data` is GenBank NC_012920 (Andrews et al. 1999, *Nature Genetics* 23:147).

## License

MIT, see [LICENSE](LICENSE).

## Author

Sourabh Kumar · bioinfosourabh@gmail.com · https://bioinfosourabh.netlify.app · ORCID https://orcid.org/0009-0009-5840-9830
