# Output

| Path | Content |
|---|---|
| `reference/mt_ref/standard.fasta`, `shifted.fasta` | mitochondrial reference and its 8 kb rotation |
| `reference/mt_ref/ShiftBack.chain` | chain file used to lift shifted calls back |
| `reference/mt_ref/standard.intervals`, `shifted.intervals` | regions called on each alignment |
| `reference/mt_ref/artifact_sites.bed` | masked positions |
| `alignment/<sample>/<sample>.{standard,shifted}.{bam,bai}` | chrM reads realigned to each reference, duplicates marked |
| `alignment/<sample>/*.duplicate_metrics.txt` | Picard duplicate metrics |
| `qc/<sample>/<sample>.wgs_metrics.txt` | CollectWgsMetrics on the standard alignment (mean/median chrM coverage) |
| `qc/<sample>/<sample>.autosomal_coverage.txt` | estimated median autosomal coverage (`--estimate_autosomal_coverage`) |
| `variants/<sample>/<sample>.filtered.vcf.gz` | all calls after filtering, multi-allelic sites split; FILTER explains why a call did not pass |
| `variants/<sample>/<sample>.pass.vcf.gz` | PASS calls only |
| `haplogroups/<sample>.haplogrep.txt` | Haplogrep 3 result with found, missing and remaining polymorphisms |
| `report/mito_variants.tsv` | every call: sample, position, ref, alt, type, AF (heteroplasmy level), alt depth, depth, class, FILTER |
| `report/mito_heteroplasmy_matrix.tsv` | PASS variants (m.<pos><ref>><alt>) by sample, AF values |
| `report/mito_summary.tsv` | per sample: haplogroup and quality, chrM coverage, PASS/homoplasmic/heteroplasmic/filtered counts, highest heteroplasmy level |
| `multiqc/multiqc_report.html` | duplicate and coverage metrics, summary table |
| `pipeline_info/` | execution report, timeline, trace, software versions |

Common FILTER values: `possible_numt` (support explainable by NuMT reads), `artifact_prone_site` (masked position), `weak_evidence`, `strand_bias`, `low_allele_frac` (below `--min_allele_fraction`), `base_qual`, `map_qual`.
