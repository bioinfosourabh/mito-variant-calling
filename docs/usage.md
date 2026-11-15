# Usage

## Sample sheet

| Column | Required | Description |
|---|---|---|
| `sample` | yes | sample name (letters, digits, `.`, `_`, `-`) |
| `bam` | yes | coordinate-sorted BAM or CRAM aligned to `--fasta`; index (`.bai`/`.crai`) used if present, built otherwise |
| `autosomal_coverage` | no | median autosomal coverage; enables the NuMT filter |

Relative paths are resolved against the sample sheet's directory.

## Reference

- `--fasta`: the genome the BAMs were aligned to. The mitochondrial contig (`--mt_contig`, default `chrM`) is extracted from it. CRAM input also needs the `.fai` and `.dict` next to the FASTA.
- `--mt_fasta`: alternatively, a FASTA with only the mitochondrial sequence.
- The control region defaults (`--control_region_start 16025`, `--control_region_end 575`) and `--shift 8000` are those of the GATK workflow for rCRS. Change them only for a different mitochondrial reference.
- `--artifact_positions`: positions masked as `artifact_prone_site` (default: `assets/mt_artifact_positions.txt`, positions 301, 302, 310, 316, 3107, 16182).

## Filtering

| Parameter | Default | Effect |
|---|---|---|
| `--min_allele_fraction` | 0.01 | lowest heteroplasmy level that can PASS |
| `--max_alt_allele_count` | 4 | FilterMutectCalls `--max-alt-allele-count` |
| `--max_low_het_sites` | 3 | if a sample has more low-level sites than this, they are all flagged |
| `--estimate_autosomal_coverage` | false | estimate the median autosomal coverage for samples without one (needs the whole-genome BAM) |
| `--homoplasmy_threshold` | 0.95 | report class: homoplasmic at or above, heteroplasmic below |

Extra Mutect2 or FilterMutectCalls arguments can be passed with `ext.args` in a custom config:

```groovy
process {
    withName: 'MUTECT2_MT' { ext.args = '--bam-output realigned.bam' }
    withName: 'FILTER_MT'  { ext.args = '--f-score-beta 1.5' }
}
```

## Haplogroups

`--haplogrep_tree` selects the Haplogrep 3 tree (default `phylotree-rcrs@17.2`; `phylotree-fu-rcrs@1.2` is the forensic update). Haplogrep downloads the tree on first use; for offline execution pass `--haplogrep_trees /path/to/haplogrep3/trees`.

## Resources

Most steps work on chrM reads only and are small. Reading the input BAM (chrM extraction and, if enabled, autosomal coverage) dominates the run time for whole genomes.
