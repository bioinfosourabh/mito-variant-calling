#!/usr/bin/env python3
"""Summarise mitochondrial variant calls and heteroplasmy levels for a cohort.

Inputs are the per-sample filtered VCFs from the pipeline (multi-allelic
records split, one sample per VCF). Records with a FILTER other than PASS are
kept in the variant table with their filter, so that NuMT and artefact flags
stay visible, but are not counted in the summary.

Outputs (in --outdir):
  mito_variants.tsv              one row per sample and variant: AF (heteroplasmy
                                 level), depth, class, FILTER
  mito_heteroplasmy_matrix.tsv   PASS variants x samples, AF values
  mito_summary.tsv               per sample: counts, haplogroup, mean coverage
  mito_summary_mqc.tsv           the summary as MultiQC custom content

Class: homoplasmic if AF >= --homoplasmy (default 0.95), otherwise heteroplasmic.

    mito_report.py --vcf S1.vcf.gz S2.vcf.gz --haplogroups S1.txt S2.txt --outdir report
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import sys


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith((".gz", ".bgz")) else open(path)


def sample_from_path(path: str) -> str:
    base = os.path.basename(path)
    return re.split(r"\.(vcf|haplogrep|haplogroup|wgs_metrics|txt)", base)[0]


def parse_vcf(path: str) -> tuple[str, list[dict]]:
    sample, records = None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                sample = f[9] if len(f) > 9 else sample_from_path(path)
                continue
            chrom, pos, _id, ref, alts, _qual, flt, _info = f[:8]
            fmt = f[8].split(":") if len(f) > 8 else []
            vals = dict(zip(fmt, f[9].split(":"))) if len(f) > 9 else {}
            alt_list = alts.split(",")
            afs = vals.get("AF", "").split(",")
            ads = vals.get("AD", "").split(",")
            dp = vals.get("DP", "")
            for i, alt in enumerate(alt_list):
                af = _float(afs[i]) if i < len(afs) else None
                alt_depth = ads[i + 1] if len(ads) > i + 1 else ""
                records.append({
                    "chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt,
                    "af": af, "dp": dp, "alt_depth": alt_depth, "filter": flt,
                    "type": "SNV" if len(ref) == len(alt) == 1 else ("MNV" if len(ref) == len(alt) else "INDEL"),
                })
    return sample or sample_from_path(path), records


def _float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def parse_haplogrep(path: str) -> dict[str, tuple[str, str]]:
    """Haplogrep 3 classify output: quoted TSV with SampleID, Haplogroup, Rank, Quality."""
    out = {}
    with open(path) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        return out
    header = [h.strip('"') for h in rows[0]]
    idx = {h: i for i, h in enumerate(header)}
    for r in rows[1:]:
        r = [c.strip('"') for c in r]
        if not r or len(r) < len(header):
            continue
        if idx.get("Rank") is not None and r[idx["Rank"]] not in ("1", ""):
            continue
        out[r[idx["SampleID"]]] = (r[idx["Haplogroup"]], r[idx.get("Quality", idx["Haplogroup"])])
    return out


def parse_wgs_metrics(path: str) -> dict[str, str]:
    """Picard CollectWgsMetrics: MEAN_COVERAGE and MEDIAN_COVERAGE."""
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh]
    for i, l in enumerate(lines):
        if l.startswith("GENOME_TERRITORY"):
            header, values = l.split("\t"), lines[i + 1].split("\t")
            d = dict(zip(header, values))
            return {"mean_coverage": d.get("MEAN_COVERAGE", ""), "median_coverage": d.get("MEDIAN_COVERAGE", "")}
    return {}


def classify(af: float | None, homoplasmy: float) -> str:
    if af is None:
        return ""
    return "homoplasmic" if af >= homoplasmy else "heteroplasmic"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--vcf", nargs="+", required=True, help="per-sample filtered VCFs")
    ap.add_argument("--haplogroups", nargs="*", default=[], help="Haplogrep 3 output files")
    ap.add_argument("--metrics", nargs="*", default=[], help="CollectWgsMetrics files named <sample>.*")
    ap.add_argument("--homoplasmy", type=float, default=0.95, help="AF at or above which a variant is homoplasmic [0.95]")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args(argv)

    haplo = {}
    for p in args.haplogroups:
        haplo.update(parse_haplogrep(p))
    metrics = {sample_from_path(p): parse_wgs_metrics(p) for p in args.metrics}

    variants, samples = [], []
    for p in args.vcf:
        sample, recs = parse_vcf(p)
        samples.append(sample)
        for r in recs:
            r["sample"] = sample
            r["class"] = classify(r["af"], args.homoplasmy)
            variants.append(r)
    samples.sort()
    variants.sort(key=lambda r: (r["sample"], r["pos"], r["ref"], r["alt"]))

    os.makedirs(args.outdir, exist_ok=True)
    cols = ["sample", "chrom", "pos", "ref", "alt", "type", "af", "alt_depth", "dp", "class", "filter"]
    with open(os.path.join(args.outdir, "mito_variants.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in variants:
            w.writerow({**r, "af": "" if r["af"] is None else f"{r['af']:.4f}"})

    passing = [r for r in variants if r["filter"] in ("PASS", ".")]
    keys = sorted({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in passing}, key=lambda k: (k[1], k[2], k[3]))
    af = {(r["sample"], r["chrom"], r["pos"], r["ref"], r["alt"]): r["af"] for r in passing}
    with open(os.path.join(args.outdir, "mito_heteroplasmy_matrix.tsv"), "w") as fh:
        fh.write("\t".join(["variant"] + samples) + "\n")
        for k in keys:
            label = f"m.{k[1]}{k[2]}>{k[3]}"
            vals = [af.get((s,) + k) for s in samples]
            fh.write("\t".join([label] + ["" if v is None else f"{v:.4f}" for v in vals]) + "\n")

    scols = ["sample", "haplogroup", "haplogroup_quality", "mean_coverage", "median_coverage",
             "pass_variants", "homoplasmic", "heteroplasmic", "max_heteroplasmy_af", "filtered_variants"]
    rows = []
    for s in samples:
        sp = [r for r in passing if r["sample"] == s]
        het = [r for r in sp if r["class"] == "heteroplasmic"]
        hg, q = haplo.get(s, ("", ""))
        m = metrics.get(s, {})
        rows.append({
            "sample": s, "haplogroup": hg, "haplogroup_quality": q,
            "mean_coverage": m.get("mean_coverage", ""), "median_coverage": m.get("median_coverage", ""),
            "pass_variants": len(sp),
            "homoplasmic": sum(1 for r in sp if r["class"] == "homoplasmic"),
            "heteroplasmic": len(het),
            "max_heteroplasmy_af": f"{max(r['af'] for r in het):.4f}" if het else "",
            "filtered_variants": sum(1 for r in variants if r["sample"] == s and r not in sp),
        })
    for name, prefix in (("mito_summary.tsv", ""), ("mito_summary_mqc.tsv",
                         "# id: 'mito_summary'\n# section_name: 'Mitochondrial variants'\n"
                         "# description: 'PASS variants per sample after GATK mitochondria-mode filtering. "
                         "Heteroplasmic: AF below the homoplasmy threshold.'\n# plot_type: 'table'\n")):
        with open(os.path.join(args.outdir, name), "w", newline="") as fh:
            fh.write(prefix)
            w = csv.DictWriter(fh, scols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"{len(samples)} samples, {len(variants)} records, {len(passing)} PASS", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
