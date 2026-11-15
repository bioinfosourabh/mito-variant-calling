#!/usr/bin/env python3
"""Simulate whole-genome-like BAMs with known mitochondrial variants.

Reference: a random 30 kb nuclear contig (chr1) plus chrM, the revised
Cambridge Reference Sequence (rCRS, GenBank NC_012920; tests/data/rCRS_chrM.fasta).

Samples (truth in truth_mito.tsv):
  MT1  haplogroup profile of 1000 Genomes HG00356 (T2b) + m.3243A>G at 25 %
  MT2  haplogroup profile of 1000 Genomes HG03352 (L3e) + m.8344A>G at 40 %
The SNV profiles were taken from the 1000 Genomes example VCF distributed
with Haplogrep 3 (MIT licence); 73A>G and 263A>G, carried by both
haplogroups but absent from that VCF, were added so that the control region
(called on the shifted reference) is exercised.

Both samples also carry a 2 kb nuclear insertion of mitochondrial DNA (a
NuMT, copy of chrM:3001-5000 with 20 substitutions) that is NOT in the
reference, so NuMT reads map to chrM and show up as low-level variants.
Nuclear coverage is ~15x and chrM coverage ~300x.

Requirements: wgsim, bwa, samtools on PATH.
    python3 tests/make_test_data.py tests/data
"""
import os
import random
import subprocess
import sys

SEED = 11
NUCLEAR_LEN = 30_000
NUMT = (3000, 5000)           # 0-based half-open slice of chrM copied into chr1
NUMT_INSERT_AT = 15_000
READ_LEN = 100
MT_COVERAGE = 300
NUC_COVERAGE = 15

PROFILES = {
    "MT1": "73A>G 263A>G 930G>A 1438A>G 1888G>A 4216T>C 4769A>G 4917A>G 5147G>A 7028C>T 8697G>A 9254A>G "
           "10463T>C 11251A>G 11719G>A 11812A>G 13368G>A 14233A>G 14905G>A 15326A>G 15452C>A 15607A>G 16126T>C",
    "MT2": "73A>G 263A>G 1438A>G 2352T>C 2483T>C 4769A>G 5580T>C 7028C>T 9377A>G 9540T>C 10398A>G 10819A>G "
           "11719G>A 12705C>T 14212T>C 14905G>A 15301G>A 15326A>G 16320C>T",
}
HETEROPLASMY = {"MT1": ("3243A>G", 0.25), "MT2": ("8344A>G", 0.40)}


def run(cmd, **kw):
    subprocess.run(cmd, check=True, **kw)


def read_fasta(path):
    with open(path) as fh:
        return "".join(l.strip() for l in fh if not l.startswith(">"))


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for n, s in seqs.items():
            fh.write(f">{n}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")


def parse(v):
    pos = int("".join(c for c in v.split(">")[0] if c.isdigit()))
    return pos, v.split(">")[0][-1], v.split(">")[1]


def apply(seq, variants):
    s = list(seq)
    for v in variants:
        pos, ref, alt = parse(v)
        assert s[pos - 1] == ref, f"reference mismatch at {v}: {s[pos - 1]}"
        s[pos - 1] = alt
    return "".join(s)


def simulate(fa, pairs, seed, tag, r1, r2):
    t1, t2 = r1 + ".tmp", r2 + ".tmp"
    run(["wgsim", "-N", str(pairs), "-1", str(READ_LEN), "-2", str(READ_LEN), "-e", "0.001",
         "-r", "0", "-R", "0", "-d", "300", "-s", "30", "-S", str(seed), fa, t1, t2],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    for t, f in ((t1, r1), (t2, r2)):
        with open(t) as src, open(f, "a") as dst:
            for i, line in enumerate(src):
                dst.write("@" + tag + "_" + line[1:] if i % 4 == 0 else line)
        os.remove(t)


def main(outdir):
    rng = random.Random(SEED)
    mt = read_fasta(os.path.join(outdir, "rCRS_chrM.fasta"))
    nuclear = "".join(rng.choices("ACGT", weights=[0.3, 0.2, 0.2, 0.3], k=NUCLEAR_LEN))
    ref_fa = os.path.join(outdir, "genome.fasta")
    write_fasta(ref_fa, {"chr1": nuclear, "chrM": mt})
    run(["samtools", "faidx", ref_fa])
    run(["bwa", "index", ref_fa], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    numt = list(mt[NUMT[0]:NUMT[1]])
    numt_sites = sorted(rng.sample(range(50, len(numt) - 50), 20))
    numt_truth = []
    for i in numt_sites:
        alt = rng.choice([b for b in "ACGT" if b != numt[i]])
        numt_truth.append(f"{NUMT[0] + i + 1}{numt[i]}>{alt}")
        numt[i] = alt
    nuclear_with_numt = nuclear[:NUMT_INSERT_AT] + "".join(numt) + nuclear[NUMT_INSERT_AT:]

    truth = [("sample", "variant", "expected_af", "source")]
    for k, (sample, profile) in enumerate(PROFILES.items()):
        variants = profile.split()
        het, het_af = HETEROPLASMY[sample]
        main_hap = apply(mt, variants)
        het_hap = apply(mt, variants + [het])
        tmp = {name: os.path.join(outdir, f"{sample}.{name}.tmp.fa") for name in ("main", "het", "nuc")}
        write_fasta(tmp["main"], {"chrM": main_hap})
        write_fasta(tmp["het"], {"chrM": het_hap})
        write_fasta(tmp["nuc"], {"chr1": nuclear_with_numt})
        mt_pairs = len(mt) * MT_COVERAGE // (2 * READ_LEN)
        nuc_pairs = len(nuclear_with_numt) * NUC_COVERAGE // (2 * READ_LEN)
        r1, r2 = (os.path.join(outdir, f"{sample}_R{i}.fq") for i in (1, 2))
        for f in (r1, r2):
            if os.path.exists(f):
                os.remove(f)
        simulate(tmp["main"], int(mt_pairs * (1 - het_af)), SEED + 10 * k + 1, f"{sample}m", r1, r2)
        simulate(tmp["het"], int(mt_pairs * het_af), SEED + 10 * k + 2, f"{sample}h", r1, r2)
        simulate(tmp["nuc"], nuc_pairs, SEED + 10 * k + 3, f"{sample}n", r1, r2)
        bam = os.path.join(outdir, f"{sample}.bam")
        rg = f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA\\tLB:{sample}"
        bwa = subprocess.Popen(["bwa", "mem", "-t", "2", "-R", rg, ref_fa, r1, r2],
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        run(["samtools", "sort", "-o", bam, "-"], stdin=bwa.stdout, stderr=subprocess.DEVNULL)
        bwa.wait()
        run(["samtools", "index", bam])
        for f in [r1, r2, *tmp.values()]:
            os.remove(f)
        truth += [(sample, v, "1.0", "haplogroup profile") for v in variants]
        truth.append((sample, het, f"{het_af}", "heteroplasmy"))
        truth += [(sample, v, f"~{NUC_COVERAGE}/{MT_COVERAGE}", "NuMT (not in reference)") for v in numt_truth]

    for f in os.listdir(outdir):
        if f.startswith("genome.fasta.") and f.split(".")[-1] in {"amb", "ann", "bwt", "pac", "sa"}:
            os.remove(os.path.join(outdir, f))
    with open(os.path.join(outdir, "truth_mito.tsv"), "w") as fh:
        for row in truth:
            fh.write("\t".join(row) + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "tests/data")
