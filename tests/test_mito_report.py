import csv
import gzip

VCF = """##fileformat=VCFv4.2
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}
chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT:AD:AF:DP\t0|1:1,300:0.997:301
chrM\t3243\t.\tA\tG\t.\tPASS\t.\tGT:AD:AF:DP\t0/1:240,80:0.250:320
chrM\t3539\t.\tC\tA\t.\tpossible_numt\t.\tGT:AD:AF:DP\t0/1:330,15:0.044:345
chrM\t8270\t.\tCACCCCCTCT\tC\t.\tPASS\t.\tGT:AD:AF:DP\t0/1:200,100:0.333:300
"""
HAPLO = '"SampleID"\t"Haplogroup"\t"Rank"\t"Quality"\t"Range"\n"{s}"\t"T2b4"\t"1"\t"0.86"\t"1-16569"\n'
METRICS = "## METRICS CLASS\tpicard.analysis.WgsMetrics\nGENOME_TERRITORY\tMEAN_COVERAGE\tSD_COVERAGE\tMEDIAN_COVERAGE\n16569\t299.5\t10\t302\n"


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def test_report(report_mod, tmp_path):
    with gzip.open(tmp_path / "S1.filtered.vcf.gz", "wt") as fh:
        fh.write(VCF.format(s="S1"))
    (tmp_path / "S2.filtered.vcf").write_text(VCF.format(s="S2").replace("0.250", "0.600"))
    (tmp_path / "S1.haplogrep.txt").write_text(HAPLO.format(s="S1"))
    (tmp_path / "S1.wgs_metrics.txt").write_text(METRICS)
    out = tmp_path / "out"
    rc = report_mod.main(["--vcf", str(tmp_path / "S1.filtered.vcf.gz"), str(tmp_path / "S2.filtered.vcf"),
                          "--haplogroups", str(tmp_path / "S1.haplogrep.txt"),
                          "--metrics", str(tmp_path / "S1.wgs_metrics.txt"), "--outdir", str(out)])
    assert rc == 0

    variants = rows(out / "mito_variants.tsv")
    assert len(variants) == 8
    v = {(r["sample"], r["pos"]): r for r in variants}
    assert v[("S1", "73")]["class"] == "homoplasmic"
    assert v[("S1", "3243")]["class"] == "heteroplasmic"
    assert v[("S1", "3243")]["alt_depth"] == "80"
    assert v[("S1", "8270")]["type"] == "INDEL"
    assert v[("S1", "3539")]["filter"] == "possible_numt"

    summary = {r["sample"]: r for r in rows(out / "mito_summary.tsv")}
    assert summary["S1"]["haplogroup"] == "T2b4"
    assert summary["S1"]["mean_coverage"] == "299.5"
    assert summary["S1"]["pass_variants"] == "3"
    assert summary["S1"]["homoplasmic"] == "1"
    assert summary["S1"]["heteroplasmic"] == "2"
    assert summary["S1"]["filtered_variants"] == "1"
    assert summary["S2"]["max_heteroplasmy_af"] == "0.6000"
    assert summary["S2"]["haplogroup"] == ""

    matrix = list(csv.reader(open(out / "mito_heteroplasmy_matrix.tsv"), delimiter="\t"))
    assert matrix[0] == ["variant", "S1", "S2"]
    m = {r[0]: r[1:] for r in matrix[1:]}
    assert m["m.3243A>G"] == ["0.2500", "0.6000"]
    assert "m.3539C>A" not in m          # filtered records are left out of the matrix
    assert (out / "mito_summary_mqc.tsv").read_text().startswith("# id: 'mito_summary'")


def test_custom_homoplasmy_threshold(report_mod, tmp_path):
    (tmp_path / "S.vcf").write_text(VCF.format(s="S"))
    report_mod.main(["--vcf", str(tmp_path / "S.vcf"), "--homoplasmy", "0.2", "--outdir", str(tmp_path / "o")])
    s = rows(tmp_path / "o" / "mito_summary.tsv")[0]
    assert s["homoplasmic"] == "3" and s["heteroplasmic"] == "0"
