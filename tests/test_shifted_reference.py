import pytest


def read_seq(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


def test_rcrs_outputs_match_gatk_resources(shift_mod, rcrs, tmp_path):
    assert shift_mod.main(["--fasta", str(rcrs), "--outdir", str(tmp_path)]) == 0
    std, sh = read_seq(tmp_path / "standard.fasta"), read_seq(tmp_path / "shifted.fasta")
    assert len(std) == len(sh) == 16569
    assert sh == std[8000:] + std[:8000]
    assert (tmp_path / "standard.intervals").read_text().strip() == "chrM:576-16024"
    assert (tmp_path / "shifted.intervals").read_text().strip() == "chrM:8025-9144"
    assert (tmp_path / "ShiftBack.chain").read_text() == (
        "chain 3 chrM 16569 + 0 8569 chrM 16569 + 8000 16569 1\n8569\n\n"
        "chain 2 chrM 16569 + 8569 16569 chrM 16569 + 0 8000 2\n8000\n\n")
    assert open(tmp_path / "shifted.fasta").readline().strip() == ">chrM"


@pytest.mark.parametrize("pos", [1, 575, 576, 8000, 8001, 16024, 16025, 16569])
def test_coordinate_round_trip(shift_mod, pos):
    s = shift_mod.standard_to_shifted(pos, 8000, 16569)
    assert shift_mod.shifted_to_standard(s, 8000, 16569) == pos


def test_shifted_base_identity(shift_mod, rcrs, tmp_path):
    shift_mod.main(["--fasta", str(rcrs), "--outdir", str(tmp_path)])
    std, sh = read_seq(tmp_path / "standard.fasta"), read_seq(tmp_path / "shifted.fasta")
    for pos in (1, 73, 263, 3243, 16126, 16569):
        assert sh[shift_mod.standard_to_shifted(pos, 8000, 16569) - 1] == std[pos - 1]


def test_artifact_bed(shift_mod, rcrs, tmp_path):
    pos = tmp_path / "pos.txt"
    pos.write_text("# comment\n301\n3107  # N in rCRS\n")
    shift_mod.main(["--fasta", str(rcrs), "--outdir", str(tmp_path), "--artifact-positions", str(pos)])
    assert (tmp_path / "artifact_sites.bed").read_text() == "chrM\t300\t301\nchrM\t3106\t3107\n"


def test_mt_contig_name_kept(shift_mod, tmp_path):
    fa = tmp_path / "mt.fa"
    fa.write_text(">MT some description\n" + "ACGT" * 4000 + "\n")
    assert shift_mod.main(["--fasta", str(fa), "--outdir", str(tmp_path / "o"),
                           "--control-start", "15000", "--control-end", "500"]) == 0
    assert (tmp_path / "o" / "standard.intervals").read_text().startswith("MT:501-14999")


@pytest.mark.parametrize("args, message", [
    (["--shift", "0"], "--shift"),
    (["--control-start", "100", "--control-end", "200"], "control region"),
    (["--shift", "100"], "does not move the control region"),
])
def test_invalid_settings(shift_mod, rcrs, tmp_path, capsys, args, message):
    assert shift_mod.main(["--fasta", str(rcrs), "--outdir", str(tmp_path)] + args) == 1
    assert message in capsys.readouterr().err


def test_rejects_multi_sequence_fasta(shift_mod, tmp_path, capsys):
    fa = tmp_path / "two.fa"
    fa.write_text(">chrM\nACGT\n>chr1\nACGT\n")
    assert shift_mod.main(["--fasta", str(fa), "--outdir", str(tmp_path / "o")]) == 1
    assert "single sequence" in capsys.readouterr().err
