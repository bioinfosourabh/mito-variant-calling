#!/usr/bin/env python3
"""Build the standard and shifted mitochondrial references used for calling
across the control region of the circular mtDNA.

Reads that span the artificial break at the end of the linear chrM sequence
(position 16569 -> 1 in rCRS) align poorly. The GATK mitochondrial workflow
therefore aligns reads twice: to the standard sequence, where variants
outside the control region are called, and to a copy rotated by --shift
bases (8000 by default), where the control region lies in the middle of the
sequence and is called. Shifted calls are lifted back with a chain file.

Outputs (in --outdir):
  standard.fasta          the input sequence (contig name kept)
  shifted.fasta           the sequence rotated by --shift bases, same contig name
  ShiftBack.chain         chain file shifted -> standard for LiftoverVcf
  standard.intervals      region called on the standard alignment
  shifted.intervals       control region in shifted coordinates
  artifact_sites.bed      known artefact positions (--artifact-positions), as BED

Coordinates are 1-based and inclusive. The control region wraps the origin,
from --control-start (16025 for rCRS) through the end of the sequence and on
to --control-end (575 for rCRS).

    make_shifted_mt_reference.py --fasta chrM.fasta --outdir mt_ref
"""
from __future__ import annotations

import argparse
import os
import sys


def read_single_fasta(path: str) -> tuple[str, str]:
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    raise ValueError(f"{path}: expected a single sequence, found more than one")
                name = line[1:].split()[0]
            else:
                chunks.append(line.upper())
    if name is None:
        raise ValueError(f"{path}: no FASTA header found")
    return name, "".join(chunks)


def rotate(seq: str, shift: int) -> str:
    """Sequence starting at 1-based position shift+1 of the input."""
    return seq[shift:] + seq[:shift]


def shifted_to_standard(pos: int, shift: int, length: int) -> int:
    """Map a 1-based position on the shifted sequence back to the standard sequence."""
    return (pos - 1 + shift) % length + 1


def standard_to_shifted(pos: int, shift: int, length: int) -> int:
    return (pos - 1 - shift) % length + 1


def chain_text(contig: str, length: int, shift: int) -> str:
    """UCSC chain format, target = shifted reference, query = standard reference."""
    first = length - shift
    return (
        f"chain 3 {contig} {length} + 0 {first} {contig} {length} + {shift} {length} 1\n"
        f"{first}\n\n"
        f"chain 2 {contig} {length} + {first} {length} {contig} {length} + 0 {shift} 2\n"
        f"{shift}\n\n"
    )


def intervals(contig: str, length: int, shift: int, control_start: int, control_end: int) -> tuple[str, str]:
    if not (1 <= control_end < control_start <= length):
        raise ValueError("control region must wrap the origin: 1 <= control_end < control_start <= length")
    standard = f"{contig}:{control_end + 1}-{control_start - 1}"
    s_start = standard_to_shifted(control_start, shift, length)
    s_end = standard_to_shifted(control_end, shift, length)
    if s_start > s_end:
        raise ValueError(f"--shift {shift} does not move the control region away from the sequence ends")
    return standard, f"{contig}:{s_start}-{s_end}"


def write_fasta(path: str, name: str, seq: str) -> None:
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i:i + 70] + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta", required=True, help="FASTA with the mitochondrial sequence only")
    ap.add_argument("--outdir", default=".", help="output directory [.]")
    ap.add_argument("--shift", type=int, default=8000, help="rotation in bases [8000]")
    ap.add_argument("--control-start", type=int, default=16025, help="first base of the control region [16025]")
    ap.add_argument("--control-end", type=int, default=575, help="last base of the control region [575]")
    ap.add_argument("--artifact-positions", help="file with 1-based positions (one per line, '#' comments) to mask")
    args = ap.parse_args(argv)

    try:
        contig, seq = read_single_fasta(args.fasta)
        length = len(seq)
        if not 0 < args.shift < length:
            raise ValueError(f"--shift must be between 1 and {length - 1}")
        standard_iv, shifted_iv = intervals(contig, length, args.shift, args.control_start, args.control_end)
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1

    os.makedirs(args.outdir, exist_ok=True)
    out = lambda name: os.path.join(args.outdir, name)  # noqa: E731
    write_fasta(out("standard.fasta"), contig, seq)
    write_fasta(out("shifted.fasta"), contig, rotate(seq, args.shift))
    with open(out("ShiftBack.chain"), "w") as fh:
        fh.write(chain_text(contig, length, args.shift))
    with open(out("standard.intervals"), "w") as fh:
        fh.write(standard_iv + "\n")
    with open(out("shifted.intervals"), "w") as fh:
        fh.write(shifted_iv + "\n")
    with open(out("artifact_sites.bed"), "w") as fh:
        if args.artifact_positions:
            with open(args.artifact_positions) as src:
                for line in src:
                    line = line.split("#")[0].strip()
                    if line:
                        p = int(line)
                        fh.write(f"{contig}\t{p - 1}\t{p}\n")
    print(f"{contig}\tlength={length}\tstandard={standard_iv}\tshifted={shifted_iv}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
