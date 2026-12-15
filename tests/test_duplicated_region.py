"""Genomes are aligned to the right copy of a region that occurs twice, on opposite strands.

The reference carries an element and a second, diverged copy of it on the other strand. Some
genomes carry both copies, some only the first, and some a single copy with the sequence of the
second. The genomes differ from the reference by substitutions only, so the true reference
position of every base is known and the alignment can be scored against it.

A match was only required to be unique within one strand, so a stretch that also occurs on the
other strand of the reference or of a genome passed as a MUM, and a genome could then be aligned
to the other copy, which shows up as SNPs that are not there.
"""
import random
import re

import pytest

from conftest import MERS_REF_FNA

COMPLEMENT = str.maketrans("ACGT", "TGCA")
ELEMENT = (8000, 14000)       # the first copy, in reference coordinates
CENTER = (1500, 4500)         # the part of the element in which the two copies differ
INSERT_AT = 22000             # where the second copy is inserted


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def substitute(base, rng):
    return rng.choice([b for b in "ACGT" if b != base])


def simulate(rng, own_snps):
    """Returns the reference, and for each genome its sequence and the reference position of each base.

    With own_snps, the genomes that carry both copies have substitutions of their own in the first
    copy, so that the reference matches their second copy over a longer stretch than their first.
    """
    lines = MERS_REF_FNA.read_text().splitlines()
    base = "".join(c if c in "ACGT" else "A" for c in "".join(lines[1:]).upper())
    a0, a1 = ELEMENT
    second = list(base[a0:a1])
    for i in range(*CENTER):
        if rng.random() < 0.08:
            second[i] = substitute(second[i], rng)
    second = "".join(second)
    ref = base[:INSERT_AT] + revcomp(second) + base[INSERT_AT:]
    b0, b1 = INSERT_AT, INSERT_AT + (a1 - a0)
    outside = [p for p in range(len(ref)) if not (a0 <= p < a1 or b0 <= p < b1)]

    # parsnp passes the genomes to the aligner in a fixed, shuffled order of their sorted names.
    # Without own_snps the wrong copy was only chosen for a genome with both copies that came after
    # one with the second copy's sequence, which is where the name "both_as_reference" puts it.
    genomes = {}
    for name, kind, flip in (("both_as_reference", "both", False), ("both_flipped", "both", True),
                             ("first_a", "first", False), ("first_b", "first", True),
                             ("first_c", "first", False), ("second_a", "second", False),
                             ("second_b", "second", True)):
        seq, pos = list(ref), list(range(len(ref)))
        if name != "both_as_reference" or own_snps:        # otherwise both_as_reference is the reference itself
            for p in rng.sample(outside, 30):
                seq[p] = substitute(seq[p], rng)
        if kind == "both" and own_snps:
            for p in (300, 900, 2000, 2600, 3300, 4100, 5200, 5700):
                seq[a0 + p] = substitute(seq[a0 + p], rng)
        if kind == "second":
            seq[a0:a1] = list(second)
        if kind != "both":
            del seq[b0:b1], pos[b0:b1]
        seq = "".join(seq)
        if flip:
            seq, pos = revcomp(seq), pos[::-1]
        genomes[name] = (seq, pos)
    return ref, genomes


def read_xmfa(path):
    """The sequence names, and the LCBs as lists of (index, start, end, strand, aligned row)."""
    names, blocks, rows = [], [], []
    for line in path.read_text().splitlines():
        if line.startswith("##SequenceFile"):
            names.append(line.split()[1])
        elif line.startswith(">"):
            m = re.match(r"> ?(\d+):(\d+)-(\d+) ([+-])", line)
            rows.append([int(m[1]), int(m[2]), int(m[3]), m[4], ""])
        elif line.startswith("="):
            blocks.append(rows)
            rows = []
        elif not line.startswith("#") and rows:
            rows[-1][4] += line.upper()
    return names, blocks


def run_and_score(run_parsnp, tmp_path, own_snps, *options):
    """Simulate, align and score: columns, aligned bases, bases on the wrong copy, false SNP columns."""
    ref, genomes = simulate(random.Random(5), own_snps)
    ref_fna = tmp_path / "ref.fna"
    ref_fna.write_text(f">ref\n{ref}\n")
    qdir = tmp_path / "genomes"
    qdir.mkdir()
    for name, (seq, _) in genomes.items():
        (qdir / f"{name}.fna").write_text(f">{name}\n{seq}\n")

    _, out = run_parsnp("-r", ref_fna, "-d", qdir, "-c", "--skip-phylogeny", *options)
    names, blocks = read_xmfa(out / "parsnp.xmfa")

    aligned = wrong_copy = false_snp_columns = columns = 0
    for rows in blocks:
        coords = []                   # for each row, the genome position of every column (None at a gap)
        for _, start, end, strand, row in rows:
            positions, k = [], 0
            for ch in row:
                if ch == "-":
                    positions.append(None)
                else:
                    positions.append(start - 1 + k if strand == "+" else end - 1 - k)
                    k += 1
            coords.append(positions)
        assert names[rows[0][0] - 1].startswith("ref")
        columns += len(rows[0][4])
        for c in range(len(rows[0][4])):
            ref_pos = coords[0][c]
            bases = {row[4][c] for row in rows}
            misplaced = False
            for (index, *_), positions in zip(rows[1:], coords[1:]):
                if ref_pos is None or positions[c] is None:
                    continue
                name = names[index - 1].rsplit(".fna", 1)[0]
                aligned += 1
                if genomes[name][1][positions[c]] != ref_pos:
                    wrong_copy += 1
                    misplaced = True
            if misplaced and "-" not in bases and len(bases) > 1:
                false_snp_columns += 1

    return len(ref), dict(columns=columns, aligned=aligned, wrong_copy=wrong_copy, false_snp_columns=false_snp_columns)


@pytest.mark.parametrize("own_snps", [False, True], ids=["copies_as_in_reference", "own_snps_in_first_copy"])
def test_genomes_are_aligned_to_the_right_copy(run_parsnp, tmp_path, own_snps):
    ref_length, summary = run_and_score(run_parsnp, tmp_path, own_snps)
    # the alignment still covers most of the reference outside the duplicated element
    assert summary["columns"] > 0.6 * ref_length, summary
    assert summary["false_snp_columns"] == 0, summary
    # a base at the edge of a block can sit one copy over without changing the alignment
    assert summary["wrong_copy"] <= 0.0005 * summary["aligned"], summary


def test_mum_unique_per_strand_restores_the_earlier_search(run_parsnp, tmp_path):
    """--mum-unique-per-strand checks uniqueness within a strand only, which pairs the wrong copies here."""
    _, summary = run_and_score(run_parsnp, tmp_path, False, "--mum-unique-per-strand")
    assert summary["wrong_copy"] > 1000, summary
