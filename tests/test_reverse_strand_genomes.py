"""With --sensitive, a genome given as its reverse complement is aligned as fully as the same genome given forward.

By default the search for matches between the anchors does not reach a genome on the reverse
strand, so such genomes lose alignment. --sensitive makes that search strand-aware.
"""
import random

from conftest import MERS_REF_FNA

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_fasta(path):
    lines = path.read_text().splitlines()
    return lines[0], "".join(lines[1:]).upper()


def mutate(seq, rng, rate):
    """Substitutions at `rate`, so that anchors are sparse and the search between them matters."""
    seq = list(seq)
    for i in range(len(seq)):
        if seq[i] in "ACGT" and rng.random() < rate:
            seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    return "".join(seq)


def aligned_columns(xmfa):
    """Total alignment columns over all LCBs of an XMFA file."""
    total, rows, in_first = 0, 0, False
    for line in xmfa.read_text().splitlines():
        if line.startswith("#"):
            continue
        if line.startswith(">"):
            rows += 1
            in_first = rows == 1
        elif line.startswith("="):
            rows = 0
        elif in_first:
            total += len(line)
    return total


def run_forward_and_flipped(run_parsnp, tmp_path, *options):
    _, ref = read_fasta(MERS_REF_FNA)
    rng = random.Random(7)
    genomes = [mutate(ref, rng, 0.02) for _ in range(8)]

    columns = {}
    for name, flip in (("forward", False), ("flipped", True)):
        d = tmp_path / name
        d.mkdir(exist_ok=True)
        for i, seq in enumerate(genomes):
            if flip and i % 2 == 0:
                seq = seq.translate(COMPLEMENT)[::-1]
            (d / f"g{i}.fna").write_text(f">g{i}\n{seq}\n")
        _, out = run_parsnp("-r", MERS_REF_FNA, "-d", d, "-c", "--skip-phylogeny", *options,
                            outdir=tmp_path / f"out_{name}{len(options)}")
        columns[name] = aligned_columns(out / "parsnp.xmfa")
    return len(ref), columns


def test_sensitive_aligns_reverse_complemented_genomes_like_forward_ones(run_parsnp, tmp_path):
    ref_length, columns = run_forward_and_flipped(run_parsnp, tmp_path, "--sensitive")
    assert columns["forward"] > 0.9 * ref_length
    assert columns["flipped"] >= 0.99 * columns["forward"], columns


def test_sensitive_aligns_more_than_the_default_when_genomes_are_reverse_complemented(run_parsnp, tmp_path):
    _, default = run_forward_and_flipped(run_parsnp, tmp_path)
    _, sensitive = run_forward_and_flipped(run_parsnp, tmp_path, "--sensitive")
    assert sensitive["flipped"] > default["flipped"], (default, sensitive)
    # with every genome forward the option only adds its guard against short matches across long gaps
    assert sensitive["forward"] >= 0.99 * default["forward"], (default, sensitive)
