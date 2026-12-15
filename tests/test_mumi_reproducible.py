"""Regression: MUMi distances must be the same on every run.

parsnp_core never initialised one field of its reverse-strand table, so the distances written to
all.mumi (which decide which genomes are recruited and which reference is picked automatically)
changed from run to run. Needs a parsnp_core built from this checkout; whether the old code shows
the variation depends on what the allocator returns, so this is a guard, not a proof.
"""
import random

N_GENOMES, LENGTH = 20, 300000


def test_mumi_distances_are_the_same_on_every_run(run_parsnp, tmp_path):
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    (tmp_path / "ref.fna").write_text(f">ref\n{ref}\n")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    complement = str.maketrans("ACGT", "TGCA")
    for i in range(N_GENOMES):
        seq = list(ref)
        for pos in rng.sample(range(LENGTH), LENGTH // 200):
            seq[pos] = rng.choice("ACGT")
        seq = "".join(seq)
        if i % 2:   # half the genomes on the reverse strand
            seq = seq.translate(complement)[::-1]
        (genomes / f"g{i:02}.fna").write_text(f">g{i}\n{seq}\n")

    reports = []
    for run in range(3):
        _, out = run_parsnp("-r", tmp_path / "ref.fna", "-d", genomes, "-M", "-p", 2, outdir=tmp_path / f"out{run}")
        reports.append((out / "config" / "recruited_genomes.lst").read_text())
    assert reports[0].count("\n") == N_GENOMES + 1
    assert reports[1] == reports[0] and reports[2] == reports[0]
