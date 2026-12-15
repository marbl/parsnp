"""Regression: a reference with two sequences of the same name.

The contigs were collected in a dict keyed on the name, so all but the last of them were dropped
without a word and the alignment ran on a shorter reference.
"""
from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta


def test_duplicate_reference_sequence_names_are_rejected(run_parsnp, tmp_path):
    (_, seq), = read_fasta(MERS_REF_FNA)
    ref = tmp_path / "dup.fna"
    ref.write_text(f">contig1 first half\n{seq[:15000]}\n>contig1 second half\n{seq[15000:]}\n")
    proc, _ = run_parsnp("-r", ref, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert "more than one sequence named 'contig1'" in log
