"""Regression: the last base of a FASTA file that does not end in a newline was dropped.

readfa() cut the last character off every line, assuming it was the newline. For a reference without a
trailing newline the copy parsnp aligns against (<name>.ref) was one base short, so the reference in
every output lacked its last base.
"""
import io

from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta


def test_readfa_keeps_the_last_base(parsnp_module):
    assert list(parsnp_module.readfa(io.StringIO(">a desc\nACGT\nAC"))) == [("a", "ACGTAC")]
    assert list(parsnp_module.readfa(io.StringIO(">a\nACGT\n>b\nGG\n"))) == [("a", "ACGT"), ("b", "GG")]
    assert list(parsnp_module.readfa(io.StringIO(">a\r\nACGT\r\nAC\r\n"))) == [("a", "ACGTAC")]


def test_reference_without_trailing_newline_keeps_its_length_on_mers(run_parsnp, tmp_path):
    hdr, seq = read_fasta(MERS_REF_FNA)[0]
    ref = tmp_path / "ref_no_newline.fna"
    ref.write_text(f">{hdr}\n{seq}")      # no "\n" at the end
    _, out = run_parsnp("-r", ref, "-d", MERS_GENOMES, "-c", "-p", 2, "--skip-phylogeny")
    assert read_fasta(out / "ref_no_newline.fna.ref")[0][1] == seq
    lengths = [l for l in (out / "parsnp.xmfa").read_text().splitlines() if l.startswith("##SequenceLength")]
    assert lengths[0] == f"##SequenceLength {len(seq)}bp"
