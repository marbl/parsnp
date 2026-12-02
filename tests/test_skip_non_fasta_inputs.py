"""Regression: stray non-FASTA files in a -d directory are skipped with a message.

A .DS_Store, a gzipped genome or an index file next to the genomes used to abort the whole run with a
UnicodeDecodeError traceback (#95).
"""
import gzip
import shutil

from conftest import MERS_GENOMES, MERS_REF_FNA


def test_stray_files_skipped_on_mers(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    shutil.copytree(MERS_GENOMES, genomes)
    (genomes / ".DS_Store").write_bytes(b"\x00\x00\x00\x01Bud1\x00\x00\x10\x00\xff\xfe" * 64)
    with gzip.open(genomes / "extra.fna.gz", "wb") as gz:
        gz.write((MERS_GENOMES / "Qatar3.fna").read_bytes())
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-p", 2, "--skip-phylogeny")
    log = proc.stdout + proc.stderr
    assert "Traceback" not in log
    assert ".DS_Store" in log and "extra.fna.gz" in log and "gzip" in log
    assert (out / "parsnp.xmfa").stat().st_size > 0


def test_looks_like_fasta(parsnp_module, tmp_path):
    assert parsnp_module.looks_like_fasta(str(MERS_REF_FNA)) == (True, "")
    empty = tmp_path / "empty.fna"
    empty.write_text("")
    assert parsnp_module.looks_like_fasta(str(empty))[0] is False
    gb = tmp_path / "x.gbk"
    gb.write_text("LOCUS       X\n")
    assert parsnp_module.looks_like_fasta(str(gb))[0] is False


def test_utf8_headers_are_accepted(parsnp_module, tmp_path):
    """Non-ASCII characters in a FASTA header are valid input, not 'binary'."""
    seq = MERS_REF_FNA.read_text().split("\n", 1)[1]
    accented = tmp_path / "accented.fna"
    accented.write_text(">isolate Jiddah-\u00e9 strain \u00b51\n" + seq, encoding="utf-8")
    assert parsnp_module.looks_like_fasta(str(accented)) == (True, "")
    # a multi-byte character straddling the end of the sniffed block must not be rejected
    straddle = tmp_path / "straddle.fna"
    straddle.write_bytes(b">" + b"x" * 4094 + "\u00e9".encode("utf-8") + b"\nACGT\n")
    assert parsnp_module.looks_like_fasta(str(straddle)) == (True, "")
    binary = tmp_path / "binary.fna"
    binary.write_bytes(b">hdr\nACGT\x00\x00\n")
    assert parsnp_module.looks_like_fasta(str(binary))[0] is False


def test_utf8_header_genome_is_aligned_on_mers(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for name in ("Qatar3.fna", "Qatar4.fna", "Taif_1_2013.fna"):
        shutil.copy(MERS_GENOMES / name, genomes / name)
    hdr, seq = (MERS_GENOMES / "Jeddah_1_2013.fna").read_text().split("\n", 1)
    (genomes / "Jeddah_1_2013.fna").write_text(hdr + " isolate Jiddah-\u00e9\n" + seq, encoding="utf-8")
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-p", 2, "--skip-phylogeny")
    assert "Skipping" not in proc.stdout + proc.stderr
    assert "##SequenceFile Jeddah_1_2013.fna" in (out / "parsnp.xmfa").read_text()


def test_gzipped_reference_is_refused_with_a_reason(run_parsnp, tmp_path):
    import gzip
    ref = tmp_path / "ref.fna.gz"
    ref.write_bytes(gzip.compress(MERS_REF_FNA.read_bytes()))
    proc, _ = run_parsnp("-r", ref, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1 and "gzip" in log and "Traceback" not in log


def test_genome_with_undecodable_bytes_far_into_the_file_is_skipped(run_parsnp, tmp_path):
    import shutil
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:4]:
        shutil.copy(f, genomes / f.name)
    # a valid first record, then a header with a Latin-1 byte well past the part that is sniffed
    (genomes / "latin1.fna").write_bytes(b">ok\n" + b"ACGT" * 5000 + b"\n>caf\xe9\nACGT\n")
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny")
    log = proc.stdout + proc.stderr
    assert "Traceback" not in log and "latin1.fna" in log
    assert "latin1.fna" not in (out / "parsnp.xmfa").read_text()
