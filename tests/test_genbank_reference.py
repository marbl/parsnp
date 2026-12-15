"""Regression: GenBank references (-g) are parsed with Biopython.

The old hand-rolled parser required a legacy "GI:" token (absent from current NCBI downloads), kept only
the first record of a multi-record file and only the last of several files.
"""
import argparse
import os
import re
import shutil
import signal
import subprocess
import sys

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, MERS_REF_GBK, REPO, read_fasta


@pytest.fixture
def gbk_without_gi(tmp_path):
    """England1.gbk as NCBI serves it today: no 'GI:' on the VERSION line or in db_xrefs."""
    text = MERS_REF_GBK.read_text()
    text = re.sub(r"(?m)^(VERSION\s+\S+)\s+GI:\d+", r"\1", text)
    text = re.sub(r'(?m)^\s+/db_xref="GI:\d+"\n', "", text)
    assert "GI:" not in text
    p = tmp_path / "England1_nogi.gbk"
    p.write_text(text)
    return p


@pytest.fixture
def gbk_two_records(tmp_path, gbk_without_gi):
    """A two-record GenBank file (the MERS record twice, second one renamed)."""
    rec = gbk_without_gi.read_text()
    accession = re.search(r"(?m)^VERSION\s+(\S+)", rec).group(1)
    base = accession.split(".")[0]
    second = rec.replace(base, "SECOND01")
    p = tmp_path / "two_records.gbk"
    p.write_text(rec + second)
    return p, [accession, accession.replace(base, "SECOND01")]


def _parse(parsnp_module, tmp_path, *gbks):
    (tmp_path / "out" / "tmp").mkdir(parents=True)
    args = argparse.Namespace(genbank=[str(g) for g in gbks])
    ref, files = parsnp_module.parse_genbank_files(args, str(tmp_path / "out"))
    return read_fasta(ref), files


def test_genbank_without_gi_parses(parsnp_module, tmp_path, gbk_without_gi):
    recs, _ = _parse(parsnp_module, tmp_path, gbk_without_gi)
    (_, expected), = read_fasta(MERS_REF_FNA)
    assert len(recs) == 1
    assert recs[0][0] == "KC164505.2"
    assert recs[0][1] == expected.upper()


def test_genbank_all_records_of_a_file(parsnp_module, tmp_path, gbk_two_records):
    gbk, ids = gbk_two_records
    recs, _ = _parse(parsnp_module, tmp_path, gbk)
    assert [h for h, _ in recs] == ids


def test_genbank_all_files(parsnp_module, tmp_path, gbk_without_gi, gbk_two_records):
    gbk2, ids = gbk_two_records
    recs, files = _parse(parsnp_module, tmp_path, gbk_without_gi, gbk2)
    assert len(files) == 2
    assert len(recs) == 3


def test_genbank_reference_end_to_end_on_mers(run_parsnp, gbk_without_gi):
    _, out = run_parsnp("-g", gbk_without_gi, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    assert (out / "parsnp.xmfa").stat().st_size > 0
    assert (out / "parsnp.ggr").stat().st_size > 0


def test_two_record_genbank_reference_is_aligned_whole_on_mers(run_parsnp, tmp_path):
    """Both records of a GenBank reference must be in the alignment, not only the first."""
    from Bio import SeqIO
    rec = SeqIO.read(str(MERS_REF_GBK), "genbank")
    first, second = rec[:12000], rec[12000:]
    for part, name in ((first, "PARTA"), (second, "PARTB")):
        part.id = part.name = part.description = name
        part.annotations = {"molecule_type": "DNA"}
    gbk = tmp_path / "two_records.gbk"
    SeqIO.write([first, second], str(gbk), "genbank")
    _, out = run_parsnp("-g", gbk, "-d", MERS_GENOMES, "-c", "-p", 2, "--skip-phylogeny", "--no-partition")
    xmfa = (out / "parsnp.xmfa").read_text()
    lengths = [l for l in xmfa.splitlines() if l.startswith("##SequenceLength")]
    assert lengths[0] == f"##SequenceLength {len(rec.seq)}bp"
    ends = [int(m) for m in re.findall(r"^> ?1:\d+-(\d+) ", xmfa, re.M)]
    assert max(ends) > 29000   # the alignment reaches into the second record


def test_genbank_reference_with_windows_line_endings_on_mers(parsnp_dir, tmp_path):
    """harvesttools never returned from a GenBank file with CRLF line endings, so the run hung after the
    alignment."""
    gbk = tmp_path / "England1_crlf.gbk"
    gbk.write_bytes(open(MERS_REF_GBK, "rb").read().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:5]:
        shutil.copy(f, genomes / f.name)
    out = tmp_path / "out"
    cmd = [sys.executable, str(REPO / "parsnp"), "-o", str(out), "-g", str(gbk), "-d", str(genomes), "-c",
           "-p", "2", "--skip-phylogeny"]
    # its own process group, so that a hung harvesttools is stopped with it
    proc = subprocess.Popen(cmd, env=dict(os.environ, PARSNPDIR=str(parsnp_dir)), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        log, _ = proc.communicate(timeout=180)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.communicate()
        pytest.fail("parsnp did not finish within 3 minutes with a CRLF GenBank reference")
    assert proc.returncode == 0, log[-3000:]
    assert (out / "parsnp.ggr").stat().st_size > 0
    assert open(gbk, "rb").read().count(b"\r\n") > 100   # the user's file is left as it is
