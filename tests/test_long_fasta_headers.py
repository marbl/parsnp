"""Regression: FASTA header lines of 2500+ characters made parsnp_core silently drop sequence.

The header was read with istream::getline into a fixed buffer; an over-long line set failbit and every
later read failed. A long first header gave a genome of length 0 ("NO MUMS FOUND", no alignment, exit 0);
a long header on a later contig dropped that contig and everything after it. Needs a parsnp_core built
from this checkout (bin/parsnp_core or $PARSNP_CORE); skipped otherwise.
"""
import os
import re
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO, read_fasta

LONG = "x" * 3000


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


def _sequence_lengths(xmfa):
    """{file name: length in bp} from the XMFA header."""
    text = xmfa.read_text()
    return dict(zip(re.findall(r"(?m)^##SequenceFile (\S+)", text),
                    map(int, re.findall(r"(?m)^##SequenceLength (\d+)bp", text))))


def _run(run_parsnp, tmp_path, records):
    """Align three MERS genomes plus `records` (written as long.fna) against the reference."""
    if _source_built_core() is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:3]:
        shutil.copy(f, genomes / f.name)
    with open(genomes / "long.fna", "w") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            fh.writelines(seq[i:i + 70] + "\n" for i in range(0, len(seq), 70))
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", "--no-maf")
    return _sequence_lengths(out / "parsnp.xmfa")


def _source_genome():
    return read_fasta(sorted(MERS_GENOMES.glob("*.fna"))[5])[0][1]


def test_long_first_header_keeps_the_genome(run_parsnp, tmp_path):
    seq = _source_genome()
    lengths = _run(run_parsnp, tmp_path, [("genome " + LONG, seq)])
    assert lengths["long.fna"] == len(seq)


def test_long_header_on_second_contig_keeps_the_contig(run_parsnp, tmp_path):
    seq = _source_genome()
    lengths = _run(run_parsnp, tmp_path, [("contig1", seq[:12000]), ("contig2 " + LONG, seq[12000:])])
    assert lengths["long.fna"] == len(seq)
