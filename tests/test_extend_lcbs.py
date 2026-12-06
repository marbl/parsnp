"""Regression: --extend-lcbs crashed with recent Biopython.

extend.py built a SeqRecord from a plain string. Recent Biopython (seen with 1.88) refuses that with
"TypeError: seq argument should be a Seq or MutableSeq object", so every --extend-lcbs run ended in a
traceback. Older Biopython (1.83) accepted the string, so this test only fails there with the newer one.
"""
import re
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA


def test_extend_lcbs_on_mers(run_parsnp, tmp_path):
    pytest.importorskip("spoa")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:4]:
        shutil.copy(f, genomes / f.name)
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", "--extend-lcbs")
    assert "Traceback" not in proc.stdout + proc.stderr
    xmfa = (out / "parsnp.xmfa").read_text()
    assert len(re.findall(r"(?m)^##SequenceFile ", xmfa)) == 5
    assert xmfa.count("\n=") > 0
