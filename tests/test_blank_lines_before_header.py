"""Regression: a FASTA file that starts with a blank line broke the run.

parsnp_core took the first line of a file as its header, whatever it held. With a blank line first, the
genome got an empty header and its real header line started a second contig, so every block of that
genome was labeled "s2" and parsnp crashed converting the alignment to MAF
(AttributeError: 'NoneType' object has no attribute 'groups'). Recent Biopython (seen with 1.88)
also refuses such a file, which broke parsnp's own FASTA reading (MAF conversion, --validate-input). A header ending in a carriage return
(Windows line endings) was written to the XMFA with it. Needs a parsnp_core built from this checkout
(bin/parsnp_core or $PARSNP_CORE); skipped otherwise.
"""
import os
import re
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO, read_fasta


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


@pytest.mark.parametrize("extra", [(), ("--validate-input",)], ids=["default", "validate-input"])
@pytest.mark.parametrize("newline", ["\n", "\r\n"], ids=["unix", "windows"])
def test_genome_starting_with_blank_lines_on_mers(run_parsnp, tmp_path, newline, extra):
    if _source_built_core() is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    originals = sorted(MERS_GENOMES.glob("*.fna"))[:4]
    for f in originals[1:]:
        shutil.copy(f, genomes / f.name)
    hdr, seq = read_fasta(originals[0])[0]
    lines = ["", "", ">" + hdr] + [seq[i:i + 70] for i in range(0, len(seq), 70)]
    (genomes / "blank_first.fna").write_bytes((newline.join(lines) + newline).encode())

    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", *extra)

    assert "Traceback" not in proc.stdout + proc.stderr
    xmfa = (out / "parsnp.xmfa").read_bytes().decode()
    block = re.search(r"##SequenceIndex (\d+)\n##SequenceFile blank_first\.fna\n##SequenceHeader (.*)\n"
                      r"##SequenceLength (\d+)bp", xmfa)
    index, header, length = block.groups()
    assert header == ">" + hdr          # not empty, and no trailing carriage return
    assert int(length) == len(seq)
    labels = set(re.findall(rf"(?m)^> ?{index}:\d+-\d+ [+-] cluster\d+ (s\d+):", xmfa))
    assert labels == {"s1"}             # one contig, not an empty one followed by the real one
    maf = (out / "parsnp.maf").read_text()
    assert f"blank_first#{hdr.split()[0]}" in maf
