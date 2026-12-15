"""Regression: spaces in the output, genome or reference path broke the run.

parsnp built its commands as strings and split them on whitespace, so "-o 'out dir'" stopped at the first
external command; partition.py and extend.py cut file names at the first space when reading XMFA headers;
and parsnp_core created directories with system("mkdir " + path).
"""
import os
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


@pytest.fixture
def spaced(tmp_path):
    """(reference, genome dir, output dir), each inside a directory with a space in its name."""
    root = tmp_path / "my project"
    genomes = root / "my genomes"
    genomes.mkdir(parents=True)
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:12]:
        shutil.copy(f, genomes / f.name)
    (root / "ref dir").mkdir()
    ref = root / "ref dir" / MERS_REF_FNA.name
    shutil.copy(MERS_REF_FNA, ref)
    return ref, genomes, root / "out dir"


PARTITIONING = pytest.mark.parametrize("mode", [("--no-partition",), ("--min-partition-size", "4")],
                                       ids=["single-run", "partitioned"])


@PARTITIONING
def test_run_completes_with_spaces_in_every_directory(run_parsnp, spaced, mode):
    ref, genomes, out = spaced
    run_parsnp("-r", ref, "-d", genomes, "-c", "-p", 2, "--vcf", "--use-fasttree", *mode, outdir=out)
    for name in ("parsnp.xmfa", "parsnp.ggr", "parsnp.maf", "parsnp.snps.mblocks", "parsnp.vcf", "parsnp.tree"):
        assert (out / name).stat().st_size > 0, name
    assert (out / "parsnp.xmfa").read_text().count("##SequenceFile ") == 13


@PARTITIONING
def test_alignment_with_spaces_in_file_names(run_parsnp, spaced, mode):
    """File names with spaces align (tree building is left out: newick labels cannot hold them as is)."""
    ref, genomes, out = spaced
    spaced_ref = ref.with_name("my ref.fna")
    ref.rename(spaced_ref)
    first = sorted(genomes.glob("*.fna"))[0]
    first.rename(genomes / "my genome.fna")
    run_parsnp("-r", spaced_ref, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", *mode, outdir=out)
    xmfa = (out / "parsnp.xmfa").read_text()
    assert "##SequenceFile my ref.fna.ref\n" in xmfa
    assert "##SequenceFile my genome.fna\n" in xmfa
    assert xmfa.count("##SequenceFile ") == 13
    assert (out / "parsnp.maf").stat().st_size > 0


def test_recombination_filter_with_spaces_in_the_output_path(run_parsnp, spaced):
    """-x makes parsnp_core create blocks/ directories itself; needs a core built from this checkout."""
    if _source_built_core() is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    if shutil.which("Profile") is None:
        pytest.skip("PhiPack (Profile) not on PATH")
    ref, genomes, out = spaced
    run_parsnp("-r", ref, "-d", genomes, "-c", "-p", 2, "-x", "--no-partition", "--skip-phylogeny", outdir=out)
    assert (out / "parsnp.xmfa").stat().st_size > 0
    assert (out / "parsnp.rec").exists()
    assert any((out / "blocks").glob("b*/seq.fna"))
