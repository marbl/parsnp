"""Regression: a genome that shares the reference's file name must not vanish from the MAF unannounced.

parsnp.maf lists the reference once. A genome with the same file name as the reference is skipped so the
reference is not listed twice when it is also in the genome directory (the usual case, harmless). But a
*different* genome that merely has the same file name was dropped from the MAF without any message,
although it is in parsnp.xmfa, the VCF and the tree.
"""
import shutil

from conftest import MERS_GENOMES, MERS_REF_FNA

WARNING = "left out of parsnp.maf"


def test_different_genome_with_reference_name_is_reported_on_mers(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    shutil.copytree(MERS_GENOMES, genomes)
    # Same file name as the reference (England1.fna), but another isolate's sequence.
    shutil.copy(MERS_GENOMES / "Jordan-N3_2012.fna", genomes / MERS_REF_FNA.name)
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-p", 2, "--skip-phylogeny")
    log = proc.stdout + proc.stderr
    assert WARNING in log
    assert str(genomes / MERS_REF_FNA.name) in log
    assert (out / "parsnp.maf").stat().st_size > 0


def test_reference_copy_in_genome_dir_is_not_reported_on_mers(run_parsnp):
    # examples/mers_virus/genomes contains England1.fna, identical to the reference.
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    assert WARNING not in proc.stdout + proc.stderr
    assert (out / "parsnp.maf").stat().st_size > 0
