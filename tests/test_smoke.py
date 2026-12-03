"""Smoke test: the default pipeline runs end to end on examples/mers_virus.

In CI this exercises the parsnp_core built from this checkout (see .github/workflows/tests.yml).
"""
from conftest import MERS_GENOMES, MERS_REF_FNA

N_GENOMES = len(list(MERS_GENOMES.glob("*.fna")))


def test_default_pipeline_on_mers(run_parsnp):
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-p", 2, "--vcf")
    log = proc.stdout + proc.stderr
    assert "Traceback" not in log
    for name in ("parsnp.xmfa", "parsnp.ggr", "parsnp.maf", "parsnp.snps.mblocks", "parsnp.tree", "parsnp.vcf"):
        assert (out / name).stat().st_size > 0, f"{name} missing or empty"
    # reference + every genome is in the alignment
    assert (out / "parsnp.xmfa").read_text().count("##SequenceFile ") == N_GENOMES + 1
    # the tree has one leaf per aligned sequence
    assert (out / "parsnp.tree").read_text().count(".fna") == N_GENOMES + 1
    # MERS genomes are ~99% identical: the core should cover almost all of the 30 kb reference
    snps = [l for l in (out / "parsnp.vcf").read_text().splitlines() if not l.startswith("#")]
    assert len(snps) > 100
