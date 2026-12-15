"""Regression: a soft-masked (lower-case) reference must not change the variant calls (#118).

harvesttools compares the reference file with the alignment case-sensitively. Lower-case reference
bases were written to the VCF as a lower-case REF with the upper-case base as ALT, and the reference
itself got a non-zero genotype there.
"""
from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta


def _vcf_rows(out):
    return [l.split("\t") for l in (out / "parsnp.vcf").read_text().splitlines() if not l.startswith("#")]


def test_soft_masked_reference_gives_the_same_vcf_on_mers(run_parsnp, tmp_path):
    (name, seq), = read_fasta(MERS_REF_FNA)
    seq = seq.upper()
    upper = tmp_path / "ref.fna"
    upper.write_text(f">{name}\n{seq}\n")
    masked_dir = tmp_path / "masked"
    masked_dir.mkdir()
    masked = masked_dir / "ref.fna"   # same file name, so the VCF sample columns are named alike
    masked.write_text(f">{name}\n{seq[:1000]}{seq[1000:8000].lower()}{seq[8000:]}\n")

    _, out_upper = run_parsnp("-r", upper, "-d", MERS_GENOMES, "-p", 2, "--vcf", "--skip-phylogeny",
                              outdir=tmp_path / "out_upper")
    _, out_masked = run_parsnp("-r", masked, "-d", MERS_GENOMES, "-p", 2, "--vcf", "--skip-phylogeny",
                               outdir=tmp_path / "out_masked")
    rows = _vcf_rows(out_masked)
    assert len(rows) > 100
    assert all(r[3].isupper() for r in rows), "lower-case REF in the VCF"
    assert all(r[9] == "0" for r in rows), "the reference differs from itself"
    assert rows == _vcf_rows(out_upper)
