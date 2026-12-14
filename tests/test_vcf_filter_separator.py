"""Regression: the VCF FILTER column must separate multiple filters with ';' (#186).

harvesttools <= 1.3 joins them with ':', which bcftools and other VCF readers reject.
"""
from conftest import MERS_GENOMES, MERS_REF_FNA


def test_filter_separator_rewritten(parsnp_module):
    fix = parsnp_module.fix_vcf_filter_separator
    rec = "1\t100\t.\tA\tG\t.\tLCB:REC\t.\tGT\t0\t1\n"
    assert fix(rec) == "1\t100\t.\tA\tG\t.\tLCB;REC\t.\tGT\t0\t1\n"
    # Only the FILTER column changes; headers and single-filter records are left alone.
    assert fix("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"a:b\">\n").endswith("a:b\">\n")
    assert fix("1\t5\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0\t1\n") == "1\t5\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0\t1\n"


def test_vcf_filter_column_on_mers(run_parsnp):
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", MERS_GENOMES, "-x", "--vcf", "-p", 2, "--skip-phylogeny")
    lines = (out / "parsnp.vcf").read_text().splitlines()
    assert lines[0] == "##fileformat=VCFv4.2"
    rows = [l.split("\t") for l in lines if not l.startswith("#")]
    assert rows
    assert not [r[6] for r in rows if ":" in r[6]]
