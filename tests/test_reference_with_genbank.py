"""Regression: -r together with -g on a multi-contig reference.

The -r FASTA was rewritten with its contigs sorted by length and aligned in that order, while
harvesttools took the contigs from the GenBank file in record order. With a short contig before a
long one, every VCF position (and the annotation track in parsnp.ggr) was on the wrong contig.
"""
from conftest import MERS_GENOMES, MERS_REF_FNA, read_fasta

SPLIT = 10000   # short contig first, so that sorting by length changes the order


def _genbank_record(name, seq):
    lines = [f"LOCUS       {name:<16} {len(seq):>11} bp    DNA              UNK 01-JAN-1980",
             f"DEFINITION  {name}.", f"ACCESSION   {name}", f"VERSION     {name}", "KEYWORDS    .",
             "SOURCE      .", "  ORGANISM  .", "            .", "FEATURES             Location/Qualifiers",
             "ORIGIN"]
    seq = seq.lower()
    for i in range(0, len(seq), 60):
        chunk = seq[i:i + 60]
        lines.append(f"{i + 1:>9} " + " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10)))
    return "\n".join(lines) + "\n//\n"


def _two_contig_reference(tmp_path, fasta_order=("ctgA", "ctgB")):
    (_, seq), = read_fasta(MERS_REF_FNA)
    contigs = {"ctgA": seq[:SPLIT].upper(), "ctgB": seq[SPLIT:].upper()}
    fna = tmp_path / "ref2.fna"
    fna.write_text("".join(f">{n}\n{contigs[n]}\n" for n in fasta_order))
    gbk = tmp_path / "ref2.gbk"
    gbk.write_text("".join(_genbank_record(n, contigs[n]) for n in ("ctgA", "ctgB")))
    return fna, gbk


def _sites(out):
    return sorted(tuple(l.split("\t")[:2]) for l in (out / "parsnp.vcf").read_text().splitlines()
                  if not l.startswith("#"))


def test_reference_fasta_with_genbank_keeps_positions_on_mers(run_parsnp, tmp_path):
    fna, gbk = _two_contig_reference(tmp_path)
    args = ("-d", MERS_GENOMES, "-p", 2, "--vcf", "--skip-phylogeny")
    _, out_g = run_parsnp("-g", gbk, *args, outdir=tmp_path / "out_g")
    _, out_rg = run_parsnp("-r", fna, "-g", gbk, *args, outdir=tmp_path / "out_rg")
    sites = _sites(out_rg)
    assert len(sites) > 100
    assert {chrom for chrom, _ in sites} == {"ctgA", "ctgB"}
    assert sites == _sites(out_g)


def test_reference_fasta_that_does_not_match_the_genbank_is_rejected(run_parsnp, tmp_path):
    fna, gbk = _two_contig_reference(tmp_path, fasta_order=("ctgB", "ctgA"))
    proc, _ = run_parsnp("-r", fna, "-g", gbk, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert "do not hold the same sequences in the same order" in log
