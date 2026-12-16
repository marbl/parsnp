"""gzip-compressed FASTA is accepted for the genomes, the reference and the query (#155)."""
import gzip
import shutil

from conftest import MERS_GENOMES, MERS_REF_FNA

NAMES = ["Qatar3.fna", "Qatar4.fna", "Taif_1_2013.fna", "Jeddah_1_2013.fna", "Al-Hasa_1_2013.fna"]


def gz_copy(src, dst):
    dst.write_bytes(gzip.compress(src.read_bytes()))
    return dst


def test_gzipped_inputs_give_the_same_alignment(run_parsnp, tmp_path):
    plain, packed = tmp_path / "plain", tmp_path / "packed"
    plain.mkdir(); packed.mkdir()
    for name in NAMES:
        shutil.copy(MERS_GENOMES / name, plain / name)
        gz_copy(MERS_GENOMES / name, packed / (name + ".gz"))
    # The reference sits among the genomes, as it often does: the genomes are shuffled from their
    # sorted paths, so its uncompressed copy must sort where the original would.
    shutil.copy(MERS_REF_FNA, plain / "England1.fna")
    ref_gz = gz_copy(MERS_REF_FNA, packed / "England1.fna.gz")
    args = ("-c", "-p", 2, "--skip-phylogeny")
    _, a = run_parsnp("-r", plain / "England1.fna", "-d", plain, *args, outdir=tmp_path / "a", cwd=tmp_path)
    proc, b = run_parsnp("-r", ref_gz, "-d", packed, *args, outdir=tmp_path / "b", cwd=tmp_path)
    order = lambda out: [l.rsplit("/", 1)[1] for l in (out / "parsnpAligner.ini").read_text().splitlines()
                         if l.startswith("file")]
    assert order(a) == order(b)
    assert "Skipping" not in proc.stdout + proc.stderr
    xmfa = (b / "parsnp.xmfa").read_text()
    assert xmfa == (a / "parsnp.xmfa").read_text()
    # genomes are named after the file without its .gz suffix
    assert "##SequenceFile Qatar3.fna\n" in xmfa and ".gz" not in xmfa
    # the uncompressed copies are temporary
    assert not (b / "tmp").exists()


def test_mix_of_compressed_and_uncompressed_genomes(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for i, name in enumerate(NAMES):
        if i % 2:
            shutil.copy(MERS_GENOMES / name, genomes / name)
        else:
            gz_copy(MERS_GENOMES / name, genomes / (name + ".gz"))
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny")
    xmfa = (out / "parsnp.xmfa").read_text()
    assert all(f"##SequenceFile {name}\n" in xmfa for name in NAMES)


def test_gzipped_query_also_among_the_genomes(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for name in NAMES:
        gz_copy(MERS_GENOMES / name, genomes / (name + ".gz"))
    _, out = run_parsnp("-q", genomes / "Qatar3.fna.gz", "-d", genomes, "-p", 2, "--skip-phylogeny")
    xmfa = (out / "parsnp.xmfa").read_text()
    assert xmfa.count("##SequenceFile Qatar3.fna\n") == 1


def test_gzipped_genomes_in_a_partitioned_run(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna")):
        gz_copy(f, genomes / (f.name + ".gz"))
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny",
                           "--min-partition-size", 10)
    assert (out / "partition").is_dir()
    headers = [l for l in (out / "parsnp.xmfa").read_text().splitlines() if l.startswith("##SequenceFile")]
    assert len(headers) == len(list(MERS_GENOMES.glob("*.fna"))) + 1


def test_same_name_compressed_and_uncompressed(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for name in NAMES:
        shutil.copy(MERS_GENOMES / name, genomes / name)
    gz_copy(MERS_GENOMES / "Qatar3.fna", genomes / "Qatar3.fna.gz")
    proc, _ = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1 and "same file stem" in log and "Traceback" not in log


def test_damaged_gzip_reference_is_refused(run_parsnp, tmp_path):
    packed = gzip.compress(MERS_REF_FNA.read_bytes())
    ref = tmp_path / "ref.fna.gz"
    ref.write_bytes(packed[:len(packed) // 2])
    proc, _ = run_parsnp("-r", ref, "-d", MERS_GENOMES, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1 and "could not be decompressed" in log and "Traceback" not in log


def test_mumi_only_reports_the_given_files_and_leaves_no_copies(run_parsnp, tmp_path):
    """-M stops before the usual cleanup: the uncompressed copies must still be removed, and the
    report must name the files that were given, not the temporary copies."""
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for name in NAMES:
        gz_copy(MERS_GENOMES / name, genomes / (name + ".gz"))
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-M")
    rows = (out / "config" / "recruited_genomes.lst").read_text().splitlines()[1:]
    assert sorted(r.split(",")[0] for r in rows) == sorted(str(genomes / (n + ".gz")) for n in NAMES)
    assert not (out / "tmp" / "gunzip").exists()


def test_skipped_genome_is_reported_by_its_given_name(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for name in NAMES:
        gz_copy(MERS_GENOMES / name, genomes / (name + ".gz"))
    (genomes / "notfasta.fna.gz").write_bytes(gzip.compress(b"hello\n"))
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "--skip-phylogeny")
    log = proc.stdout + proc.stderr
    assert f"Skipping {genomes / 'notfasta.fna.gz'}" in log
    assert "notfasta" not in (out / "parsnp.xmfa").read_text()
