"""Regression: auto-picking the reference (-q without -r) must not overwrite the user's query file.

The sorted copy of the picked reference was written to `ref`, which at that point still pointed at the
query FASTA, so the user's input file was overwritten.
"""
import hashlib
import shutil

from conftest import MERS_GENOMES, MERS_REF_FNA


def test_query_file_untouched_on_mers(run_parsnp, tmp_path):
    query = tmp_path / "query.fna"
    shutil.copy(MERS_REF_FNA, query)
    before = hashlib.sha256(query.read_bytes()).hexdigest()
    _, out = run_parsnp("-q", query, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    assert hashlib.sha256(query.read_bytes()).hexdigest() == before
    assert (out / "parsnp.xmfa").stat().st_size > 0


def _sequence_files(xmfa):
    return [l.split(" ", 1)[1] for l in xmfa.read_text().splitlines() if l.startswith("##SequenceFile ")]


def test_autopick_uses_a_genome_as_reference_and_keeps_the_query_on_mers(run_parsnp, tmp_path):
    query = tmp_path / "query.fna"
    shutil.copy(MERS_REF_FNA, query)
    _, out = run_parsnp("-q", query, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny")
    files = _sequence_files(out / "parsnp.xmfa")
    genomes = {f.name for f in MERS_GENOMES.glob("*.fna")}
    assert files[0].endswith(".ref") and files[0][:-4] in genomes, files[0]   # the picked reference
    assert "query.fna" in files
    assert len(files) == len(set(files))


def test_query_that_is_also_in_the_genome_directory_is_aligned_once(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:8]:
        shutil.copy(f, genomes / f.name)
    query = sorted(genomes.glob("*.fna"))[3]
    _, out = run_parsnp("-q", query, "-d", genomes, "-p", 2, "--skip-phylogeny")
    files = _sequence_files(out / "parsnp.xmfa")
    assert len(files) == 8, files
    assert len({f[:-4] if f.endswith(".ref") else f for f in files}) == 8


def test_query_with_the_name_of_another_genome_is_refused(run_parsnp, tmp_path):
    query = tmp_path / sorted(MERS_GENOMES.glob("*.fna"))[0].name   # same name, different file
    shutil.copy(MERS_REF_FNA, query)
    proc, _ = run_parsnp("-q", query, "-d", MERS_GENOMES, "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1 and "same file name" in log and "Traceback" not in log


def test_autopick_without_the_mumi_filter_is_refused(run_parsnp, tmp_path):
    query = tmp_path / "query.fna"
    shutil.copy(MERS_REF_FNA, query)
    proc, out = run_parsnp("-q", query, "-d", MERS_GENOMES, "-c", "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1 and "-q without -r" in log and "Traceback" not in log
