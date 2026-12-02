"""Regression: failed partitions are reported and handled instead of crashing the run.

With -c (no filtering), a genome that shares no multi-MUMs with the reference makes its partition's
parsnp_core run produce no alignment. parsnp used to treat that as success (exit code 0) and then crash
with FileNotFoundError while merging; when the partition intersection was empty (#153) it carried on
with 0 reference bases and no hint of which genomes were responsible.
"""
import random
import shutil

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO


def _random_genome(path, seed, length=30000):
    rng = random.Random(seed)
    path.write_text(f">{path.stem}\n" + "".join(rng.choice("ACGT") for _ in range(length)) + "\n")


def test_one_failed_partition_is_dropped_on_mers(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    shutil.copytree(MERS_GENOMES, genomes)
    _random_genome(genomes / "junk_genome.fna", seed=1)
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "--min-partition-size", 10,
                           "-p", 2, "--skip-phylogeny")
    log = proc.stdout + proc.stderr
    assert "Traceback" not in log
    assert "1 of 5 partitions failed" in log
    # The run must not claim the dropped genomes were aligned, and must say so again at the end.
    n_in_xmfa = (out / "parsnp.xmfa").read_text().count("##SequenceFile ")
    assert f"Aligned {n_in_xmfa} genomes" in log
    assert log.rstrip().splitlines()[-1].count("MISSING from the output") == 1
    xmfa = (out / "parsnp.xmfa").read_text()
    assert "junk_genome" not in xmfa
    assert xmfa.count("##SequenceFile ") > 30   # the genomes of the four good partitions are there


def test_all_partitions_failed_exits_cleanly(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for i in range(4):
        _random_genome(genomes / f"junk{i}.fna", seed=10 + i)
    proc, _ = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "--min-partition-size", 2,
                         "-p", 2, "--skip-phylogeny", check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "Traceback" not in log
    assert "All 2 partitions failed" in log


@pytest.fixture(scope="module")
def partition_module():
    import sys
    sys.path.insert(0, str(REPO))
    return pytest.importorskip("partition")


def test_empty_intersection_names_low_coverage_partition(partition_module, caplog):
    # Two partitions aligned the MERS reference; a third aligned only a sliver disjoint from them.
    chunks = {
        "0000000000": {0: [(0, 30000)]},
        "0000000001": {0: [(0, 30000)]},
        "0000000002": {0: [(30050, 30100)]},
    }
    with caplog.at_level("WARNING"):
        result = partition_module.get_intersected_intervals(chunks)
    assert sum(len(v) for v in result.values()) == 0
    assert f"{partition_module.CHUNK_PREFIX}-0000000002: 50" in caplog.text


def test_no_partitions_raises_clear_error(partition_module):
    with pytest.raises(ValueError, match="No partition"):
        partition_module.get_intersected_intervals({})


def test_phylogeny_is_skipped_when_dropped_partitions_leave_too_few_genomes(run_parsnp, tmp_path):
    """4 sequences are enough for a tree, but not once the junk genome's partition is dropped."""
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:3]:
        shutil.copy(f, genomes / f.name)
    _random_genome(genomes / "junk_genome.fna", seed=1)
    proc, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "--min-partition-size", 2, "-p", 2, check=False)
    log = proc.stdout + proc.stderr
    assert proc.returncode == 0, log[-2000:]
    assert "Skipping phylogeny construction" in log
    assert (out / "parsnp.xmfa").stat().st_size > 0


def test_crash_of_parsnp_core_is_not_reported_as_divergence(parsnp_module, tmp_path, monkeypatch, caplog):
    out = tmp_path / "out"
    (out / "log").mkdir(parents=True)
    (out / "parsnpAligner.ini").write_text(";\n")
    monkeypatch.setattr(parsnp_module, "run_logged_command", lambda **kw: 139)
    assert parsnp_module.run_parsnp_aligner(str(out)) == 139
    text = caplog.text
    assert "exit code 139" in text and "divergent" not in text
