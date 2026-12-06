"""Regression: parsnp.unalign (-u/--unaligned) lost bases and whole regions.

Every region was written one base short, single-base regions were skipped (two-base ones had a header and
no sequence), and output stopped for all genomes as soon as the last genome had no regions left. Needs a
parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE); skipped otherwise.
"""
import os
import re
import shutil
import subprocess

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO, read_fasta


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


def _as_core_sees_it(fasta):
    return re.sub("[^ACGT]", "N", read_fasta(fasta)[0][1].upper())


def _read_unalign(path):
    """[(file name, 0-based inclusive start, end, sequence)]"""
    records = []
    for chunk in path.read_text().split("=\n"):
        if not chunk.strip():
            continue
        header, _, body = chunk.partition("\n")
        m = re.match(r">\d+:(\d+)-(\d+) \+ (\S+)$", header)
        assert m, header
        records.append((m.group(3), int(m.group(1)), int(m.group(2)), body.replace("\n", "")))
    return records


@pytest.fixture
def unaligned_run(run_parsnp, tmp_path):
    """(genome sequences by file name, unaligned records, aligned intervals by file name)."""
    if _source_built_core() is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:8]:
        shutil.copy(f, genomes / f.name)
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-u", "-p", 2, "--skip-phylogeny")

    # parsnp_core stores every base that is not A, C, G or T as N
    seqs = {f.name: _as_core_sees_it(f) for f in genomes.glob("*.fna")}
    ref = next(out.glob("*.ref"))
    seqs[ref.name] = _as_core_sees_it(ref)
    records = _read_unalign(out / "parsnp.unalign")

    xmfa = (out / "parsnp.xmfa").read_text()
    index_to_name = dict(zip(re.findall(r"(?m)^##SequenceIndex (\d+)", xmfa),
                             re.findall(r"(?m)^##SequenceFile (\S+)", xmfa)))
    aligned = {name: [] for name in seqs}   # 1-based inclusive
    for idx, start, end in re.findall(r"(?m)^>\s*(\d+):(\d+)-(\d+) ", xmfa):
        aligned[index_to_name[idx]].append((int(start), int(end)))
    return seqs, records, aligned, out


def test_each_unaligned_record_holds_exactly_its_region(unaligned_run):
    seqs, records, _, _ = unaligned_run
    assert records
    for name, start, end, seq in records:
        assert len(seq) == end - start + 1, f"{name}:{start}-{end} has {len(seq)} bases"
        assert seq.upper() == seqs[name][start:end + 1], f"{name}:{start}-{end}"


def test_every_base_outside_the_alignment_is_in_parsnp_unalign(unaligned_run):
    seqs, records, aligned, _ = unaligned_run
    for name, seq in seqs.items():
        covered = [False] * len(seq)
        for start, end in aligned[name]:
            covered[start - 1:end] = [True] * (end - start + 1)
        for rname, start, _, rseq in records:
            if rname == name:
                covered[start:start + len(rseq)] = [True] * len(rseq)
        missing = [i for i, c in enumerate(covered) if not c]
        assert not missing, f"{name}: {len(missing)} bases in neither parsnp.xmfa nor parsnp.unalign, e.g. {missing[:5]}"


def test_no_aligned_base_is_listed_as_unaligned(unaligned_run):
    """Only the MUMs counted as aligned, so every base between two MUMs of an LCB (each SNP, for a start)
    was written to parsnp.unalign although it is in the alignment."""
    seqs, records, aligned, _ = unaligned_run
    for name, seq in seqs.items():
        in_lcb = [False] * len(seq)
        for start, end in aligned[name]:
            in_lcb[start - 1:end] = [True] * (end - start + 1)
        both = [i for rname, start, _, rseq in records if rname == name
                for i in range(start, start + len(rseq)) if in_lcb[i]]
        assert not both, f"{name}: {len(both)} bases are in parsnp.xmfa and in parsnp.unalign, e.g. {both[:5]}"


def test_regions_do_not_depend_on_which_genome_is_last(unaligned_run, tmp_path):
    """Output used to stop once the last genome had no regions left, cutting the others short.

    A guard for the rewritten loop: on the MERS genomes the old code happens not to truncate, so this
    test also passes without the fix (the other two tests do not).
    """
    _, records, _, out = unaligned_run
    expected = sorted((name, start, end) for name, start, end, _ in records)
    ini = (out / "parsnpAligner.ini").read_text()
    files = re.findall(r"(?m)^file\d+=(.*)$", ini)
    assert len(files) == 8
    for shift in range(1, len(files)):
        rotated = files[shift:] + files[:shift]
        outdir = tmp_path / f"rot{shift}"
        outdir.mkdir()
        new_ini = re.sub(r"(?m)^file(\d+)=.*$", lambda m: f"file{m.group(1)}={rotated[int(m.group(1)) - 1]}", ini)
        new_ini = re.sub(r"(?m)^outdir=.*$", f"outdir={outdir}", new_ini)
        ini_path = tmp_path / f"rot{shift}.ini"
        ini_path.write_text(new_ini)
        proc = subprocess.run([_source_built_core(), str(ini_path)], cwd=tmp_path,
                              capture_output=True, text=True, timeout=600)
        assert proc.returncode == 0, proc.stderr[-2000:]
        got = sorted((name, start, end) for name, start, end, _ in _read_unalign(outdir / "parsnp.unalign"))
        assert got == expected, f"regions differ when {os.path.basename(rotated[-1])} is the last genome"
