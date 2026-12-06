"""Regression: the MUM search read past the end of a sequence that shares no character with the reference.

Find_UM skipped leading characters that do not occur in the indexed reference region without looking for
the end of the buffer. A genome with no A/C/G/T at all sent it off
the end, and so did a gap between two anchors that holds only the N padding parsnp puts between contigs.
parsnp_core then segfaulted, but only on some runs of the same input, so each test here runs the aligner
several times. Needs a parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE); skipped
otherwise.
"""
import os
import re
import shutil
import subprocess

import pytest

from conftest import MERS_GENOMES, MERS_REF_FNA, REPO, read_fasta

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
REPEATS = 12


def revcomp(s):
    return "".join(COMP.get(c, "N") for c in reversed(s))


class Lcg:
    """Small linear congruential generator, so the genomes do not depend on the Python version."""
    def __init__(self, seed):
        self.state = seed & 0xFFFFFFFF

    def below(self, n):
        self.state = (1664525 * self.state + 1013904223) & 0xFFFFFFFF
        return (self.state >> 8) % n


def variant(anc, seed, snp_per_1000, n_inv, n_move, n_dup, n_contigs):
    """`anc` with inversions, translocations and duplications, then SNPs, then cut into shuffled contigs."""
    r = Lcg(seed)
    s = anc
    for _ in range(n_inv):
        a = r.below(len(s) - 3000); b = a + 200 + r.below(2500)
        s = s[:a] + revcomp(s[a:b]) + s[b:]
    for _ in range(n_move):
        a = r.below(len(s) - 3000); b = a + 200 + r.below(2500)
        seg = s[a:b]; s = s[:a] + s[b:]; c = r.below(len(s)); s = s[:c] + seg + s[c:]
    for _ in range(n_dup):
        a = r.below(len(s) - 3000); b = a + 200 + r.below(1500); c = r.below(len(s))
        s = s[:c] + s[a:b] + s[c:]
    out = []
    for ch in s:
        if r.below(1000) < snp_per_1000 and ch in "ACGT":
            ch = "ACGT"[("ACGT".index(ch) + 1 + r.below(3)) % 4]
        out.append(ch)
    s = "".join(out)
    cuts = sorted({1000 + r.below(len(s) - 2000) for _ in range(n_contigs - 1)})
    parts = [s[a:b] for a, b in zip([0] + cuts, cuts + [len(s)])]
    order = list(range(len(parts)))
    for i in range(len(order) - 1, 0, -1):
        j = r.below(i + 1); order[i], order[j] = order[j], order[i]
    return [(f"contig{n + 1}", revcomp(parts[i]) if r.below(2) else parts[i]) for n, i in enumerate(order)]


def _source_built_core():
    for cand in (os.environ.get("PARSNP_CORE"), REPO / "bin" / "parsnp_core"):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return str(cand)
    return None


def _write_fasta(path, records):
    with open(path, "w") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            fh.writelines(seq[i:i + 70] + "\n" for i in range(0, len(seq), 70))


def _rerun_core(run_parsnp, genomes, tmp_path, last=None):
    """(return codes, LCB counts, ini) of REPEATS direct parsnp_core runs on `genomes` against the MERS reference."""
    core = _source_built_core()
    if core is None:
        pytest.skip("needs parsnp_core built from this checkout (bin/parsnp_core or $PARSNP_CORE)")
    # parsnp writes the aligner's ini before running it; the run itself may fail, which is the point
    _, out = run_parsnp("-r", MERS_REF_FNA, "-d", genomes, "-c", "-p", 2, "--skip-phylogeny", "--no-maf",
                        "--no-partition", check=False)
    ini = (out / "parsnpAligner.ini").read_text()
    if last:
        # parsnp shuffles the genomes; put the one under test in the last slot, where master crashes
        files = re.findall(r"(?m)^file\d+=(.*)$", ini)
        files.sort(key=lambda f: os.path.basename(f) == last)
        ini = re.sub(r"(?m)^file(\d+)=.*$", lambda m: f"file{m.group(1)}={files[int(m.group(1)) - 1]}", ini)
    codes, logs = [], []   # logs: number of LCBs written by each run
    for n in range(REPEATS):
        outdir = tmp_path / f"core{n}"
        outdir.mkdir()
        ini_path = tmp_path / f"core{n}.ini"
        ini_path.write_text(re.sub(r"(?m)^outdir=.*$", f"outdir={outdir}", ini))
        proc = subprocess.run([core, str(ini_path)], cwd=tmp_path, capture_output=True, text=True, timeout=600)
        codes.append(proc.returncode)
        xmfa = outdir / "parsnpAligner.xmfa"
        logs.append(xmfa.read_text().count("\n=") if xmfa.exists() else 0)
    return codes, logs, ini


def test_genome_without_bases_does_not_crash_the_aligner(run_parsnp, tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for f in sorted(MERS_GENOMES.glob("*.fna"))[:3]:
        shutil.copy(f, genomes / f.name)
    _write_fasta(genomes / "nobases.fna", [("nothing to align", "N" * 30000)])
    codes, lcbs, ini = _rerun_core(run_parsnp, genomes, tmp_path, last="nobases.fna")
    assert "nobases.fna" in ini
    assert codes == [0] * REPEATS
    # no MUM can span a genome that has no bases, so there is nothing to align
    assert lcbs == [0] * REPEATS


def test_rearranged_contigs_do_not_crash_the_aligner(run_parsnp, tmp_path):
    """Default parameters, three rearranged copies of the MERS reference, two of them in three contigs."""
    ancestor = read_fasta(MERS_REF_FNA)[0][1].upper()
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    # (seed, SNPs per 1000 bases, inversions, translocations, duplications, contigs)
    for n, spec in enumerate([(2900, 5, 2, 1, 1, 1), (2901, 7, 0, 0, 1, 3), (2902, 5, 1, 2, 0, 3)]):
        _write_fasta(genomes / f"v{n}.fna", variant(ancestor, *spec))
    codes, lcbs, _ = _rerun_core(run_parsnp, genomes, tmp_path)
    assert codes == [0] * REPEATS
    assert min(lcbs) > 0 and len(set(lcbs)) == 1   # every run aligned, and all runs agree
