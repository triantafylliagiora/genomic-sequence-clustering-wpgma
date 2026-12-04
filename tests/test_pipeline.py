import os
import sys

import numpy as np
import pytest
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fasta_parser import ParseSeqFile
from sequence_alignment import AlignByDP, get_needleman_wunsch, get_traceback
from distance_matrix import ComputeDistMatrix, corrected_distance
from clustering import Cluster, ClusterWithHeights

EXAMPLES = os.path.join(ROOT, "examples")


# ---------- FASTA parsing ----------

def write(tmp_path, text):
    p = tmp_path / "in.fasta"
    p.write_text(text)
    return str(p)


def test_one_line_format(tmp_path):
    f = write(tmp_path, ">a ACGT\n>b acgg\n")
    assert ParseSeqFile(f) == [("a", "ACGT"), ("b", "ACGG")]


def test_standard_multiline_format(tmp_path):
    f = write(tmp_path, ">a some description\nACGT\nAC\n\n>b\nGGTT\n")
    assert ParseSeqFile(f) == [("a", "ACGTAC"), ("b", "GGTT")]


@pytest.mark.parametrize("text", [
    "ACGT\n",                 # sequence without header
    ">a ACGN\n",              # invalid character
    ">a\n",                   # header without sequence
    ">a ACGT\n>a GGGG\n",     # duplicate label
])
def test_malformed_input_raises(tmp_path, text):
    with pytest.raises(Exception):
        ParseSeqFile(write(tmp_path, text))


def test_missing_file_raises():
    with pytest.raises(Exception):
        ParseSeqFile("does_not_exist.fasta")


# ---------- Alignment ----------

def test_identical_sequences_align_without_gaps():
    assert get_traceback("ACGT", "ACGT") == ("ACGT", "ACGT")
    assert get_needleman_wunsch("ACGT", "ACGT")[4][4] == 4 * 5


def test_single_deletion_gives_one_gap():
    a, b = get_traceback("ACGTT", "ACTT")
    assert len(a) == len(b) == 5
    assert b.count("-") == 1 and a.count("-") == 0
    assert a.replace("-", "") == "ACGTT" and b.replace("-", "") == "ACTT"


def test_align_all_pairs():
    seqs = [("a", "ACGT"), ("b", "ACGA"), ("c", "TTTT")]
    assert set(AlignByDP(seqs)) == {(0, 1), (0, 2), (1, 2)}


# ---------- Distances ----------

def test_jukes_cantor():
    assert corrected_distance(0.0) == 0.0
    assert corrected_distance(0.1) == pytest.approx(-0.75 * np.log(1 - 4 / 3 * 0.1))
    assert corrected_distance(0.8) == 30.0  # saturation


def test_distance_matrix_is_symmetric_with_zero_diagonal():
    seqs = ParseSeqFile(os.path.join(EXAMPLES, "simulated_family.fasta"))
    D = np.array(ComputeDistMatrix(AlignByDP(seqs)))
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0)


# ---------- WPGMA clustering ----------

def test_identical_sequences_are_joined_first():
    seqs = ParseSeqFile(os.path.join(EXAMPLES, "toy_one_line.fasta"))
    D = ComputeDistMatrix(AlignByDP(seqs))
    tree = Cluster(D, [s[0] for s in seqs])
    assert "(Human,Chimp)" in tree or "(Chimp,Human)" in tree


def test_all_identical_raises():
    with pytest.raises(Exception):
        Cluster([[0, 0], [0, 0]], ["a", "b"])


def test_simulated_family_recovers_true_groups():
    seqs = ParseSeqFile(os.path.join(EXAMPLES, "simulated_family.fasta"))
    tree = Cluster(ComputeDistMatrix(AlignByDP(seqs)), [s[0] for s in seqs])
    for group in ["A1", "A2", "B1", "B2"]:
        assert f"({group}_a,{group}_b)" in tree or f"({group}_b,{group}_a)" in tree


@pytest.mark.parametrize("seed", range(20))
def test_merge_heights_match_scipy_weighted_linkage(seed):
    """Our WPGMA must give the same merge distances as SciPy's 'weighted' linkage (= WPGMA)."""
    rng = np.random.default_rng(seed)
    n = int(rng.integers(3, 12))
    pts = rng.normal(size=(n, 4))
    D = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
    _, merges = ClusterWithHeights(D, [f"s{i}" for i in range(n)])
    ours = sorted(m[2] for m in merges)
    ref = sorted(linkage(squareform(D, checks=False), method="weighted")[:, 2])
    assert np.allclose(ours, ref)


def test_newick_has_branch_lengths_and_is_ultrametric():
    D = np.array([[0, 2, 6], [2, 0, 6], [6, 6, 0]], dtype=float)
    newick, merges = ClusterWithHeights(D, ["a", "b", "c"])
    assert newick == "((a:1,b:1):2,c:3);"
    assert [m[2] for m in merges] == [2.0, 6.0]
