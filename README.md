# Sequence clustering with WPGMA, from scratch

A small Python pipeline that goes from DNA sequences to a tree: Needleman-Wunsch global alignment, Jukes-Cantor distances and WPGMA clustering, each written by hand with only NumPy. The goal was to understand what tools like Clustal or SciPy do under the hood, so the implementation is checked against SciPy in the tests.

MSc course project by Triantafyllia Giora and Jesus Esteban.

![WPGMA tree for a simulated sequence family](figures/simulated_family_tree.png)

*Tree built by this pipeline for 8 simulated 120 bp sequences (`examples/simulated_family.fasta`). The sequences were evolved along a known tree (two clades, A and B, each with two sub-groups), and the pipeline recovers that structure.*

## Pipeline

| Step | Module | What it does |
|---|---|---|
| 1. Parse | `fasta_parser.py` | Reads standard FASTA (multi-line) or one-record-per-line files; checks labels are unique and sequences only contain A, C, G, T |
| 2. Align | `sequence_alignment.py` | Needleman-Wunsch global alignment for every pair (match +5, mismatch −2, linear gap −6) |
| 3. Distance | `distance_matrix.py` | p-distance over ungapped columns, then Jukes-Cantor correction d = −¾ ln(1 − 4p/3); saturated pairs (p ≥ 0.75) get d = 30 |
| 4. Cluster | `clustering.py` | WPGMA: repeatedly merge the closest pair of clusters, and set the new cluster's distance to every other cluster to the plain average of the two merged rows |

The output is a Newick tree with branch lengths. WPGMA assumes a molecular clock, so the tree is ultrametric: each merge sits at height d/2.

## Quick start

```bash
git clone https://github.com/triantafylliagiora/genomic-sequence-clustering-wpgma.git
cd genomic-sequence-clustering-wpgma
pip install -r requirements.txt

python demo.py examples/simulated_family.fasta        # step-by-step output and Newick tree
python plot_tree.py examples/simulated_family.fasta   # saves tree.png
python -m pytest tests                                 # 36 tests
```

Using the modules directly:

```python
from fasta_parser import ParseSeqFile
from sequence_alignment import AlignByDP
from distance_matrix import ComputeDistMatrix
from clustering import Cluster, ClusterWithHeights

seqs = ParseSeqFile("examples/simulated_family.fasta")   # [(label, sequence), ...]
D = ComputeDistMatrix(AlignByDP(seqs))                    # n x n Jukes-Cantor distances
labels = [label for label, _ in seqs]

Cluster(D, labels)              # topology only: '(((B2_a,B2_b),(B1_a,B1_b)),...)'
ClusterWithHeights(D, labels)   # Newick with branch lengths, plus SciPy-style merge table
```

## Input format

Both layouts work and can be mixed:

```
>seq1 optional description          >seq1 ACGTACGT
ACGTACGTACGT                        >seq2 ACGTTCGT
ACGT
>seq2
ACGTTCGTACGA
```

In the standard layout the label is the first word of the header. In the one-line layout, everything after the label is read as sequence when it contains only A, C, G and T.

## Tests

`tests/test_pipeline.py` covers parsing (both formats, malformed input), alignment, the Jukes-Cantor formula, and clustering. The key check builds random distance matrices and confirms that our WPGMA merge distances match `scipy.cluster.hierarchy.linkage(method="weighted")`, which is WPGMA, on 20 random cases.

## Limitations

- Linear gap penalty, not affine; alignment is O(nm) per pair in pure Python, so this is meant for tens of short sequences, not genomes.
- Pairwise alignments are done independently (no multiple sequence alignment), and gapped columns are ignored when counting differences.
- WPGMA gives correct trees only when rates are roughly equal across lineages. Neighbour-joining or maximum likelihood would be the next step for real data.
- `examples/toy_one_line.fasta` uses primate names as labels, but the sequences are invented 16 bp strings for demonstration only.

## License

MIT, see `LICENSE`.
