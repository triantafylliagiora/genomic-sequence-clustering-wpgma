"""Draw the WPGMA tree for a FASTA file as a dendrogram.

Usage: python plot_tree.py <fasta_file> [output.png]
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.cluster.hierarchy import dendrogram

from fasta_parser import ParseSeqFile
from sequence_alignment import AlignByDP
from distance_matrix import ComputeDistMatrix
from clustering import ClusterWithHeights


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    fasta_file = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "tree.png"

    sequences = ParseSeqFile(fasta_file)
    labels = [label for label, _ in sequences]
    distances = ComputeDistMatrix(AlignByDP(sequences))
    newick, merges = ClusterWithHeights(distances, labels)
    print(newick)

    # Our own merges, in SciPy's linkage format; SciPy is only used for drawing.
    Z = np.array(merges, dtype=float)
    fig, ax = plt.subplots(figsize=(8, 0.45 * len(labels) + 1.5))
    dendrogram(Z, labels=labels, orientation="left", ax=ax, color_threshold=0)
    ax.set_xlabel("Jukes-Cantor distance at which clusters merge")
    ax.set_title(f"WPGMA tree: {fasta_file}")
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
