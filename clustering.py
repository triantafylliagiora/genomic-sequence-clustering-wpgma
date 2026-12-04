import numpy as np
from typing import Tuple, Union


def merge_labels(labels: list[str], row: int, col: int) -> list[str]:
    """Create a new cluster label by merging two existing labels.
    The function takes the labels at positions row and col, wraps them
    into one cluster, removes the original labels and inserts the new label at the start of the list."""
    new_label = f"({labels[row]},{labels[col]})"
    new_labels = [labels[k] for k in range(len(labels)) if k not in (row, col)]
    new_labels.insert(0, new_label)
    return new_labels


def find_closest_pair(matrix: np.ndarray) -> Tuple[int, int, float]:
    """Return (row, col, distance) of the closest pair of clusters.
    Zero distances count: identical sequences are the closest possible pair
    and must be merged first. Ties are broken by the first pair found (row-major order)."""
    n = len(matrix)
    if n < 2:
        raise Exception("Malformed input")
    lowest = float("inf")
    row, col = None, None
    for i in range(n):
        for j in range(i + 1, n):
            if matrix[i, j] < lowest:
                lowest = matrix[i, j]
                row, col = i, j
    if row is None:
        raise Exception("Malformed input")
    return row, col, float(lowest)


def reduction_matrix(matrix: np.ndarray, labels: list[str]) -> Tuple[np.ndarray, list[str]]:
    """Merge the closest pair of clusters into a new cluster and build the reduced
    distance matrix with the WPGMA rule: d(new, k) = (d(row, k) + d(col, k)) / 2.
    The new cluster is placed at index 0."""
    row, col, _ = find_closest_pair(matrix)

    b = []
    for i in range(len(matrix)):
        if i not in (row, col):
            b.append((matrix[row, i] + matrix[col, i]) / 2)

    new_matrix = np.delete(matrix, [row, col], axis=0)
    new_matrix = np.delete(new_matrix, [row, col], axis=1)

    size = len(new_matrix) + 1
    WPGMA_matrix = np.zeros((size, size))
    WPGMA_matrix[1:, 1:] = new_matrix
    WPGMA_matrix[1:, 0] = b
    WPGMA_matrix[0, 1:] = b
    WPGMA_matrix[0, 0] = 0

    new_labels = merge_labels(labels, row, col)

    return WPGMA_matrix, new_labels


def _validate(matrix, labels) -> np.ndarray:
    if not isinstance(matrix, (list, np.ndarray)) or not all(isinstance(l, str) for l in labels):
        raise Exception("malformed input")
    matrix = np.array(matrix, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or matrix.shape[0] != len(labels):
        raise Exception("malformed input")
    if len(labels) > 1 and not np.any(matrix[~np.eye(len(labels), dtype=bool)]):
        raise Exception("Sequences are identical. They should be further examined.")
    return matrix


def Cluster(matrix: Union[list[list[float]], np.ndarray], labels: list[str]) -> str:
    """Perform WPGMA clustering until one cluster remains.
    Input : list(list(float)), list(string)
    Output : string (representing the tree topology, e.g. ((A,B),C))"""
    matrix = _validate(matrix, labels)
    labels = list(labels)
    while len(labels) > 1:
        matrix, labels = reduction_matrix(matrix, labels)
    return labels[0]


def ClusterWithHeights(matrix: Union[list[list[float]], np.ndarray], labels: list[str]) -> Tuple[str, list[Tuple[int, int, float, int]]]:
    """WPGMA clustering that also records the tree's branch lengths.

    Returns:
      newick: the tree in Newick format with branch lengths, e.g. ((A:0.5,B:0.5):1.0,C:1.5);
              Each merge happens at height d/2, so the tree is ultrametric.
      merges: one (cluster_a, cluster_b, distance, size) row per merge in SciPy linkage
              format: leaves are 0..n-1 and the cluster made at step k gets id n+k.
    """
    matrix = _validate(matrix, labels)
    n = len(labels)
    nodes = [(label, 0.0, i, 1) for i, label in enumerate(labels)]  # (newick, height, id, size)
    merges = []
    while len(nodes) > 1:
        row, col, d = find_closest_pair(matrix)
        (na, ha, ia, sa), (nb, hb, ib, sb) = nodes[row], nodes[col]
        h = d / 2
        merged = (f"({na}:{h - ha:.6g},{nb}:{h - hb:.6g})", h, n + len(merges), sa + sb)
        merges.append((min(ia, ib), max(ia, ib), d, sa + sb))
        matrix, _ = reduction_matrix(matrix, [str(k) for k in range(len(nodes))])
        nodes = [merged] + [nodes[k] for k in range(len(nodes)) if k not in (row, col)]
    return nodes[0][0] + ";", merges
