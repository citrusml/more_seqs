#!/usr/bin/env python3
"""Evaluate TCS, TCSr, TCSr_norm, and TCSr2 for all inferred trees of a single HOG."""

import argparse
from collections import deque
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import toytree


def load_taxa_lineages(tsv_path: Path) -> Dict[str, Set[str]]:
    """Load ``{species_code: set(clade_tokens)}`` from ``*_taxa.tsv``."""
    taxa_map: Dict[str, Set[str]] = {}
    for line in tsv_path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) >= 3:
            taxa_map[parts[0].strip()] = {
                tok.strip() for tok in parts[2].split(",") if tok.strip()
            }
    return taxa_map


def compute_tree_tcs(
    tree_newick: str,
    taxa_map: Dict[str, Set[str]],
    method: str = "",
) -> float:
    """Compute rooted TCS (DessimozLab/ampliphy-analysis compatible)."""
    if not tree_newick or not tree_newick.strip():
        return math.nan
    try:
        t = toytree.tree(tree_newick.strip())
    except Exception:
        return math.nan

    if method != "gs":
        for node in t.treenode.traverse():
            if node.dist < 0:
                if hasattr(node, "_dist"):
                    node._dist = 0.0
                else:
                    node.dist = 0.0
        try:
            t = t.mod.root_on_minimal_ancestor_deviation()
        except Exception:
            try:
                t = t.mod.root_on_midpoint()
            except Exception:
                pass

    for n in t.treenode.iter_leaves():
        clean_name = n.name.strip("'\"")
        n.lineage = taxa_map.get(clean_name[:5], set())

    def _overlap(node: Any) -> Set[str]:
        if node.is_leaf():
            node.leaf_size = 1
            node.leaf_acc = 0
            node.tax_score = 0
            return node.lineage
        sets: List[Set[str]] = []
        leaf_size = 0
        leaf_acc = 0
        tax_score = 0
        for c in node.children:
            sets.append(_overlap(c))
            leaf_size += c.leaf_size
            leaf_acc += c.leaf_acc
            tax_score += c.tax_score
        valid_sets = [s for s in sets if s]
        if valid_sets:
            nset = valid_sets[0].copy()
            for cs in valid_sets[1:]:
                nset = nset.intersection(cs)
            node.tax_score = tax_score + len(nset) * leaf_size
        else:
            nset = set()
            node.tax_score = tax_score
        node.leaf_size = leaf_size
        node.leaf_acc = leaf_acc + leaf_size
        return nset

    root = t.treenode
    overlap = _overlap(root)
    if root.leaf_size <= 0:
        return 0.0
    return float((root.tax_score - root.leaf_acc * len(overlap)) / root.leaf_size)


def _build_unrooted_graph(tree_newick: str) -> Tuple[Dict[int, Set[int]], Dict[str, int]]:
    """Build an undirected adjacency list and leaf map from a Newick string."""
    t = toytree.tree(tree_newick.strip())
    adj: Dict[int, Set[int]] = {}
    node_id: Dict[Any, int] = {}
    leaf_map: Dict[str, int] = {}

    for idx, node in enumerate(t.treenode.traverse()):
        node_id[node] = idx
        adj[idx] = set()
        if node.is_leaf():
            leaf_map[node.name.strip("'\"")] = idx

    for node in t.treenode.traverse():
        u = node_id[node]
        for child in node.children:
            v = node_id[child]
            adj[u].add(v)
            adj[v].add(u)

    root_idx = node_id[t.treenode]
    if len(adj[root_idx]) == 2:
        u, v = tuple(adj[root_idx])
        adj[u].discard(root_idx)
        adj[v].discard(root_idx)
        adj[u].add(v)
        adj[v].add(u)
        del adj[root_idx]

    return adj, leaf_map


def _count_clade_groups(
    adj: Dict[int, Set[int]],
    all_leaves: Set[int],
    clade_leaves: Set[int],
) -> int:
    """Count groups ``k_c`` formed by ``clade_leaves`` on the unrooted tree.

    Matches ``src/tcsr_calculator.py:count_clade_groups_in_tree`` exactly by
    iteratively pruning ``clade_leaves`` and internal nodes devoid of non-clade
    leaves, then counting boundary edges connecting pruned subtrees to the
    non-clade backbone.
    """
    n_leaves = len(all_leaves)
    n_c = len(clade_leaves)

    if n_c == n_leaves:
        return 0
    if n_c <= 1 or (n_leaves - n_c) <= 1:
        return 1

    non_c_leaves = all_leaves - clade_leaves
    degrees = {u: len(nbrs) for u, nbrs in adj.items()}
    pruned: Set[int] = set(clade_leaves)
    queue: List[int] = list(clade_leaves)

    idx = 0
    while idx < len(queue):
        u = queue[idx]
        idx += 1
        for v in adj[u]:
            if v not in pruned:
                degrees[v] -= 1
                if v not in non_c_leaves and degrees[v] <= 1:
                    pruned.add(v)
                    queue.append(v)

    boundary_count = 0
    for u in pruned:
        for v in adj[u]:
            if v not in pruned:
                boundary_count += 1

    return boundary_count


def compute_tree_tcsr_metrics(
    tree_newick: str,
    taxa_map: Dict[str, Set[str]],
) -> Tuple[float, float, float, int]:
    """Compute ``(tcsr_raw, tcsr_norm, tcsr2, max_penalty)`` on an unrooted tree."""
    if not tree_newick or not tree_newick.strip():
        return math.nan, math.nan, math.nan, 0
    try:
        adj, leaf_map = _build_unrooted_graph(tree_newick)
    except Exception:
        return math.nan, math.nan, math.nan, 0

    all_leaves = set(leaf_map.values())
    num_leaves = len(all_leaves)
    if num_leaves == 0:
        return math.nan, math.nan, math.nan, 0

    clade_to_leaves: Dict[str, Set[int]] = {}
    for name, nid in leaf_map.items():
        for c in taxa_map.get(name[:5], set()):
            clade_to_leaves.setdefault(c, set()).add(nid)

    raw_score = 0
    eval_clades = 0
    max_penalty = 0
    for c, c_leaves in clade_to_leaves.items():
        if len(c_leaves) == num_leaves or len(c_leaves) <= 1:
            continue
        eval_clades += 1
        max_penalty += len(c_leaves) - 1
        k_c = _count_clade_groups(adj, all_leaves, c_leaves)
        raw_score += max(0, k_c - 1)

    tcsr_norm = float(raw_score) / eval_clades if eval_clades > 0 else 0.0
    tcsr2 = 1.0 - (float(raw_score) / max_penalty) if max_penalty > 0 else 1.0
    return float(raw_score), tcsr_norm, tcsr2, max_penalty


def main() -> None:
    """Evaluate TCS and TCSr/TCSr2 across all trees for one HOG."""
    parser = argparse.ArgumentParser(description="Evaluate TCS & TCSr2 for one HOG.")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--hog-id", required=True)
    parser.add_argument("--taxa-tsv", type=Path, required=True)
    parser.add_argument("--sss-json", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--tree",
        action="append",
        required=True,
        help="Method=Path pairs, e.g., --tree msa_ml=path/to/tree.nwk",
    )
    args = parser.parse_args()

    taxa_map = load_taxa_lineages(args.taxa_tsv)
    sss_data = json.loads(args.sss_json.read_text(encoding="utf-8"))

    tcs_row: Dict[str, Any] = {
        "dataset": args.dataset,
        "hog_id": args.hog_id,
    }
    tcsr_row: Dict[str, Any] = {
        "dataset": args.dataset,
        "hog_id": args.hog_id,
        "max_penalty": 0,
    }

    for spec in args.tree:
        method, path_str = spec.split("=", 1)
        nwk = Path(path_str).read_text(encoding="utf-8") if Path(path_str).exists() else ""
        tcs_val = compute_tree_tcs(nwk, taxa_map, method=method)
        tcs_row[f"tcs_{method}"] = round(tcs_val, 4) if not math.isnan(tcs_val) else None

        raw_r, norm_r, tcsr2, max_pen = compute_tree_tcsr_metrics(nwk, taxa_map)
        if max_pen > 0:
            tcsr_row["max_penalty"] = max_pen
        tcsr_row[f"tcsr_{method}"] = raw_r if not math.isnan(raw_r) else None
        tcsr_row[f"tcsr_norm_{method}"] = round(norm_r, 4) if not math.isnan(norm_r) else None
        tcsr_row[f"tcsr2_{method}"] = round(tcsr2, 4) if not math.isnan(tcsr2) else None

    for key in ("mean_sss", "median_sss", "mean_identity"):
        tcs_row[key] = sss_data.get(key)
        tcsr_row[key] = sss_data.get(key)

    out_payload = {"sss": sss_data, "tcs": tcs_row, "tcsr": tcsr_row}
    args.output.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
