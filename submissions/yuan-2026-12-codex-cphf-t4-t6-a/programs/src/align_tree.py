#!/usr/bin/env python3
"""Align q-row evaluation lines along a component tree; save actual improvements.

python3 src/align_tree.py FAMILY.txt --t 5 --q 4 --out-dir staging --verify-rank
python3 src/align_tree.py PG_DUMP.json --edges 0-1,1-2 --masks-per-edge 16

Raw families have one component per non-comment line, k base-q encodings of
t-vector columns per line. CPHF(n;k,q,t) comments supply missing t/q metadata.
PG dumps and vector receipts are also accepted through align2.read_components.
Dependencies: adjacent pg_select.py and align2.py; no new packages.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import re
import time
from typing import Any

from align2 import read_components
from pg_select import Field, develop, projective_evaluations, verify_rank


def read_family(path: Path, strength: int | None, order: int | None, affine: bool) -> tuple[int, int, list[list[list[int]]], list[str]]:
    text = path.read_text()
    comments = [line for line in text.splitlines() if line.lstrip().startswith("#")]
    if text.lstrip().startswith("{") or affine:
        t, q, components = read_components(path, strength, order)
        return t, q, components, comments
    match = re.search(r"CPHF\(\s*(\d+)\s*;\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)", text)
    if match is not None:
        n, k, header_q, header_t = map(int, match.groups())
        if strength is not None and strength != header_t or order is not None and order != header_q:
            raise ValueError("CLI field/strength conflicts with family header")
        strength, order = header_t, header_q
    if strength is None or order is None:
        raise ValueError("Raw family requires --t and --q, or a CPHF(n;k,q,t) header")
    rows = [[int(x) for x in line.split()] for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")]
    if len(rows) < 2 or any(len(row) != len(rows[0]) for row in rows) or len(rows[0]) < strength:
        raise ValueError("Bad raw family matrix shape")
    if match is not None and (len(rows) != n or len(rows[0]) != k):
        raise ValueError("Raw family differs from CPHF header dimensions")
    if any(not 0 <= value < order ** strength for row in rows for value in row):
        raise ValueError("Raw family point code out of range")
    components = [[Field.digits(value, order, strength) for value in row] for row in rows]
    return strength, order, components, comments


def zero_witnesses(field: Field, points: list[list[int]], evaluations: list[list[int]], limit: int) -> dict[int, list[list[int]]]:
    result: dict[int, list[list[int]]] = {}
    full_mask = (1 << len(points)) - 1
    for x in evaluations:
        values = [field.dot(x, point) for point in points]
        mask = sum(1 << c for c, value in enumerate(values) if not value)
        if mask == full_mask:
            continue  # The all-zero evaluation is only one row, not a q-line.
        witnesses = result.setdefault(mask, [])
        if len(witnesses) < limit:
            witnesses.append(x)
    return result


def parse_edges(value: str | None, n: int) -> set[tuple[int, int]]:
    if value is None:
        return set(itertools.combinations(range(n), 2))
    result = set()
    for edge in value.split(","):
        match = re.fullmatch(r"\s*(\d+)\s*[-:]\s*(\d+)\s*", edge)
        if match is None:
            raise ValueError(f"Bad edge {edge}")
        a, b = sorted(map(int, match.groups()))
        if a == b or a < 0 or b >= n:
            raise ValueError("Edge index out of range")
        result.add((a, b))
    return result


def write_rows(rows: set[bytes], components: list[list[list[int]]], t: int, q: int, args: argparse.Namespace, receipt: dict[str, Any]) -> Path:
    case = f"t{t}_k{len(components[0])}_v{q}"
    args.out_dir.mkdir(parents=True, exist_ok=True)
    destination = args.out or args.out_dir / f"{case}__align_tree_N{len(rows)}.txt"
    with destination.open("w") as output:
        output.write("# tree alignment of common-zero-set evaluation lines; explicit deduplicated OA union\n")
        for row in sorted(rows):
            output.write(" ".join(str(value) for value in row) + "\n")
    receipt.update({"case": case, "N": len(rows), "scaled_component_vectors": components})
    destination.with_suffix(destination.suffix + ".receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return destination


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--t", type=int)
    parser.add_argument("--q", type=int)
    parser.add_argument("--affine-state", action="store_true")
    parser.add_argument("--edges", help="Restrict allowed component pairs, e.g.0-1,1-2")
    parser.add_argument("--masks-per-edge", type=int, default=8)
    parser.add_argument("--witnesses-per-mask", type=int, default=1)
    parser.add_argument("--seconds", type=float, default=120.0)
    parser.add_argument("--verify-rank", action="store_true")
    parser.add_argument("--save-initial", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("staging"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    t, q, components, comments = read_family(args.input, args.t, args.q, args.affine_state)
    field = Field(q)
    n, k = len(components), len(components[0])
    if args.verify_rank:
        verify_rank(field, components, t)
    evaluations = projective_evaluations(field, t)
    tables = [zero_witnesses(field, points, evaluations, args.witnesses_per_mask) for points in components]
    allowed = parse_edges(args.edges, n)
    graph: dict[tuple[int, int], list[int]] = {}
    for a, b in sorted(allowed):
        masks = set(tables[a]) & set(tables[b])
        if masks:
            graph[a, b] = sorted(masks, key=lambda mask: (mask.bit_count(), mask))[:args.masks_per_edge]
    print(json.dumps({"t": t, "q": q, "n": n, "k": k, "zero_graph_edges": {f"{a}-{b}": len(masks) for (a, b), masks in graph.items()}}), flush=True)
    labels = list(range(n))
    tree_edges: list[dict[str, Any]] = []
    best_rows = develop(field, components)
    initial_N = len(best_rows)
    best_N = initial_N
    saved = 0
    if args.save_initial:
        receipt = {"source_input": str(args.input), "source_comments": comments, "tree_edges": [], "rank_reverified": args.verify_rank, "initial_N": initial_N}
        path = write_rows(best_rows, components, t, q, args, receipt)
        print(json.dumps({"saved_initial": str(path), "N": initial_N}), flush=True)
        saved += 1
    for merge in range(n - 1):
        best_trial = None
        for (a, b), masks in graph.items():
            if labels[a] == labels[b]:
                continue
            members = [r for r in range(n) if labels[r] == labels[b]]
            for mask in masks:
                for witness_a in tables[a][mask]:
                    for witness_b in tables[b][mask]:
                        if time.monotonic() - started > args.seconds:
                            break
                        values_a = [field.dot(witness_a, point) for point in components[a]]
                        values_b = [field.dot(witness_b, point) for point in components[b]]
                        if any(bool(x) != bool(y) for x, y in zip(values_a, values_b)):
                            raise AssertionError("Column scaling changed a zero set")
                        scales = [field.mul[x][field.inv[y]] if y else 1 for x, y in zip(values_a, values_b)]
                        trial = [[point[:] for point in points] for points in components]
                        for r in members:
                            trial[r] = [[field.mul[scale][value] for value in point] for scale, point in zip(scales, components[r])]
                        if [field.dot(witness_b, point) for point in trial[b]] != values_a:
                            raise AssertionError("Tree edge evaluation alignment failed")
                        rows = develop(field, trial)
                        info = {"a": a, "b": b, "scaled_cluster": members, "zero_set_hex": hex(mask), "witness_a": witness_a, "witness_b": witness_b, "column_scales": scales}
                        if best_trial is None or len(rows) < len(best_trial[0]):
                            best_trial = (rows, trial, info)
        if best_trial is None:
            break
        rows, components, edge_info = best_trial
        old_label = labels[edge_info["b"]]
        new_label = labels[edge_info["a"]]
        labels = [new_label if label == old_label else label for label in labels]
        tree_edges.append(edge_info)
        bound = n * (q ** t - 1) + 1 - len(tree_edges) * (q - 1)
        if len(rows) > bound:
            raise AssertionError(f"Actual union {len(rows)} exceeds tree-overlap bound {bound}")
        print(json.dumps({"merge": len(tree_edges), "clusters": len(set(labels)), "actual_N": len(rows), "tree_bound": bound}), flush=True)
        if len(rows) < best_N:
            if args.verify_rank:
                verify_rank(field, components, t)
            best_N = len(rows)
            best_rows = rows
            receipt = {"source_input": str(args.input), "source_comments": comments, "tree_edges": tree_edges[:], "cluster_labels": labels, "rank_reverified": args.verify_rank, "initial_N": initial_N, "tree_bound": bound, "elapsed_seconds": time.monotonic() - started}
            path = write_rows(best_rows, components, t, q, args, receipt)
            print(json.dumps({"saved": str(path), "N": best_N, "improvement": initial_N - best_N}), flush=True)
            saved += 1
        if time.monotonic() - started > args.seconds:
            break
    print(json.dumps({"done": True, "initial_N": initial_N, "best_N": best_N, "merges": len(tree_edges), "saved": saved, "elapsed_seconds": time.monotonic() - started}), flush=True)
    return 0 if best_N < initial_N else 1


if __name__ == "__main__":
    raise SystemExit(main())
