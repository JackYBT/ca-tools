#!/usr/bin/env python3
"""Select a maximum column subset of a PGCPHF dump, align rows, develop.

python3 src/pg_select.py staging/pg_....json --seconds 60 --align --out-dir staging

The dump's C++ exact scan lists every bad t-set. Binary keep variables satisfy
sum(keep[c] for c in bad_set) <= t-1. SciPy MILP maximizes retained columns.
An exact greedy fallback is always available if the solver reaches its limit.
Optional scaling aligns evaluation rows having identical zero sets; homogeneous
rank coverage is unchanged. Every output row is explicitly developed and deduped.
MILP API reference: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.milp.html
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix


class Field:
    def __init__(self, q: int) -> None:
        self.q = q
        self.add = [[0] * q for _ in range(q)]
        self.sub = [[0] * q for _ in range(q)]
        self.mul = [[0] * q for _ in range(q)]
        self.inv = [0] * q
        if q in (2, 3, 5, 7, 11, 13, 17, 19, 23):
            for a in range(q):
                for b in range(q):
                    self.add[a][b] = (a + b) % q
                    self.sub[a][b] = (a - b) % q
                    self.mul[a][b] = a * b % q
        else:
            extensions = {4: (2, 2, [1, 1, 1]), 8: (2, 3, [1, 1, 0, 1]), 9: (3, 2, [1, 0, 1]), 16: (2, 4, [1, 1, 0, 0, 1]), 25: (5, 2, [2, 0, 1])}
            if q not in extensions:
                raise ValueError(f"Unsupported field order {q}")
            p, dimension, polynomial = extensions[q]
            digits = [self.digits(a, p, dimension) for a in range(q)]
            for a in range(q):
                for b in range(q):
                    self.add[a][b] = self.encode([(digits[a][j] + digits[b][j]) % p for j in range(dimension)], p)
                    self.sub[a][b] = self.encode([(digits[a][j] - digits[b][j]) % p for j in range(dimension)], p)
                    product = [0] * (2 * dimension - 1)
                    for i in range(dimension):
                        for j in range(dimension):
                            product[i + j] = (product[i + j] + digits[a][i] * digits[b][j]) % p
                    for degree in range(2 * dimension - 2, dimension - 1, -1):
                        factor = product[degree]
                        for j in range(dimension + 1):
                            product[degree - dimension + j] = (product[degree - dimension + j] - factor * polynomial[j]) % p
                    self.mul[a][b] = self.encode(product[:dimension], p)
        for a in range(1, q):
            self.inv[a] = next(b for b in range(1, q) if self.mul[a][b] == 1)

    @staticmethod
    def digits(value: int, base: int, width: int) -> list[int]:
        result = []
        for _ in range(width):
            result.append(value % base)
            value //= base
        return result

    @staticmethod
    def encode(values: list[int], base: int) -> int:
        value = 0
        for digit in reversed(values):
            value = value * base + digit
        return value

    def dot(self, a: list[int], b: list[int]) -> int:
        value = 0
        for x, y in zip(a, b):
            value = self.add[value][self.mul[x][y]]
        return value

    def rank(self, matrix: list[list[int]]) -> int:
        if not matrix:
            return 0
        a = [row[:] for row in matrix]
        rank = 0
        for col in range(len(a[0])):
            pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
            if pivot is None:
                continue
            a[pivot], a[rank] = a[rank], a[pivot]
            iv = self.inv[a[rank][col]]
            a[rank] = [self.mul[x][iv] for x in a[rank]]
            for i in range(rank + 1, len(a)):
                factor = a[i][col]
                if factor:
                    a[i] = [self.sub[x][self.mul[factor][y]] for x, y in zip(a[i], a[rank])]
            rank += 1
            if rank == len(a):
                break
        return rank


def read_dump(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text())
    if data.get("format") != "PGCPHF_DUMP_V1":
        raise ValueError("Unexpected dump format")
    t, q, n, k = (int(data[key]) for key in ("t", "q", "n", "k"))
    if len(data["components"]) != n or any(len(row) != k for row in data["components"]):
        raise ValueError("Bad component matrix shape")
    points = data["points"]
    if any(len(point) != t or any(not 0 <= x < q for x in point) for point in points):
        raise ValueError("Bad point table")
    if any(not 0 <= point < len(points) for row in data["components"] for point in row):
        raise ValueError("Point index out of range")
    for edge in data["bad_tsets"]:
        if len(edge) != t or len(set(edge)) != t or any(not 0 <= col < k for col in edge):
            raise ValueError("Malformed bad t-set")
    return data


def greedy_columns(bad: np.ndarray, k: int) -> np.ndarray:
    keep = np.ones(k, dtype=bool)
    active = np.ones(len(bad), dtype=bool)
    while active.any():
        degrees = np.bincount(bad[active].ravel(), minlength=k)
        column = int(degrees.argmax())
        if degrees[column] <= 0:
            raise AssertionError("Active bad sets without a column")
        keep[column] = False
        active &= ~(bad == column).any(axis=1)
    for column in np.flatnonzero(~keep):
        keep[column] = True
        if keep[bad].all(axis=1).any():
            keep[column] = False
    return np.flatnonzero(keep)


def select_columns(data: dict[str, Any], seconds: float) -> tuple[list[int], dict[str, Any]]:
    t, k = data["t"], data["k"]
    bad = np.asarray(data["bad_tsets"], dtype=np.int32).reshape((-1, t))
    if len(bad) == 0:
        return list(range(k)), {"solver": "no_bad_tsets", "optimal": True}
    greedy = greedy_columns(bad, k)
    row_indices = np.repeat(np.arange(len(bad), dtype=np.int32), t)
    columns = bad.ravel()
    matrix = csc_matrix((np.ones(len(columns)), (row_indices, columns)), shape=(len(bad), k))
    result = milp(
        c=-np.ones(k),
        integrality=np.ones(k, dtype=np.int32),
        bounds=Bounds(np.zeros(k), np.ones(k)),
        constraints=LinearConstraint(matrix, np.full(len(bad), -np.inf), np.full(len(bad), t - 1)),
        options={"time_limit": seconds, "mip_rel_gap": 0.0, "presolve": True, "threads": 1},
    )
    chosen = greedy
    incumbent = None
    if result.x is not None:
        mask = np.asarray(result.x) > 0.5
        if mask[bad].all(axis=1).any():
            raise AssertionError("MILP returned an invalid column subset")
        incumbent = np.flatnonzero(mask)
        if len(incumbent) >= len(chosen):
            chosen = incumbent
    if result.status == 0 and incumbent is not None and len(incumbent) < len(greedy):
        raise AssertionError("Claimed MILP optimum is worse than an exact feasible subset")
    mask = np.zeros(k, dtype=bool)
    mask[chosen] = True
    if mask[bad].all(axis=1).any():
        raise AssertionError("Selected subset retains a bad t-set")
    info = {"solver": "scipy.milp", "status": int(result.status), "message": str(result.message), "optimal": bool(result.status == 0 and incumbent is not None), "greedy_k": len(greedy), "selected_k": len(chosen)}
    if getattr(result, "mip_gap", None) is not None:
        info["mip_gap"] = float(result.mip_gap)
    return [int(x) for x in chosen], info


def projective_evaluations(field: Field, t: int) -> list[list[int]]:
    result = []
    for code in range(1, field.q ** t):
        vector = field.digits(code, field.q, t)
        if next(x for x in vector if x) == 1:
            result.append(vector)
    return result


def zero_set_evaluations(field: Field, points: list[list[int]], evaluations: list[list[int]]) -> dict[int, tuple[list[int], list[int]]]:
    result = {}
    for x in evaluations:
        values = [field.dot(x, point) for point in points]
        mask = sum(1 << c for c, value in enumerate(values) if value == 0)
        result.setdefault(mask, (x, values))
    return result


def develop(field: Field, components: list[list[list[int]]]) -> set[bytes]:
    union: set[bytes] = set()
    for points in components:
        k, t = len(points), len(points[0])
        rows = [bytes(k)]
        for coordinate in range(t):
            contributions = [bytes(field.mul[value][point[coordinate]] for point in points) for value in range(field.q)]
            rows = [bytes(field.add[a][b] for a, b in zip(row, contribution)) for row in rows for contribution in contributions]
        union.update(rows)
    return union


def align_and_develop(field: Field, components: list[list[list[int]]], limit: int) -> tuple[set[bytes], dict[str, Any], list[list[list[int]]]]:
    t, k = len(components[0][0]), len(components[0])
    evaluations = projective_evaluations(field, t)
    by_component = [zero_set_evaluations(field, points, evaluations) for points in components]
    masks = set.intersection(*(set(table) for table in by_component))
    masks.discard((1 << k) - 1)  # A zero evaluation is not a nonzero shared row.
    ordered = sorted(masks, key=lambda mask: (mask.bit_count(), mask))[:limit]
    best_rows = develop(field, components)
    best_info: dict[str, Any] = {"aligned": False, "common_zero_sets": len(masks), "patterns_tried": len(ordered)}
    best_components = components
    for mask in ordered:
        scaled = []
        witnesses = []
        for r, points in enumerate(components):
            witness, values = by_component[r][mask]
            witnesses.append(witness)
            scales = [field.inv[value] if value else 1 for value in values]
            scaled.append([[field.mul[scale][entry] for entry in point] for scale, point in zip(scales, points)])
            expected = [0 if mask >> c & 1 else 1 for c in range(k)]
            if [field.dot(witness, point) for point in scaled[-1]] != expected:
                raise AssertionError("Scaling failed to align evaluation row")
        rows = develop(field, scaled)
        if len(rows) < len(best_rows):
            best_rows = rows
            best_components = scaled
            best_info = {"aligned": True, "common_zero_sets": len(masks), "patterns_tried": len(ordered), "zero_set_hex": hex(mask), "zero_count": mask.bit_count(), "evaluation_witnesses": witnesses}
    return best_rows, best_info, best_components


def verify_rank(field: Field, components: list[list[list[int]]], t: int) -> None:
    for columns in itertools.combinations(range(len(components[0])), t):
        if not any(field.rank([row[col] for col in columns]) == t for row in components):
            raise AssertionError(f"Retained columns fail exact rank cover: {columns}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dump", type=Path)
    parser.add_argument("--seconds", type=float, default=60.0)
    parser.add_argument("--min-k", type=int, default=0)
    parser.add_argument("--align", action="store_true")
    parser.add_argument("--align-limit", type=int, default=16)
    parser.add_argument("--verify-rank", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("staging"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    data = read_dump(args.dump)
    kept, selection = select_columns(data, args.seconds)
    print(json.dumps({"dump": str(args.dump), "input_k": data["k"], "kept_k": len(kept), "selection": selection}), flush=True)
    if len(kept) < max(args.min_k, data["t"]):
        print("Selected subset is below minimum k; no array written", flush=True)
        return 1
    field = Field(data["q"])
    components = [[data["points"][row[col]] for col in kept] for row in data["components"]]
    if args.verify_rank:
        verify_rank(field, components, data["t"])
    alignment: dict[str, Any] = {"aligned": False}
    if args.align:
        rows, alignment, components = align_and_develop(field, components, args.align_limit)
    else:
        rows = develop(field, components)
    if args.verify_rank and alignment.get("aligned"):
        verify_rank(field, components, data["t"])
    args.out_dir.mkdir(parents=True, exist_ok=True)
    case = f"t{data['t']}_k{len(kept)}_v{data['q']}"
    destination = args.out or args.out_dir / f"{case}__pgselect_N{len(rows)}.txt"
    with destination.open("w") as output:
        output.write("# PGCPHF maximum-column subset; explicit OA union with duplicate rows removed\n")
        for row in sorted(rows):
            output.write(" ".join(str(value) for value in row) + "\n")
    receipt = {"source_dump": str(args.dump), "case": case, "N": len(rows), "kept_columns": kept, "selection": selection, "alignment": alignment, "rank_reverified": args.verify_rank, "scaled_component_vectors": components, "elapsed_seconds": time.monotonic() - started}
    destination.with_suffix(destination.suffix + ".receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"saved": str(destination), "case": case, "N": len(rows), "alignment": alignment, "elapsed_seconds": receipt["elapsed_seconds"]}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
