#!/usr/bin/env python3
"""Align two-dimensional evaluation spaces by independent column scalings.

python3 src/align2.py PG_DUMP.json --out-dir staging --verify-rank
python3 src/align2.py AFFINE.state --t 4 --q 5 --pair 0 1 --preserve-constant

Uses Field/develop/verify_rank from the adjacent pg_select.py. Input may be a
PGCPHF_DUMP_V1 JSON, pg_select receipt JSON, direct vector JSON, or affine point
state (first integer k, then n rows of k encoded AG(t-1,q) points).

Two projected 2-vectors have the same projective-label sequence modulo GL(2,q)
iff their canonical signatures match. Each column is then independently scaled
to make the two projected vector sequences identical. This preserves every
homogeneous rank and shares an entire q^2-row evaluation space. Final arrays are
explicitly developed and deduplicated; receipts retain all scaling witnesses.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import re
import time
from typing import Any, Iterator

from pg_select import Field, develop, verify_rank


def read_components(path: Path, strength: int | None, order: int | None) -> tuple[int, int, list[list[list[int]]]]:
    text = path.read_text()
    if text.lstrip().startswith("{"):
        data = json.loads(text)
        if data.get("format") == "PGCPHF_DUMP_V1":
            t, q = int(data["t"]), int(data["q"])
            components = [[data["points"][point] for point in row] for row in data["components"]]
        elif "scaled_component_vectors" in data:
            match = re.fullmatch(r"t(\d+)_k(\d+)_v(\d+)", data["case"])
            if match is None:
                raise ValueError("Cannot read case slug in receipt")
            t, q = int(match[1]), int(match[3])
            components = data["scaled_component_vectors"]
        else:
            t, q = int(data["t"]), int(data["q"])
            components = data["component_vectors"]
    else:
        if strength is None or order is None:
            raise ValueError("Affine state input requires --t and --q")
        t, q = strength, order
        values = [int(x) for line in text.splitlines() if not line.startswith("#") for x in line.split()]
        if not values:
            raise ValueError("Empty affine state")
        k, encoded = values[0], values[1:]
        if k < t or len(encoded) % k:
            raise ValueError("Malformed affine state shape")
        if any(not 0 <= x < q ** (t - 1) for x in encoded):
            raise ValueError("Affine point identifier out of range")
        components = [[[1] + Field.digits(x, q, t - 1) for x in encoded[start:start + k]] for start in range(0, len(encoded), k)]
    if len(components) < 2:
        raise ValueError("Need at least two components")
    k = len(components[0])
    if k < t or any(len(row) != k for row in components):
        raise ValueError("Bad component column counts")
    if any(len(point) != t or any(not 0 <= x < q for x in point) for row in components for point in row):
        raise ValueError("Bad component vector")
    return t, q, components


def constant_coefficients(field: Field, points: list[list[int]]) -> list[int] | None:
    """Solve w.point_c=1; free variables zero. None iff ones is not in code."""
    t = len(points[0])
    a = [point[:] + [1] for point in points]
    pivot_columns = []
    rank = 0
    for col in range(t):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[pivot], a[rank] = a[rank], a[pivot]
        iv = field.inv[a[rank][col]]
        a[rank] = [field.mul[x][iv] for x in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][col]:
                factor = a[i][col]
                a[i] = [field.sub[x][field.mul[factor][y]] for x, y in zip(a[i], a[rank])]
        pivot_columns.append(col)
        rank += 1
    if any(not any(row[:t]) and row[t] for row in a):
        return None
    result = [0] * t
    for i, col in enumerate(pivot_columns):
        result[col] = a[i][t]
    if any(field.dot(result, point) != 1 for point in points):
        raise AssertionError("Constant coefficient solve failed")
    return result


def two_spaces(field: Field, t: int, constant: list[int] | None = None) -> Iterator[list[list[int]]]:
    """Each 2-space once, by RREF; optionally only those containing constant."""
    q = field.q
    if constant is not None:
        pivot = next(i for i, x in enumerate(constant) if x)
        coordinates = [i for i in range(t) if i != pivot]
        for code in range(1, q ** (t - 1)):
            digits = field.digits(code, q, t - 1)
            if next(x for x in digits if x) != 1:
                continue
            other = [0] * t
            for i, value in zip(coordinates, digits):
                other[i] = value
            yield [constant[:], other]
        return
    for first in range(t - 1):
        for second in range(first + 1, t):
            positions = [(0, col) for col in range(first + 1, t) if col != second]
            positions += [(1, col) for col in range(second + 1, t)]
            for values in itertools.product(range(q), repeat=len(positions)):
                basis = [[0] * t for _ in range(2)]
                basis[0][first] = basis[1][second] = 1
                for (row, col), value in zip(positions, values):
                    basis[row][col] = value
                yield basis


def apply2(field: Field, matrix: list[list[int]], vector: tuple[int, int]) -> tuple[int, int]:
    a, b = vector
    return (field.add[field.mul[matrix[0][0]][a]][field.mul[matrix[0][1]][b]],
            field.add[field.mul[matrix[1][0]][a]][field.mul[matrix[1][1]][b]])


def canonical_projection(field: Field, points: list[list[int]], basis: list[list[int]]) -> tuple[bytes, list[int], list[list[int]]] | None:
    pairs = [(field.dot(basis[0], point), field.dot(basis[1], point)) for point in points]
    labels = []
    distinct_pairs = []
    distinct_labels = set()
    q = field.q
    for a, b in pairs:
        label = q + 1 if a == b == 0 else (q if a == 0 else field.mul[b][field.inv[a]])
        labels.append(label)
        if label != q + 1 and label not in distinct_labels:
            distinct_labels.add(label)
            distinct_pairs.append((a, b))
    if len(distinct_pairs) < 2:
        return None  # Projected function space has dimension below two.
    a, b = distinct_pairs[:2]
    determinant = field.sub[field.mul[a[0]][b[1]]][field.mul[a[1]][b[0]]]
    if not determinant:
        raise AssertionError("Distinct projective labels are dependent")
    iv = field.inv[determinant]
    transform = [[field.mul[b[1]][iv], field.mul[field.sub[0][b[0]]][iv]],
                 [field.mul[field.sub[0][a[1]]][iv], field.mul[a[0]][iv]]]
    if len(distinct_pairs) >= 3:
        c = apply2(field, transform, distinct_pairs[2])
        if not c[0] or not c[1]:
            raise AssertionError("Third distinct label collapsed to an axis")
        transform = [[field.mul[value][field.inv[c[row]]] for value in transform[row]] for row in range(2)]
    scales, signature = [], []
    for pair in pairs:
        x, y = apply2(field, transform, pair)
        scale = field.inv[x if x else y] if (x or y) else 1
        x, y = field.mul[x][scale], field.mul[y][scale]
        scales.append(scale)
        signature.append(q + 1 if x == y == 0 else (q if x == 0 else y))
    transformed_basis = [[field.add[field.mul[transform[row][0]][basis[0][col]]][field.mul[transform[row][1]][basis[1][col]]] for col in range(len(basis[0]))] for row in range(2)]
    return bytes(signature), scales, transformed_basis


def signature_pairs(signature: bytes, q: int) -> list[tuple[int, int]]:
    return [(0, 0) if label == q + 1 else ((0, 1) if label == q else (1, label)) for label in signature]


def constant_renormalizer(field: Field, signature: bytes) -> list[int] | None:
    pairs = signature_pairs(signature, field.q)
    for coefficient in [(1, b) for b in range(field.q)] + [(0, 1)]:
        values = [field.add[field.mul[coefficient[0]][a]][field.mul[coefficient[1]][b]] for a, b in pairs]
        if all(values):
            return [field.inv[value] for value in values]
    return None


def grassmann_count(q: int, t: int) -> int:
    return ((q ** t - 1) * (q ** (t - 1) - 1)) // ((q ** 2 - 1) * (q - 1))


def bilinear_evaluation_rank(field: Field, first: list[list[int]], second: list[list[int]]) -> int:
    # A matched two-dimensional pencil supplies a nonzero bilinear form
    # u1(x)v2(y)-u2(x)v1(y) vanishing on every corresponding column pair.
    # Full rank of the t^2 outer-product evaluations therefore forbids a match.
    matrix = [[field.mul[x][y] for x in a for y in b] for a, b in zip(first, second)]
    return field.rank(matrix)


def write_candidate(field: Field, components: list[list[list[int]]], metadata: dict[str, Any], destination: Path | None, out_dir: Path, previous_N: int | None) -> tuple[int, Path | None]:
    rows = develop(field, components)
    if previous_N is not None and len(rows) >= previous_N:
        return len(rows), None
    t, k = len(components[0][0]), len(components[0])
    case = f"t{t}_k{k}_v{field.q}"
    out_dir.mkdir(parents=True, exist_ok=True)
    path = destination or out_dir / f"{case}__align2_N{len(rows)}.txt"
    with path.open("w") as output:
        output.write("# two-dimensional rowspace alignment by independent column scaling; explicit deduplicated union\n")
        for row in sorted(rows):
            output.write(" ".join(str(x) for x in row) + "\n")
    metadata.update({"case": case, "N": len(rows), "scaled_component_vectors": components})
    path.with_suffix(path.suffix + ".receipt.json").write_text(json.dumps(metadata, indent=2) + "\n")
    return len(rows), path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--t", type=int)
    parser.add_argument("--q", type=int)
    parser.add_argument("--pair", nargs=2, type=int, default=[0, 1])
    parser.add_argument("--preserve-constant", action="store_true")
    parser.add_argument("--seconds", type=float, default=180.0)
    parser.add_argument("--max-subspaces", type=int, default=250000)
    parser.add_argument("--max-matches", type=int, default=1)
    parser.add_argument("--verify-rank", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("staging"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    t, q, original = read_components(args.input, args.t, args.q)
    field = Field(q)
    first, second = args.pair
    if first == second or min(first, second) < 0 or max(first, second) >= len(original):
        raise ValueError("Bad component pair")
    if len(original) > 2 and not args.preserve_constant:
        raise ValueError("For >2 components, use --preserve-constant to retain global constant rows")
    if len(original[0]) >= t * t:
        kernel_rank = bilinear_evaluation_rank(field, original[first], original[second])
        print(json.dumps({"bilinear_evaluation_rank": kernel_rank, "full_rank": t * t}), flush=True)
        if kernel_rank == t * t:
            print("NO_MATCH: bilinear evaluations have full rank, so no nonzero pencil determinant can vanish", flush=True)
            return 1
    constants: list[list[int] | None] = [None] * len(original)
    if args.preserve_constant:
        constants = [constant_coefficients(field, points) for points in original]
        if any(value is None for value in constants):
            raise ValueError("Constant-ones evaluation is absent from an input component")
    count = (q ** (t - 1) - 1) // (q - 1) if args.preserve_constant else grassmann_count(q, t)
    if count > args.max_subspaces:
        raise ValueError(f"{count} subspaces exceed --max-subspaces={args.max_subspaces}")
    print(json.dumps({"t": t, "q": q, "n": len(original), "k": len(original[0]), "pair": args.pair, "subspaces_per_component": count, "preserve_constant": args.preserve_constant}), flush=True)
    if args.verify_rank:
        verify_rank(field, original, t)
    signatures: dict[bytes, tuple[list[int], list[list[int]], list[list[int]]]] = {}
    for index, basis in enumerate(two_spaces(field, t, constants[first])):
        if index % 256 == 0 and time.monotonic() - started > args.seconds:
            print("TIME_LIMIT during first component enumeration", flush=True)
            return 1
        canonical = canonical_projection(field, original[first], basis)
        if canonical is not None:
            signature, scales, transformed_basis = canonical
            signatures.setdefault(signature, (scales, transformed_basis, basis))
    print(f"FIRST_COMPONENT signatures={len(signatures)} elapsed={time.monotonic()-started:.2f}s", flush=True)
    matches, best_N = 0, None
    for index, basis in enumerate(two_spaces(field, t, constants[second])):
        if index % 256 == 0 and time.monotonic() - started > args.seconds:
            print("TIME_LIMIT during second component enumeration", flush=True)
            break
        canonical = canonical_projection(field, original[second], basis)
        if canonical is None:
            continue
        signature, second_scales, second_basis = canonical
        if signature not in signatures:
            continue
        first_scales, first_basis, first_original_basis = signatures[signature]
        common_scale = constant_renormalizer(field, signature) if args.preserve_constant else [1] * len(signature)
        if common_scale is None:
            continue
        first_scales = [field.mul[a][b] for a, b in zip(first_scales, common_scale)]
        second_scales = [field.mul[a][b] for a, b in zip(second_scales, common_scale)]
        components = [[point[:] for point in points] for points in original]
        for component, scales, witness in ((first, first_scales, first_basis), (second, second_scales, second_basis)):
            components[component] = [[field.mul[scale][x] for x in point] for scale, point in zip(scales, original[component])]
            expected = [(field.mul[a][s], field.mul[b][s]) for (a, b), s in zip(signature_pairs(signature, q), common_scale)]
            observed = [(field.dot(witness[0], point), field.dot(witness[1], point)) for point in components[component]]
            if observed != expected:
                raise AssertionError("Two-dimensional alignment witness failed")
        if args.preserve_constant and any(constant_coefficients(field, points) is None for points in components):
            raise AssertionError("Alignment lost a constant-ones row")
        if args.verify_rank:
            verify_rank(field, components, t)
        metadata = {"source_input": str(args.input), "pair": args.pair, "shared_dimension": 2, "canonical_signature": list(signature), "first_evaluation_basis": first_basis, "second_evaluation_basis": second_basis, "first_original_basis": first_original_basis, "second_original_basis": basis, "first_column_scales": first_scales, "second_column_scales": second_scales, "preserve_constant": args.preserve_constant, "rank_reverified": args.verify_rank, "elapsed_seconds": time.monotonic() - started}
        N, path = write_candidate(field, components, metadata, args.out, args.out_dir, best_N)
        bound = 2 * q ** t - q ** 2 if len(original) == 2 else len(original) * (q ** t - q) + q - (q ** 2 - q)
        if N > bound:
            raise AssertionError(f"Deduplicated union {N} exceeds proven alignment bound {bound}")
        matches += 1
        best_N = N if best_N is None else min(best_N, N)
        print(json.dumps({"saved": str(path) if path is not None else None, "N": N, "proven_bound": bound, "match": matches, "elapsed_seconds": time.monotonic()-started}), flush=True)
        if matches >= args.max_matches:
            break
    if not matches:
        print(f"NO_MATCH elapsed={time.monotonic()-started:.2f}s", flush=True)
        return 1
    print(f"DONE matches={matches} best_N={best_N}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
