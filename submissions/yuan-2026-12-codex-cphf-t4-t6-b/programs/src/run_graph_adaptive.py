#!/usr/bin/env python3
"""Resume graph CPHF staircases with at most2 workers x2 solver threads.

python3 src/run_graph_adaptive.py
python3 src/run_graph_adaptive.py --list-only

Each family receives <=3 successive successful extensions per round, then moves
to the back of the rotation. One failed300s attempt also ends its round. Search
outputs, logs, and near-miss state filenames are unique. Exact array checking
and comparison with the live table are done by separate checking scripts (not shipped).
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures as cf
from dataclasses import dataclass
import datetime as dt
import json
import os
from pathlib import Path
import re
import signal
import socket
import subprocess
import tempfile
import threading
import time
from typing import Any
from zoneinfo import ZoneInfo


PT = ZoneInfo("America/Los_Angeles")
STOP = threading.Event()
INF = 10 ** 18
CASE_RE = re.compile(r"^t(\d+)_k(\d+)_v(\d+)(?:__|\.txt$)")


@dataclass(frozen=True)
class Family:
    t: int
    q: int
    n: int
    graph: str

    @property
    def key(self) -> str:
        return f"{self.t}:{self.q}:{self.n}:{self.graph}"

    @property
    def edges(self) -> int:
        if self.graph == "matching":
            return self.n // 2
        if self.graph in ("path", "star"):
            return max(0, self.n - 1)
        if self.graph == "cycle":
            return self.n if self.n >= 3 else max(0, self.n - 1)
        if self.graph == "clique":
            return self.n * (self.n - 1) // 2
        if self.graph == "none":
            return 0
        raise ValueError(f"Unknown graph {self.graph}")

    @property
    def N(self) -> int:
        return self.n * (self.q ** self.t - self.q) + self.q - self.edges * (self.q * self.q - self.q)


@dataclass(frozen=True)
class State:
    family: Family
    k: int
    misses: int
    path: Path
    modified_ns: int


DEFAULT_FAMILIES = [
    # Requested near misses first; duplicate rounds rotate through all families.
    Family(4, 4, 5, "matching"), Family(4, 4, 6, "matching"),
    Family(4, 5, 4, "matching"), Family(4, 5, 3, "matching"),
    Family(4, 5, 5, "matching"), Family(4, 7, 4, "matching"),
    Family(4, 8, 4, "matching"), Family(4, 9, 4, "matching"),
    Family(4, 11, 3, "matching"), Family(4, 13, 3, "matching"),
    # Fresh larger-N staircases; q9,n5 is diagnosed but beyond defaultk120.
    Family(4, 5, 6, "matching"), Family(4, 7, 5, "matching"),
    Family(4, 11, 4, "matching"), Family(4, 4, 7, "matching"),
    Family(4, 9, 5, "matching"),
    # Smaller one/two-miss staircases still improve their represented k frontier.
    Family(4, 4, 4, "matching"), Family(4, 4, 3, "path"),
    Family(4, 5, 3, "path"), Family(4, 7, 3, "path"),
    Family(4, 8, 3, "path"), Family(4, 9, 3, "path"),
    # Strengths5/6 near-minimum states, after the strength4 priorities.
    Family(5, 4, 4, "matching"), Family(5, 4, 3, "path"),
    Family(5, 4, 5, "matching"), Family(5, 4, 6, "matching"),
    Family(6, 4, 5, "matching"), Family(6, 4, 4, "matching"),
    Family(6, 3, 3, "path"), Family(6, 4, 3, "path"),
    Family(5, 5, 3, "path"), Family(6, 5, 2, "path"),
]


def atomic_json(path: Path, value: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w") as output:
            json.dump(value, output, indent=2)
            output.write("\n")
        os.replace(temporary, path)
    finally:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass


def timestamp() -> str:
    return dt.datetime.now(PT).isoformat(timespec="seconds")


def terminate(process: subprocess.Popen[bytes]) -> None:
    if process.poll() is not None:
        return
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        process.wait(timeout=2)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()


def deadline(value: str) -> float:
    parsed = dt.datetime.fromisoformat(value.replace("Z", "+00:00"))
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=PT)
    return parsed.timestamp()


class Driver:
    def __init__(self, args: argparse.Namespace) -> None:
        self.args = args
        self.root = args.root.resolve()
        kit = args.kit or (self.root / "kit" if (self.root / "kit").exists() else self.root.parent / "kit")
        self.tables = json.loads((kit / "records.json").read_text())["tables"]
        self.baseline = []
        for line in (kit / "BASELINE.tsv").read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                self.baseline.append(tuple(map(int, line.split()[:4])))
        self.binary = (self.root / args.binary).resolve()
        self.logs = self.root / "logs"
        self.staging = self.root / "staging"
        self.receipts = self.root / "receipts"
        for folder in (self.logs, self.staging, self.receipts):
            folder.mkdir(parents=True, exist_ok=True)
        self.run_id = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S") + f"_p{os.getpid()}"
        self.seed_nonce = int.from_bytes(os.urandom(5), "big")
        self.lock = threading.RLock()
        self.ordinal = 0
        self.state_cache: dict[str, tuple[tuple[int, int, int], State | None]] = {}
        self.array_cache: dict[str, tuple[tuple[int, int, int], tuple[int, int, int, int] | None]] = {}
        self.history: dict[str, Any] = {"run_id": self.run_id, "seed_nonce": self.seed_nonce, "host": socket.gethostname(), "started_pt": timestamp(), "stop_pt": dt.datetime.fromtimestamp(args.stop, PT).isoformat(), "workers": args.workers, "threads_per_solver": args.threads, "attempts": [], "families": {}}

    def bound(self, t: int, k: int, q: int) -> int:
        live = next((int(row["N"]) for row in self.tables.get(f"t{t}_v{q}", {}).get("rows", []) if int(row["k"]) >= k), 0)
        own = min((N for T, K, Q, N in self.baseline if T == t and Q == q and K >= k), default=INF)
        return min(live, own)

    def first_record(self, family: Family, maximum: int | None = None) -> int | None:
        return next((k for k in range(family.t + 1, (maximum or self.args.max_k) + 1) if family.N < self.bound(family.t, k, family.q)), None)

    def states(self, family: Family) -> list[State]:
        result = []
        directories = [self.staging, self.root / "states"] + [Path(path) for path in self.args.state_dir]
        with self.lock:
            for directory in directories:
                if not directory.exists():
                    continue
                for path in directory.glob("*.state"):
                    try:
                        stat = path.stat()
                        stamp = (stat.st_ino, stat.st_mtime_ns, stat.st_size)
                        cached = self.state_cache.get(str(path))
                        if cached is not None and cached[0] == stamp:
                            state = cached[1]
                        else:
                            words = path.read_text().split()
                            state = None
                            if len(words) >= 9 and words[0] == "GRAPH_OVERLAP_V1":
                                t, q, n, k, variables, edges = map(int, words[1:7])
                                graph, misses = words[7], int(words[8])
                                candidate_family = Family(t, q, n, graph)
                                expected = 9 + n * (t - 1) + variables * k
                                if len(words) == expected and variables == n * (t - 1) - edges and edges == candidate_family.edges and k >= t and misses >= 0:
                                    state = State(candidate_family, k, misses, path.resolve(), stat.st_mtime_ns)
                            self.state_cache[str(path)] = (stamp, state)
                        if state is not None and state.family == family:
                            result.append(state)
                    except (OSError, ValueError):
                        continue
        return result

    def represented_max(self, family: Family) -> int:
        best = 0
        with self.lock:
            for folder in (self.root / "checked", self.root / "out", self.staging):
                if not folder.exists():
                    continue
                for path in folder.glob(f"t{family.t}_k*_v{family.q}*.txt"):
                    match = CASE_RE.match(path.name)
                    if match is None or (int(match[1]), int(match[3])) != (family.t, family.q):
                        continue
                    try:
                        stat = path.stat()
                        if time.time() - stat.st_mtime < 2:
                            continue
                        stamp = (stat.st_ino, stat.st_mtime_ns, stat.st_size)
                        cached = self.array_cache.get(str(path))
                        if cached is not None and cached[0] == stamp:
                            data = cached[1]
                        else:
                            with path.open("rb") as source:
                                N = sum(bool(line.strip()) and not line.strip().startswith(b"#") for line in source)
                            after = path.stat()
                            if (after.st_ino, after.st_mtime_ns, after.st_size) != stamp:
                                continue
                            t, k, q = map(int, match.groups())
                            data = (t, k, q, N) if q ** t <= N < self.bound(t, k, q) else None
                            self.array_cache[str(path)] = (stamp, data)
                        if data is not None and data[3] <= family.N:
                            best = max(best, data[1])
                    except OSError:
                        continue
        return best

    def choose(self, family: Family) -> tuple[int, State | None, dict[str, Any]] | None:
        minimum = self.first_record(family)
        if minimum is None:
            return None
        states = self.states(family)
        valid = [state for state in states if state.misses == 0]
        represented = self.represented_max(family)
        highest = max(valid, key=lambda state: (state.k, state.modified_ns), default=None)
        if highest is not None:
            target = max(highest.k + 1, represented + 1)
        else:
            target = max(family.t, minimum - 2)
            if represented >= target:
                target = max(minimum, represented + 1)
            # A near miss already at a productive target is a stronger start
            # than rebuilding two irrelevant warm-up column counts.
            productive_failed = [state for state in states if state.misses > 0 and max(minimum, represented + 1) <= state.k <= target + 2 and state.misses <= 3]
            if productive_failed:
                target = min(productive_failed, key=lambda state: (state.misses, state.k)).k
        if target > self.args.max_k:
            return None
        same_target = [state for state in states if state.k == target]
        if same_target:
            warm = min(same_target, key=lambda state: (state.misses, -state.modified_ns))
        elif highest is not None:
            warm = highest
        elif states:
            warm = min(states, key=lambda state: (abs(state.k - target), state.misses, -state.modified_ns))
        else:
            warm = None
        return target, warm, {"first_record_k": minimum, "represented_max_k": represented, "highest_valid_k": highest.k if highest else None, "expected_N": family.N, "warm_k": warm.k if warm else None, "warm_misses": warm.misses if warm else None}

    def event(self, data: dict[str, Any]) -> None:
        with self.lock:
            self.history["attempts"].append(data)
            self.history["families"][data["family"]] = data
            atomic_json(self.receipts / f"graph_adaptive_resume_{self.run_id}.json", self.history)
            with (self.logs / "graph_adaptive_events.jsonl").open("a") as output:
                output.write(json.dumps(data) + "\n")

    def attempt(self, family: Family, target: int, warm: State | None, plan: dict[str, Any]) -> dict[str, Any]:
        remaining = self.args.stop - time.time()
        budget = min(self.args.attempt_seconds, remaining - 10)
        if budget < 10 or STOP.is_set():
            return {"status": "STOP", "family": family.key}
        with self.lock:
            self.ordinal += 1
            ordinal = self.ordinal
        seed = self.args.seed + self.seed_nonce * 1000003 + ordinal
        tag = f"{self.run_id}_a{ordinal}_s{seed}"
        name = f"t{family.t}_q{family.q}_n{family.n}_{family.graph}_k{target}_{tag}"
        destination = self.staging / f"t{family.t}_k{target}_v{family.q}__graph_adapt_{family.graph}_n{family.n}_{tag}.txt"
        log = self.logs / ("graph_adapt_" + name + ".log")
        command = [str(self.binary), str(family.t), str(family.q), str(family.n), str(target), family.graph, f"{budget:.3f}", str(self.args.threads), str(destination), str(seed)]
        if warm is not None:
            command.append(str(warm.path))
        data: dict[str, Any] = {"family": family.key, "target_k": target, "seed": seed, "started_pt": timestamp(), "command": command, "log": str(log), "output": str(destination), "warm_state": str(warm.path) if warm else None, **plan}
        print("GRAPH_ADAPT_START", family.key, "k", target, "warm", warm.k if warm else None, "miss", warm.misses if warm else None, "sec", round(budget), flush=True)
        timed_out = False
        started = time.monotonic()
        with log.open("wb") as output:
            process = subprocess.Popen(command, cwd=self.root, stdout=output, stderr=subprocess.STDOUT, start_new_session=True)
            limit = min(time.time() + budget + 40, self.args.stop)
            try:
                while process.poll() is None:
                    if STOP.is_set() or time.time() >= limit:
                        timed_out = True
                        terminate(process)
                        break
                    try:
                        process.wait(timeout=0.5)
                    except subprocess.TimeoutExpired:
                        pass
            finally:
                terminate(process)
        state_path = destination.with_suffix(destination.suffix + ".state")
        final_state = next((state for state in self.states(family) if state.path == state_path.resolve()), None)
        success = process.returncode == 0 and final_state is not None and final_state.misses == 0 and destination.exists()
        status = "SUCCESS_RANK" if success else ("TIMEOUT" if timed_out else ("NO_COVER" if process.returncode == 1 else "ERROR"))
        data.update({"status": status, "returncode": process.returncode, "finished_pt": timestamp(), "elapsed_seconds": time.monotonic() - started, "state": str(state_path) if state_path.exists() else None, "best_misses": final_state.misses if final_state else None})
        self.event(data)
        print("GRAPH_ADAPT_END", family.key, "k", target, status, "miss", data["best_misses"], flush=True)
        return data

    def round(self, family: Family) -> dict[str, Any]:
        last: dict[str, Any] = {"family": family.key, "status": "EXHAUSTED"}
        for _ in range(self.args.steps_per_round):
            if STOP.is_set() or time.time() + 20 >= self.args.stop:
                return {"family": family.key, "status": "STOP"}
            plan = self.choose(family)
            if plan is None:
                return {"family": family.key, "status": "EXHAUSTED"}
            target, warm, details = plan
            last = self.attempt(family, target, warm, details)
            if last["status"] != "SUCCESS_RANK":
                break
        return last

    def run(self, families: list[Family]) -> None:
        queue = collections.deque()
        for family in families:
            threshold = self.first_record(family)
            if threshold is None:
                print("GRAPH_ADAPT_SKIP", family.key, "N", family.N, "first_record_k", self.first_record(family, max(300, self.args.max_k)), "max_k", self.args.max_k, flush=True)
                continue
            queue.append(family)
        if self.args.list_only:
            for family in queue:
                plan = self.choose(family)
                print(json.dumps({"family": family.key, "N": family.N, "target_k": plan[0] if plan else None, "warm_state": str(plan[1].path) if plan and plan[1] else None, "choice": plan[2] if plan else None}), flush=True)
            return
        if not self.binary.is_file():
            raise FileNotFoundError(f"Missing required graph solver {self.binary}")
        print("GRAPH_ADAPT_RUNNING", "workers", self.args.workers, "threads", self.args.threads, "stop", dt.datetime.fromtimestamp(self.args.stop, PT).isoformat(), flush=True)
        pending: dict[cf.Future[dict[str, Any]], Family] = {}
        with cf.ThreadPoolExecutor(max_workers=self.args.workers) as executor:
            while (queue or pending) and not STOP.is_set() and time.time() + 20 < self.args.stop:
                while queue and len(pending) < self.args.workers:
                    family = queue.popleft()
                    pending[executor.submit(self.round, family)] = family
                if not pending:
                    break
                done, _ = cf.wait(pending, timeout=1, return_when=cf.FIRST_COMPLETED)
                for future in done:
                    family = pending.pop(future)
                    try:
                        result = future.result()
                    except Exception as error:
                        print("GRAPH_ADAPT_DRIVER_ERROR", family.key, repr(error), flush=True)
                        continue
                    if result["status"] not in ("STOP", "EXHAUSTED", "ERROR"):
                        queue.append(family)
        print("GRAPH_ADAPT_COMPLETE", timestamp(), flush=True)


def parse_families(value: str | None) -> list[Family]:
    if value is None:
        return DEFAULT_FAMILIES[:]
    result = []
    for entry in value.split(","):
        t, q, n, graph = entry.split(":")
        result.append(Family(int(t), int(q), int(n), graph))
    return list(dict.fromkeys(result))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--kit", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("bin/graph_blocks"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--attempt-seconds", type=float, default=300)
    parser.add_argument("--steps-per-round", type=int, default=3)
    parser.add_argument("--max-k", type=int, default=120)
    parser.add_argument("--stop", "--until-utc", type=deadline, default=deadline("2026-12-12T20:35:00-08:00"))
    parser.add_argument("--seed", type=int, default=202612120000)
    parser.add_argument("--families", help="Override priority rotation as t:q:n:graph,...")
    parser.add_argument("--state-dir", action="append", default=[])
    parser.add_argument("--list-only", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.workers <= 2 or not 1 <= args.threads <= 2 or not 1 <= args.steps_per_round <= 3:
        parser.error("workers/threads must be1..2; steps-per-round must be1..3")
    if not 0 < args.attempt_seconds <= 300:
        parser.error("attempt-seconds must bepositive and <=300")
    signal.signal(signal.SIGTERM, lambda *_: STOP.set())
    signal.signal(signal.SIGINT, lambda *_: STOP.set())
    Driver(args).run(parse_families(args.families))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
