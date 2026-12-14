#!/usr/bin/env python3
"""Automated Pareto staircase runner using ./t2_full_opt (reduce + extend)."""
import os, subprocess, sys, glob

def count_rows(path):
    n = 0
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"): n += 1
    return n

def run_cmd(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout

def reduce_ca(in_path, v, k, out_prefix, step_sec, threads, stop_N):
    rc, out = run_cmd(["./t2_full_opt", "reduce", in_path, str(v), str(k), out_prefix,
                       str(step_sec), str(threads), str(stop_N)])
    # Find smallest reduced file
    best_p, best_N = in_path, count_rows(in_path)
    for fn in glob.glob(out_prefix + "_N*.txt"):
        n = count_rows(fn)
        if n < best_N:
            best_N = n
            best_p = fn
    return best_p, best_N, out

def extend_ca(in_path, v, k_in, add_rows, out_path, time_sec, threads, seed=777777):
    rc, out = run_cmd(["./t2_full_opt", "extend", in_path, str(v), str(k_in), str(add_rows),
                       out_path, str(time_sec), str(threads), str(seed)])
    if rc == 0 and os.path.exists(out_path):
        return True, out
    return False, out

def run_staircase(seed_path, v, k_start, k_end, bounds, out_dir, threads=16,
                  init_add=6, red_step_sec=6.0, ext_sec=10.0):
    """bounds: dict k -> table_bound_N (must get strictly < bounds[k])."""
    os.makedirs(out_dir, exist_ok=True)
    # Step 0: reduce the seed itself first!
    cur_p = seed_path
    cur_N = count_rows(cur_p)
    print(f"\n=== STAIRCASE v={v} k={k_start}..{k_end} seed={seed_path} (N={cur_N}) ===", flush=True)
    red_pref = os.path.join(out_dir, f"tmp_v{v}_k{k_start}")
    cur_p, cur_N, _ = reduce_ca(cur_p, v, k_start, red_pref, red_step_sec, threads, v*v)
    print(f"  seed k={k_start}: reduced to N={cur_N} (bound={bounds.get(k_start)})", flush=True)
    if k_start in bounds and cur_N < bounds[k_start]:
        dst = os.path.join(out_dir, f"t2_k{k_start}_v{v}__N{cur_N}.txt")
        if cur_p != dst:
            open(dst, "w").write(open(cur_p).read())
        print(f"  >>> RECORD SAVED {dst} (N={cur_N} < {bounds[k_start]})", flush=True)

    cur_k = k_start
    last_add = init_add
    while cur_k < k_end:
        nxt_k = cur_k + 1
        B = bounds.get(nxt_k, 10**9)
        max_add = B - 1 - cur_N
        if max_add < 0:
            print(f"  STOP v={v} at k={nxt_k}: cur_N={cur_N} >= bound-1={B-1}", flush=True)
            break
        # Try extending with adaptive add_rows
        # Start with a safe guess that solves fast (so we can reduce down cleanly!)
        # For large cliffs (max_add >= 25), start around min(max_add, max(last_add, min(30, max_add)))
        if max_add >= 20:
            tries = [min(max_add, max(last_add + 2, 10)), min(max_add, max(last_add + 10, 25)), max_add]
        elif max_add == 0:
            tries = [0]
        else:
            tries = [min(max_add, max(0, last_add)), min(max_add, max(1, last_add + 2)), max_add]
        if cur_N < B and 0 not in tries:
            tries = [0] + tries
        # Deduplicate preserving order
        seen = set()
        tries = [x for x in tries if not (x in seen or seen.add(x))]

        ext_ok = False
        ext_path = os.path.join(out_dir, f"tmp_ext_v{v}_k{nxt_k}.txt")
        used_add = 0
        for ad in tries:
            ok, out = extend_ca(cur_p, v, cur_k, ad, ext_path, ext_sec, threads, seed=10000 + nxt_k*97 + ad)
            if ok:
                ext_ok = True
                used_add = ad
                break
            else:
                last_line = [l for l in out.splitlines() if "EXTEND_FAIL" in l]
                print(f"    try k={nxt_k} +{ad} (N={cur_N+ad}<{B}) fail: {last_line[-1] if last_line else ''}", flush=True)
        if not ext_ok:
            print(f"  STOP v={v}: could not extend to k={nxt_k} below {B}", flush=True)
            break

        # Reduce the extended array down!
        red_pref = os.path.join(out_dir, f"tmp_v{v}_k{nxt_k}")
        new_p, new_N, _ = reduce_ca(ext_path, v, nxt_k, red_pref, red_step_sec, threads, cur_N)
        last_add = max(2, new_N - cur_N + 2)
        cur_p, cur_N, cur_k = new_p, new_N, nxt_k
        if cur_N < B:
            dst = os.path.join(out_dir, f"t2_k{cur_k}_v{v}__N{cur_N}.txt")
            open(dst, "w").write(open(cur_p).read())
            print(f"  >>> RECORD SAVED {dst} (N={cur_N} < {B}, save={B-cur_N})", flush=True)
        else:
            print(f"  k={cur_k}: N={cur_N} not < {B}", flush=True)

if __name__ == "__main__":
    # Usage: python3 run_staircase.py <plan_spec>
    # Format: seed_path:v:k_start:k_end:init_add:bounds_csv (k1=B1,k2=B2,...)
    out_dir = sys.argv[1]
    red_sec = float(sys.argv[2])
    ext_sec = float(sys.argv[3])
    raw_specs = []
    for arg in sys.argv[4:]:
        if arg.startswith("@"):
            for line in open(arg[1:]):
                s = line.strip()
                if s and not s.startswith("#"):
                    raw_specs.append(s)
        else:
            raw_specs.append(arg)
    for spec in raw_specs:
        parts = spec.split(":")
        seed_path, v, ks, ke, ia, bstr = parts[0], int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]), parts[5]
        bounds = {}
        for kv in bstr.split(","):
            kk, bb = kv.split("=")
            bounds[int(kk)] = int(bb)
        run_staircase(seed_path, v, ks, ke, bounds, out_dir, threads=16, init_add=ia,
                      red_step_sec=red_sec, ext_sec=ext_sec)
