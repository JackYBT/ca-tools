#!/usr/bin/env python3
"""Fuse the exactly checked q13/k34 parent to q12 and remove a redundant zero row.

python3 src/fuse_zero.py

Only a parent with a stored exact-checker proof (matching checker/stdout/body SHA256) is accepted.
For each prefix k30..34, original distinct rows and fused rows are deduplicated.
If fewer than2^4 original distinct full rows map to the fused all-zero row,
deleting that row preserves strength4. The output is still checked by an exact checker.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path

from check_daemon_v2 import Queue,atomic_json,atomic_write,digest,parse_rows


def select_parent(queue: Queue) -> tuple[dict,Path,bytes,list[bytes]]:
    case='t4_k34_v13';checker_sha=digest(queue.checker.read_bytes());candidates=[]
    for receipt in queue.receipts.glob(f'v2_{case}__sha256_*.check.json'):
        try:
            metadata=json.loads(receipt.read_text())
            if metadata.get('case')!=case:continue
            stdout_name=metadata.get('stdout_file');checked_name=metadata.get('checked_file')
            if not isinstance(stdout_name,str) or Path(stdout_name).name!=stdout_name:continue
            if not isinstance(checked_name,str) or Path(checked_name).name!=checked_name:continue
            if not queue.proof_valid(metadata,queue.receipts/stdout_name,checker_sha):continue
            parent=queue.checked/checked_name;raw=parent.read_bytes();sha=digest(raw)
            if sha!=metadata.get('sha256') or sha!=metadata.get('frozen_sha256'):continue
            if metadata.get('checked_sha256')!=sha:continue
            rows=parse_rows(raw,34,13)
            if len(rows)!=int(metadata.get('N',-1)):continue
            candidates.append((len(rows),sha,str(parent),metadata,parent,raw,rows,str(receipt)))
        except (OSError,ValueError,TypeError):
            continue
    if not candidates:raise RuntimeError('No q13/k34 parent has current-checker V2 proof plus matching stdout/body hashes')
    best=min(candidates,key=lambda item:(item[0],item[1],item[2]))
    metadata={**best[3],'proof_receipt':best[7]}
    return metadata,best[4],best[5],best[6]


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent.parent)
    parser.add_argument('--kit',type=Path)
    args=parser.parse_args()
    # Only Queue's proof/bound helpers are used; no checker jobs are started.
    args.until_utc=None;args.jobs=1;args.min_strength=4
    queue=Queue(args)
    metadata,parent,parent_raw,rows=select_parent(queue)
    parent_sha=digest(parent_raw)
    snapshot=json.loads((queue.kit/'records.json').read_text())['tables']
    translation=bytes(0 if value==12 else value for value in range(256))
    proof=('For any4 columns, the original covering array realizes all16 tuples over{0,12}. '
           'These require16 distinct original rows. At mostm0 original distinct full rows map '
           'to the fused full-zero row. Ifm0<16, at leastone binary preimage tuple is realized '
           'by a row whose fused full row is nonzero. Thus every projected all-zero4tuple '
           'survives removal. Other projected tuples cannot rely on a full-zero row.')
    staged=[]
    for k in range(30,35):
        original=list(dict.fromkeys(row[:k] for row in rows))
        m0=sum(all(value in (0,12) for value in row) for row in original)
        fused=list(dict.fromkeys(row.translate(translation) for row in original))
        zero=bytes(k);zero_present=zero in fused
        if not zero_present or not m0<16:
            print('FUSE_ZERO_SKIP',k,'m0',m0,'zero_present',zero_present,flush=True)
            continue
        fused.remove(zero)
        N=len(fused);case=f't4_k{k}_v12'
        snapshot_bound=next((int(row['N']) for row in snapshot.get('t4_v12',{}).get('rows',[]) if int(row['k'])>=k),0)
        checked=queue.checked_best(case)
        threshold=min(snapshot_bound,queue.bound(4,k,12),queue.own(4,k,12),checked)
        if N>=threshold:
            print('FUSE_ZERO_DOMINATED',case,N,'threshold',threshold,flush=True)
            continue
        destination=queue.staging/f'{case}__fusion_zero_q13_k34_N{N}_src{parent_sha[:16]}.txt'
        raw=b'# q13-to-q12 fusion; full-zero row removed by binary-preimage counting proof\n'+b''.join(b' '.join(str(value).encode() for value in row)+b'\n' for row in fused)
        atomic_write(destination,raw,readonly=True)
        receipt={'method':'symbol_fusion_and_redundant_full_zero_removal','case':case,'N':N,
                 'candidate_sha256':digest(raw),'parent_case':'t4_k34_v13','parent_file':str(parent),
                 'parent_sha256':parent_sha,'parent_receipt':metadata['proof_receipt'],
                 'parent_checker_sha256':metadata['checker_sha256'],'parent_stdout_sha256':metadata['stdout_sha256'],
                 'parent_returncode':metadata['returncode'],'parent_proof_version':metadata['receipt_version'],
                 'parent_N':len(rows),'restricted_distinct_N':len(original),
                 'fused_distinct_N_before_zero_removal':N+1,'m0':m0,'binary_preimage_count':16,
                 'fused_zero_present':True,'full_zero_removed':True,'proof_argument':proof,
                 'snapshot_bound':snapshot_bound,'baseline_bound':queue.own(4,k,12),
                 'checked_best_before_staging':checked,'exact_check_required_before_counting':True}
        atomic_json(destination.with_suffix('.fusion_zero.json'),receipt)
        staged.append({'case':case,'N':N,'m0':m0,'file':str(destination)})
        print('FUSE_ZERO_STAGED',case,N,'m0',m0,flush=True)
    atomic_json(queue.receipts/('fuse_zero_parent_'+parent_sha[:16]+'.json'),{'parent_file':str(parent),'parent_sha256':parent_sha,'staged':staged,'proof_argument':proof})
    print('FUSE_ZERO_DONE',len(staged),'staged; independent exact checks still required',flush=True)
    return 0 if staged else 1


if __name__=='__main__':raise SystemExit(main())
