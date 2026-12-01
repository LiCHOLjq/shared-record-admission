"""Transfer finite row-restriction obstructions to 64-variable admission rules."""
import argparse
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
from datetime import datetime, timezone
from audit import adjacency,orders
from study_counter import split_safe

HERE=Path(__file__).resolve().parent


def solve(owned,ids,cap,block):
    outer=sorted(set(range(64))-set(block),key=lambda i:hashlib.sha256(str(ids[i]).encode("ascii")).digest())
    all_fields=set().union(*(owned[i] for i in block))
    coverage=set();presets=[]
    for k in range(len(outer)+1):
        presets.append((abs(2*cap-len(coverage)-len(coverage|all_fields)),k))
        if k<len(outer):coverage.update(owned[outer[k]])
    _,k=min(presets);fixed=outer[:k];f=set().union(*(owned[i] for i in fixed))
    masks=[set()]
    for i in block:masks.extend([s|(owned[i]-f) for s in masks])
    safe=[len(s)+len(f)<=cap for s in masks]
    unsafe=[m for m,v in enumerate(safe) if not v and all(safe[m^(1<<j)] for j in range(10) if m&(1<<j))]
    graph={u:set() for u in unsafe};proof={}
    for u,v in combinations(unsafe,2):
        pair=split_safe(u,v,safe)
        if pair:
            graph[u].add(v);graph[v].add(u);proof[u,v]=pair
    clique=[]
    for start in sorted(unsafe,key=lambda u:(-len(graph[u]),u)):
        if len(graph[start])+1<=len(clique):continue
        seen=[start];left=graph[start].copy()
        while left:
            u=max(left,key=lambda j:(len(graph[j]&left),len(graph[j]),-j))
            seen.append(u);left.intersection_update(graph[u])
        if len(seen)>len(clique):clique=seen
    def lift(x):
        return sum(1<<i for i in fixed)+sum(1<<i for j,i in enumerate(block) if x&(1<<j))
    trades=[]
    for u,v in combinations(sorted(clique),2):
        lifted=[lift(x) for x in (u,v,*proof[u,v])]
        u,v,b,c=lifted
        # Audit the actual 64-row decisions, independently from restricted table.
        occup=[len(set().union(*(owned[i] for i in range(64) if x&(1<<i)))) for x in lifted]
        assert min(occup[:2])>cap>=max(occup[2:]) and (u|v,u&v)==(b|c,b&c)
        trades.append([str(x) for x in lifted])
    return dict(block=block,fixed=fixed,lower=max(1,len(clique)),trades=trades)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output",type=Path);args=p.parse_args()
    out=dict(utc=datetime.now(timezone.utc).isoformat(),
             protocol_sha256=hashlib.sha256((HERE/"large_protocol.md").read_bytes()).hexdigest(),sources={})
    for path in sorted((HERE/"inputs").glob("*.tar.gz")):
        a=adjacency(path);order=orders(a)["rcm"];total=len(order)//64;count=min(total,12);rows=[]
        for j in range(count):
            index=(2*j+1)*total//(2*count);ids=order[64*index:64*(index+1)]
            needed=[a[v] for v in ids];cap=len(set().union(*needed))//2
            all_s=[solve(needed,ids,cap,list(range(i,i+10))) for i in range(0,60,10)]
            best=max(all_s,key=lambda r:r["lower"])
            rows.append(dict(index=index,ids=ids,capacity=cap,lowers=[o["lower"] for o in all_s],
                             fixed_prefixes=[len(o["fixed"]) for o in all_s],strongest=best))
        print(path.name,len(rows),sum(r["strongest"]["lower"]>=2 for r in rows),
              sum(r["strongest"]["lower"]>=3 for r in rows),flush=True)
        out["sources"][path.name]=rows
    with args.output.open("xb") as f:
        with gzip.GzipFile(fileobj=f,mode="wb",mtime=0) as gz:gz.write(json.dumps(out,separators=(",",":")).encode())


if __name__=="__main__":main()
