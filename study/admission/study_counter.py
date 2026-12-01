"""Count and certify independent linear rules for exact sparse-row admission."""
import argparse
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import sys
import tarfile
import time
from datetime import datetime, timezone
import numpy as np
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from study import rcm,role


def load(path):
    name=path.name.split(".")[0]
    with tarfile.open(path) as tar:
        f=tar.extractfile(f"{name}/{name}.mtx")
        rows=(line.split() for line in f if line.strip() and not line.startswith(b"%"))
        n,m,nz=map(int,next(rows));assert n==m
        adj=[set() for _ in range(n)]
        for vals in rows:
            i,j=int(vals[0])-1,int(vals[1])-1
            if i!=j and (len(vals)==2 or float(vals[2])!=0):
                adj[i].add(j);adj[j].add(i)
    return adj


def split_safe(u,v,safe):
    common=u&v;both=u^v;x=both
    while x:
        p=common|x;q=common|(both^x)
        if safe[p] and safe[q]:return p,q
        x=(x-1)&both
    return None


def weights(safe_max,group,n):
    X=[[1 if a&(1<<i) else 0 for i in range(n)]+[-1] for a in safe_max]
    X.extend([[-int(bool(b&(1<<i))) for i in range(n)]+[1] for b in group])
    ret=linprog([1]*n+[0],A_ub=X,b_ub=[0]*len(safe_max)+[-1]*len(group),
                bounds=[(0,None)]*(n+1),method="highs")
    if not ret.success:return None
    ws=[round(x*10000) for x in ret.x[:-1]]
    def value(m):return sum(w for i,w in enumerate(ws) if m&(1<<i))
    budget=max(map(value,safe_max))
    if not all(value(b)>budget for b in group):return None
    from math import gcd
    g=gcd(*ws,budget) or 1
    return [*[v//g for v in ws],budget//g]


def analyze(sets,cap,measures):
    n=len(sets);all_masks=range(1<<n);full=(1<<n)-1
    safe=[cost<=cap for cost in measures["exact"]]
    unsafe=[m for m in all_masks if not safe[m] and all(safe[m^(1<<i)] for i in range(n) if m&(1<<i))]
    maximal=[m for m in all_masks if safe[m] and all(not safe[m|(1<<i)] for i in range(n) if not m&(1<<i))]
    graph={a:set() for a in unsafe};proof={};used=set();matching=[]
    for u,v in itertools.combinations(unsafe,2):
        pair=split_safe(u,v,safe)
        if pair:
            graph[u].add(v);graph[v].add(u);proof[u,v]=pair
            if not (used&set(pair)):
                used.update(pair);matching.append([u,v,*pair])
    order=sorted(unsafe,key=lambda u:(-len(graph[u]),u));clique=[]
    for start in order:
        if len(graph[start])+1<=len(clique):continue
        trial=[start];rest=graph[start].copy()
        while rest:
            v=max(rest,key=lambda u:(len(graph[u]&rest),len(graph[u]),-u))
            trial.append(v);rest.intersection_update(graph[v])
        if len(trial)>len(clique):clique=trial
    cols=[]
    for u in order:
        for group in cols:
            if graph[u].isdisjoint(group):
                group.append(u);break
        else:cols.append([u])
    rules=[]
    def construct(group):
        w=weights(maximal,group,n)
        if w is not None:rules.append(w);return
        if len(group)==1:
            mask=group[0];rules.append([int(bool(mask&(1<<i))) for i in range(n)]+[mask.bit_count()-1]);return
        a=len(group)//2;construct(group[:a]);construct(group[a:])
    for g in cols:construct(g)
    if not rules:rules=[[0]*(n+1)]
    ans=dict(capacity=cap,safe=sum(safe),minimal_unsafe=len(unsafe),lower=max(1,len(clique)),upper=len(rules),
             rules=rules,clique=sorted(clique),trades=[[u,v,*proof[u,v]] for u,v in itertools.combinations(sorted(clique),2)],
             disjoint_safe_trades=matching,tree_false_reject=sum(a and b>cap for a,b in zip(safe,measures["tree"])),
             additive_false_reject=sum(a and b>cap for a,b in zip(safe,measures["add"])))
    assert ans["lower"]<=ans["upper"]
    return ans


def verify(record,needed):
    n=len(needed);masks=range(1<<n);capacity=record["capacity"]
    values=[len(set().union(*(needed[i] for i in range(n) if m&(1<<i)))) for m in masks]
    safe=[v<=capacity for v in values]
    admitted=[True]*len(safe)
    for rule in record["rules"]:
        assert len(rule)==n+1 and min(rule)>=0
        totals=[0]*(1<<n)
        for m in range(1,1<<n):
            b=m&-m;totals[m]=totals[m^b]+rule[b.bit_length()-1]
        admitted=[v and cost<=rule[-1] for v,cost in zip(admitted,totals)]
    assert admitted==safe and record["safe"]==sum(safe)
    for u,v,p,q in record["trades"]+record["disjoint_safe_trades"]:
        assert not safe[u] and not safe[v] and safe[p] and safe[q]
        assert (u^v)==(p^q) and (u&v)==(p&q)
    assert set(itertools.combinations(record["clique"],2))=={tuple(t[:2]) for t in record["trades"]}
    ends=[m for t in record["disjoint_safe_trades"] for m in t[-2:]]
    assert len(set(ends))==len(ends)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output",type=Path);a=p.parse_args()
    start=time.perf_counter()
    output={"utc":datetime.now(timezone.utc).isoformat(),"python":platform.python_version(),
            "hashes":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                      (Path(__file__),HERE/"protocol.md",HERE.parent/"study.py")},"sources":{}}
    for sets,expected in [([1,2,4,8],1),([1,1,2,2],2)]:
        x=analyze(sets,1,role(sets,0));assert x["lower"]==x["upper"]==expected
    for path in sorted((HERE/"inputs").glob("*.tar.gz")):
        adj=load(path);n=len(adj);rows=[]
        for label,order in (("native",list(range(n))),("rcm",rcm(adj))):
            count=n//10-1
            for j in range(12):
                i=1+(2*j+1)*count//24
                panel=order[10*i:10*i+10];previous=order[10*i-10:10*i]
                prior=set().union(*(adj[v]|{v} for v in previous))
                for warm in (False,True):
                    sets=[(adj[v]|{v})-(prior if warm else set()) for v in panel]
                    packed=[sum(1<<v for v in s) for s in sets]
                    measures=role(packed,0)
                    for q in [1,2,3]:
                        cap=q*measures["exact"][-1]//4
                        r=analyze(packed,cap,measures)
                        verify(r,sets)
                        rows.append(dict(order=label,index=i,panel=panel,warm=warm,quarter=q,**r))
        primary=[r for r in rows if r["quarter"]==2 and not r["warm"] and r["order"]=="rcm"]
        print(path.name,sum(r["lower"]>=2 for r in primary),sum(r["lower"]>=3 for r in primary),flush=True)
        output["sources"][path.name]=dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),n=n,rows=rows)
    output["seconds"]=time.perf_counter()-start
    with a.output.open("xb") as raw:
        with gzip.GzipFile(fileobj=raw,mode="wb",mtime=0) as f:
            f.write(json.dumps(output,separators=(",",":")).encode())


if __name__=="__main__":main()
