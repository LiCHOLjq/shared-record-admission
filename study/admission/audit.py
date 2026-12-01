"""Rebuild original panels; audit all certificates and fixed-size rejection bounds."""
import argparse
from collections import Counter
import gzip
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path
import tarfile
from datetime import datetime, timezone

HERE=Path(__file__).resolve().parent


def adjacency(path):
    name=path.name.split(".")[0]
    with tarfile.open(path) as archive:
        data=[l for l in archive.extractfile(f"{name}/{name}.mtx") if l.strip() and not l.startswith(b"%")]
    n,m,num=map(int,data[0].split())
    assert n==m and len(data)==1+num
    out=[{i} for i in range(n)]
    for line in data[1:]:
        a,b,*v=line.split()
        if not v or float(v[0])!=0:
            i,j=int(a)-1,int(b)-1;out[i].add(j);out[j].add(i)
    return out


def orders(adj):
    n=len(adj);key=lambda i:(len(adj[i]),i)
    seen=set();listing=[]
    for v in sorted(range(n),key=key):
        if v in seen:continue
        frontier=[v];seen.add(v)
        while frontier:
            listing.extend(frontier);nxt=[]
            for u in frontier:
                more=sorted(adj[u]-seen,key=key);nxt.extend(more);seen.update(more)
            frontier=nxt
    return {"rcm":listing[::-1],"native":list(range(n))}


def totals(w):
    w=list(w);v=[0]
    for c in w:v.extend([x+c for x in v])
    return v


def fixed_count(safe,h):
    allowed=[u for u,x in enumerate(safe) if x and u.bit_count()==h]
    over=[u for u,x in enumerate(safe) if not x and u.bit_count()==h]
    witness={(u&v,u|v):(u,v) for u,v in combinations(over,2)}
    graph={p:set() for p in allowed}
    for p,q in combinations(allowed,2):
        if (p&q,p|q) in witness:
            graph[p].add(q);graph[q].add(p)
    packed=[]
    for p in sorted(graph,key=lambda x:(len(graph[x]),x)):
        if graph[p]:
            q=min(graph[p],key=lambda x:(len(graph[x]),x))
            u,v=witness[p&q,p|q];packed.append([u,v,p,q])
            for x in (p,q):
                for neighbor in list(graph[x]):graph[neighbor].discard(x)
                graph[x].clear()
    return dict(safe=len(allowed),must_reject_at_least=len(packed),trades=packed)


def theorem_tests():
    results=[]
    for m in range(2,9):
        groups=[3<<(2*i) for i in range(m)];limit=(1<<m)-2
        declined=0;safe_n=0;half=0
        rows=list(range(1<<(2*m)))
        scores=totals([1<<i for i in range(m) for _ in range(2)])
        for x in rows:
            ok=any(not x&g for g in groups)
            assert scores[x]>limit or ok
            if x.bit_count()==m and ok:
                safe_n+=1;declined+=scores[x]>limit
                assert (scores[x]>limit)!=(scores[(len(rows)-1)^x]>limit)
                half+=1
        assert safe_n==comb(2*m,m)-(1<<m) and 2*declined==safe_n==half
        results.append([m,safe_n,declined])
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("output",type=Path)
    a=parser.parse_args();f=HERE/"results.json.gz"
    raw=json.loads(gzip.decompress(f.read_bytes()))
    report=dict(utc=datetime.now(timezone.utc).isoformat(),results_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
                theorem=theorem_tests(),cells=0,masks=0,primary=[])
    for file,s in raw["sources"].items():
        p=HERE/"inputs"/file;assert hashlib.sha256(p.read_bytes()).hexdigest()==s["sha256"]
        adj=adjacency(p);perms=orders(adj)
        for r in s["rows"]:
            i=r["index"];perm=perms[r["order"]];panel=perm[10*i:10*i+10]
            assert panel==r["panel"]
            cache=set().union(*(adj[v] for v in perm[10*i-10:10*i])) if r["warm"] else set()
            owned=[adj[v]-cache for v in panel]
            # A distinct request mask per column; each column contributes once
            # exactly when that mask intersects the requested subset.
            histogram=Counter(sum(1<<j for j,f in enumerate(owned) if v in f)
                              for v in set().union(*owned))
            exact=[sum(count for req,count in histogram.items() if mask&req) for mask in range(1024)]
            assert r["capacity"]==max(exact)*r["quarter"]//4
            safe=[v<=r["capacity"] for v in exact];assert sum(safe)==r["safe"]
            allowed=[True]*1024
            for row in r["rules"]:
                assert min(row)>=0 and len(row)==11
                allowed=[v and s<=row[-1] for v,s in zip(allowed,totals(row[:-1]))]
            assert allowed==safe
            assert {tuple(t[:2]) for t in r["trades"]}==set(combinations(r["clique"],2))
            for u,v,b,c in r["trades"]+r["disjoint_safe_trades"]:
                assert safe[b] and safe[c] and not safe[u] and not safe[v]
                assert (u|v,u&v)==(b|c,b&c)
            ends=[v for trade in r["disjoint_safe_trades"] for v in trade[2:]]
            assert len(set(ends))==len(ends)
            assert max(len(r["clique"]),1)==r["lower"]<=r["upper"]==len(r["rules"])
            if r["order"]=="rcm" and not r["warm"] and r["quarter"]==2:
                report["primary"].append(dict(graph=file,index=i,distinct_nonempty_patterns=len(histogram),
                                               all_pattern_capacity=max(exact),size_five=fixed_count(safe,5)))
            report["cells"]+=1;report["masks"]+=1024
    assert report["cells"]==576 and len(report["primary"])==48
    with a.output.open("x",encoding="utf8") as dest:json.dump(report,dest,separators=(",",":"))


if __name__=="__main__":main()
