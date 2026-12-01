"""Exact two-wave schedules for replicated one-hop graph records."""
import argparse
from collections import deque
from datetime import datetime, timezone
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import statistics
import tarfile
import time

HERE=Path(__file__).resolve().parent


def read(path):
    with tarfile.open(path,"r:gz") as arc:
        member,=[f for f in arc if f.name.endswith(".mtx")]
        lines=(l for l in arc.extractfile(member) if not l.startswith(b"%") and l.strip())
        n,m,entries=map(int,next(lines).split())
        assert m==n
        adj=[set() for _ in range(n)]
        for line in lines:
            raw_i,raw_j,val=line.split()[:3]
            i,j=int(raw_i)-1,int(raw_j)-1
            if i!=j and float(val):
                adj[i].add(j);adj[j].add(i)
    return adj


def rcm(adj):
    order=[];unseen=set(range(len(adj)))
    key=lambda v:(len(adj[v]),v)
    for root in sorted(unseen,key=key):
        if root not in unseen:continue
        q=deque([root]);unseen.remove(root)
        while q:
            u=q.popleft();order.append(u)
            step=sorted(unseen & adj[u],key=key)
            unseen.difference_update(step);q.extend(step)
    return order[::-1]


def union(items):
    total=0
    for x in items:total|=x
    return total


def role(sets,credit):
    # For the role's fixed old or new endpoint, credit is unused endpoint headroom.
    n=len(sets);cap=union(sets).bit_count()
    pair=sorted(((sets[i]&sets[j]).bit_count(),i,j) for i in range(n) for j in range(i))
    pair=[(weight,1<<i,1<<j,i,j) for weight,i,j in reversed(pair) if weight]
    size=1<<n;union_bits=[0]*size;sum_sizes=[0]*size
    exact=[];add=[];tree=[]
    for mask in range(size):
        if mask:
            bit=mask&-mask;i=bit.bit_length()-1
            union_bits[mask]=union_bits[mask^bit]|sets[i]
            sum_sizes[mask]=sum_sizes[mask^bit]+sets[i].bit_count()
        parents=list(range(n))
        def root(i):
            while parents[i]!=i:
                parents[i]=parents[parents[i]];i=parents[i]
            return i
        overlap=0
        for weight,bi,bj,i,j in pair:
            if mask&bi and mask&bj:
                a=root(i);b=root(j)
                if a!=b:parents[a]=b;overlap+=weight
        need=lambda v:max(0,min(v,cap)-credit)
        exact.append(need(union_bits[mask].bit_count()))
        add.append(need(sum_sizes[mask]))
        tree.append(need(sum_sizes[mask]-overlap))
        assert exact[-1]<=tree[-1]<=add[-1]
    return dict(exact=exact,add=add,tree=tree)


def one_direction(rows,foot,where,old,new,capacity):
    dest=1-where
    earlier=role([foot[v]&~old[dest] for v in rows],capacity[dest]-old[dest].bit_count())
    later=role([foot[v]&~new[where] for v in rows],capacity[where]-new[where].bit_count())
    full=(1<<len(rows))-1
    return {method:[max(x, later[method][full^i]) for i,x in enumerate(values)]
            for method,values in earlier.items()}


def schedule(adj,parts,moves):
    foot=[sum(1<<u for u in (neigh|{v})) for v,neigh in enumerate(adj)]
    orig=[union(foot[v] for v in p) for p in parts]
    after=[parts[j].difference(moves[j]).union(moves[1-j]) for j in range(2)]
    dest=[union(foot[v] for v in p) for p in after]
    capacity=[max(a.bit_count(),b.bit_count()) for a,b in zip(orig,dest)]
    costs=[one_direction(rows,foot,i,orig,dest,capacity) for i,rows in enumerate(moves)]
    one=max((a|b).bit_count()-c for a,b,c in zip(orig,dest,capacity))
    result=dict(one=one,endpoint_capacity=capacity,moves=moves,plans={})
    def replay(masks):
        early=[{v for j,v in enumerate(rows) if m&(1<<j)} for m,rows in zip(masks,moves)]
        mid=[parts[j].difference(early[j]).union(early[1-j]) for j in range(2)]
        peak=0;witness=None
        # Independent ordinary-set simulation of the two in-before-out corner states.
        for wave,(start,end) in enumerate(((parts,mid),(mid,after))):
            for rank in range(2):
                owner=start[rank]|end[rank]
                resident=owner.union(*(adj[v] for v in owner))
                excess=len(resident)-capacity[rank]
                if excess>peak:peak=excess;witness=[wave+1,rank,len(resident)]
        return peak,witness
    for method in ("exact","add","tree"):
        bound=max(min(d[method]) for d in costs)
        allowed=[[m for m,x in enumerate(d[method]) if x<=bound] for d in costs]
        first=[ms[0] for ms in allowed]
        best=[min(ms,key=lambda m:(d["exact"][m],m)) for ms,d in zip(allowed,costs)]
        actual,wit=replay(first);tiebest,_=replay(best)
        assert actual==max(d["exact"][m] for d,m in zip(costs,first))
        assert tiebest==max(d["exact"][m] for d,m in zip(costs,best))
        result["plans"][method]=dict(reservation=bound,first_masks=first,actual=actual,
                                    best_tie_masks=best,best_tie_actual=tiebest,peak_corner=wit)
    assert result["plans"]["exact"]["actual"]==result["plans"]["exact"]["reservation"]<=one
    return result


def test():
    # Enumerate both the in-before-out corner and every permitted intermediate state.
    checks=0
    for g in range(64):
        adj=[set() for _ in range(4)]
        for i,(u,v) in enumerate(itertools.combinations(range(4),2)):
            if g&(1<<i):adj[u].add(v);adj[v].add(u)
        for a in range(16):
            for b in range(16):
                for rank in (0,1):
                    def resident(x):
                        vs={v for v in range(4) if ((x>>v)&1)==rank}
                        return vs.union(*(adj[v] for v in vs))
                    possible=[x for x in range(16) if not (x^a)&~(a^b)]
                    assert len(resident(a)|resident(b))==max(len(resident(x)) for x in possible)
                    checks+=1
    reductions=0
    for weights in itertools.combinations_with_replacement(range(1,5),5):
        total=sum(weights)
        if total%2:continue
        half=total//2
        feasible=False
        for m in range(1<<len(weights)):
            fwd=sum(x for j,x in enumerate(weights) if m&(1<<j))
            for early_back in (0,half,2*half):
                h=max(fwd,early_back,total-fwd,total-early_back)
                feasible|=h<=half
        oracle=any(sum(xs)==half for k in range(len(weights)+1)
                   for xs in itertools.combinations(weights,k))
        assert feasible==oracle;reductions+=1
    return dict(direct_rank_wave_checks=checks,partition_instances=reductions)


def report(rows):
    ratios=lambda name,other:[(1-r["plans"]["exact"]["reservation"]/size) if size else 0
                              for r in rows for size in [r["plans"][name][other]]]
    savings=statistics.median(ratios("add","reservation"))
    tree_wins=sum(x>0 for x in ratios("tree","reservation"))
    return dict(median_saving_additive=savings,strict_tree_wins=tree_wins,
                strict_additive_wins=sum(x>0 for x in ratios("add","reservation")),
                strict_vs_best_additive_tie=sum(x>0 for x in ratios("add","best_tie_actual")),
                strict_vs_best_tree_tie=sum(x>0 for x in ratios("tree","best_tie_actual")),
                pass_gate=savings>=.25 and tree_wins>=2)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("output",type=Path)
    a=parser.parse_args();start=time.perf_counter()
    out=dict(utc=datetime.now(timezone.utc).isoformat(),python=platform.python_version(),
             affinity=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else None,
             script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             protocol_sha256=hashlib.sha256((HERE/"protocol.md").read_bytes()).hexdigest(),controls=test(),sources={})
    for path in sorted((HERE/"inputs").glob("*.tar.gz")):
        adj=read(path);rows=[];n=len(adj)
        for layout,order in [("native",list(range(n))),("rcm",rcm(adj))]:
            blocks=[set(order[j*n//8:(j+1)*n//8]) for j in range(8)]
            for j in range(7):
                parts=blocks[j:j+2]
                moving=[sorted(p,key=lambda u:(len(adj[u]&p)-len(adj[u]&parts[1-k]),u))[:12]
                        for k,p in enumerate(parts)]
                rows.append(dict(order=layout,interface=j,**schedule(adj,parts,moving)))
        stats=report(rows)
        out["sources"][path.name]=dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            vertices=n,edges=sum(map(len,adj))//2,rows=rows,summary=stats)
        print(path.name,stats,flush=True)
    require=len(out["sources"])==4 and all(len(v["rows"])==14 for v in out["sources"].values())
    assert require
    out["seconds"]=time.perf_counter()-start
    with a.output.open("x",encoding="utf8") as f:json.dump(out,f,indent=1)


if __name__=="__main__":main()
