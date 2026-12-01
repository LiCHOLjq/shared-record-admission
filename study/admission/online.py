"""Use compile-time panel counter rules or measured pair overlaps at admission time."""
from itertools import combinations


class CounterGate:
    """Maintain the exact compiled bounds for one fixed panel, cache and capacity."""
    def __init__(self,rules):
        if not rules or not rules[0]:
            raise ValueError("supply compiled nonnegative panel rules")
        self.rows=len(rules[0])-1
        if any(len(rule)!=self.rows+1 or any(type(v)!=int or v<0 for v in rule) for rule in rules):
            raise ValueError("invalid integer rule")
        self.costs=list(zip(*(r[:-1] for r in rules)))
        self.remaining=[r[-1] for r in rules]
        self.active=0

    def can_add(self,i):
        if not 0<=i<self.rows:raise IndexError(i)
        return bool(self.active&(1<<i)) or all(w<=r for w,r in zip(self.costs[i],self.remaining))

    def reserve(self,i):
        if not self.can_add(i):return False
        if not self.active&(1<<i):
            for j,c in enumerate(self.costs[i]):self.remaining[j]-=c
            self.active|=1<<i
        return True

    def release(self,i):
        if not 0<=i<self.rows:raise IndexError(i)
        if self.active&(1<<i):
            for j,c in enumerate(self.costs[i]):self.remaining[j]+=c
            self.active^=1<<i


class HunterGate:
    """Safe upper admission using pair overlaps, per-row counts and an all-row cap."""
    def __init__(self,footprints,capacity):
        self.n=len(footprints);self.capacity=capacity
        self.sizes=[len(f) for f in footprints]
        self.full=len(set().union(*footprints))
        self.edges=sorted(((len(footprints[i]&footprints[j]),i,j)
                          for i,j in combinations(range(self.n),2)),reverse=True)

    def permits(self,mask):
        if mask<0 or mask >= 1<<self.n:raise ValueError("invalid request mask")
        load=sum(s for i,s in enumerate(self.sizes) if mask&(1<<i))
        if min(load,self.full)<=self.capacity:return True
        parent=list(range(self.n))
        def root(i):
            while i!=parent[i]:
                parent[i]=parent[parent[i]];i=parent[i]
            return i
        for w,i,j in self.edges:
            if not w:break
            if mask&(1<<i) and mask&(1<<j):
                a=root(i);b=root(j)
                if a!=b:
                    parent[a]=b;load-=w
                    if load<=self.capacity:return True
        return False


def test_records(output):
    import gzip,json,hashlib,time
    from pathlib import Path
    from audit import adjacency
    base=Path(__file__).resolve().parent
    frozen=base/"results.json.gz";src=json.loads(gzip.decompress(frozen.read_bytes()))
    ncell=checks=tree_errors=0;start=time.perf_counter()
    for filename,data in src["sources"].items():
        adj=adjacency(base/"inputs"/filename)
        for r in data["rows"]:
            if r["warm"] or r["quarter"]!=2 or r["order"]!="rcm":continue
            sets=[adj[i] for i in r["panel"]];n=len(sets)
            costs=[set()]
            for s in sets:costs.extend([a|s for a in costs])
            truth=[len(s)<=r["capacity"] for s in costs]
            hg=HunterGate(sets,r["capacity"])
            refused=0
            for mask,ok in enumerate(truth):
                actual=hg.permits(mask);assert not actual or ok
                refused+=ok and not actual
                if not ok:continue
                gate=CounterGate(r["rules"])
                for i in range(n):
                    if mask&(1<<i):assert gate.reserve(i)
                assert gate.active==mask
                for i in range(n):
                    next_mask=mask|(1<<i)
                    assert gate.can_add(i)==truth[next_mask]
                    assert gate.reserve(i)==truth[next_mask];checks+=1
                    if not mask&(1<<i):gate.release(i)
                    assert gate.active==mask
            assert refused==r["tree_false_reject"];tree_errors+=refused;ncell+=1
    report=dict(cells=ncell,admission_transitions=checks,hunter_decisions=ncell*1024,
                hunter_false_denials=tree_errors,seconds=time.perf_counter()-start,
                inputs_sha256=hashlib.sha256(frozen.read_bytes()).hexdigest())
    with output.open("x",encoding="utf8") as f:json.dump(report,f,indent=1)
    print(report)


if __name__=="__main__":
    import argparse
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output",type=Path)
    test_records(p.parse_args().output)
