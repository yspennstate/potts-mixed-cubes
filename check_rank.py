"""Independent arithmetic tests of the mixed simplex boundary inequality."""
from math import comb
from itertools import combinations
from collections import Counter
import json,sys
def columns(d,k):
    rows={s:j for j,s in enumerate(combinations(range(d),k-1))}
    result=[]
    for f in combinations(range(d),k):
        col=[0]*len(rows)
        for i in range(k):
            col[rows[f[:i]+f[i+1:]]]=(-1)**i
        result.append(col)
    return result
def prime(d,k,p):
    cols=columns(d,k)
    minimum=d*len(cols)
    distribution=Counter()
    def rec(j,base,count):
        nonlocal minimum
        if j==len(cols):
            if count and count<len(cols):
                gap=d*len(base)-k*count
                assert gap>=min(k,d-k),(d,k,p,count,gap)
                minimum=min(gap,minimum)
                if gap==min(k,d-k):distribution[count]+=1
            return
        rec(j+1,base,count)
        v=[a%p for a in cols[j]]
        for ix in range(len(v)):
            if not v[ix]:continue
            if ix not in base:
                inv=pow(v[ix],-1,p)
                b={**base,ix:[a*inv%p for a in v]}
                rec(j+1,b,count+1)
                return
            t=v[ix]
            v=[(a-t*z)%p for a,z in zip(v,base[ix])]
        rec(j+1,base,count+1)
    rec(0,{},0)
    assert minimum==min(k,d-k)
    return dict(d=d,k=k,q=p,method='field',tested=2**len(cols)-2,minimum=minimum,extremal_sizes=dict(distribution))
def composite(d,k,q):
    cols=columns(d,k);dist=Counter()
    def rec(j,sub,count):
        if j==len(cols):
            if 0<count<len(cols):
                lhs=len(sub)**d
                rhs=q**(k*count+min(k,d-k))
                assert lhs>=rhs
                if lhs==rhs:dist[count]+=1
            return
        rec(j+1,sub,count)
        sums={tuple((a+r*z)%q for a,z in zip(x,cols[j])) for x in sub for r in range(q)}
        rec(j+1,sums,count+1)
    rec(0,{(0,)*len(cols[0])},0)
    assert dist
    return dict(d=d,k=k,q=q,method='image',tested=2**len(cols)-2,minimum=min(k,d-k),extremal_sizes=dict(dist))
def main(large=False):
    results=[]
    for d in range(3,7 if large else 6):
        for k in range(2,d):
            for p in [2,3,5]:
                if comb(d,k)<=20:results.append(prime(d,k,p))
            if d<=4:
                for q in [4,6,8]:results.append(composite(d,k,q))
    print('PASS',sum(i['tested'] for i in results),'family/modulus pairs',len(results),'parameter triples')
    for method in ('field','image'):
        print(method,sum(i['tested'] for i in results if i['method']==method))
    print('nontrivial extremal sizes',[(r['d'],r['k'],r['q'],s) for r in results for s in r['extremal_sizes'] if s not in (1,comb(r['d'],r['k'])-1)])
    with open('rank_checks'+('_large' if large else '')+'.json','w') as f:json.dump(results,f,indent=2,sort_keys=True)
if __name__=='__main__':main('--large' in sys.argv)
