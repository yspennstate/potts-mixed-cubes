"""Finite checks for the facet profile. Standard library only.

On a 2x2x1 box, test all 2^20 assignments, grouping exterior choices
only when their counts per site coincide. Build the actual boundary
columns and separately count free components. For the 2x2x2 box compare
two independent enumerations of the polynomial D_2 for both types.
No finite check verifies a thermodynamic limit.
"""
from itertools import combinations,product
from math import comb,prod
from collections import Counter
import json
from pathlib import Path

def box(shape):
    d=len(shape)
    sites=list(product(*(range(n) for n in shape)))
    incident={}
    for i,x in enumerate(sites):
        for j in range(d):
            for t in [0,1]:
                face=(j,tuple(v+(t if r==j else 0) for r,v in enumerate(x)))
                incident.setdefault(face,[]).append(i)
    inner=[f for f,s in incident.items() if len(s)==2]
    outer=[[f for f,s in incident.items() if s==[i]] for i in range(len(sites))]
    return sites,incident,inner,outer

def columns(faces):
    result={};rows={}
    for j,x in faces:
        a=0
        for t in range(len(x)):
            if t==j:continue
            for h in (0,1):
                z=tuple(v+(h if r==t else 0) for r,v in enumerate(x))
                row=tuple(sorted([j,t])),z
                a^=1<<rows.setdefault(row,len(rows))
        result[j,x]=a
    return result

def rank2(vectors):
    piv={}
    for z in vectors:
        while z:
            k=z.bit_length()
            if k not in piv:
                piv[k]=z
                break
            z^=piv[k]
    return len(piv)

def components(n,closed):
    # A single exterior vertex joins every boundary-closed site.
    labels=list(range(n+1))
    for edge in closed:
        i=edge[0];j=edge[1] if len(edge)==2 else n
        a,b=labels[i],labels[j]
        if a!=b:labels=[a if x==b else x for x in labels]
    return len(set(labels))-1

def facet_test():
    sites,inc,inner,outer=box((2,2,1));n=len(sites)
    C=columns(inc)
    ntested=nassign=nmixed=npen=0
    poly=Counter()
    for F in product((0,1),repeat=len(inner)):
        internal={f for f,b in zip(inner,F) if b}
        for ext in product(*(range(len(a)+1) for a in outer)):
            opened=internal.union(*(faces[:k] for faces,k in zip(outer,ext)))
            closed=[v for f,v in inc.items() if f not in opened]
            c=components(n,closed)
            assert rank2(C[f] for f in opened)==len(opened)-c
            multiplicity=prod(comb(len(a),k) for a,k in zip(outer,ext))
            ntested+=1;nassign+=multiplicity
            degree=[sum(i in inc[f] for f in opened) for i in range(n)]
            if any(r in [0,6] for r in degree):continue
            nmixed+=multiplicity
            b=sum(r not in [1,5] for r in degree)
            nB=degree.count(5)
            ell=sum(len(v)==2 and {degree[i] for i in v}=={1,5} for v in closed)
            assert 4*c<=4*b+2*nB-ell
            assert 8*c+b+ell<=4*nB+sum(r-1 for r in degree if r!=5)
            if ell:npen+=multiplicity
            if not b+ell:poly[nB]+=multiplicity
    assert nassign==2**len(inc)==1048576
    assert npen>0
    return dict(assigned=nassign,representatives=ntested,mixed=nmixed,closed_unlike=npen,
                two_by_two_by_one=[poly[i] for i in range(n+1)])

def polynomial_bits():
    sites,inc,inner,outer=box((2,2,2))
    coeff=Counter()
    for masks in product((0,1),repeat=len(inner)):
        degree=[0]*len(sites)
        for f,z in zip(inner,masks):
            for i in inc[f]:degree[i]+=z
        # Three interior faces at each site determine the only possible type.
        isB=[int(r>=2) for r in degree]
        ways=prod(comb(3,1+4*t-r) for t,r in zip(isB,degree))
        if any(not z and isB[inc[f][0]]!=isB[inc[f][1]] for f,z in zip(inner,masks)):continue
        coeff[sum(isB)]+=ways
    return [coeff[k] for k in range(9)]

def polynomial_sites():
    # Enumerate type words. Crossings are forced open. On each side,
    # the exceptional facets select a matching of the remaining sites
    # with three independent exterior options per unmatched site.
    sites,inc,inner,outer=box((2,2,2))
    nbr=[set() for _ in sites]
    for f in inner:
        i,j=inc[f]
        nbr[i].add(j);nbr[j].add(i)
    def ways(I):
        if not I:return 1
        i=min(I)
        S=I-{i}
        return 3*ways(S)+sum(ways(S-{j}) for j in nbr[i]&S)
    coeff=Counter()
    for w in product((0,1),repeat=8):
        B={i for i,v in enumerate(w) if v}
        A=set(range(8))-B
        if any(len(nbr[i]&B)>1 for i in A):continue
        A0={i for i in A if not nbr[i]&B}
        coeff[len(B)]+=ways(A0)*ways(B)
    return [coeff[k] for k in range(9)]
if __name__=='__main__':
    result=facet_test()
    a=polynomial_sites()
    assert a==polynomial_bits() and a[0]==a[-1] and sum(a)>2*a[0]
    result['D_2_coefficients_in_order_of_B_count']=a
    result['D_2_total']=sum(a)
    out=json.dumps(result,indent=2)+'\n'
    print(out,end='')
    Path(__file__).with_name('facet_checks.json').write_bytes(out.encode())
