"""Finite challenges to the directional grading and the parity argument."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product, permutations
from certify import check, Q, table


@lru_cache(None)
def choices(x,grades,method):
    # Terms (grade, exponent 1, exponent 2, recipient charge). The last
    # component uses the limiting prices C0=0, C1=7, C2=14, alpha=7
    # for the ternary tensor, and delta=9, alpha=7 for the refinement.
    code=sum(d*3**s for s,d in enumerate(x))
    active=tuple((t,3*s+d,0,t) for s,(t,d) in enumerate(zip(grades,x,strict=True)))
    if method=="ternary":
        third=tuple((0,0,3*s+d,14) for s,d in enumerate(x))
        return (((0,0,0,0),),active,third)
    return (((0,0,0,0),),((0,0,code,0),),
             tuple((t,u,code,2+t) for t,u,_,_ in active))


@lru_cache(None)
def cofactor(bad,grades,method):
    terms=Counter()
    for perm in permutations(range(len(bad)+1)):
        sign=(-1)**sum(a>b for a,b in combinations(perm,2))
        factors=[choices(x,grades,method)[perm[i]] for i,x in enumerate(bad)]
        for codes in product(*factors):
            # Combine the common-reader terms before using their degree.
            terms[perm[-1],sum(x[0] for x in codes),sum(x[1] for x in codes),
                  sum(x[2] for x in codes)]+=sign
    return [(t,v) for t,v in terms.items() if v]


def expand(x,bad,grades,method):
    d=0 if len(bad)<2 else min(t for i,t in enumerate(grades) if bad[0][i]!=bad[1][i])
    classes=(0,0,14-d) if method=="ternary" else (0,0,2)
    result=Counter()
    for (j,u,v,w),a in cofactor(bad,grades,method):
        for t,b,c,price in choices(x,grades,method)[j]:
            check(price<=classes[len(bad)]+t+u,"local charge",method,bad,grades)
            result[t+u,v+b,w+c,price]+=a
    return {k:x for k,x in result.items() if x},classes[len(bad)]


def combine(terms):
    res=Counter()
    for (t,u,v,_),a in terms.items():
        res[t,u,v]+=a
    return {k:x for k,x in res.items() if x}


def first(cols,grades,method):
    if len(cols)==1 or (method=="subset" and len(cols)==2):
        return 0
    return min(d for d,letters in zip(grades,zip(*cols,strict=True),strict=True)
               if len(set(letters))>1)


def grade_tests(out):
    rows=[]
    shapes=[(3,(0,14)),(2,(0,2,14)),(2,(0,7,14)),(2,(0,6,7,14))]
    for k,layout in shapes:
        W=list(product(range(k),repeat=len(layout)))
        for m in ("ternary","subset"):
            cases=terms=bad_cells=cheap=leaks=0
            for count in range(3):
                for bad in combinations(W,count):
                    for grades in (layout,tuple(14-j for j in layout)):
                        for y in W:
                            answer,base=expand(y,bad,grades,m)
                            polynomial=combine(answer)
                            terms+=len(answer)
                            if y in bad:
                                check(not polynomial)
                                bad_cells+=1
                                # Deliberately delete the highest-priced branch.
                                # A surviving odd term would leak a unit error.
                                if answer:
                                    top=max(t[3] for t in answer)
                                    alt=combine({t:v for t,v in answer.items() if t[3]<top})
                                    leaks+=int(any(v%2 for v in alt.values()))
                                continue
                            cases+=1
                            lead=min(t[0] for t,v in polynomial.items() if v%2)
                            check(lead==first((*bad,y),grades,m))
                            if count==2 and m=="ternary":
                                check(lead+base<=14)
                            if (m,count) in (("ternary",1),("subset",2)):
                                varying=lambda j: any(y[j]!=x[j] for x in bad)
                                if varying(0) and varying(-1):
                                    check(lead==0)
                                    cheap+=1
            check(cheap and leaks)
            rows.append(dict(method=m,alphabet=k,grades=" ".join(map(str,layout)),
                             valid_targets=cases,cross_cases=cheap,terms=terms,exact_zeros=bad_cells,
                             unsafe_truncation_leaks=leaks))
    table(out/"grade_tests.csv",rows)
    cofactor.cache_clear()
    return {k:sum(r[k] for r in rows) for k in
            ("valid_targets","cross_cases","terms","exact_zeros","unsafe_truncation_leaks")}


def joint_cap():
    layout=(0,7,14)
    W=list(product((0,1),repeat=3))
    target=(W[7],W[3],W[0])
    bad=((W[0],W[1]),(W[1],),(W[2],W[4]))
    columns=pairs=pruned=0
    for grades,m in product((layout,layout[::-1]),("ternary","subset")):
        lead=sum(first((*b,y),grades,m) for b,y in zip(bad,target,strict=True))
        cap=lead+sum(expand(y,b,grades,m)[1] for b,y in zip(bad,target,strict=True))
        values=[]
        for b in bad:
            by_column={}
            for x in W:
                a,_=expand(x,b,grades,m)
                by_column[x]=[(t,w,k*5**u*7**v) for (t,u,v,w),k in a.items()]
            values.append(by_column)
        for word in product(W,repeat=3):
            before=after=0
            for (t,p,x),(u,q,y),(v,r,z) in product(*(values[i][w] for i,w in enumerate(word))):
                pairs+=1
                if p+q+r>cap:
                    pruned+=1
                if t+u+v==lead:
                    before+=x*y*z
                    if p+q+r<=cap:
                        after+=x*y*z
            check(before==after)
            if any(x in b for x,b in zip(word,bad,strict=True)):
                check(before==0)
            columns+=1
    check(pruned>0)
    return dict(columns=columns,products=pairs,pruned=pruned)


def kernel(rows):
    # Integer row operations with a carried identity. No right operations.
    n=len(rows)
    a=[list(row)+[int(i==j) for j in range(n)] for i,row in enumerate(rows)]
    k=0
    for j in range(len(rows[0])):
        while True:
            pool=[i for i in range(k,n) if a[i][j]]
            if not pool:
                break
            i=min(pool,key=lambda i:abs(a[i][j]))
            a[i],a[k]=a[k],a[i]
            if len(pool)==1:
                k+=1
                break
            for r in range(k+1,n):
                f=a[r][j]//a[k][j]
                a[r]=[x-f*y for x,y in zip(a[r],a[k],strict=True)]
    check(all(not any(x[:-n]) for x in a[k:]))
    return [x[-n:] for x in a[k:]]


def rank2(masks):
    basis={}
    for row in masks:
        while row:
            j=row.bit_length()-1
            if j not in basis:
                basis[j]=row
                break
            row^=basis[j]
    return len(basis)


def kernels():
    candidates=[x for x in product((-1,0,1),repeat=3) if 1<=sum(abs(j) for j in x)<=2]
    counts=Counter()
    traps=0
    cells=0
    for rows in product(candidates,repeat=3):
        L=kernel(rows)
        counts[len(L)]+=1
        reduced=[sum((a%2)<<i for i,a in enumerate(vec)) for vec in L]
        check(rank2(reduced)==len(L))
        binary=[sum((a%2)<<i for i,a in enumerate(row)) for row in rows]
        traps+=int(rank2(binary)<3-len(L))
        # Distinct source targets are 3,4,5. The last two words stand for
        # inconsistent lifts after enforcing one remote parity equation.
        for vec in L:
            for x in range(8):
                val=sum(a*((r[x] if x<3 else 0)+Q*int(x==3+i)+
                      Q**2*(-1)**(i+x)*(2**120+3*i+2*x+1))
                      for i,(r,a) in enumerate(zip(rows,vec,strict=True)))
                check(val%Q==0 and val//Q%2==(vec[x-3]%2 if 3<=x<6 else 0))
                cells+=1
    check(traps and counts[2]>0)
    return dict(matrices=sum(counts.values()),kernel_sizes=dict(counts),
                extra_binary_dependencies=traps,lifted_cells=cells)


def parity_cases(out):
    # Four assignments (two bits, both duplicated). Fix the clean row to 0.
    # All possible positions of one double and two single rows. All four
    # remote tests, including the identity, are evaluated for each pattern.
    W=range(16)
    ys=(0,3,12,15)
    correct=set(ys)
    syndrome=lambda x: ((x^(x>>1))&1)|(((x>>1)^(x>>2))&2)
    check({x for x in W if not syndrome(x)}==correct)
    passes=[[int(not (m&syndrome(x)).bit_count()%2) for x in W] for m in range(4)]
    results=[]
    for d in ys[1:]:
        dirty=tuple(x for x in ys[1:] if x!=d)+(d,)
        options=[[(x,) for x in W if x!=y] for y in dirty[:2]]
        options.append(list(combinations((x for x in W if x!=d),2)))
        cases=0
        pivot_hist=Counter()
        for pattern in product(*options):
            cases+=1
            raw={x for b in pattern for x in b if x in correct and x}
            pivots=[{op(b) for b in pattern}&raw for op in (min,max)]
            check(2*max(map(len,pivots))>=len(raw))
            cross=[any(x in correct and x//8!=y//8 for x in b)
                   for y,b in zip(dirty,pattern,strict=True)]
            consistent=[set(b)&correct for b in pattern]
            # h=0 contains one clean and one dirty row, so the count
            # charges one unit of overlap before the factor 1/2.
            expected4=4+2+2+1-2*sum(cross[:2])-cross[2]-2*(1+len(raw))
            total=0
            for test in passes:
                recovered=1
                selected=0
                columns=set()
                for y,b,c,j in zip(dirty,pattern,consistent,cross,strict=True):
                    if j or any(test[x] for x in b if x not in correct):
                        continue
                    if not c:
                        recovered+=1
                    elif y//8:
                        selected+=1
                        columns.update(c)
                recovered+=max(0,selected-len(columns))
                total+=recovered
            check(total>=expected4)
            pivot_hist[max(map(len,pivots))]+=1
        results.append(dict(double_target=d,patterns=cases,tests=4*cases,
                            **{"pivots_"+str(i):pivot_hist[i] for i in range(4)}))
    table(out/"parity_tests.csv",results)
    check(sum(r["patterns"] for r in results)==70875)
    return dict(patterns=70875,parity_evaluations=4*70875)


def pivots():
    words=range(8)
    tests=0
    for order in (list(words),list(reversed(words))):
        code={x:i for i,x in enumerate(order)}
        # Two odd entries on the first row and only the target on the second.
        for i,j in combinations(order,2):
            for k in words:
                for x,y in product(words,repeat=2):
                    v=(int(x==i)-int(x==j)+Q*(-1)**x*(2**125+1))
                    w=(int(y==k)+Q*(-1)**y*(2**201+1))
                    coeff=int(code[x]+code[y]==code[i]+code[k])
                    check(v*w*coeff%2==int(x==i and y==k))
                    tests+=1
    # Two different orders in two factors can defeat a common unadjusted sum.
    # (0,1) and (1,0) give the same sum if the second pivot is chosen last.
    bad=[(x,y) for x,y in product((0,1),repeat=2) if x+y==1]
    check(bad==[(0,1),(1,0)])
    return tests


def run(out):
    return dict(graded=grade_tests(out),aggregate=joint_cap(),kernel=kernels(),
                parity=parity_cases(out),pivot_cells=pivots())
