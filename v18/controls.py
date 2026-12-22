"""Independent local observations and ordinary baselines on the g256 support."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from decimal import Decimal as D, localcontext
from certify import check, Q, table, widths, upper_ratio, lg, logs, print_up
from markers import efficiency
from barrier import C, ALPHABET, MASSES


def dec(q):
    return D(q.numerator)/q.denominator


def bit(u, mask):
    return (u & mask).bit_count() % 2


def support(plan):
    hist = dict(plan.types)
    check(plan.name == "g256" and plan.n == 8)
    expected = {129:12, 65:10, 130:14, 8:2976, 1:2982, 128:2986}
    for mask, n in expected.items():
        check(hist[16,8,mask] == n)
    return expected


def matched(out):
    rows = []
    cells = 0
    for hidden in (False, True):
        shifts = Counter()
        local = defaultdict(set)
        for u,v in product(range(16), repeat=2):
            s = 1 + ((v & 1) if hidden else (u >> 3))
            bad = u ^ s
            shifts[s] += 1
            local[bad].add(u)
            if not hidden:
                check(bad ^ (1 + (bad >> 3)) == u)
            if hidden and not v%2:
                check(bad ^ 1 == u)
            for x in range(16):
                lift = Q**2 * (-1)**(x+v) * ((u+1)*2**111+2*v+1)
                t0 = Q*int(x == u)+lift
                ts = t0+int(x == bad)
                td = t0+int(x in (u^1, u^2))
                for t in (t0,ts,td):
                    check(round(F(t,Q))%Q == int(x==u))
                check((t0//Q)%2 == int(x==u) and ts%2 == int(x==bad))
                cells += 1
        check(shifts == {1:128, 2:128})
        check(len(local)==16 and all(len(s)==1+int(hidden) for s in local.values()))
        rows.append(dict(offset="private" if hidden else "visible",ones=shifts[1],twos=shifts[2],
                         ambiguous_observations=sum(len(s)>1 for s in local.values()),alphabet=len(local)))
    table(out/"local_inverse.csv", rows)
    return cells


def checked_signs(out):
    # Only the low five bits influence the mismatches. The paired copy cancels
    # every unchanged bit. Check every byte, both endpoints and every offset.
    linear = []
    for m in range(32):
        hits = sum(bit(delta,m) for delta in range(1,17))
        doubles = int(bit(1,m) and bit(2,m))
        linear.append(dict(mask=m,offsets_detected=hits,both_double_errors_detected=doubles))
    table(out/"byte_masks.csv",linear)
    check(max(r["offsets_detected"] for r in linear) == 9)
    mask = 19
    check(linear[mask] == dict(mask=mask, offsets_detected=9, both_double_errors_detected=1))
    counts = Counter()
    for v,x in product(range(32),range(256)):
        side,offset = divmod(v,16)
        for copies in (1,2):
            data = [x,x,x,x]
            data[2*side] ^= 1+offset
            if copies==2:
                data[2*side+1] ^= 1+offset
            sign = 1
            for value in data:
                sign *= (-1)**bit(value,mask)
            keep = (1+sign)//2
            check(keep == int(copies==2 or not bit(1+offset,mask)))
            counts[copies] += 1-keep
    check(counts[1] == 2*9*256 and counts[2] == 0)
    return dict(mask=mask,one_copy_rejections=counts[1],two_copy_rejections=counts[2],
                per_setting=32*256)


def hidden_states(out):
    # Even a joint deterministic map of the two endpoint words has 32
    # equally likely originals for every observation. All other visible
    # coordinates are fixed. Enumerate the preimages independently.
    states=0
    collisions=0
    deltas=tuple([(k,0) for k in range(1,17)]+[(0,k) for k in range(1,17)])
    for a,b in product(range(256),repeat=2):
        origins={(a^u,b^v) for u,v in deltas}
        collisions+=len(origins)!=32
        states+=len(origins)
    check(states==32*65536 and not collisions)
    # Project the copied bytes only. Corrupting h on a bad cell cannot
    # affect this sign. Changing both copies, or matched changes on the
    # two endpoints, can instead defeat it.
    rows=[]
    for label,shift in (("lower",(1,0,0,0)),("upper",(0,0,1,0)),
                        ("both_endpoints",(1,0,1,0)),("both_copies",(1,1,0,0))):
        for corrupt in (0,1):
            killed=0
            for a,b in product(range(32),repeat=2):
                for k in range(1,17):
                    obs=tuple(x^(k*d) for x,d in zip((a,a,b,b),shift,strict=True))+(corrupt,0)
                    killed+=sum(bit(x,19) for x in obs[:4])%2
            check(killed==(9*1024 if sum(shift)==1 else 0))
            rows.append(dict(perturbation=label,damage_control=corrupt,cells=16*1024,killed=killed))
    table(out/"sign_controls.csv",rows)
    return dict(preimages=states,observations=65536,origins_per_observation=32,
                largest_blind_single_fraction="1/32",sign_cells=sum(r["cells"] for r in rows))


def lower_power(f,b):
    if not f or f==1:
        return F(f)
    return efficiency(b*lg(1/f))


def charges(out):
    c,d,c2 = MASSES
    check(c==c2 and d+2*c==1 and c*ALPHABET==C)
    b = upper_ratio(-1,-1)
    rho = F(7,8)/widths(-7,7)[0]
    rows=[]
    def add(method, fractions, price=F(0), exponent=F(1)):
        lower=sum(p*lower_power(f,exponent) for p,f in zip(MASSES,fractions,strict=True))
        bound=price+lg(1/lower)
        with localcontext() as ctx:
            ctx.prec=72
            B=(D(257).sqrt()/(D(305).sqrt()+7)) if exponent!=1 else D(1)
            R=D(14)/(D(305).sqrt()+7) if price==rho else dec(price)
            m=sum(dec(p)*dec(f)**B for p,f in zip(MASSES,fractions,strict=True) if f)
            ref=R-m.ln()/D(2).ln()
            check(0<=D(print_up(bound))-ref < D("1.5e-15"), method)
        rows.append(dict(method=method,clean=str(fractions[0]),single=str(fractions[1]),
                         double=str(fractions[2]),selector_up=print_up(price),
                         width_up=print_up(exponent),charge_up=print_up(bound)))
        return bound
    add("clean_only",(1,0,0))
    add("full_two_terms",(1,1,0),F(1))
    add("fixed_action",(1,F(1,32),0))
    check(add("fixed_action_private_cover",(1,F(1,32),0),exponent=b)>F("1.558"))
    ordinary=add("sign",(1,F(9,16),1),rho)
    tilted=add("sign_private_cover",(1,F(9,16),1),rho,b)
    check(ordinary<F("0.854") and tilted<F("0.769"))
    add("visible_or_original_inverse",(1,1,0))
    check(add("private_bit_thinning",(1,F(1,2),0))==1)
    add("private_bit_thinning_tilted",(1,F(1,2),0),exponent=b)
    table(out/"control_charges.csv",rows)
    return dict(sign_up=print_up(ordinary),sign_tilted_up=print_up(tilted))


def run(plan,out):
    return dict(group354_support=support(plan),matched_cells=matched(out),
                sign_test=checked_signs(out),hidden=hidden_states(out),charges=charges(out))
