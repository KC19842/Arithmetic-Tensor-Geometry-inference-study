"""Independent planning flags and predeclared alternatives for the neural study."""
from dataclasses import dataclass
from itertools import permutations
from math import prod
from time import perf_counter_ns
from geometry import wire_cost
from modes import SHAPE,TARGET,NATIVE
from arithmetic import retrieval_test

@dataclass(frozen=True)
class Arm:
    rule: str = "native"
    conventional: bool = False  # existing safe affine/ConvBN graph rewrite
    graph: bool = False
    cache: bool = False
    arithmetic: bool = False
    description: str = ""

# Mechanisms are selectable independently. A compiler/runtime is shared by all.
ARMS = {
    "A": Arm(description="Original eager evaluation"),
    "B": Arm("tuned",True,True,True,False,"Empirical order, fusion, graph and LRU"),
    "C": Arm("line",False,False,False,True,"Geometry and arithmetic gate only"),
    "D": Arm("line",True,True,True,True,"Conventional execution plus geometry and arithmetic gate"),
    "E": Arm("size",True,True,True,False,"Matched conventional temporary size"),
    "D-G": Arm("native",True,True,True,True,"No geometry, native order"),
    "D-R": Arm("line",True,True,True,False,"No arithmetic gate"),
    "M": Arm("mac",True,True,True,False,"Minimum multiply-accumulates"),
    "P": Arm("axes",True,True,True,True,"Alternative axis placement"),
    "LRU": Arm(cache=True,description="Exact memoization only"),
    "Graph": Arm(graph=True,description="Original graph replay only"),
    "D-cache": Arm("line",True,True,False,True,"Combined without LRU")
}

def sizes(order, batch):
    shape = list(SHAPE)
    terms = []
    macs = 0
    for axis in order:
        macs += batch * prod(shape) * TARGET[axis]
        shape[axis] = TARGET[axis]
        terms.append(batch*prod(shape))
    return terms[:-1], macs

def wire_score(order,batch,axes=False):
    # Modeling hypothesis. Scheduling steps are not tensor powers.
    points = order if axes else range(4)
    return sum(wire_cost([(points[i],0),(points[i+1],0)], n)
               for i,n in enumerate(sizes(order,batch)[0]))

def describe(order,batch):
    temp, macs = sizes(order,batch)
    return dict(order=''.join(map(str,order)),temporary_elements=sum(temp),macs=macs,
                line=wire_score(order,batch),axes=wire_score(order,batch,True))

def rank_plans(rule,batch):
    if rule=='native':
        return NATIVE
    if rule in ('size','mac'):
        def key(order):
            temp,macs = sizes(order,batch)
            return sum(temp) if rule=='size' else macs
    elif rule in ('line','axes'):
        def key(order):
            return wire_score(order,batch,rule=='axes')
    else:
        raise ValueError("Invalid static selector")
    return min(permutations(NATIVE),key=key)

def arithmetic_gate(spec):
    if spec is None or spec.get('family')!='two_route' or not spec.get('grid_proven'):
        return dict(applicable=False,excluded=False,reason='No verified two-route target, grid and modular lift.')
    return retrieval_test(spec['bits'],spec['m'],spec['v'],spec['tolerance'],b=spec['b'],q=spec['q'])

def choose(arm,model,batch,tuned=None):
    # No FP neural model here has a verified Y=Z+L+G representation.
    start = perf_counter_ns()
    gate = arithmetic_gate(None) if arm.arithmetic else None
    middle = perf_counter_ns()
    if model!='modes':
        order = None
    elif arm.rule=='tuned':
        order = tuned
    else:
        order = rank_plans(arm.rule,batch)
    end = perf_counter_ns()
    return order,gate,(middle-start)/1e6,(end-middle)/1e6
