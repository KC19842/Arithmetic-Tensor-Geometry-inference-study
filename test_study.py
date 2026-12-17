"""Independent CPU checks for planner, quality, cache and applied inference logic."""
from itertools import permutations
from pathlib import Path
import unittest
import numpy as np
import torch
from planning import ARMS, Arm, arithmetic_gate, choose, rank_plans, sizes
from modes import load, NATIVE
from quality import evaluate
from reuse import Runner
from reuse_study import HiddenCache, HalfLogits
from workloads import streams, digest
from analyze import midranks, ratio_samples, estimate

class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.set_num_threads(1)
        torch.manual_seed(1030)

    def test_flag_independence(self):
        self.assertEqual(ARMS['A'].rule,'native')
        self.assertFalse(ARMS['C'].conventional or ARMS['C'].cache or ARMS['C'].graph)
        for a in ['D','E','D-R','D-G','M']:
            self.assertTrue(ARMS[a].cache and ARMS[a].graph and ARMS[a].conventional)
        for name in ('conv','mlp'):
            for arm in ARMS.values():
                self.assertIsNone(choose(arm,name,16)[0])
        self.assertIsNone(choose(Arm(cache=True),'modes',1)[1])
        self.assertFalse(choose(ARMS['D'],'modes',1)[1]['applicable'])
        self.assertIsNone(choose(ARMS['D-R'],'modes',1)[1])

    def test_orders(self):
        for b in [1,3,8,16,64]:
            self.assertEqual(rank_plans('line',b),(3,2,0,1))
            self.assertEqual(rank_plans('size',b),rank_plans('line',b))
            self.assertEqual(rank_plans('mac',b),(2,3,1,0))
            self.assertEqual(rank_plans('axes',b),(3,2,1,0))
        self.assertEqual(sizes(NATIVE,1),([980,1260,945],21245))
        with self.assertRaises(ValueError): rank_plans('unknown',1)

    def test_exact_linear_correspondence(self):
        net=load('modes','cpu').double()
        x=torch.randn(2,1,28,28,dtype=torch.float64)
        product=net.maps[0].weight
        for m in list(net.maps)[1:]:
            product=torch.kron(product,m.weight)
        expected=net.tail(x.flatten(1) @ product.T)
        for order in permutations(NATIVE):
            net.order=order
            torch.testing.assert_close(net(x),expected,rtol=1e-10,atol=1e-10)

    def test_gate(self):
        spec=dict(bits=32,m=2**32,v=2**32,tolerance=.01,b=1,q=31,family='two_route')
        self.assertFalse(arithmetic_gate(spec)['applicable'])
        spec['grid_proven']=True
        self.assertTrue(arithmetic_gate(spec)['excluded'])
        self.assertFalse(arithmetic_gate(dict(spec,q=7))['excluded'])

    def test_replay_safety(self):
        inputs=torch.arange(8.).reshape(4,2)
        cache=Runner(lambda x:x+1,1,device='cpu')
        y=cache(inputs)
        y.zero_()
        self.assertTrue(torch.equal(cache(inputs.clone()),inputs+1))
        cache(inputs+2)
        cache(inputs)
        self.assertEqual((cache.hits,cache.misses),(1,3))
        cache.clear()
        self.assertEqual((cache.hits,cache.misses,cache.payload),(0,0,0))
        shifted=inputs+4
        for fn in [HiddenCache(lambda x:2*x,lambda x:x+1,8,'cpu'),
                   HalfLogits(lambda x:2*x+1,8,'cpu')]:
            torch.testing.assert_close(fn(inputs),inputs*2+1)
            torch.testing.assert_close(fn(shifted),shifted*2+1)
            self.assertEqual((fn.hits,fn.misses),(1,3))

    def test_workloads(self):
        data=(torch.randn(1000,1,2,2),torch.arange(1000)%10)
        cases=streams(data,16,16,12)
        for k,trace in cases.items():
            self.assertEqual(digest(trace),digest(streams(data,16,16,12)[k]))
            count=len({x.numpy().tobytes() for x,y in trace})
            self.assertEqual(count,{'identical':1,'overlap':8}.get(k,16))
        self.assertTrue(all(torch.equal(y,torch.arange(16)%10) for x,y in cases['semantic']))

    def test_quality(self):
        r=torch.eye(3)
        labels=torch.arange(3)
        self.assertTrue(evaluate(r,r,labels)['passed'])
        self.assertFalse(evaluate(r.flip(1),r,labels)['passed'])
        with self.assertRaises(ValueError): evaluate(r*float('nan'),r,labels)

    def test_bootstrap_pairing(self):
        times={k:np.array([1.,8.,4.]) for k in ARMS}
        times['E']*=2
        contrasts=ratio_samples(times)
        (v,l,h),_=estimate(contrasts['E/D'],np.random.default_rng(2).integers(0,3,(500,3)))
        self.assertEqual((v,l,h),(2.,2.,2.))
        np.testing.assert_equal(midranks([1.,4.,4.,0.]),[2.,3.5,3.5,1.])

if __name__=='__main__':
    unittest.main(verbosity=2)
