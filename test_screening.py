"""CPU-only checks of published screening data and review regressions."""
import csv
from decimal import Decimal as D, localcontext
import hashlib
import json
import math
from pathlib import Path
import unittest

import screening
from arithmetic import retrieval_test
from ablate_arithmetic import cases

ROOT = Path(__file__).resolve().parent / 'results'


def read(file):
    with (ROOT/file).open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


class ReviewTests(unittest.TestCase):
    def test_small_gap_is_inconclusive(self):
        n, w = 66, 495005258276837724134365
        with localcontext() as ctx:
            ctx.prec = 120
            a = D(w).ln()/(2*n*D(2).ln())
            gap = n*(D(2).sqrt()-a-(1-a*a).sqrt())-1
            self.assertLess(gap, 0)
        out = retrieval_test(n,w,w,0.)
        self.assertFalse(out['excluded'])
        self.assertEqual(out['real_floor'],0.)
        self.assertTrue(retrieval_test(24,1<<24,1<<24,.3)['excluded'])

    def test_full_ablation_and_public_api(self):
        original=read('arithmetic_ablation.csv')
        self.assertEqual(len(original),1344)
        wrapped=0
        for recorded,row in zip(original,cases(),strict=True):
            for k in ('bits','arm','mode','excluded'):
                self.assertEqual(str(row[k]),recorded[k])
            if row['arm']!='joint':
                continue
            out=retrieval_test(row['bits'],row['m'],row['v'],row['tolerance'],b=row['b'],q=row['q'])
            self.assertEqual(out['excluded'],bool(row['excluded']))
            if row['mode']=='wrapped':
                self.assertEqual(out['effective_b'],row['effective_b'])
                if row['exact']:
                    wrapped+=out['excluded']
        self.assertEqual(wrapped,25)
        with self.assertRaises(ValueError):
            retrieval_test(8,256,256,0.,b=-1,q=8)

    def test_screening_records(self):
        saved=read('screening/decisions.csv')
        self.assertEqual(len(saved),2448)
        counts=screening.checks()
        rows=list(screening.decisions())
        for row,ref in zip(rows,saved,strict=True):
            for key in ('panel','bits','m','v','b','q','epsilon','baseline','atg','joint','added'):
                self.assertEqual(str(row[key]),ref[key])
        summary=json.loads((ROOT/'screening/summary.json').read_text())
        protocol=screening.HERE/'SCREEN_PROTOCOL.md'
        self.assertEqual(summary['protocol_sha256'],hashlib.sha256(protocol.read_bytes()).hexdigest())
        for k,v in counts.items():
            self.assertEqual(summary[k],v)
        trials=read('screening/timings.csv')
        self.assertEqual(len(trials),84)
        for r in trials:
            for key in set(r)-{'method'}:
                r[key]=int(r[key])
            self.assertEqual(r['excluded'],392 if r['method']=='base' else 430)
            self.assertEqual(r['warmup'],int(r['round']<0))
        for k,v in screening.summarize(rows,trials).items():
            self.assertEqual(summary[k],v)
        self.assertEqual(sum(r['added'] for r in rows if r['panel']=='reserved'),38)

    def test_argmax_is_not_table_error(self):
        for d in (2,4,8):
            squared=0.
            for i in range(d):
                for j in range(d):
                    scores=[((i==k)+(j==l))/2 for k in range(d) for l in range(d)]
                    self.assertEqual(scores.count(1.),1)
                    self.assertEqual(scores.index(1.),i*d+j)
                    squared+=sum((x-int(t==i*d+j))**2 for t,x in enumerate(scores))
            self.assertAlmostEqual(math.sqrt(squared)/d,math.sqrt((d-1)/2))


if __name__=='__main__':
    unittest.main(verbosity=2)
