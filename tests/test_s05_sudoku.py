"""S05 proposal, layer separation, geometry and reversal checks."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"experiments"))
from s05_sudoku import (agreement, project_sheet, reverse_depth, span_mask,
                        validate_selection, PRIOR_LAYERS, Strip, RAYS, LAYERS, STEPS)
from s05_views import Explorer, reversed_indices
from dfxmproj2layer.sudoku_expand import candidate_bank
from dfxmproj2layer.sudoku_orders import compatible, segments
from dfxmproj2layer.sudoku_lines import LineSudoku
from dfxmproj2layer.sudoku_steps import Policy
from dfxmproj2layer.sudoku_priors import layer_costs, solve_with_cost


class TestS05Sudoku(unittest.TestCase):
    def test_exact_reversal(self):
        bank = np.array([[0,2,1],[0,1,2],[1,2,0],[2,1,0]])
        np.testing.assert_array_equal(reversed_indices(bank),[2,3,0,1])
        with self.assertRaises(ValueError):
            reversed_indices(np.array([[1,0],[1,0]]))
        np.testing.assert_array_equal(reversed_indices(np.array([[0]])),[0])

    def test_proposals(self):
        for n in (7,9,11):
            args = np.ones(n),0.,[(np.array([0,1]),np.array([[1.,3.]]))],128
            bank,_ = candidate_bank(*args,np.random.default_rng(0))
            replay,_ = candidate_bank(*args,np.random.default_rng(0))
            np.testing.assert_array_equal(bank,replay)
            self.assertEqual(len(set(map(tuple,bank))),128)
            self.assertTrue((np.sort(bank,axis=1)==np.arange(n)).all())
            self.assertTrue(all(len(set(col))==n for col in bank.T))
            np.testing.assert_array_equal(bank[:64],bank[64:,::-1])
            pair = segments(np.ones(n),0.,bank)
            i,j = compatible(pair,pair,np.arange(n),np.arange(n),2)
            np.testing.assert_array_equal(i,j)
            self.assertEqual(len(i),128)

    def test_cropped_projection_and_reversal(self):
        info = dict(d=[0.],tf=dict(registered=[127.5,127.5,1.,1.,0.,0.,0.,0.]))
        # Translation places layer row 150 at TF57 row 100.
        info["tf"]["registered"][1] -= 50
        xy,r,d,ok = project_sheet(np.array([[125,150,0],[125,175,0],[254,150,0]]),info)
        np.testing.assert_array_equal(xy[0],[125,100])
        self.assertEqual((r[0],d[0]),(3147,26))
        np.testing.assert_array_equal(ok,[True,False,False])
        mask = span_mask(np.array([[False,True,False,True,False]]))
        np.testing.assert_array_equal(mask,[[False,True,True,True,False]])
        np.testing.assert_array_equal(reverse_depth(mask,np.zeros(3,int)+[1,2,3],np.zeros(3,int)),[3,2,1])

    def test_angular_prior(self):
        mask = np.ones((1,12),bool)
        s = LineSudoku((1,1),mask,mask,1.,np.array([0,0]),np.array([[0.,0.],[.5,.5]]),
                       np.ones(2),(np.array([],int),np.array([],int)),Policy())
        s.seek(14)
        def cost(x):
            return layer_costs(s,np.zeros(len(x),int),np.ones(len(x),int),np.array(x))
        one = cost([[0.,0.]])
        np.testing.assert_allclose(one,cost([[0.,0.],[0.,0.]]))
        np.testing.assert_allclose(cost([[1.,1.]]),0.)
        np.testing.assert_allclose(cost([[0.,0.],[.5,.5]]),0.)
        self.assertEqual(solve_with_cost(s,8*one).argmin(),0)
        self.assertEqual(solve_with_cost(s,8*one[::-1]).argmin(),1)
        np.testing.assert_allclose(solve_with_cost(s,one*0),s.cost)

    def test_selection_and_denominators(self):
        for ids in [[24],[27,27],[41],[True],[23.]]:
            with self.assertRaises(ValueError):
                validate_selection(ids,8)
        self.assertEqual(validate_selection([31,23],8),(23,31))
        x = agreement(np.array([.10,.11,np.inf]),np.ones(3,bool))
        self.assertEqual((x["agree"],x["recovery"],x["coverage"]),(.5,1/3,2/3))
        self.assertIsNone(agreement(np.array([np.inf]),np.array([True]))["agree"])

    @unittest.skipUnless(all(p.exists() for p in (RAYS,LAYERS,STEPS)),"Local S05 archive required")
    def test_archive_and_evaluation_isolation(self):
        t = Strip()
        self.assertEqual((t.small>=0).sum(),44648)
        self.assertEqual(len(t.s.proposals),204)
        self.assertEqual((t.baseline>=0).sum(),52216)
        self.assertEqual(t.s.count[3147],9)
        t.load_reference()
        t.prepare()
        report,owner,cost = t.comparison(PRIOR_LAYERS,8)
        self.assertEqual((report["held"]["total"],report["held"]["hits"]),(7509,1299))
        self.assertEqual(t.p05(owner,cost)["filled"],46)
        self.assertEqual(t.eval.sum(),7509)
        keys = t.r*101+t.d
        self.assertFalse(np.intersect1d(keys[t.eval],keys[t.inside & ~t.eval]).size)
        view = Explorer(t)
        data = dict(layers=[],strength=8,step=12,ray=3147,sheet=30,scan=True,frame=True)
        base = view.view(data)
        self.assertEqual([item["paired"] for item in base["log"][::4]],[1983,703,579,529])
        self.assertEqual(base["log"][-1]["pairs"],1081)
        self.assertEqual(len(np.unique(t.s.owner[view.supported])),51)
        self.assertEqual(len(base["detail"]["observations"]),10)
        self.assertTrue(any(int(row[5])==3147 for row in base["sheet"]))
        for r in (3147,3161,0):
            detail = view.inspect(r)
            for i in detail["retained"]:
                j = detail["reverse"][i]
                self.assertEqual(detail["orders"][i],detail["orders"][j][::-1])
                self.assertAlmostEqual(detail["costs"][j]-detail["costs"][i],
                                       sum(detail["terms"][j])-sum(detail["terms"][i]))
                faces = [n["compatible"] for n in detail["neighbors"] if n["compatible"] is not None]
                self.assertEqual(detail["supported"][i],bool(faces and i!=j and j in detail["retained"]
                                                            and all(x[i] and x[j] for x in faces)))
        self.assertEqual(view.view(dict(data,step=0))["detail"]["trace"][0],128)
        self.assertEqual(view.view(data)["detail"]["retained"],base["detail"]["retained"])
        full = view.view(dict(data,layers=PRIOR_LAYERS))
        self.assertEqual(full["log"][-1]["paired"],69)
        self.assertEqual(len(np.unique(t.s.owner[view.supported])),5)
        np.testing.assert_array_equal(view.owner,owner)
        np.testing.assert_allclose(view.costs[-1],cost,atol=1e-9,rtol=0)
        self.assertEqual(full["frame"]["held"],report["held"])
        with self.assertRaises(ValueError):
            view.view(dict(data,layers=[28]))
        priors = t.priors
        t.ref["angle"][t.eval] += 100.
        t.prepare()
        for j in PRIOR_LAYERS:
            np.testing.assert_array_equal(priors[j],t.priors[j])
        np.testing.assert_array_equal(t.solve([],8)[0],t.baseline)
        np.testing.assert_array_equal(t.solve(PRIOR_LAYERS,0)[0],t.baseline)
