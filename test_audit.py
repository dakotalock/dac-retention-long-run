from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import json
import random
import unittest
from audit import Incompatible, Run, solve, verify, verify_report

def case(ds, e, rr, b=0):
    return Run.parse(dict(readings=ds,meter_radius=e,retention=rr,bias_radius=b))

class AuditTest(unittest.TestCase):
    def test_worked_example_and_window_reset(self):
        p = json.loads(Path(__file__).with_name("example.json").read_text())
        run = Run.parse(p)
        self.assertEqual(verify_report(run,solve(run)),
                         {"lower":["10515249/500000"]*2,"upper":["42"]*2})
        for i in range(len(run.lo)):
            one = case(run.d[i:i+2],1,[(run.lo[i],run.hi[i])],3)
            self.assertEqual(solve(one)["lower"]["outer"],"0")

    def test_prior_signed_solver_positive_cases(self):
        for r,want in [
            ([["1/2","1/2"]]*2,["1/2","5"]),
            ([["2/5","3/5"]]*2,["0","145/18"]),
            ([["1/2","1/2"],["2/5","3/5"]],["1/2","20/3"]),
            ([["2/5","3/5"],["1/2","1/2"]],["0","20/3"]),
        ]:
            run = case([14,5,"7/2"],1,r)
            a = solve(run)
            self.assertEqual([a["lower"]["outer"],a["upper"]["outer"]],want)
            self.assertEqual([a["lower"]["gap"],a["upper"]["gap"]],["0","0"])

    def test_interior_retention_and_zero(self):
        run = case([10,6,0,0],0,[["2/5","4/5"],["1/2",1],["1/2",1]])
        result = solve(run)
        self.assertEqual(result["lower"]["retention"],["3/5","1/2","1/2"])
        self.assertEqual(result["lower"]["attained"],"3")
        self.assertEqual(verify_report(run,result)["upper"],["17/2"]*2)

    def test_exact_incompatible_and_boundary(self):
        with self.assertRaises(Incompatible):
            solve(case([10,5,4],0,[["1/2","1/2"]]*2))
        # Each adjacent pair is possible alone; their shared middle is not.
        with self.assertRaises(Incompatible):
            solve(case([10,5,3], [0,1,0], [["1/2","1/2"]]*2))
        run = case([10,6],0,[["1/2","1/2"]],2)
        self.assertEqual(run.bias_band(),(F(-2),F(-2)))
        self.assertEqual(verify_report(run,solve(run))["lower"],["0","0"])

    def test_invalid_witnesses_and_loose_dual(self):
        run = case([14,5,"7/2"],1,[["2/5","3/5"]]*2)
        out = solve(run)
        damaged = deepcopy(out)
        damaged["upper"]["attained"] = "100"
        with self.assertRaises(ValueError):
            verify_report(run,damaged)
        b,x = F(out["upper"]["bias"]),list(map(F,out["upper"]["readings"]))
        m = len(out["upper"]["multipliers"])
        bound, attained = verify(run,"upper",b,x,[F(0)]*m)
        self.assertGreaterEqual(bound,attained)
        with self.assertRaises(ValueError):
            verify(run,"upper",b,x,[F(1)]*m)

    def test_fuzz_exact_feasibility_and_certificates(self):
        rng = random.Random(81)
        for _ in range(80):
            n=rng.randrange(2,12)
            hs = [F(rng.randrange(5,11),10) for _ in range(n-1)]
            ls = [h/2 for h in hs]
            path = [F(rng.randrange(1,100))]
            for h in hs:
                path.append(path[-1]*h*F(rng.randrange(4,11),10))
            e=[F(rng.randrange(0,10),9) for _ in path]
            b = F(rng.randrange(-12,13),6)
            ds = [x-b+v*F(rng.randrange(-3,4),3) for x,v in zip(path,e)]
            run = case(ds,list(e),list(zip(ls,hs)),2)
            a,z=run.bias_band()
            self.assertTrue(a<=b<=z)
            report=solve(run)
            results=verify_report(run,report)
            for side in results:
                self.assertLess(F(report[side]["gap"]),F(1,10**6))
            self.assertLessEqual(F(results["lower"][1]),F(results["upper"][1]))

    def test_120_intervals(self):
        q=120
        run = case(range(200,200-q-1,-1),1,[["999/1000",1]]*q,2)
        report=solve(run)
        self.assertEqual(verify_report(run,report)["upper"],["122"]*2)
        self.assertLess(F(report["lower"]["gap"]),F(1,10**6))
