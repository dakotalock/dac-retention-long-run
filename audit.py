"""Long-run hard-band DAC tracer uptake audit, with rational certificates."""
from fractions import Fraction as F
from dataclasses import dataclass
from decimal import Decimal
from math import isfinite
import argparse
import json

Z = F(0)

def rat(v):
    if isinstance(v, bool):
        raise ValueError("Expected a rational number, not a boolean")
    return F(str(v))

class Incompatible(ValueError):
    """The declared hard bands admit no physical reading history."""

@dataclass(frozen=True)
class Run:
    d: tuple
    e: tuple
    lo: tuple
    hi: tuple
    bias: F

    @classmethod
    def parse(cls, p):
        d = tuple(map(rat, p["readings"]))
        es = p["meter_radius"]
        e = tuple(map(rat, es)) if isinstance(es, list) else (rat(es),)*len(d)
        rr = [tuple(map(rat, pair)) for pair in p["retention"]]
        b = rat(p.get("bias_radius", 0))
        if len(d)<2 or len(e)!=len(d) or len(rr)!=len(d)-1:
            raise ValueError("Need n>=2 readings, n meter radii, and n-1 retention bands")
        if b<0 or any(v<0 for v in e) or any(not 0<l<=h<=1 for l,h in rr):
            raise ValueError("Radii must be nonnegative, retention bands in (0,1]")
        return cls(d,e,tuple(l for l,h in rr),tuple(h for l,h in rr),b)

    def bias_band(self):
        # Every propagated upper bound at j must dominate zero and the raw lower there.
        # Zero only needs checking for unpropagated uppers because all hi are positive.
        a = tuple(d-e for d,e in zip(self.d,self.e))
        u = tuple(d+e for d,e in zip(self.d,self.e))
        lower, upper = max(-self.bias, -min(u)), self.bias
        for i in range(len(a)):
            g = F(1)
            for j in range(i,len(a)):
                if j>i:
                    g *= self.hi[j-1]
                rhs = g*u[i]-a[j]
                if g<1:
                    upper = min(upper,rhs/(1-g))
                elif rhs<0:
                    raise Incompatible("A downstream lower reading exceeds a propagated upper")
        if lower>upper:
            raise Incompatible("No common bias gives a feasible nonnegative history")
        return lower,upper

    def witness(self, raw, bias_band):
        clamp = lambda x,l,h: max(l,min(x,h))
        b = clamp(raw[0], *bias_band)
        lows = [max(Z,d-e+b) for d,e in zip(self.d,self.e)]
        for i in reversed(range(len(self.hi))):
            lows[i] = max(lows[i], lows[i+1]/self.hi[i])
        x = []
        for i,(d,e) in enumerate(zip(self.d,self.e)):
            ceiling = min(d+e+b,self.hi[i-1]*x[-1]) if i else d+e+b
            if lows[i]>ceiling:
                raise ArithmeticError("Exact witness recovery failed")
            x.append(clamp(raw[1+i],lows[i],ceiling))
        return b,x

def lp(run, side):
    # Variables are b, x_0..x_n, then after-exchange uptake epigraphs when minimizing.
    n = len(run.d)
    box = [(-run.bias,run.bias)]
    box += [(Z,d+e+run.bias) for d,e in zip(run.d,run.e)]
    if side == "lower":
        box += [(Z,run.lo[i]*box[i+1][1]) for i in range(n-1)]
    elif side != "upper":
        raise ValueError("side must be lower or upper")
    rows, rhs = [], []
    def add(row, bound=Z):
        rows.append(row)
        rhs.append(bound)
    for i,(d,e) in enumerate(zip(run.d,run.e),1):
        add({0:F(-1),i:F(1)},d+e)
        add({0:F(1),i:F(-1)},-d+e)
    c = [Z]*len(box)
    for i in range(1,n):
        add({i:-run.hi[i-1],i+1:F(1)})
        if side == "lower":
            k = n+i
            add({i:run.lo[i-1],i+1:F(-1),k:F(-1)})
            c[k] = F(1)
        else:
            c[i] -= 1
            c[i+1] += 1/run.hi[i-1]
    return c, rows, rhs, box

def verify(run, side, bias, x, y):
    """Return (exterior bound, attainable total) using only rational arithmetic."""
    if len(x)!=len(run.d) or abs(bias)>run.bias or any(
        v<0 or abs(v-d-bias)>e for v,d,e in zip(x,run.d,run.e)
    ) or any(v>h*u for u,v,h in zip(x,x[1:],run.hi)):
        raise ValueError("Invalid reading witness")
    c,rows,rhs,box = lp(run,side)
    if len(y)!=len(rows) or any(v>0 for v in y):
        raise ValueError("Invalid inequality multipliers (must be nonpositive)")
    residual = c[:]
    for row,m in zip(rows,y):
        for k,a in row.items():
            residual[k] -= m*a
    bound = sum(m*b for m,b in zip(y,rhs)) + sum(
        v*(l if v>=0 else h) for v,(l,h) in zip(residual,box)
    )
    if side=="lower":
        exact = sum(max(Z,l*u-v) for l,u,v in zip(run.lo,x,x[1:]))
        return max(Z,bound),exact
    exact = sum(u-v/h for h,u,v in zip(run.hi,x,x[1:]))
    return -bound,exact

def solve(run):
    allowed = run.bias_band()  # Independent exact feasibility, not HiGHS status.
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    out = {"feasible_bias": list(map(str,allowed))}
    def recover(v):
        if not isfinite(v):
            raise ArithmeticError("Non-finite optimizer proposal")
        return rat(v).limit_denominator(10**9)

    for side in ("lower","upper"):
        c,rows,rhs,box = lp(run,side)
        rr,cc,vv = zip(*((i,k,float(a)) for i,r in enumerate(rows) for k,a in r.items()))
        matrix = coo_matrix((vv,(rr,cc)),shape=(len(rows),len(c))).tocsc()
        sol = linprog(list(map(float,c)),A_ub=matrix,b_ub=list(map(float,rhs)),
                      bounds=[(float(l),float(h)) for l,h in box], method="highs")
        if not sol.success:
            raise ArithmeticError("Exact feasibility holds but HiGHS did not produce a proposal: "
                                  +sol.message)
        b,x = run.witness([recover(v) for v in sol.x],allowed)
        y = [min(Z,recover(v)) for v in sol.ineqlin.marginals]
        bound,attained = verify(run,side,b,x,y)
        if side=="lower":
            r = [max(l,v/u) if u else l for l,u,v in zip(run.lo,x,x[1:])]
        else:
            r = list(run.hi)
        out[side] = {"outer":str(bound),"attained":str(attained),
                     "gap":str(abs(bound-attained)),"bias":str(b),"readings":list(map(str,x)),
                     "retention":list(map(str,r)),"multipliers":list(map(str,y))}
    return out

def verify_report(run, report):
    results = {}
    for side in ("lower","upper"):
        rec = report[side]
        b,x,y = rat(rec["bias"]),list(map(rat,rec["readings"])),list(map(rat,rec["multipliers"]))
        expected = ([max(l,v/u) if u else l for l,u,v in zip(run.lo,x,x[1:])]
                    if side=="lower" else list(run.hi))
        if list(map(rat,rec["retention"])) != expected:
            raise ValueError("Invalid retention witness")
        a,v = verify(run,side,b,x,y)
        if (rat(rec["outer"]),rat(rec["attained"]),rat(rec["gap"])) != (a,v,abs(a-v)):
            raise ValueError("Reported certificate values disagree")
        results[side] = [str(a),str(v)]
    if tuple(map(rat,report["feasible_bias"])) != run.bias_band():
        raise ValueError("Incorrect feasible bias interval")
    return results

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scenario")
    parser.add_argument("--verify",metavar="REPORT")
    args = parser.parse_args()
    try:
        with open(args.scenario) as f:
            run = Run.parse(json.load(f,parse_float=Decimal))
        if args.verify:
            with open(args.verify) as f:
                result = verify_report(run,json.load(f,parse_float=Decimal))
        else:
            result = solve(run)
    except (ValueError,ArithmeticError,KeyError,TypeError) as exc:
        parser.exit(2,f"{exc}\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
