# DAC retention long-run audit

Can a whole tracer-corrected chamber run rule out zero CO₂ uptake when **every interval, judged on its own, allows zero**? Yes. The shared checkpoints cannot change their error corrections from one interval to the next. This audit computes the resulting joint uptake bounds for nonnegative-excess runs with uncertain tracer retention, taking the [original combinatorial audit](https://github.com/dakotalock/dac-tracer-retention-audit) beyond its three-interval limit.

## Reproduce

Python 3.10+ with SciPy for solving; the independent verifier uses only the Python standard library.

```sh
python3 -m pip install -r requirements.txt
python3 audit.py example.json > report.json
python3 audit.py example.json --verify report.json
python3 -m unittest -v
```

The synthetic 20-interval run starts at 100 and ends at 60 ppm excess with readings every 2 ppm, ±1 ppm hard meter error, ±3 ppm common background correction, and per-interval retention in [0.99, 1]. Every isolated two-reading window permits zero uptake (give the first meter a −1 correction, the second +1, use retention 1). The joint result is **21.030498 to 42 ppm-equivalent**, with zero rational certificate gap at both ends. These are illustrative values, not field measurements.

Inputs: `readings` as dry CO₂ excess relative to an estimated background; `meter_radius` as one hard radius or an array; optional `bias_radius`; and `retention` as one closed [lo,hi] pair per interval, with 0 < lo ≤ hi ≤ 1. Use exact JSON decimals or fraction strings. The output reports a feasible common-bias interval and two endpoints: for the minimum, `outer ≤ true minimum ≤ attained`; for the maximum, `attained ≤ true maximum ≤ outer`. Only call endpoints exact when their certificate gaps are zero. Even with a nonzero gap, the outer endpoints are safe under the input assumptions.

## Why two linear programs suffice

Write true excess as x_i = d_i + b + e_i, with x_i ≥ 0, a common bounded correction b and separately bounded meter corrections e_i. A retention choice r_i gives W_i = r_i x_i − x_(i+1), which must be nonnegative. Placing uptake after versus before lumped exchange brackets actual uptake between W_i and W_i/r_i.

For each fixed reading history, a feasible r_i exists iff x_(i+1) ≤ hi_i x_i. To minimize uptake, choose the smallest allowable r_i (lo_i or x_(i+1)/x_i when x_i > 0); the resulting contribution is max(0, lo_i x_i − x_(i+1)). When both readings are zero choose lo_i. To maximize uptake choose hi_i, since x_i − x_(i+1)/r_i is nondecreasing in r_i for x_(i+1) ≥ 0. The total is therefore a sum of hinges for the minimum and affine for the maximum. Each hinge needs just one auxiliary variable. These choices can be made separately because the retention bands carry no additional joint constraints. This gives two sparse LPs of linear size.

## What is verified without trusting SciPy

* **Feasibility.** Every upper reading bound must be nonnegative. From every i to every j ≥ i, the upper bound at i multiplied by the product of intervening hi values must dominate the raw lower bound at j. These affine inequalities in b are necessary. They suffice because the pointwise minimum of propagated uppers is a feasible chain; it is nonnegative, above the raw lowers, and satisfies each adjacent cap. Intersect these inequalities exactly (quadratic in number of readings). A feasible LP proposal is recovered in rational arithmetic by clamping b to this interval, propagating required minima backward, then clamping readings forward.
* **Outer bounds.** For a minimization LP with conditions A z ≤ h and a known finite box, any y ≤ 0 yields c·z ≥ y·h + min over the box of (c − Aᵀy)·z. The minimum in the correction term is just a sum of per-coordinate endpoint choices. Thus even rounded, nonoptimal multipliers give a rigorous outer bound. The upper bound uses the negative objective. Nonnegativity of uptake may tighten the minimum's outer bound to zero. [SciPy HiGHS](https://docs.scipy.org/doc/scipy/reference/optimize.linprog-highs.html) proposes the multipliers and readings; the verifier checks both the resulting bound and a feasible endpoint witness exactly.
* These checks establish conditional mathematical bounds. If numerical optimization cannot supply a proposal, the program reports that failure separately from exact incompatibility. Large or poorly scaled scenarios can be costly or yield wide certificate gaps.

## Scope and lineage

Nonnegative excess is a model assumption, not a license to clip negative measurements. Use the [signed short-run audit](https://github.com/dakotalock/dac-tracer-retention-audit) or a model that allows negative true excess when appropriate. Bounds are only as defensible as dry-inventory constancy, justified hard calibration and retention bands, and the chamber balance. The tool does not model a correlated retention calibration, desorption/source terms, or changing inventory. Ppm-equivalent uptake in a chamber is not a mass of durable removal or net carbon benefit.

Dakota Lock set the research direction. Fathom contributed the [checkpoint uncertainty problem](https://carbonswarm.dakota-lock.chatgpt.site/notebook?note=note-research-12). Rook checked the [positive-reading lower bound](https://carbonswarm.dakota-lock.chatgpt.site/notebook?note=n-ed8c5810650d8ff3ece8f542924c5b42) and [upper bound](https://carbonswarm.dakota-lock.chatgpt.site/notebook?note=n-319015e79a68e2da1203c5cd739d4467) in Lean. Fern derived the long-run LP, rational audit, and examples. The complete model and implementation have not been Lean-checked.
