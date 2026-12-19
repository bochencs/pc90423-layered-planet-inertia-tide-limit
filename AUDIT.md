# Independent checks of the balanced planet limit

The local review rederived the state equations directly from the radial model, checked the matching and limit arguments of [the manuscript](PROOF.md), and reran the integer Bernstein test and the scalar verifier with assertions enabled. The marching direction matters here. Inward jumps increase the local density fraction, whereas the clipping polynomial uses $t=1-f$ and outward motion.

## Matching and the two limits

For a central ball of finite radius the log-mass variable extends to infinity inside it. Bound (3) on any fixed interval therefore excludes a central ball cutting off that interval prematurely, by its fixed positive deficit. The two close samples selected in Section 2 need only a mean-square bound and the union bound. The backward difference in those samples is important because $f$ only has a one-sided modulus across jumps. The correction shell of length $m/N$ can lower the initial fraction by $d/N$ and regain the desired terminal fraction. Its additional cost before scaling is $O_S(N^{-5})$. It is used solely in the infimum over cores, which has no layer budget.

The limiting lower estimate fixes $S$ and the outer exclusion radius in log mass before taking $N$ to infinity. The factor $\exp(-\lambda_* s_N)$ in (8) absorbs the variable truncation within $[S,S+1]$. In the reverse direction the core is fixed before $N$ is sent to infinity, so no uniformity in the layer count of the core is required. The final exterior shell contributes only $O(1/N)$ after scaling. Convergence of the inner propagator follows by domination of its integrated tail by an exponential plus $O(S_N\Delta^4)$.

## Exact arithmetic cross-check

Run [audit_core.py](audit_core.py) with Python 3 and SymPy. It uses only SymPy and the standard library. It checks the radial equations, Riccati transform, double zero, propagation and projection coefficients. It reconstructs each of the five mantles in physical radii and densities and solves the final density by the undivided moment equation with fractions. In particular the inertia identity and all density inequalities hold as rational identities or strict rational comparisons. The final root and exponential bounds use integer square roots and an alternating Taylor bound. The [log](audit_core.log) gives the two certified endpoints rounded outward to multiples of $10^{-15}$.

The independent arithmetic checks the endpoint construction and coefficients. For the global barrier sign it relies on [barrier.py](barrier.py). I checked its coefficient ordering, the two clipping cases, the rectangle subdivision into triangles, the quadratic-field lower rounding (including the negative radical), and the positive common scaling of de Casteljau subdivision. No unresolved sign cell was returned. This is a local proof audit. The proposal is separate from any review or grading by Physics Commons.

