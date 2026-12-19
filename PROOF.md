# The balanced layer and central-density limit for the inertia–tide ratio

## Main result

For the layered-fluid planet of [issue 3468](https://github.com/OpenRSI-Foundation/physics-commons/issues/3468) the limit exists and satisfies
$$
 \boxed{\quad 0.0111444<
 \lim_{N\to\infty} N^4\bigl(C-G_N(N^{8/13})\bigr)<0.0112388 .\quad}
$$
The ratio of the endpoints is below $1.00848$. We characterize the limit as a universal exterior-shell term plus a single, $N$-independent infimum over finite inner planets. No existence of a minimizing density for that infimum is needed.

The logarithmic mass coordinates, the local fifth-power shell loss, graded mesh and nonlinear transport calculation are based on [Zhang and Cui, accompanying proof, §§3–14](https://github.com/DelicateNorman/planet-inertia-tides/blob/baaf51f567066a284a503e2e1043a5ed7bcd614e/proof.md). We give the arguments used here for clarity and to track the changed boundary conditions. The additional steps are a short correction shell for arbitrary near-optimal interiors, a corresponding modification of the exterior construction, a comparison function that depends on the density fraction and inertia as well as tidal deficit, and an explicit six-layer core. The two finite certificates are [barrier.py](barrier.py) and [scalar.py](scalar.py).

## 1. Coordinates and the core value

Use the problem's variables $x,f,z$ at a truncation radius $r$ and set
$$
 s=-\log(m(r)/M),\quad a=35/39,\quad f_*=7/9,\quad
 C=\tfrac{21}{16}a^{5/2},\quad G=\frac{3x^{5/2} z}{2(1-z)},\quad
 D=C-G,\quad D_c=C-1 .
$$
The variable $s$ increases inward from the surface at zero. The density average is $\bar\rho$ and the central density is $\rho_c$. Put
$$
 R=\rho_c/\bar\rho,\quad U=\log R+\tfrac32\log x,\qquad
 B(x)=\tfrac52(1/x-1),\quad H(x,f)=x+2x/(3f)-5/3.
$$
For either one-sided value at a jump, $0<f\le x\le1$. Indeed $x$ is the ratio between the density weighted by $5u^4/r^5$ on $[0,r]$ and that weighted by $3u^2/r^3$ there. The numerator is at least the local density, and no larger than the denominator by monotonicity. The tidal equation keeps $2/5\le z<1$ by its endpoint signs.

Using $d\log m/d\log r=3f$, direct differentiation within a constant-density shell gives
$$
 f'=f-1,\quad x'=H(x,f),\quad U'=-B(x),\quad D'=F(x,C-D),\qquad
 F(x,G)=\frac{18x^5+(125-111x)x^{3/2}G-32G^2}{30x^{5/2}}.
$$
Here primes refer to $s$. Inward jumps of $f$ are nonnegative while the other three variables are continuous. On the central ball $f=x=1$, $U=0$ and $D=D_c$. Write
$$
 D'=-W(x)+\lambda(x)D-b(x)D^2,\quad
 W(x)=-F(x,C),\quad \lambda(x)=-F_G(x,C),\quad b(x)=32/(30x^{5/2}).
$$
The numerator of $30u^5 W(u^2)$ divided by $(u-\sqrt a)^2$ is a polynomial with strictly positive Bernstein coefficients on $[0,1]$, checked in §5. Thus $W\ge0$ with only this double zero. Outward propagation of the linear term by an integrating factor with nonnegative source $W+bD^2$ gives $D>0$ at any finite radius. Substitution yields
$$
 H(a,f_*)=0,\quad
 \lambda_*=\lambda(a)=13/7,\quad B(a)=2/7,\quad q=\lambda_*/B(a)=13/2,
$$

$$
 \alpha=\tfrac12 W''(a)=35\sqrt{1365}/1664,\quad
 \kappa=H_f(a,f_*)(f_*-1)=20/91,\quad \beta=b(a)/\lambda_* .
$$

Call a finite inner planet **matched** if it satisfies the same positivity and ordering conditions as in the question, has arbitrary finite layer count and contrast, and at its outer boundary has
$$
 x=a,\qquad f_{\rm in}\ge f_*,\qquad 0<D<D_c .
$$
Here $f_{\rm in}$ is the trace from the planet's material before its surface drop to vacuum. Each such planet can be rescaled to any desired radius and mean density without changing $R,x,f,z$. Define
$$
 K_*=\inf_{\rm matched}\ R^q\,\frac{D}{1-\beta D},
 \qquad P_0=\frac{\alpha\kappa^2}{720}\left(\frac5{\lambda_*}\right)^5.
 \tag{1}
$$
The quantities $R,D$ in the infimum are at that outer boundary, $\beta D_c<1$, and §6 exhibits a matched planet. We will prove that the limit equals $P_0+K_*$.

## 2. The exterior loss and a good truncation

Take any sequence obeying the cap with $D(0)=O(N^{-4})$. For constants $c_1,c_2>0$ and all sufficiently small $D\ge0$,
$$
 D'\le c_1D-c_2(x-a)^2. \tag{2}
$$
This follows from the double zero and compactness away from $x=0$, with small $x$ covered by the strictly negative numerator of $F(x,C-D)$ there. A first-hit argument and integration with the factor $e^{-c_1s}$ imply, on every fixed $[0,S]$,
$$
 D(s)=O_S(N^{-4}),\qquad \int_0^S(x-a)^2\,ds=O_S(N^{-4}).
 \tag{3}
$$
Since $x'\ge-5/3$, a fixed upward excursion persists to the right and a downward one to the left. Thus $x\to a$ uniformly on compact subintervals of $(0,\infty)$, and $\limsup x(0)\le a$. On the same interior intervals $f\to f_*$ uniformly including both traces, since $f'\ge-1$ and jumps are upward inward. A positive deviation would persist on a right interval, forcing $x'$ negative and bounded away from zero there by monotonicity of $H$ in $f$. A negative deviation would persist on a left interval with the opposite effect. This contradicts uniform convergence of $x$.

For fixed $0<\delta<S$ put $\omega(s)=e^{-\lambda_*s}$. Inside a homogeneous piece in $[\delta,S]$ we have $x''=H_x H+H_f(f-1)=\kappa+o(1)$ uniformly. On a piece of length $\ell$ with rescaled coordinate $v\in[0,1]$, this gives $x-a=$ an affine function of $v$ plus $\ell^2(\kappa v^2/2+o(1))$. Projecting off the affine functions gives
$$
 \int_{\rm piece}(x-a)^2ds\ \ge\ (\kappa^2/720-o(1))\ell^5 ,
$$
since $v^2/2-v/2+1/12$ has squared integral $1/720$ and is orthogonal to $1,v$. The mesh tends to zero by (3), so Hölder's inequality on at most $N$ such pieces gives
$$
 \liminf N^4\int_\delta^S\omega(x-a)^2 ds
 \ \ge\ \frac{\kappa^2}{720}\left(\int_\delta^S\omega^{1/5}\,ds\right)^5 .
 \tag{4}
$$
Indeed $N^4\sum\ell_i^5\min_i\omega\ge(\sum\ell_i\min_i\omega^{1/5})^5$.

For passing the inner cost through this interval we need a truncation with quantitative control of **both** $x$ and $f$. Choose $s_N\in[S,S+1]$, away from jumps, such that
$$
 |x(s_N)-a|+|x(s_N-1/N)-a|\le c_S N^{-2}.
$$
Such a point exists by integrating the two squared errors and using (3) on the slightly larger interval. Then
$$
 f(s_N)\ge f_*-c'_S/N. \tag{5}
$$
To see this, on the preceding interval of length $1/N$ one has $f(s)\le f(s_N)+1/N$. If the right side is below $f_*$, then $H(a,f(s))\ge c(f_*-f(s_N)-1/N)$ for some $c>0$. The equation for $x-a$ is linear with this inhomogeneity and bounded coefficient $1+2/(3f)$ by compact-interval convergence of $f$. Integration between the two chosen values of $x$ proves (5).

## 3. One shell corrects the terminal state

Truncate the planet at $s_N$, ignoring its original exterior. At this new outer edge write the state as $x_i,f_i,D_i,R_i$. Add a single constant-density shell outward, of log-mass length $m/N$, starting with $f(0+)=f_*-d/N$. Here $m>0$ is a sufficiently large fixed constant depending on $S$, and $d$ is adjustable. In outward log-mass time $v$, $\dot f=1-f$, $\dot x=-H(x,f)$. Set $c=-H_f(a,f_*)>0$. For $d$ in a fixed bounded interval, Taylor expansion using $x_i-a=O_S(N^{-2})$ gives
$$
 x_{\rm out}-x_i=\frac c{N^2}\left[-dm+(1-f_*)m^2/2\right]+O_S(N^{-3}),\quad
 f_{\rm out}=f_*+\frac{(1-f_*)m-d}{N}+O_S(N^{-2}). \tag{6}
$$
Take $d$ between $(1-f_*)m/4$ and $3(1-f_*)m/4$. Choose $m$ large enough that the smaller $d$ exceeds $c'_S$ and $c(1-f_*)m^2/4$ exceeds the bound on $N^2|x_i-a|$ by one. Thus the jump is allowed by (5), the two endpoints bracket $x_{\rm out}=a$ for large $N$, and $f_{\rm out}>f_*$ throughout. By continuity an exact correction exists. The shell is physical because one can append a positive density equal to the specified initial fraction of the current mean and enlarge the radius until the mass grows by $e^{m/N}$.

On this shell $x-a=O_S(N^{-2})$, so $W=O_S(N^{-4})$. The deficit equation and (3) give $D_{\rm out}=D_i+O_S(N^{-5})$ and $R_{\rm out}/R_i=1+O_S(N^{-1})$. In particular this planet is matched, with no restriction on the extra layer used for the definition (1). Since $R_i\le\rho_c\le N^{8/13}$, its cost implies
$$
 R_i^q D_i\ge K_* - o(1). \tag{7}
$$
The cap and $U'=-B$ give
$$
 R_i^q\le N^4 \left(\frac{x(0)}{x_i}\right)^{3q/2}
                 \exp\!\left(-q\int_0^{s_N}B(x)\,ds\right).
$$
The prefactor in parentheses has limsup at most one. For the integral, Fatou on $[0,S]$ and uniform convergence on $[S,S+1]$ give $\int_0^{s_N}B\ge B(a)s_N-o(1)$. Combining with (7),
$$
 \liminf N^4 e^{-\lambda_*s_N} D(s_N)\ \ge K_* .
 \tag{8}
$$

Set $l=\lambda(x)-b(x)D$. Integrating the deficit equation gives
$$
 D(\delta)=e^{-\int_\delta^{s_N} l}D(s_N)+
            \int_\delta^{s_N}e^{-\int_\delta^s l} W(x(s))\,ds. \tag{9}
$$
Here $l\to\lambda_*$ uniformly on $[\delta,S+1]$. Use (8) for the first term, discard the nonnegative integral beyond $S$, and use (4) with $W=(\alpha+o(1))(x-a)^2$ for the rest. By (2), $D(0)\ge e^{-c_1\delta}D(\delta)$. Taking $\delta\downarrow0$ and then $S\to\infty$ yields
$$
 \liminf N^4D(0)\ge K_*+P_0.
$$
For the optimized values choose profiles within $o(N^{-4})$ of the supremum along a subsequence realizing its scaled liminf. If this liminf is finite (as §4 will ensure), they satisfy the hypothesis of §2.


## 4. Joining an arbitrary matched core to the exterior mesh

Fix one matched core with $m$ layers, final contrast $R$ and deficit $D_{\rm in}$. Allocate $n=N-m$ exterior shells to $[0,S_N]$ with
$$
 S_N=B(a)^{-1}\log(N^{8/13}/R)-N^{-1/4}/10 .
$$
Then $N^4 e^{-\lambda_*S_N}\to R^q$. Choose nodes $0=s_0<\cdots<s_n=S_N$ with $e^{-\lambda_*s_j/5}$ equally spaced. The lengths $h_j=s_j-s_{j-1}$ satisfy $\Delta=\max h_j=O(N^{-1/5})$, $h_{j+1}=h_j+O(h_j^2)$ by expanding the logarithm of consecutive grid values. Indeed the uniform grid step divided by the smallest grid value is $O(N^{-1}e^{\lambda_*S_N/5})$. Prescribe
$$
 x_j=a+\kappa h_{j+1}^2/12\quad (0\le j<n),\qquad x_n=a.
$$
The **exact last value** lets us attach the fixed core of (1). Its effect on just one shell must be checked.

In each shell of length $h$ start at its outer end with $x_o$ and $f=p$. At inward distance $v$, $f(v)=1-(1-p)e^v$. The smooth function $(x(h)-x_o)/h$ has limit $H(x_o,p)$ at $h=0$, with nonzero $p$ derivative near $(a,f_*)$. Thus the required difference quotient determines a unique nearby $p=f_*+O(h)$ by the implicit function theorem. Taylor expansion gives
$$
 \frac{x(h)-x_o}{h}=H_f(a,f_*)(p-f_*)+\kappa h/2+O(h^2).
$$
For $j<n$ the left side is $O(h^2)$, giving $p=f_*+(1-f_*)h/2+O(h^2)$ and $f(h)=f_*-(1-f_*)h/2+O(h^2)$. On the last shell the left side equals $-\kappa h/12$, giving instead
$$
 p=f_*+\tfrac7{12}(1-f_*)h+O(h^2),\qquad
 f(h)=f_*-\tfrac5{12}(1-f_*)h+O(h^2).
$$
Every inward jump is positive for large $N$, including the join to the fixed core by $f_{\rm in}\ge f_*$. The actual density for a shell is $p\bar\rho_o$, and its ratio of inner to outer radius is $(1-(1-e^{-h})/p)^{1/3}$, strictly between zero and one. Starting at surface radius and mean density one imposes the correct mass and density ratios. Rescale the fixed core at the inner join. The inertia equation integrated back outward then agrees with all prescribed $x$ by uniqueness.

On every shell $x-a=O(h^2)$ and on all except the last
$$
 x(s_{j-1}+hv)-a=\kappa h^2(1/12-v/2+v^2/2)+O(h^3),\qquad 0\le v\le1.
$$
Hence the log central density is
$$
 \log R+\int_0^{S_N} B(x)\,ds+\tfrac32\log(a/x_0)
 =\log R+B(a)S_N+O((1+S_N)\Delta^2).
$$
The error is $o(N^{-1/4})$, so the cap holds for all sufficiently large $N$. The linearly weighted loss satisfies
$$
 N^4\int_0^{S_N}e^{-\lambda_*s}W(x(s))\,ds\longrightarrow P_0 . \tag{10}
$$
Indeed each shell contributes before scaling $(\alpha\kappa^2/720+O(h))e^{-\lambda_*s_{j-1}}h^5$ except the last, bounded by a constant times the same exponential times $h^5$. Moreover $e^{-\lambda_*s_{j-1}/5}h=(1+O(h))n^{-1}\int_0^{S_N}e^{-\lambda_*s/5}ds$. Thus every scaled contribution is $O(1/N)$, making the last negligible. The tail beyond fixed $S$ has scaled loss $O(e^{-\lambda_*S/5}+1/N)$ by the grid rule.

To recover the nonlinear propagation, in outward distance $v=S_N-s$ the deficit $d(v)=D(S_N-v)$ obeys $\dot d=W-\lambda d+bd^2$. Since $W=O(\Delta^4)$, $\lambda\to\lambda_*$ and $b\to b(a)<2$ uniformly, the initial value $0<D_{\rm in}<D_c<0.1$ stays in $[0,0.1]$ by the endpoint signs for large $N$. Then $d(v)\le D_{\rm in}e^{-c v}+O(\Delta^4)$ for fixed $c>0$. On bounded $v$ intervals continuous dependence gives the limit
$$
 d_{\rm ref}(v)=\frac{D_{\rm in} e^{-\lambda_*v}}{1-\beta D_{\rm in}(1-e^{-\lambda_*v})}.
$$
Using $S_N\Delta^4\to0$ for the tail,
$$
 \int_0^{S_N} b(x)D\,ds\to -\log(1-\beta D_{\rm in}),\qquad
 \int_0^{S_N}|\lambda(x)-\lambda_*|\,ds=O(S_N\Delta^2)=o(1).
$$
In (9) over $[0,S_N]$, the weight divided by $e^{-\lambda_*s}$ is therefore uniformly bounded. It tends to one on every fixed $s$ interval and at $S_N$ tends to $1/(1-\beta D_{\rm in})$. The tail estimate for (10) leaves that limit of the integral unchanged. The full constructed coefficient is consequently
$$
 P_0+R^q D_{\rm in}/(1-\beta D_{\rm in}) .
$$
This holds for each fixed core as $N\to\infty$. Taking the infimum proves the limsup bound $P_0+K_*$ and completes convergence.

## 5. Lower certificate for the core cost

The variables for the comparison are
$$
 u=\sqrt x,\quad u_0=\sqrt a=\sqrt{1365}/39,\quad \epsilon=1-u_0,\quad
 y=\max\{-1/2,(u-u_0)/\epsilon\},\quad
 d=\min\{D/D_c,1\},\quad t=1-f .
$$
Use the following rational polynomial $P=10^{-7}\sum d^i y^j(A_{ij}+t B_{ij})$.

| $(i,j)$ | $A_{ij}$ | $B_{ij}$ |
|---|---:|---:|
| $(1,0)$ | $-832247$ | $0$ |
| $(0,2)$ | $-636385$ | $636385$ |
| $(0,3)$ | $-2627196$ | $312771$ |
| $(1,1)$ | $400607$ | $-548844$ |
| $(1,2)$ | $4721087$ | $3028004$ |
| $(2,0)$ | $27569$ | $153820$ |
| $(2,1)$ | $-716786$ | $-7775387$ |
| $(3,0)$ | $-987464$ | $4253250$ |

We claim that
$$
 \mathcal H=qU+\log(D_c d)+P(d,y,t) \tag{11}
$$
is nondecreasing **outward**. Across an outward density drop only $t$ jumps, upward, and $P_t\ge0$ by the sign certificate below. In outward log-mass time the derivatives are $\dot U=B(x)$, $\dot D=-F(x,C-D)$, $\dot x=5/3-x-2x/(3f)$, $\dot t=-t$. Set
$$
 N_F=\frac{18u^{10}+(125-111u^2)u^3(C-D_c d)-32(C-D_c d)^2}{30 D_c}.
$$
For the unclipped state, $u^5fd\,\dot{\mathcal H}$ equals
$$
 Q=f\left[\frac{65}{4}u^3(1-u^2)d
           -N_F(1+dP_d)-u^5 d t P_t\right]
   +\frac{u^4 d}{2\epsilon}
       \left[(5/3-u^2)f-2u^2/3\right]P_y . \tag{12}
$$
If $D\ge D_c$ drop the $N_F$ term and set $d=1$. If $y$ is clipped from below drop the last term and divide (12) by $f>0$. These prescriptions apply almost everywhere by the chain rule for absolutely continuous functions, also on sets of equality at a cut. The code checks all the resulting polynomials are nonnegative. Equation (11) is therefore monotone on each shell and across jumps, proving the claim.

At the center $P(1,1,0)=-0.0650815$. At a matched surface $y=0$ and
$$
 10^7 P(d,0,t)=-832247d+(27569+153820t)d^2+(-987464+4253250t)d^3.
$$
Since $0\le t\le2/9$ the last coefficient is negative and the whole expression is nonpositive for $0\le d\le1$. Thus (11) gives
$$
 R^q\frac D{1-\beta D}\ \ge\ R^q D\ \ge\
 D_c\,e^{-0.0650815} a^{-39/4}.
 \tag{13}
$$
This is a bound on all matched cores, including arbitrarily many layers.

### Reproducing the polynomial signs

[barrier.py](barrier.py) computes in $\mathbb Q(\sqrt{1365})$, substituting $f=u^2(1-T)$ with $T\in[0,1]$ to cover exactly $0\le f\le x$. Endpoint $f=0$ is used only for polynomial signs. Use $H,J,T$ as independent unit cube coordinates in this check. For unclipped variables use both maps $(y,d)=(sH,HJ),(sHJ,H)$ for each $s=1,-1/2$, with $u=u_0+\epsilon y$. They cover the two rectangles separated by $y=0$. Both (12) and $P_t$ are divisible by $H^2$ after substitution. Divide exactly and check the quotients. For $d$ alone clipped use $y=(3H-1)/2$, $d=1$. For $y$ clipped take $u=(u_0-\epsilon/2)H$, $y=-1/2$, $d=J$ or $1$ as applicable. The jump sign already covers these cases because $P_t$ is independent of $t$.

For any power coefficients $p_k$ in degree $n$, the Bernstein coefficients are $\sum_{k\le j}p_k\binom jk/\binom nk$, applied successively in each dimension. Multiplication by $n!$ clears the binomial denominators. The script takes exact integer lower bounds for $10^{22}$ times these coefficients using integer square roots on the quadratic field components. It subdivides cyclically by midpoint de Casteljau interpolation on axes of positive degree, using positive common rescaling by $2^n$ at each split. All interpolated coefficients are lower bounds up to a common positive factor. Only a nonnegative minimum passes, by the Bernstein partition of unity. For $W$ in §1, use the single-variable polynomial $-(18u^{10}+(125-111u^2)u^3 C-32C^2)/(u-u_0)^2$ on $[0,1]$ and require strict positivity of all coefficients.

The [log](barrier.log) reports leaf counts $12,178,1,33$ for the four unclipped derivative boxes, $1,3,1,1$ for the jump tests and $3,1,1$ for the clipped derivatives. The maximum bisection depth is 15. The rational coefficients were found by a sampled linear program. No floating-point search or assumption of a globally optimal polynomial enters this proof.

## 6. Explicit upper certificate

Start with a homogeneous ball $(x,z,f_{\rm prev},R)=(1,2/5,1,1)$. Append five mantles in outward order. In each row $y$ denotes the ratio of inner to outer radius, independent of the comparison coordinates above, and $f$ the mantle density divided by the **outer** mean density.

| mantle | $10^6 y$ | $10^6 f$ |
|---|---:|---:|
|1|688363|819889|
|2|874174|809582|
|3|887613|806488|
|4|898167|803894|
|5|944358|set from $x_{\rm new}=a$|

For the old state $x,z$, put
$$
 R_s=f+(1-f)y^{-3},\qquad x_{\rm new}=f(1-y^5)+R_s y^5 x .
$$
The mean density ratio across the shell is $R_s$, and the inertia formula follows by integrating its two moments. For row five solve the affine equation exactly,
$$
 f=\frac{a-y^2x}{1-y^5-y^2(1-y^3)x}.
$$
Within a constant-density shell $v=z+3f(r)/5$ obeys $dv/d\log r=5v(1-v)$ by substitution in the stated radial equation, giving
$$
 v_i=z+3f/(5R_s),\qquad z_{\rm new}=\frac1{1+(1/v_i-1)y^5}-3f/5 .
$$
Update $R\gets R R_s$, $f_{\rm prev}\gets f$. Each row satisfies $0<f<1$ and $f_{\rm prev}>f/R_s$ before the update. The final $f$ exceeds $7/9$, $R\approx1.8209525752$, $D\approx0.00007853548$ and $0<D<D_c$.

The independent [scalar.py](scalar.py) check uses 190-bit Arb balls, verifying the jumps, positivity, endpoint fraction and
$$
 0.0111444<P_0+D_c e^{-0.0650815}a^{-39/4}
 \le P_0+K_*\le P_0+\frac{R^q D}{1-\beta D}<0.0112388 .
$$
Run `python barrier.py` and `python scalar.py` with assertions enabled, using SymPy, NumPy and python-flint. The corresponding [scalar log](scalar.log) includes the computed endpoint ratio. The auxiliary searches in this directory are unnecessary for verification.

