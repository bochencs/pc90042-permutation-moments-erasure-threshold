# A finite spectral law for the permutation-moment gap

The threshold is given by a finite algebraic rule using integer compositions, determinants, ordered real roots of univariate polynomials and sign tests. Section 6 gives a closed terminal interval in every rank. Section 7 computes its exact onset in rank three.

## 1. Convention and the formula

Write $g=\gamma$, $h=1/2-g$. Use four rows in this order:

$$ (X,Y,U,V)=(a,a',b',b),\qquad (|X|,|Y|,|U|,|V|)=(s,t,1-t,1-s), $$

where bars on rows mean sum. Thus $0\le s\le1/2$, $1/2+g\le t\le1$. Put

$$ R_{Ar}=p_r(Y)-p_r(X),\qquad R_{Br}=p_r(V)-p_r(U),\qquad 2\le r\le D+1. $$

Here is a root formula. The finite list $\mathcal T_D(g)$ in it is specified by Sections 2–3. Entries are a number $f$, four explicit rows, and a discrete label $L$.

$$\boxed{\displaystyle 2\varepsilon_{\rm crit}(D,g)=\min_{e\in\mathcal T_D(g)} f_e.} \tag{1}$$

Return the rows of the first least entry (any fixed ordering of labels, matrices and increasing roots suffices). **All** optimal multiplicity and signed active-moment patterns, including simultaneous ties and patterns unique to transition points, are exactly

$$ \{L_e:e\in\mathcal T_D(g),\ f_e=\min_{j\in\mathcal T_D(g)}f_j\}. \tag{2} $$

This specifies patterns even on a slack branch; one need not regard arbitrary slack spectra as unique. For $d_D(s,t)$ use only $X,Y$, fixed masses, and the $A$ residuals throughout. The same minimum, without division by two, gives $d_D$. Section 4 specifies the transition numbers as filtered univariate roots, so (1) need not be recomputed at a continuum of gaps. Section 5 gives moment-specific reductions for generating the table.

The distances are positive. In fact, if moments 2 through $D+1$ agree on rows of sums $s<t$, the formal identity

$$ \prod_i(1+Y_i z)= e^{(t-s)z}\prod_i(1+X_i z)\pmod {z^{D+2}} $$

follows by taking logs. The coefficient of $z^{D+1}$ is zero on the left and strictly positive on the right. Compactness now suffices. This also justifies using nonempty active sets and a strict sign for the distance.

## 2. The integer labels and their polynomials

1. For each row choose a zero count $m_0\in[0,D]$ and an ordered composition $(m_1,\ldots,m_l)$ of $D-m_0$ into positive integers (empty for zero). Introduce $l$ distinct levels $0<x_1<\cdots<x_l\le1$. The row is $0^{[m_0]},x_1^{[m_1]},\ldots,x_l^{[m_l]}$, with brackets denoting repetition. In every polynomial use $p_r=\sum_j m_j x_j^r$. Impose the row sums above; for a nonempty row eliminate its last level by its sum. For an empty row set its mass to zero. Include the indicated mass bounds. Optionally label each mass endpoint as attained or strict, to track those transitions too.
2. At every residual choose a trit $\sigma\in\{-1,0,1\}$, not all zero. For the first nonzero trit set $f=\sigma R$. Impose $f>0$, $\sigma R=f$ for every nonzero trit and $-f<R<f$ for every zero trit. Thus nonzero trits are **exactly** the signed active moments, not just moments with positive multipliers.
3. Introduce one margin $w\in[0,1]$. Replace each strict test $B>0$ by $B-w\ge0$. Write the resulting equalities as $E_i=0$ and weak inequalities as $B_j\ge0$. Include the box $0\le x_i\le1$ for every remaining variable (including masses and margin). Hereafter $x$ denotes the vector of all remaining variables, of length $n\le4D+3$. Retain all box tests, even when redundant. Duplicate tests may be deleted. In particular all polynomial degrees in $x$ are at most $D+1$.

The following instructions consist solely of finite algebraic operations. Two indeterminates $\tau,\rho$ are used for coefficient extraction, **not** numerical tolerances. For each subset $J$ of the weak tests put

$$ G_J=\sum_i E_i^2+\sum_{j\in J}B_j^2+\tau(f-\rho w)+\tau^2\left(\sum_{i=1}^n x_i^{2D+4}\right). \tag{3} $$

Use $m=2D+3$, $N=m^n$. Form $n$ matrices $T_i$ of order $N$ as follows. Columns are indexed by monomials with all exponents $<m$. Multiply a column monomial by $x_i$ and reduce using

$$ x_j^m\longmapsto -\frac{\partial_j(G_J-\tau^2\sum_i x_i^{m+1})}{(m+1)\tau^2}. \tag{4} $$

Always take the first eligible $j$. Each replacement lowers total degree, so the resulting coefficients give a finite column. No quotient-ring assumptions are needed.

For a Laurent polynomial let $[a]_{\rm low}$ mean the coefficient of its **lowest nonzero** power of $a$, testing coefficients as whole polynomials in the other letters. Use formal $Z$ and $v=(v_1,\ldots,v_n)$. Compute

$$ H(Z,v)=[\rho]_{\rm low}[\tau]_{\rm low}\det\left(Z I_N-\sum_i v_iT_i\right). \tag{5} $$

Specialize the physical input before taking low coefficients, unless using the interval recipe below. Either of these equivalent reading rules suffices for (1)–(2):

* **Simple rule.** One may instead specialize $v$ to each unit vector **before both low operations**, take the real roots in $Z$ of the resulting $n$ nonzero polynomials, and use their Cartesian product for candidate $x$. A nonzero constant has no roots.
* **Correlated rule.** Take the square-free part $S$ of $H$ in all its letters, removing factors independent of $Z$. If constant, skip. Choose the first $v\in\{0,\ldots,2N^2+2N\}^n$ where the leading coefficient in $Z$ and the discriminant in $Z$ of $S$ do not vanish. For each real root $z$ of $S(Z,v)$ use the single tuple

$$ x_i=-S_{v_i}(z,v)/S_Z(z,v). \tag{6} $$

Differentiate before specializing $v$. The grid works since the product tested is a nonzero polynomial of degree at most $2N^2+2N$ (use the Sylvester determinant); a nonzero polynomial cannot vanish on a product grid larger than its individual degrees, by univariate interpolation. The total degree of $H$ in $Z,v$ is $N$.

**Filter:** retain only tuples satisfying every original test of this label and $w>0$, using exact signs. Restore eliminated levels and expand the compositions. Append $(f,\text{rows},L)$ to the table. No requirement on the signs indexed by $J$ is needed in this filter. Extraneous roots that pass it are actual admissible witnesses.

There are $2^{O(D)}$ labels and subsets per label combined: each row has $2^D$ choices and only $O(D)$ tests are needed. The correlated rule produces at most $(2D+3)^{4D+3}$ tuples per subset, before filtering. These bounds count candidate tuples rather than arithmetic operations or bit complexity.

## 3. Proof of both bounds

Every surviving entry has precisely the two normalized pairs and the signed errors prescribed by its label. Its distance is $f$. This is the constructive upper bound in (1).

For the reverse bound, take **any** globally optimal label, and one realizing point with margin $w_0>0$. Write $c$ for the true minimum. Allowing $w=0$ in this label gives a compact set $K$ on which $f\ge c$: levels may coalesce and extra moments may tie, but the rows stay admissible and the maximum is still $f$. For $0<\rho<1$ let $x_\rho$ minimize $f-\rho w$ on $K$. Every such minimizer satisfies

$$ w(x_\rho)\ge w_0,\qquad c\le f(x_\rho)\le c+\rho. \tag{7} $$

We show the determinant finds at least one such limiting witness. Consider on all of $\mathbb R^n$ the continuously differentiable function obtained from (3) by using $\sum_j\min(B_j,0)^2$ for the inequality sum. For fixed $\rho$ and $\tau>0$ it attains a minimum. Its minimizers stay bounded as $\tau\downarrow0$: the box penalties dominate the squared distance to the box, and the negative part contributed by $\tau(f-\rho w)$ is absorbed up to a bounded constant by $\tau^2\sum x_i^{2D+4}$. Indeed $|f-\rho w|\le C(1+\|x\|^{D+1})$ and completing a square leaves a positive multiple of $\tau^2\|x\|^{2D+4}$ outside a fixed ball. Comparison with any point of $K$ now shows the penalties tend to zero. Dropping the nonnegative penalties and dividing by $\tau$ in that comparison shows every cluster point minimizes $f-\rho w$ on $K$.

At each unconstrained minimum choose $J$ to be the violated tests. Then $\nabla G_J=0$, including when tests vanish, since the squared hinge has derivative zero there. The row of evaluations of the column monomials is nonzero (it contains 1), and by (4) is a common left eigenvector of the $T_i$ with eigenvalues $x_i$. Thus the determinant vanishes identically in $v$ upon setting $Z=v\cdot x$.

Take $\tau\downarrow0$ along a converging subsequence with constant $J$. Divide by the lowest power of $\tau$ and pass to the limit. For fixed $\rho$ outside finitely many exceptional values the lowest coefficient used formally stays nonzero after specialization (there are finitely many $J$ and coefficients). Now take such $\rho\downarrow0$, again with constant $J$ along a subsequence and a convergent tuple. Dividing by the lowest power of $\rho$ gives

$$ H(v\cdot x_*,v)\equiv0,\qquad x_*\in K,\quad f(x_*)=c,\quad w(x_*)\ge w_0. $$

For the simple rule apply the very same subsequences to the finitely many specialized determinants, excluding their finite exceptional sets too. For the correlated rule $Z-v\cdot x_*$ divides $H$ by monic division, hence occurs in $S$ over the reals. Its simple root at the chosen direction gives exactly (6) by differentiation. Thus either reading recovers a point of the original strict label with cost $c$. This argument works for **each** optimal label. In particular if any admissible pair had distance strictly below (1), a compact global minimizer would give a smaller table entry, a contradiction. No regularity of the parameter, minimizer, or active constraints was assumed.

## 4. All regime transitions as filtered roots

Here are explicit univariate instructions for generating the entire phase diagram at rank $D$. Use the simple rule for convenience. The following products can be built without naming algebraic functions. Work over $\mathbb Q(g)$ and initialize a cut list with 0 and $1/2$. Whenever a nonzero rational function is recorded, add real roots of its numerator and denominator in this interval. Ignore identically zero expressions.

1. Record all nonzero coefficients of the specialized determinants (in $\tau,\rho,Z$) before taking low terms. For every resulting nonconstant coordinate polynomial take its monic square-free part in $Z$, recording leading coefficients, denominators of the monic irreducible factors and their discriminants and pairwise resultants within the polynomial. Record constant polynomials too. Thus outside the cuts the real roots of each coordinate list are simple after removing permanent repetitions, and ordered roots vary analytically. This follows locally from the implicit function theorem; no roots escape through infinity away from the cuts.
2. For each tuple list and each filter test polynomial $B$ (including $w$), form

$$ W_B(T)=\prod_{z_1,\ldots,z_n}(T-B(z_1,\ldots,z_n)), $$

   using **all complex** coordinate roots of the square-free polynomials. These are successive ordinary resultants with monic polynomials, one coordinate at a time. For comparisons use the same construction with two independent lists and $B=f_i-f_j$, including two copies of the same list. Record the lowest nonzero coefficient in $T$ of each $W_B$ and all coefficient denominators. Skip empty lists. This handles persistent equalities, for which a plain constant-term resultant would vanish identically.
3. Sort the cuts. On each open interval evaluate (1)–(2) at one rational sample; keep the winning root indices to give the formula on that whole interval. At every cut in the open physical range run Sections 2–3 **afresh at the cut**. For the exact transitions of multiplicities and signed active sets keep precisely cuts where the left, point and right sets (2) are not all equal. The unpruned list with root indices also gives a valid piecewise algebraic law, including any changes of winning root with unchanged physical label.

To see sufficiency, on an uncut interval the number of zero factors in each product is constant, being the order at $T=0$. Locally every nonzero factor stays nonzero by continuity, so each zero factor must remain zero. Real signs and all winner comparisons are therefore fixed. This proves the transition test in both directions, including isolated labels. For arbitrary real inputs the formulas use ordered real arithmetic at the input, or equivalently comparison with the algebraic cuts.

## 5. Branch structure and reductions

At any fixed-mass branch optimum with both masses positive let $l_X,l_Y$ count distinct positive levels. There is a subset of $k$ signed active moments with

$$ k+1\le l_X+l_Y\le 2k,\qquad \max(l_X,l_Y)\le 1+\operatorname{var}(\sigma_{r_1},\ldots,\sigma_{r_k})\le k. \tag{8} $$

Here variation counts sign changes in increasing degree. To prove it, vary the distinct levels on their open ordered face, eliminating the two mass equations. The convex hull of the signed active gradients contains zero: otherwise projection of zero onto that hull gives, upon negation, a strict descent direction for every active function. A minimal convex representation of zero uses $k$ affinely independent gradients (an affine dependence would allow removal of a coefficient). Thus $k\le l_X+l_Y-1$. With positive weights $\lambda_j$ summing to one define

$$ H_1(u)=\sum_j\lambda_j\sigma_{r_j}r_j u^{r_j-1}. $$

The mass equations and cancellation of multiplicities give $H_1(X_i)=A$, $H_1(Y_i)=B$ on the positive levels. Each horizontal line meets this polynomial on the positive axis at most $1+\operatorname{var}(\sigma)$ times by Descartes' rule, proving (8). Also $tB-sA=f\sum_j r_j\lambda_j>0$. For zero smaller mass the answer is $t^2/D$ by the uniform larger row.

For (1) alone one can require both branches to be fixed-mass optimal, by replacing each independently. For (2) apply (8) to a branch that must minimize at fixed masses, **not** to arbitrary slack witnesses. In particular a branch strictly dominating the other must minimize at fixed masses, since otherwise replacing it lowers the maximum. If both tie and both can be improved, replacing both contradicts optimality, so at least one obeys (8). These give safe composition and trit pruning tests. A branch with just one strictly dominant moment at a branch minimum must have smaller row concentrated and larger row uniform: strict convexity of a single power forces a local maximum on one simplex and minimum on the other; the reversed choice contradicts the sign. The dominant degree must then be 2: writing $a=t/D$, if $s\ge a$ then $Da^r-s^r\le a^{r-2}(Da^2-s^2)$, and if $s<a$ then $Da^r<Da^2-s^2$ for $r>2$, $D\ge3$.

The common-polynomial relaxation with free atom weights is not exact in general. For instance take $D=3$, $t=1/2$, $s=1/10$. The true branch distance is $1/12-1/100$ by the square bound and the concentrated/uniform witness. Even restricting the relaxed smaller support to $[0,s]$ would change the relaxation compared with $[0,1]$: on $[0,1]$ put mass $1/2$ at $1/5$ and the rest at zero, keeping the larger row uniform. This relaxed pair has distance $1/12-1/50$, so the relaxed optimum is strictly smaller than the integer-multiplicity optimum. Counting support points does not enforce integer weights.

## 6. A closed terminal law in every rank

Put $L=1/(4D)-h^2$. Universally $R_{B2}\ge (1-s)^2/D-(1-t)^2\ge L$. Equality forces the endpoint masses and $U=(h,0,\ldots)$, $V=(1/(2D))^{[D]}$. Consequently the **exact set** on which the answer in (1) equals $L$ is specified also by the smaller test

$$ L>0,\quad |D(2D)^{-r}-h^r|\le L\ (3\le r\le D+1),\quad d_D(1/2,1-h)\le L. \tag{9} $$

Use the two-row table for the last test. Necessity follows from equality, sufficiency by concatenation. In particular **$0<h\le1/(10D)$ always lies in this phase**. Here is an explicit witness. Take the forced $U,V$, $Y=((1-h)/D)^{[D]}$, and, padding by zeros, take

$$ X=\begin{cases}(9/20,1/20)&D=4,\\(2/5,1/10)&D=5,\\(1/(2m))^{[m]},\quad m=\lceil D/4\rceil&\text{otherwise}.\end{cases} $$

Indeed $3/(4D)\le p_2(X)\le1/D$ (in the ordinary case $D/4\le m\le D/3$). Hence $-2h/D\le R_{A2}\le1/(4D)-(2h-h^2)/D\le L$. The higher $B$ powers separately lie below $L$. For $D\ge6$, $p_3(X)=1/(8m^2)\le1/(4D)$ since $2m^2\ge D$, and $h^2\le p_3(Y)\le1/D^2<L$. Fourth and higher powers of $X$ are bounded by $p_3(X)/2<L$. For $D=3,4,5$ the cubic differences are strictly within $L$ by substituting $ (1-1/(10D))^3/D^2\le p_3(Y)\le 1/D^2$ and the displayed rows; both fourth powers separately are below $L$. Higher powers only decrease. This proves the stated interval without determinant evaluation.

### Exact onset in all ranks $D\ge100$

Let $h_D$ be the unique positive root

$$ h_D^2+h_D^3=\frac1{4D}+\frac1{8D^2}. $$

For **every $D\ge100$**, (1) equals $L$ if and only if $g\ge1/2-h_D$. At onset the forced branch ties $+2,-3$ (sign followed by degree); immediately inside it only $+2$ is active for the following witness. Necessity is the negative cubic test in (9). For sufficiency let $0<h\le h_D<1/(2\sqrt D)$, $T=1-h$, $Q=T^2/D$, $m=\lfloor1/(4Q)\rfloor$. Use uniform $Y$ of sum $T$. Take $m$ copies of $c=(1/2-b)/m$ and one copy of $b$ in $X$, padding by zeros, where

$$ b=\frac{1/2-\sqrt{m((m+1)Q-1/4)}}{m+1}. $$

Indeed $1/(4(m+1))<Q\le1/(4m)$, so $0\le b\le c$, $p_2(X)=Q$ and $m+1\le D$ since $T\ge0.95$. By Cauchy and the maximum entry bound,

$$ 2Q^2\le p_3(X)\le Q/(2m)\le 2T^4/(D^2(1-4/D)). $$

Thus $0\le D^2(p_3(X)-p_3(Y))\le T^3(2T/(1-4/D)-1)$. If $h\le0.488/\sqrt D$, this is at most $2/0.96-1<1.18$, whereas $D^2 L\ge(1/4-0.488^2)D\ge1.1856$. Otherwise $T<1-4/D$ so the cubic bound is below 1, whereas $D^2 L\ge D^2h^3-1/8>0.488^3\sqrt D-1/8>1$. Fourth and higher $A$ powers are individually below $1/D^2$ since $c\le2/(D-4)$ and $p_3(X)\le 2/(0.96D^2)$. On $B$, the positive cubic is bounded by $1/(8D^2)$, the negative cubic by the defining condition, and fourth and higher powers individually by $1/(16D^2)$. This proves sufficiency, strictly away from the stated ties.

## 7. Worked transition: exact onset of (9) for D = 3

Let $u_*$ be the unique positive root of

$$ -160u^6-36u^4+16u^3+54u^2+5=0. $$

Then (1) equals $1/12-h^2$ **if and only if**

$$ g\ge 1/2-u_*^2/(1+2u_*^2)=0.2313848654\ldots. $$

Write $u=\sqrt{h/(1-2h)}$, $T=1-h$, $W=u/(1+2u^2)$. Use the forced $U,V$, $X=(1/2,0,0)$ and $Y=((T+2W)/3,(T-W)/3,(T-W)/3)$. These give $R_{A2}=L$. At the transition $R_{A3}=-L$ as well. To check sufficiency the following table gives numerators up to positive constants after clearing positive denominators, in ascending powers of $u$. The last column counts distinct zeros on $[0,763/1000]$.

|test|coefficients|zeros|
|---|---|---|
|$L-R_{A3}$|7,0,18,-16,36,0,-32|0|
|$L+R_{A3}$|5,0,54,16,-36,0,-160|1|
|$L-R_{B3}$|5,0,30,0,-12,0,-32|0|
|$L+R_{B3}$|7,0,42,0,12,0,-160|0|
|$L-R_{A4}$|47,0,248,-128,504,-128,32,0,-736|0|
|$L+R_{A4}$|25,0,328,128,360,128,-1184,0,-1568|0|
|$L-R_{B4}$|35,0,280,0,408,0,-608,0,-736|0|
|$L+R_{B4}$|37,0,296,0,456,0,-544,0,-1568|0|

For reproducibility, the zero counts follow by forming $(1+z)^d P(763z/(1000(1+z)))$ and counting coefficient sign changes (zero except one in the second row, whose endpoint signs differ), or by the accompanying rational checks. The second row changes sign between $761/1000$ and $763/1000$ and has one positive root by Descartes. All rows are positive at zero.

For necessity suppose $u>u_*$ and $L>0$. If equality were possible, the sums would be $1/2,T$. Set $v=p_2(X)$. Then $T^2/3-L\le v\le1/4$ and Newton's identity gives $p_3(X)\ge3v/4-1/16$ (the omitted term is $3X_1X_2X_3$). For a triple of sum $T$ and square sum $q$ the cubic is at most

$$ F(q)=(T^3+6T b^2+2b^3)/9,\qquad b=\sqrt{(3q-T^2)/2}. $$

Indeed after centering, the cubic on the fixed-radius circle is maximized with two equal smaller entries: the multiplier equation is quadratic, and comparing the two signs gives this expression; radius zero is immediate. Allowing negative entries only enlarges the circle. This $F$ is increasing and convex, so $F(v+L)-3v/4+1/16+L$ is maximized at an endpoint. At $v=1/4$ it is negative by the second table row ($b=W$). At the other endpoint its negative has numerator $160u^6+12u^4-42u^2-5$, positive at $761/1000$ and thereafter by Descartes. Thus $p_3(Y)-p_3(X)<-L$, impossible. If $L\le0$ positivity already excludes equality. This proves the transition including its endpoint.
