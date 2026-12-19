# Rossby triads on cubic ratio curves and beyond

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90369 / 19 December 2026 / Equal contributions as solvers

## 1. Bounds on fixed families

Consider exact resonances on the square torus:
$$
 \frac a{a^2+b^2}=\frac x{x^2+y^2}
  +\frac{a-x}{(a-x)^2+(b-y)^2},\qquad
 \frac{x+iy}{a+ib}=\frac{1+X-iY}{2}
$$
for integers $a,b>0$, $x,y$ with $ax(a-x)\ne0$. We use the ratio coordinates $X,Y$ of [Kopp](https://arxiv.org/pdf/1605.04637v3), (1.22)–(1.23), in the convention of the [proposal note](https://github.com/DelicateNorman/rossby-quartic-bound/blob/42df087982ebfa948dfa08e80253bb19a7d8ff88/proof.md), denoted P.

**Theorem.** Let $D$ be a fixed irreducible plane curve over $\mathbb Q$. For triads with $(X,Y)\in D$:

1. If $D$ is a cubic, then $a\ll_D b^3$.
2. In **any** degree, if $D$ is geometrically integral of positive geometric genus, then for every $\epsilon>0$,
$$
                       a\ll_{D,\epsilon} b^{1+\epsilon}.
$$

In particular P's quartic bound for a fixed union of lines and conics extends to any fixed finite union of curves of degree at most three and curves of positive genus. In this class only the two lines and one ellipse in P can need more than a cubic bound. A fixed algebraic curve carrying a sequence with unbounded $a/b^4$ would have to contain a rational component of degree at least four. This does **not** supply a uniform bound as the curve varies, or control sequences escaping all fixed curves. Section 9 gives an exact parameter test in arbitrary degree: a counterexample sequence confined to a fixed algebraic curve would yield a polynomial Pell-orbit witness. Constants need not be effective.

The difficulty in the cubic case is not the smooth locus of a smooth cubic. A singular cubic can have two conjugate contacts concentrating almost all the zeros of the meridional coordinate. We account for cancellations, force symmetry in several cases by intersection counts, and exclude the dangerous contacts by checking that the would-be cubic is smooth.

**Reductions.** We may work with primitive quadruples: scaling by a positive integer increases $a,b$ equally. If a $\mathbb Q$-irreducible curve splits geometrically, rational points lie in intersections of the distinct conjugate components, hence form a finite set. Each ratio point fixes the output direction and hence at most one primitive quadruple with the required signs, as recalled next.

\newpage

## 2. The horizontal locus and positive genus

Put $s=2Z$, $t=Y$, $u=X+Z$ in homogeneous coordinates $[X:Y:Z]$, and set
$$
 L=s-2u,\quad F=t^2+u^2,\quad H=F-2su,\quad Q=FH-s^2uL .
$$
Kopp's coordinates for $[a:b:x:y]$ are
$$
 A=s^3tL,\quad B=sQ,\quad R=tFH,\quad I=F(uH-s^2L).
 \tag{1}
$$
Indeed, for $\zeta=(x+iy)/(a+ib)$ the real part of $(1/(\zeta(1-\zeta))-1)/(a+ib)$ vanishes, and the numerator is nonzero since $\zeta^2-\zeta+1=0$ has no solution in $\mathbb Q(i)$. Its imaginary part and negative real part give the direction $[A:B]$ after clearing a common factor. The identities $sR=uA+tB$, $sI=uB-tA$ recover the input. In the affine chart $Z=1$,
$$
 Q=(X^2+Y^2-1)^2+4(X^2-1),\qquad
 b/a=Q/(-8XY).
 \tag{2}
$$
Here $A=-16XY$ and $B=2Q$. The real locus $Q=0$ (the oval) is smooth, and with $h=(X^2+Y^2-1)/2$ satisfies
$$
 X^2+h^2=1,\quad Y^2=h(h+2),\quad 0\le h\le1.
 \tag{3}
$$
It has only two rational points, $(\pm1,0)$: otherwise $X\ne0$ since $Y^2=3$ is impossible over $\mathbb Q$, and setting the output to 1 gives a fully nonzonal rational horizontal resonance, contrary after clearing denominators to [Kishimoto–Yoneda, Theorem 3](https://arxiv.org/pdf/1409.1031v1).

**Positive genus.** As $a/b\to\infty$ the ratios stay bounded by (2), since at infinity $Q$ grows quartically. Take the smooth projective normalization of $D$ with height $\mathcal H$ from the pullback of the plane hyperplane bundle. This is ample, and, off finitely many singular points, the rational lifts have
$$
 \mathcal H\ll_D a^2
$$
when $a/b$ is large: $x,y=O(a)$ and the ratio coordinates have common denominator $a^2+b^2$.

For a smooth projective curve of positive genus, distinct rational points tending to an algebraic point cannot have $\mathcal H$ times any fixed positive power of the distance bounded. See [McKinnon–Roth](https://arxiv.org/pdf/1306.2976v2), Definitions 2.7–2.9 and p. 18, Remark (c) after Proposition 2.14: the Albanese map has finite fibers here (with a rational base point, the Abel map is injective since a degree-one function would force genus zero). Use the real place and multiplicative heights over $\mathbb Q$.

\newpage

If $a>b^{1+\epsilon}$ along infinitely many primitive triads, choose a subsequence with $a\to\infty$. The distinct lifts tend after extraction to a point over the oval. The rational function $B/A$ has a zero of some order $m>0$ there; it is not identically zero for a curve carrying admissible points. Thus the limit point is algebraic. In a local parameter, distance is comparable to $|b/a|^{1/m}\le a^{-\epsilon/(m(1+\epsilon))}$. This contradicts the preceding approximation statement, proving the second bound.

## 3. The singular cubic budget

A geometrically integral plane cubic is either smooth of genus one, already handled, or has a unique double point, necessarily rational. In the latter case projecting from it gives the rational normalization, with base-point-free cubic coordinates. Indeed the singularity is unique by intersection with a line through two double points; the pencil through it has one residual intersection. The pullback of a generic line has degree three. The finitely many singular ratio points themselves cause no issue.

Substitute the three cubics into (1), then cancel **all** common binary factors. Write $d$ for the remaining degree and $A_0,B_0,R_0,I_0$ for the reduced forms with denominators cleared. At a coprime integer parameter pair of height $T$ (maximum absolute entry), their numerical gcd is bounded in terms of $D$. The reduced forms have no common projective zero; on each affine chart a polynomial Bézout identity over $\mathbb Q$ gives, after clearing and homogenizing, an integer multiple of a power of one parameter in their ideal. Use both charts and coprimality. The primitive height is therefore comparable to $T^d$, using compactness on the real unit square boundary for the lower bound.

At a real finite ratio point the identities following (1) show that common cancellation is precisely the smaller order of $A,B$. Thus a meridional zero remaining there has $A_0\ne0$. Let $m$ be its multiplicity and $r$ the algebraic degree of its parameter. Near it
$$
 a\asymp_D T^d,\qquad b\gg T^{d-\sigma m},
 \quad \sigma=
 \begin{cases}
 1&r=1,\\
 2&r=2,\\
 2+\delta &r\ge3
 \end{cases}
 \tag{4}
$$
for any fixed $\delta>0$. Use a rational chart with denominator comparable to $T$, then integer separation, the quadratic minimal polynomial, or Roth's theorem (McKinnon–Roth, pp. 2, 19). Constants may also depend on $\delta$. We need only $\sigma m\le 2d/3$. Real points at infinity are harmless for $a/b$ by (2).

\newpage

**Finite losses.** At a common finite zero, $XY=Q=0$. Indeed $Q(X,0)=(X^2-1)(X^2+3)$ and $Q(0,Y)=(Y^2-3)(Y^2+1)$. These give eight simple base points:
$$
 E_\pm=(\pm1,0),\qquad I_\pm=(\pm i\sqrt3,0),\qquad
 J_\pm=(0,\pm\sqrt3),\qquad K_\pm=(0,\pm i).
$$
At each the gradients of $XY,Q$ are independent. Hence the common loss per branch is the smaller order of the centered coordinates, its multiplicity. Write $C$ for the sum of these losses, i.e. the sum of the cubic's multiplicities at the eight points. The axis $Y=0$ contributes at most three by Bézout. On $X=0$ the $J$ and $K$ pairs are separately conjugate and smooth by rationality of the singularity; at most one pair occurs by the line intersection bound.

**Infinity.** Write $f$ for a lower bound on the total degree of the zeros of $B_0$ over the line at infinity. There are three rows:
$$
 \begin{array}{c|cc}
   &d& f\\ \hline
 \text{no circular points}&15-C&3\\
 \text{ordinary circular}&11-C&3\\
 \text{special circular}&9-C&1
 \end{array}
 \tag{5}
$$
At a noncircular point at infinity $Q\ne0$ and $(R,I)\ne(0,0)$, so $B$ retains the order of $s$. If the cubic passes through either circular point $[1:\pm i:0]$ it passes through both, each simple on the line at infinity by conjugacy and degree. There $F,H$ vanish and differ by $2su$ of order one. If both orders are one, $R$ has order two, $I$ at least two, $A$ order three, $B$ at least three. Thus two orders cancel and at least one remains in $B_0$ at each circular point, giving the ordinary row even if $Q$ vanishes to higher order.

If one order exceeds one, $Q$ has order exactly two from $-s^2uL$. All four forms vanish to at least order three, exactly three for $A,B$. Conjugacy gives this at both points. This is the special row.

**Endpoints.** At $E_\pm$, $Q$ has leading transverse term a nonzero multiple of $X\mp1$, with restriction to $X=\pm1$ equal to $Y^4$. Along a branch the order of $X\mp1$ is at most three by line intersection. Hence the order of $Q$ equals that of $X\mp1$, and after cancellation $m\le2$. A surviving zero requires a vertical tangent. It has rational parameter: at a smooth point use the inverse; at the double point a unique branch is rational, and if two branches are conjugate their distinct tangent lines cannot include one rational line unless each is separately rational. Thus $m\le2$ and $d\ge m+1$ suffice in (4).

\newpage

## 4. The complete list of dangerous contacts

All other real zeros are above nonrational finite points of the oval. These points are smooth on the cubic, with parameter degree equal to their coordinate field degree. Conjugate parameters give equal orders, so
$$
                    rm\le d-f .
$$
For $r\ge3$ choose $\delta$ small in (4); since $f\ge1$ this suffices. For $r=2$ only $3m>d$ is dangerous. From (5) the possibilities are
$$
 \begin{array}{c|l}
  \text{no circular points}& (d,m)=(15,6),(14,5),(13,5),(11,4)\\
  \text{ordinary circular}&(11,4)\\
  \text{special circular}&(9,4),(8,3),(7,3),(5,2).
 \end{array}
 \tag{6}
$$
There are eight distinct pairs, with $(11,4)$ in two rows. We will use **at least** $m$ orders of contact on the oval itself: at a smooth intersection this is the order of the cubic equation restricted to the oval, equivalently the order of $Q$ on the cubic, before removing any common factor.

**Reflection.** We recall the argument from P §4. At a real quadratic point off the endpoints let $r'=Y/h$, so $h=2/((r')^2-1)$. If $r'$ is rational, $Y,h$ are fixed and conjugation flips $X$. Otherwise write $(X+1)/h=\lambda r'+\mu$ with rational coefficients. By (3),
$$
 (\lambda r'+\mu)((r')^2-1)-(\lambda r'+\mu)^2-1=0.
$$
If $\lambda\ne0$ this cubic gives a third, rational root distinct from $\pm1$. The same formulas reconstruct a rational point of (3) with $h\ne0$, impossible. Thus $\lambda=0$ and $h=2\mu/(1+\mu^2)$, so $X,h$ are fixed and conjugation flips $Y$.

Let $x_0$ denote the coordinate fixed by this reflection and $w$ the other (in the following algebra these are **shape** coordinates, not wave numbers). Near the points use $x_0$ as a local coordinate on the oval. Put
$$
 \begin{array}{c|cc}
 & (x_0,w)&r(x_0)=\sqrt{1+\eta x_0^2}\\ \hline
 \eta=-1 &(X,Y)& h\\
 \eta=+1 &(Y,X)&1+h
 \end{array}
 \qquad w^2=2r(x_0)-\eta-x_0^2 .
 \tag{7}
$$
Write $p$ for the common rational $x_0$ value. Then $w\ne0$ and $r(p)>0$ is rational. Both signs of $w$ occur.

\newpage

## 5. Reflected cubics

For the first row of (6) when $m\ge5$, the cubic and its reflection coincide. Otherwise they have intersection multiplicity at least $m$ at each conjugate point (both are smooth and agree with the same local oval graph to that order), contradicting Bézout's total nine. For the ordinary circular row the two circular points contribute at least two further intersections besides $2m=8$, again forcing coincidence.

In the first row at $(11,4)$, $C=4$ forces the $J$ or $K$ pair since at most three losses are on $Y=0$. If these points are the contact pair, the raw contacts have order at least five because of cancellation. Otherwise the selected pair gives two further common points of the reflected cubics. This too forces coincidence. A reflection-invariant irreducible cubic has an equation even in $w$, since an odd one would have a factor $w$.

Writing $x$ temporarily for $x_0$, the equation is now
$$
                    L(x)w^2-N(x)=0,\qquad \deg L\le1,\quad\deg N\le3 .
 \tag{8}
$$
Here $L\ne0$, $L,N$ are coprime and $L(p)\ne0$. We use this simple test:

**If the homogeneous binary cubic associated to $N$ has nonzero discriminant, the plane cubic (8) is smooth.** In the affine chart a singular point would have $w=0$ and $N=N'=0$. At infinity $[0:1:0]$ is smooth from the linear form homogenizing $L$. For any other infinity point take $x=1$. If the linear coefficient of $L$ is zero the cubic coefficient of $N$ is nonzero by degree and there is no such point. Otherwise a singular point would have $w=0$ and $N$ would have a multiple zero at infinity.

**Four finite losses in (8).** We give a test for $C=4$ also used later. In both applications the conjugate pair consumes the entire allowed finite budget $2m=d-f$, so no other finite zero of $B_0$ remains. One of the $J,K$ pairs must occur and give two losses. If they are the contact pair, use the higher raw order $m+1$ instead, as treated below. Suppose henceforth they are not the pair.

If $w=X$, $N$ has the two roots $\pm\sqrt3$ or $\pm i$, both simple by degree and conjugacy. The remaining homogeneous linear factor has a rational root distinct from them. Thus (8) is smooth. For $w=Y$ there are two losses on $Y=0$. If these are the $I$'s, $N$ has distinct roots $\pm i\sqrt3$ and the same smoothness test applies. A smooth endpoint $E$ is impossible: (8) has vertical tangent there, so $Q$ has order at least two, leaving a finite zero after cancellation. The only remaining case has both losses at one singular $E$.

\newpage

For this singular-endpoint case with $m=4$, replace $X$ by $-X$ if necessary to place the endpoint at $+1$. Since $N$ has a double root there and the cubic passes through the $J$'s or the $K$'s, the equation has the form
$$
 (a_1 X+c)Y^2-(X-1)^2(d_1 X+q c)=0,\quad q=3\ (J),\quad q=-1\ (K).
$$
Parametrize $X=2v/(1+v^2)$, $h=(1-v^2)/(1+v^2)$, $Y^2=2h+h^2$. Multiplying the restriction by $(1+v^2)^3$ and removing $v(v-1)$ for $J$ gives a linear combination of
$$
 (v+1)(v^2+3),\quad (1+v^2)(v^2-2v+3),\quad (v-1)^3 .
$$
It is nonzero by independence. Contact four at a nonendpoint, non-$J$ pair forces this to be a multiple of $(v-v_0)^4$, $v_0=p/(1+r(p))\in\mathbb Q$, $0<|v_0|<1$. But the linear functional on coefficients in increasing powers with weights $(4,-3,-4,1,0)$ kills the span and gives $4v_0(v_0^3+3v_0^2-6v_0-1)$ on this fourth power. The cubic has no rational root. 
For $K$, remove only $v-1$; the zero at $K$ is at infinity in this parametrization. The resulting span has independent generators
$$
 v(v+1)(v^2+3),\quad (1+v^2)^2,\quad v(v-1)^3 .
$$
Now $(-1,0,-1,0,3)$ kills the span and gives $-v_0^4-6v_0^2+3$ on the fourth power, again with no rational root. This finishes $m=4$. We handle the singular endpoint with $m=2$ in §7.

## 6. Two tests by Taylor matching

These tests finish the first two rows of (6), including any raw contact five at a $J$ in the first row. Put $v=p/(1+r(p))$, so
$$
 p=\frac{2v}{1-\eta v^2},\qquad r(p)=\frac{1+\eta v^2}{1-\eta v^2},\qquad |v|<1 .
$$
Write $r_i=[(x-p)^i]r(x)$. Normalize $L=1+k(x-p)$ in (8). The polynomial $T=(N+(\eta+x^2)L)/2$ has degree at most three, and at most two for a circular cubic since the top form is a multiple of $x^2+w^2$.

Use $l=5$ in the general test and $l=4$ in the circular test. Contact of order $\ge l$ forces
$$
 k=-r_{l-1}/r_{l-2},\quad
 T=r_0+\sum_{i=1}^{l-2}(r_i+kr_{i-1})(x-p)^i,\qquad
 N=2T-(\eta+x^2)L .
 \tag{9}
$$
Indeed $Lr-T$ vanishes to the required order. Here $r_2=\eta/(2r_0^3)$, $r_3=-p/(2r_0^5)$, $r_4=(4\eta p^2-1)/(8r_0^7)$. At $p=0$ the order-five condition would require $r_4=0$; in the circular order-four test $k=0$ would give degree at most two. Thus $v\ne0$. In each of the four cases (9) has nonzero cubic discriminant by §8. Smoothness contradicts our reduction to a singular cubic.

\newpage

## 7. The special circular row

After reflecting $X$ if necessary, this cubic has equation
$$
 (a_1 X+b_1 Y)(h-X)+ch+d_1 X+e_1Y+f_1=0,
 \quad (a_1,b_1)\ne(0,0).
 \tag{10}
$$
Indeed its leading part is $(a_1X+b_1Y)(X^2+Y^2)/2$. At the circular points one of $X^2+Y^2\pm 2XZ+Z^2$ has order at least two by the special condition in §3. Choosing the minus sign means $X^2+Y^2=2XZ+O(Z^2)$ there. Hence the quadratic part plus $X(a_1 X+b_1 Y)$ vanishes at both directions, i.e. is proportional to $X^2+Y^2$. This gives (10).

At the conjugate pair the restrictions for both signs of the flipped coordinate vanish through order $m-1$. Consequently both their average and their difference divided by twice that nonzero coordinate vanish to order $\ge m$.

**Flipping $X$.** Use $x=Y$, $h=r(x)-1$. The odd coefficient $a_1 h-b_1 x+d_1$ must vanish to order $\ge2$. Since $h''\ne0$ this requires $a_1\ne0$ and the order is exactly two. Normalize $a_1=1$. Then
$$
 b_1=p/r(p)\ne0,\qquad d_1=1-1/r(p)\in(0,1/2).
$$
Here $p\ne0$ and $0<h<1$. Only $(5,2)$ remains. The four losses require one of the $J,K$ pairs.

At the $K$'s, $h=-1$, so passage through them forces $e_1=b_1$ and $f_1=c$. The average of (10) over the two signs of $X$, on the oval, then becomes
$$
 r(x)(b_1 x+c+r(x)-2).
$$
If zero at $p$, it has derivative $2p\ne0$, impossible.

With the $J$'s we have $e_1=0$, $f_1=-c$. At $I_\pm$ we have $h=-2$ and passing through both would require $d_1=2$. At $E_\pm$ the values are $-1\pm d_1-c$ and the $Y$ derivatives are $\mp b_1$. At most one endpoint occurs, and only simply. Thus we cannot have two losses on $Y=0$.

**Flipping $Y$.** Here $x=X$, $h=r(x)$. The odd coefficient is $b_1(h-x)+e_1$. Since $h'(p)=-p/r(p)\ne1$ for rational $p$ (otherwise $p^2=1/2$), it follows that $b_1=e_1=0$. Normalize $a_1=1$. For raw order at least three the function
$$
                 (x+c)r(x)-x^2+d_1x+f_1
$$
vanishes to that order at $p$. This forces
$$
 c=(1-r_1)/r_2-p,\qquad d_1=2p-r_0-(p+c)r_1,\qquad
 f_1=p^2-d_1p-(p+c)r_0 .
$$
The binary cubic to test in (8) is now
$$
 N=(1-x^2)(x+c)+2(x^2-d_1 x-f_1).
 \tag{11}
$$
Its discriminant never vanishes for rational $v$, $|v|<1$, including zero, by §8. This excludes all raw orders at least three.

\newpage

In the remaining $(5,2)$ case the contact pair cannot be the $J$'s since that would require raw order at least three. Apply §5's four-loss test. In the only case left there, a singular endpoint in (11), passage through the $J$'s gives $f_1=-c$. At $x=1$, $N=N'=0$ would force $c=0$ (a common factor $x$); at $x=-1$ it would force $c=1$ (a common factor $x+1$). Both contradict irreducibility. If instead the $K$'s occur, $f_1=c$. Then $N(1)=0$ gives $d_1=1-c$, making $N=-(x+c)(x-1)^2$, again reducible in (8); $N(-1)=0$ gives $d_1=c-1$ and $N'(-1)=-4$, excluding a double point there. This completes the special row.

## 8. Rational discriminant certificate

For clarity we specify a short exact calculation for §§6–7. Use $v$ as above, and for (11) use $\eta=-1$. For $N=A_3 x^3+A_2 x^2+A_1 x+A_0$, compute
$$
 \mathcal D=A_2^2 A_1^2-4A_3 A_1^3-4A_2^3 A_0
                 -27 A_3^2 A_0^2+18 A_3 A_2 A_1 A_0 .
$$
Reduce to a rational function in $v$. In the numerator remove all factors $v-1,v+1,v^2+1$, and **only in (9)** remove powers of $v$. None can vanish in the case in question. Clear denominators of coefficients and divide by the integer content, choosing the sign for positive leading coefficient. Call the resulting polynomial $P(v)$. The table gives $\deg P$, a prime $l_0$ and the residue
$$
 \operatorname{lc}(P)\prod_{j=0}^{l_0-1}P(j)\pmod {l_0}.
$$

$$
 \begin{array}{l|rrr}
   &\deg P& l_0 &\text{residue}\\ \hline
 (9),\ \eta=-1,\ l=4 &6&5&2\\
 (9),\ \eta=-1,\ l=5 &14&7&6\\
 (9),\ \eta=+1,\ l=4 &6&5&3\\
 (9),\ \eta=+1,\ l=5 &14&7&4\\
 (11)&17&5&1
 \end{array}
$$
All are nonzero. A rational root in lowest terms would give a root in the residue field or, if its denominator vanished there, a zero of the leading coefficient. In (11) the stripped numerator before sign and content normalization is nonzero also at $v=0$ (the degree-17 factor has constant 132). This proves the required discriminant claims, so all pairs in (6) are excluded. Equation (4) proves the cubic bound.

**Reproduction.** The script **contact.py** obtains $r_i$ by squaring the series, computes the discriminants and prints all factors before the residue tests. **independent.py** lists the five primitive polynomials, excludes all rational roots directly and checks the discriminant identities at 54 rational parameters each by solving linear systems. The latter samples are a cross-check only.

\newpage

## 9. A finite test in any degree on a rational family

There is a further consequence for the search for a negative answer. **If a sequence with unbounded $a/b^4$ lies on a fixed algebraic curve over $\mathbb Q$ in the ratio plane, one can obtain such a sequence by polynomial expressions on a single integral Pell orbit.** The degrees of these polynomials are not bounded here. The [previous orbit test](https://github.com/DelicateNorman/rossby-quartic-bound/blob/42df087982ebfa948dfa08e80253bb19a7d8ff88/orbit.py) in P §7 was only a sufficient test; its software caps the degree at 40.

Indeed one component would give unbounded ratios. It has geometric genus zero by §2 and a rational smooth point since there are infinitely many distinct ratios. Its normalization is $\mathbb P^1$ over $\mathbb Q$. Conversely a fixed polynomial orbit gives ratios on an algebraic curve or a constant point by taking rational functions on the norm conic. A constant shape cannot give divergence.

Here is the precise test. Restrict (1) to any nonconstant rational parametrization by base-point-free homogeneous binary forms over $\mathbb Q$, and again cancel and clear denominators in all four coordinates. Assume $A_0 B_0 R_0(A_0-R_0)$ is not identically zero; otherwise there are no admissible generic points. The test applies to rational parameters; to cover all smooth rational points of a rational curve use its normalization.

The ratio is unbounded **if and only if** there is a real projective parameter where
$$
 B_0=0,\quad A_0\ne0,\quad
 r=[\mathbb Q(\text{parameter}):\mathbb Q]\in\{1,2\},\quad
 4rm>3d ,
 \tag{12}
$$
with $m$ the multiplicity of the zero, and $B_0/A_0>0$ on at least one adjacent side. A simultaneous overall sign is immaterial. The script **family.py** tests (12), including the parameter at infinity; its scope is the supplied parametrization.

For necessity take a subsequence with $a/b^4\to\infty$. Compactness gives a limiting parameter, necessarily over a finite shape as in §2. Thus $A_0\ne0$ there by the affine identities. Equation (4) applies in any degree by the same two-chart argument. For $r\ge3$, $rm\le d$ and $(2+\delta)m<3d/4$ for small $\delta>0$. For $r=1,2$ even equality $4rm=3d$ would bound $a/b^4$. This proves necessity.

For sufficiency choose an affine chart for the parameter, allowing a swap at infinity. Approximate the zero from the indicated side by integer pairs of size $T$ with error comparable to $T^{-r}$. We specify pairs linear or affine in a Pell orbit below. Evaluating the **reduced forms themselves**, without any numerical division, gives integer coordinates with
$$
 |a|\asymp T^d,\qquad |b|\asymp T^{d-rm}.
$$
As the parameters are distinct, all forbidden zeros are avoided eventually. Choose the overall sign so $a,b>0$ eventually. The growth difference $d-4(d-rm)$ is positive. Primitivity is not required; dividing by a numerical gcd would only improve the ratio.

\newpage

**The pairs.** At a rational zero $u_0/v_0$, $v_0>0$, use $(u_0P\pm1,v_0 P)$ with $P+Q_1\sqrt2=(3+2\sqrt2)^j$. At a real quadratic zero write it as $(c_0+c_1\sqrt D)/c_2$ with integers $c_i$, $c_2>0$, $c_1\ne0$, and nonsquare $D>1$. Use
$$
 (c_0Q_1+c_1 P,\ c_2 Q_1),\quad
 P+Q_1\sqrt D=(P_0+Q_0\sqrt D)(U+V\sqrt D)^j ,
$$
with positive integral seed and a positive integral norm-one unit $U+V\sqrt D>1$. Choose the seed on the desired side, taking account of the sign of $c_1$. The fixed nonzero norm gives $|P/Q_1-\sqrt D|\asymp Q_1^{-2}$. In both constructions $j$ tends through positive integers.

For completeness a unit always exists: the pigeonhole principle on fractional parts of $k\sqrt D$ gives infinitely many positive integer pairs $(P,Q_1)$ with $|P-Q_1\sqrt D|\le1/Q_1$. Thus their nonzero integral norms are bounded. Take two with the same norm and the same pair of residues modulo its absolute value. The quotient of the larger positive real number by the smaller, computed by conjugation, has integral coefficients and norm one; being greater than one, it has both coefficients positive.

The resulting coordinates have total degree at most $d$ in $P,Q_1$. They satisfy the cleared identity on the orbit, hence on the norm conic since the orbit is infinite. Thus (12) is compatible with the previous orbit verification method, although when $d>40$ a higher input cap may be needed. It does not say that unboundedness without the fixed-curve hypothesis would have an algebraic witness.

**Context.** [Wu and Peng's five examples](https://doi.org/10.5281/zenodo.24591008) rule out Kopp's proposed coefficient even on primitive triads. Their [circle paper, Theorem 3](https://doi.org/10.5281/zenodo.24613761), proves sharpness of power four via a Pell family. Neither result gives unboundedness of the quartic ratio. The present test distinguishes strict excess from equality and does not settle the [uniform problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3311). The proof relies on the fixed-family height calculation, not a numerical cutoff for the input wavevectors.
