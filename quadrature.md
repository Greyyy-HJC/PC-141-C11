# A rational sign test for the folded eigenangle integral

The folded law and its comparison with the plaquette law come from
[Denis Titov, Physics Commons #4325, §4](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md#4-stochastic-comparison-and-an-outward-rounded-integral).
The implementation here uses a positive rational rule with verified moment errors.
All decimals below denote exact rational numbers.

## Quantity enclosed

For $0.74\le\eta\le 0.81$ and $0.67\le U\le 0.685$, put

$$
r=\pi t,\qquad s=rh/3,\qquad X=2\cos r\cos s+\cos(2s),
\qquad J=\sin^2 r\,(\cos(3s)-\cos r)^2 .
$$

The script encloses the integral over the unit square of

$$
F(t,h)=tJ\,(X/3-U)\exp\big(2X-6-\eta(2r^2+6s^2)\big).
$$

The change of variables has Jacobian $\pi^2t/3$. Omitting $\pi^2/3$ and multiplying
by $\exp(-6)$ preserves the sign. The reference density has positive total mass,
so a strictly negative upper endpoint certifies $E_\nu[X/3]<U$.
The sign test depends on the separate proof of the comparison and its value of $\eta$.

Run `python3 -I integral.py 0.7957 0.6797` for the bound in [upper.md](upper.md).
The program accepts decimals or fractions. At the same $\eta$ the smaller
endpoint $0.6796$ fails the sign test.

## Uniform analytic bound

Keep one coordinate real in $[0,1]$ and vary the other over a complex disk
about any point of $[0,1]$, of radius $1/5$ for $t$ or $1/3$ for $h$.
In either case $|t|\le 6/5$, $|\operatorname{Im}r|<0.63$ and
$|\operatorname{Im}s|<0.35$, using $\pi<22/7$. Both sine and cosine have
modulus at most $\cosh(\operatorname{Im}z)$ at $z$. Bounds on the moduli
for the arguments $r,s,2s,3s$ are respectively $5/4,1.1,1.3,2$.
These follow by bounding the series after the constant term by
$(y^2/2)/(1-y^2/12)$ for $|y|\le 1.05$.

Thus $|X|\le 4.05$. The real part of the exponent is bounded above by

$$
2(4.05)-6+0.81\big(2(0.63)^2+6(0.35)^2\big)<4.
$$

As $\exp(4)<81$, a common modulus bound for the two disks is

$$
|F|\le (6/5)(5/4)^2(2+5/4)^2(4.05/3+0.685)\,81 < M=4096 .
$$

## Quadrature error

The grid has ten equal panels in $t$ and six in $h$. On a panel with
midpoint $c$ and half-width $b$, integrate the normalized average of
$f(x)=F(c+bx,h)$ or $F(t,c+bx)$ for $-1\le x\le 1$.
The rule has sixteen signed locations in opposite pairs with positive
weights. The tabulated seeds approximate the Gauss–Legendre rule. Only
their explicit rational values matter. After normalizing the integer weights
to sum to one, `rule()` computes every error

$$
\delta_j=\left|\sum_i w_i x_i^j-\frac12\int_{-1}^1 x^j\,dx\right|
\qquad(0\le j<32)
$$

in rational arithmetic and checks $\max_j\delta_j<10^{-25}$.

Let $R$ denote the corresponding analytic disk radius. Both axes have
$z=b/R=1/4$. The Taylor coefficients of $f$ at zero have absolute values
at most $Mz^j$ by Cauchy's estimate. Since both the integral average and
the quadrature rule are probability measures, every remaining absolute
moment error is at most two. This gives a panel error bounded by

$$
M\left(\sum_{j=0}^{31}\delta_jz^j+\frac{2z^{32}}{1-z}\right).
$$

The panel average preserves this bound. In the product rule, insert and
subtract the result obtained by quadrature on just one axis. The positivity
and unit mass of that rule give a total error at most the sum of the two
axis bounds, less than $1.19\cdot 10^{-15}$.

## Evaluation and rounding

Grid coordinates, $\eta$ and $U$ are rounded outward to intervals with
denominator $10^{24}$. The identity
$\pi/4=\arctan(1/2)+\arctan(1/3)$ follows from tangent addition, with
both angles positive and less than $\pi/4$. For each alternating series
the first 48 terms give a lower bound and the next term encloses the error.
Every interval product takes the minimum and maximum of the four endpoint
products. Rescaling uses integer floor and ceiling, including for negative data.

On $0\le x\le4$ the degree-45 Taylor polynomial for cosine has zero last
coefficient. Its remainder is at most $4^{46}/46!<10^{-24}$. Double and
triple angles are evaluated by polynomial identities. For the exponential
the script divides the negative of the exponent by 32, checks that this
argument lies in $[0,2]$, and evaluates the degree-32 expansion of
$\exp(-x)$. The remainder is at most $2^{33}/33!<10^{-24}$, since the
derivatives have modulus at most one on this real interval. The code
adds a grid unit on each side before the five squarings. Each series
is evaluated by interval Horner recursion. Finally the integer weights
are applied to the interval endpoints, the sum is normalized exactly,
and the two analytic quadrature errors are added outward before testing
the sign. No floating-point comparisons enter the verdict.
