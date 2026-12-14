# A whole-line upper bound on backflow

**Result.** The 40 regions and parity coefficient in `submission/certificate.json` give

$$
\boxed{c_{\rm BM}\le U=0.038588519}.
$$

At this value the certified interior determinant floor exceeds $4.9783\times10^{-10}$, and the remaining frequency loss is below $0.038588516135$. The two tests below therefore hold strictly. Numerical enclosures are in `trace/`.

## Compression

Use units with $[X,P]=i$ and mass one. Over time $T>0$ the leftward gain is the expectation of $\Theta(X)-\Theta(X+TP)$. Set $x'=-\sqrt T P$, $p'=(X+TP)/\sqrt T$. This canonical pair converts the difference to $\Theta(x'+p')-\Theta(p')$ and the momentum condition to support in $x'\le0$. The positive wedge of the difference lies in $x'\ge0$ and contributes zero: in the Wigner integral the two position arguments have midpoint $x'$, so at least one is outside the support for $x'>0$.

The canonical change $(q,r)=(p',-x'-p')$ maps the negative wedge to the positive quadrant. Write $A$ for its Weyl operator and $Q=1_{X+P\ge0}$ in these coordinates. The gain is now the expectation of $-A$ on $Q$. The negative-quadrant regions $qr\ge k$ with $k\ge0$ have Weyl operators $B_k$ with $QB_kQ=0$, by the same midpoint argument in a quadrature coordinate proportional to $q+r$. Parity $\Pi$ reverses this quadrature, which has no atom at zero, so $Q\Pi Q=0$. Thus for the submitted coefficients,

$$
c_{\rm BM}\le -\inf\sigma(H),\qquad H=A+\sum_j b_j B_{k_j}+\gamma\Pi.
$$

The identities hold first for smooth states supported strictly inside the half-space, then by density and boundedness. No sign condition on the Wigner distribution or energy restriction is needed.

## Dilation fibers

Use the same Mellin transform on each half-line, with kernel $x^{-1/2-i\eta/2}/\sqrt{4\pi}$ for $x>0$. It is unitary by the logarithmic change of variable and Fourier Plancherel. Parity swaps components. The positive quadrant kernel is $\Theta(x+y)[\delta(x-y)/2+i\,\mathrm{PV}(1/(x-y))/(2\pi)]$. Reflection and the threshold phase $\exp(2ik(x-y)/(x+y))$ on the nonlocal part give the negative region. Substitution $|y/x|=e^{2t}$ gives the task's fibers:

$$
d_k=\tfrac12+\frac1\pi\int_0^\infty\frac{\sin(\eta t-2k\tanh t)}{\sinh t}\,dt,\qquad
z_k=\frac1{2\pi i}\int_0^\infty\frac{e^{i\eta t-2ik\coth t}}{\cosh t}\,dt.
$$

Set $a=d_0=(1+e^{-\pi\eta})^{-1}$, $d=\sum b_jd_{k_j}$ and $z=\overline{z_0}+\sum b_jz_{k_j}+\gamma$. The fiber is $M=\left(\begin{smallmatrix}a&z\\\bar z&d\end{smallmatrix}\right)$. Its entries are bounded: for the diagonal correction the numerator after subtracting the zero-threshold integrand is bounded by $2k\tanh t$, and the off-diagonal majorant is integrable. It suffices to prove $M+UI\succeq0$ at every real frequency.

## Interval data

The official version 2 replay interprets every binary64 coefficient as its exact rational value. With $h=1/50$, $R=16384$, it encloses all $2R/h+1$ nodes. The diagonal correction uses $(e^{-2ik\tanh t}-1)/\sinh t$, extended by $-2ik$ at zero. Shifting the off-diagonal path to height $\alpha=1/1024$ adds the segment

$$
i\int_0^\alpha e^{-\eta y-2k\cot y}\sec y\,dy
$$

before division by $2\pi i$. The small arc vanishes by boundedness in the upper right quadrant near zero. The segment uses 101 interval moments and the exponential series through degree 100. With $S=\sum|b_j|$, the integrated remainder is at most $\alpha S\sec(\alpha)e^{16}16^{101}/101!$. For positive thresholds the omitted initial fraction $10^{-8}$ of the moment integrals is bounded using the exponential at its upper endpoint.

The horizontal rules use a length $2^{23}$ interval DFT with time step $\Delta=2\pi/(2^{23}h)$ and cutoff $L\ge48$. The order-24 Euler–Maclaurin remainder uses the integrated Cauchy bound $2\zeta(24)24!(\Delta/(2\pi\rho))^{24}B$, with $B$ bounding the integral of the disk supremum and radii $24/R$ and $0.99\alpha$ respectively. The omitted integrals are bounded by $4Se^{-L}/(1-e^{-2L})$ and $2Se^{R\alpha-L}\sec\alpha$. The receipt records both contributions separately. These enclosures, including the analytic zero-threshold term, are the numerical inputs to the following tests.

## Between nodes

For $|\eta|<16$ use $g=(a+U)(d+U)-|z|^2$. Since $a+U>0$, positivity of $g$ suffices. Write $T_b=\sum b_j$, $K=\sum|b_j|k_j$. For orders $j=1,\ldots,4$ use the entry derivative bounds

$$
A_j=2j!,\quad D_j=|T_b|A_j+4Kj!/\pi,\quad
Z_j=((1+|T_b|)j!+2K(j!+(j-1)!))/\pi.
$$

These follow by differentiating the Fourier integrals, using $\mathrm{sech}\,t\le2e^{-t}$, $\coth t\le1+1/t$, and separating the zero-threshold terms. For the diagonal one can integrate the exponential series for $1/\sinh t$. Use $A_0=1+U$, $D_0=|T_b|+K+U$, $Z_0=\max_{\rm nodes}|z|+hZ_1/2$. Leibniz gives $F=\sum_{j=0}^4\binom4j(A_jD_{4-j}+Z_jZ_{4-j})$ bounding $|g^{(4)}|$.

The centered second difference divided by $h^2$ bounds $g''$ at its center up to $Fh^2/12$. Interpolating $g''$ adds $Fh^2/8$. Thus the larger adjacent second difference plus $5Fh^2/24$ bounds curvature from above on each interior cell. Subtract its positive part times $h^2/8$ from the smaller endpoint determinant.

The two end cells and the bands from 16 to $R$ use matrix interpolation. Put $V=16e^{-2}$ and $K_2=\sum|b_j|k_j^2$. The task's bounded-variation estimate at minimum absolute frequency $q$ is

$$
C(q)=\max\{E,|T_b|E+(2KV+8K_2)/(\pi q)\}
+\frac{V(1+|T_b|)+2K(14+\pi/2)}{2\pi q},\qquad E=\pi^2e^{-\pi q}.
$$

It bounds the matrix second derivative by integration by parts in the differentiated integrals. Parity has zero derivative. Concavity of the smallest eigenvalue and the operator-norm interpolation error give an upper loss of the band node maximum plus $C(q)h^2/8$.

## Infinite tails

The diagonal correction on the full line can be shifted by $\pm i\pi/4$ according to the sign of frequency. Using $-i\,\mathrm{sech}(t)\int_0^{2k}e^{-is\tanh t}\,ds$ gives an error at most $\sqrt2 K e^{8-R\pi/4}$ on either tail. The logistic error is at most $e^{-\pi R}$. For $k=0$ two integrations by parts give $|z_0|\le(1/R+1/R^2)/(2\pi)$ since the total variation of the derivative of $\mathrm{sech}$ is one on the half-line.

For $k>0$ the phase derivative $\eta+2k/\sinh^2 t$ is monotone. On the positive tail the first derivative test gives $|z_k|\le1/(\pi R)$. For $\eta=-q\le-R$, split at $\mathrm{arsinh}\sqrt{k/q}$ and $\mathrm{arsinh}(2\sqrt{k/q})$. Outside the middle interval the absolute derivative is at least $q$ and $q/2$ respectively; the middle length is at most $\sqrt{k/q}$. Hence $|z_k|\le(\sqrt{k/R}+6/R)/(2\pi)$. Add the absolute weighted bounds, the base term and $|\gamma|$. Testing the shifted matrix with these magnitude bounds and the diagonal lower bounds covers both tails. The union of all cells and tails is the real line, so the direct integral and compression give the stated universal bound.
