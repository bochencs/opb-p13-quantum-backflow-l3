# Construction and replay

## Search

I used the task statement, its mathematical notes, the version 2 verification sources and the grading functions. The search used Gaussian quadrature on piecewise complex paths, with the diagonal singularity subtracted analytically. Beyond negative frequency magnitude 100, the path turns down after the stationary region and the search approximates both diagonals by zero. The official replay uses its own interval transforms.

For fixed thresholds each sampled fiber gives a second-order cone constraint. With trial loss $u$ and interpolation allowance $p$ the constraint is

$$
\|(a-d,2\operatorname{Re}z,2\operatorname{Im}z)\|_2\le a+d+2(u-p).
$$

I introduced absolute-weight bounds to price the negative tail and added violating or nearly active frequencies after each solve. The first short grid gave a misleading objective near $0.03798$. Extending the negative grid through $16384$ exposed peaks beyond the initial sample. Requiring nonnegative total weight and using matrix curvature gave about $0.038613$. Allowing a negative signed total and updating the determinant allowance lowered this to about $0.038590$.

The final search used eight low thresholds including zero, followed by 32 equally spaced square roots from $0.4$ to $2$. Fourteen solves gave an estimated padded maximum near $0.038588519$. The two largest coefficients are approximately $26.25672$ and $-25.06833$ at $0$ and $0.00038$. The signed sum is approximately $-0.02548645$, the absolute sum $52.53903$ and the absolute first moment $0.09467713$. The parity term is $0.035877534438361426$.

## Certification

An initial replay on the staged file certified L3. I copied that file into `submission/` and reran the unmodified checker there. Both runs returned $0.038588519$. The archived grid, moments and local receipt from staging match the respective SHA-256 digests in the submission verdict.

| Quantity | Value (approximate) |
|---|---:|
| Sampled loss maximum at $\eta=-467.22$ | $0.038588298159$ |
| Global matrix bound | $0.038693927787$ |
| Local matrix bound | $0.038660695052$ |
| Negative tail | $0.038588516135$ |
| Positive tail | $0.026794831108$ |
| Central determinant floor at the reported bound | $4.9783960\times10^{-10}$ |

The decisive verification combined central determinant interpolation with outer bounded variation. The negative tail nearly saturates the resulting bound. Whether another choice of thresholds or auxiliary operator reaches $0.03850$ remains open here.
