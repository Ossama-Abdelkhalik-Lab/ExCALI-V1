# Method of ExCALI v1 and v1.1

The input is $\mathbf r_1$, $\mathbf r_2$, the time of flight $\Delta t$ and $\mu$. The output is the velocities $\mathbf v_1$, $\mathbf v_2$ of the elliptic transfer with less than one revolution. Every problem takes one contour sum and one Newton step; a few take a second pass (step 4).

## 1. The equation

With $r_{12} = r_1 + r_2$ and the universal variable $z \in (0, 4\pi^2)$, let

$$A = \pm\sqrt{r_1 r_2 + \mathbf r_1\cdot\mathbf r_2}, \qquad C(z) = \frac{1-\cos\sqrt z}{z}, \qquad S(z) = \frac{\sqrt z - \sin\sqrt z}{z^{3/2}},$$

$$y(z) = r_{12} + A\,\frac{zS-1}{\sqrt C}, \qquad \Phi(z) = \left(\frac yC\right)^{3/2} S + A\sqrt y - \sqrt\mu\,\Delta t .$$

$A$ is positive for transfer angles below 180° and negative above. $\Phi$ increases with $z$, so it has one root $z^\ast$, and that root gives the transfer.

Two equal forms avoid losing digits:

- **$y$:** with $y_{\rm end} = |\mathbf r_1-\mathbf r_2|^2 / (r_{12}+\sqrt2\,|A|)$,
  - $A > 0$: $y = y_{\rm end} + 2\sqrt2\,|A| \sin^2(\sqrt z/4)$
  - $A < 0$: $y = y_{\rm end} + 2\sqrt2\,|A| \cos^2(\sqrt z/4)$
- **$A$ when $\mathbf r_1\cdot\mathbf r_2 < 0$** (near 180°): $A^2 = |\mathbf r_1\times\mathbf r_2|^2 / (r_1r_2-\mathbf r_1\cdot\mathbf r_2)$

## 2. First guess

The guess only has to pick the right rectangle. It comes from a table, one for each sign of $A$, with bilinear interpolation. The tables are filled by bisection in the first call. With the parabolic time

$$t_p = \frac{1}{\sqrt\mu}\left(\frac{\sqrt2}{3}\,y_0^{3/2} + A\sqrt{y_0}\right), \qquad y_0 = y(0),$$

| | v1 | v1.1 |
|---|---|---|
| Size | 64 x 32 | 256 x 128 |
| First axis | $(y_{\rm end}/r_{12})^{1/2}$ | $(y_{\rm end}/r_{12})^{1/4}$ |
| Second axis | $\sqrt{t_p/\Delta t}$ | $\sqrt{(T_0+1)/(T+1)}$ |
| Stored value | $z$ | $H$, where $z = 4\pi^2\,t/(t+H)$ |
| Guess below $z = 2$ | one step of a Taylor series at $z = 0$ | from the table |

In v1.1, $T = \sqrt\mu\,\Delta t/r_{12}^{3/2}$, $T_0$ is its value at $\Delta t = t_p$, and $t = (T^2-T_0^2)/(T+1)^2$. Storing $H$ keeps the relative accuracy of both $z$ and $4\pi^2 - z$, so the guess also finds the right rectangle close to either end.

## 3. The root from a contour integral

$1/\Phi$ has a simple pole at $z^\ast$. For a closed contour around $z^\ast$ and any point $c$,

$$z^\ast = c + \frac{\oint (z-c)\,\Phi(z)^{-1}\,dz}{\oint \Phi(z)^{-1}\,dz} .$$

![Contour rectangles along the real axis](contour_rectangles.png)

The contour is a thin rectangle with center $c$. $\Phi$ is real on the real axis, so the lower half mirrors the upper half. Only the upper half is summed, and only imaginary parts are kept:

$$z^\ast \approx c + \frac{{\rm Im}\sum_k W_k (z_k-c)/\Phi(z_k)}{{\rm Im}\sum_k W_k/\Phi(z_k)} .$$

The points $z_k$ are Gauss-Legendre points on the top edge, plus one point on each side. The rectangles are fixed and built in the first call:

| Rectangles | Number | Range | Points | Used when the guess is |
|---|---:|---|---:|---|
| Regular | 161 | $c \pm 0.25$, centers $4\pi^2 k/160$ | 2 + 2 | anywhere else |
| Near 0 | 42 | $L/4$ to $3L$, $L = 2^{-40}, \dots, 2$ | 8 + 2 | below 2 |
| Near $4\pi^2$, v1 | 42 | $4\pi^2 - 3L$ to $4\pi^2 - L/4$ | 8 + 2 | within 2 of $4\pi^2$ |
| Near $4\pi^2$, v1.1 | 42 | $4\pi^2 - 3L$ to $4\pi^2 - L/2$ | 8 + 2 | within 2 of $4\pi^2$ |

- Their height is $10^{-7}$, or $0.1L$ if that is smaller. The figure is not to scale: the regular rectangles are narrower and overlap.
- Everything that depends only on $z_k$ is stored with the rectangle. A problem then needs square roots and a division at each point, but no sine or cosine.

## 4. Newton step and checks

One step corrects the result, $z \leftarrow z - \Phi/\Phi'$, with

$$\Phi' = \left(\frac yC\right)^{3/2}\left[\frac{2C^2-3S}{4zC} + \frac{3S^2}{4C}\right] + \frac A8\left[\frac{3S\sqrt y}{C} + \frac{A\sqrt C}{\sqrt y}\right].$$

Below $z = 0.5$, $S$ comes from its series. Two checks catch a wrong rectangle:

1. If the contour result lies outside its rectangle, the sum is repeated on the rectangle that contains it.
2. If the Newton step is longer than 0.001 of the rectangle's width, the sum and the step are repeated on the rectangle that contains the corrected value.

## 5. Velocities

$$f = 1 - \frac{y}{r_1}, \qquad g = A\sqrt{\frac y\mu}, \qquad \dot g = 1 - \frac{y}{r_2}, \qquad \mathbf v_1 = \frac{\mathbf r_2 - f\,\mathbf r_1}{g}, \qquad \mathbf v_2 = \frac{\dot g\,\mathbf r_2 - \mathbf r_1}{g} .$$

## Refused problems

The velocities are NaN when

- $\Delta t < t_p$: the transfer is hyperbolic;
- $|A| < 10^{-12}$ or $|g| < 10^{-12}$: the angle is 180°, where the transfer plane is undefined, or the numbers are too small for these fixed limits;
- $y_{\rm end} < \sqrt2\cdot10^{-7}\,r_{12}$: the angle is within about 0.06° of 0° or 360° with nearly equal radii, the same rule as ivLam.

The $10^{-12}$ limits are in the caller's units, so use units in which the positions are not tiny.

## Serial and vectorized builds

Both builds solve problems in blocks, 8 at a time in the serial build and 32 in the vectorized one (`-DEXCALI_VECTOR`), and a single problem with separate code. The serial build takes sines from a small table; the vectorized one uses a polynomial, so that the loops have no branches.
