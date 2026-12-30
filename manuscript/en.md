# One-way and round-trip light times under endpoint constraints

### Free fall, fixed separation and passive supports for a localized onboard source

**Abstract.** A prescribed gravitational source can shorten both one-way and round-trip light times between two freely falling clocks, relative to a matched reference history. Can these advances persist at every emission time if the change in proper separation is removed? We study linear perturbations about flat spacetime in synchronous coordinates set by an initially comoving congruence. The control variable is instantaneous proper separation. The two observables are a difference between clocks and an elapsed time on the emitter's clock.

For perturbations and controls of compact duration, fixing the separation makes the time integral of each observable vanish. A combination of shifted readings removes the arbitrary common motion of both endpoints. Its second time moment is strictly positive for pulse D of the earlier study. At initial radii of 10 and 40 metres, separate arithmetic tests force both observables to take both signs.

For a uniform test rod with free, unloaded ends and a positive subluminal low-frequency sound speed, neither observable can avoid two sign changes under our assumptions. With finite end masses, D still forces two echo sign changes and both signs in one-way timing. Near-end command latency can also reverse the echo.

**Main numerical result.** At fixed separation within prescribed reset windows, we enclose the infimum of the largest positive delay across all emission times and both observables. The relaxation allows both ends of a laboratory arm to move. Values are dimensionless first-order coefficients.

| Source history | Lower bound | Upper bound |
|---|---:|---:|
| One D pulse | 0.006642918781 | 0.006642980212 |
| 32 pulses of amplitude 1/16 | 0.000447929595 | 0.000448017457 |

The two histories differ in duration and driving. These deterministic enclosures use analytic estimates, rational arithmetic and constructive controls. They contain no allowance for unknown material properties or higher-order gravity.

**Keywords**　Gravitational timing, proper separation, radar distance, time shifts, minimax control

> This theoretical follow-up to [1] has no experimental or independent peer validation. An advance is a change relative to a reference experiment. It establishes neither propulsion nor superluminal propagation.

<!-- page -->

## 1　Which clock measures which distance?

Let a source of radius $R$ have background mass $M$. Consider the unobstructed direct ray on its positive symmetry axis. The emitter A and reflector B start at radii $aR$ and $bR$ with $1\le a<b$. Use $R$ and $R/c$ as units of length and time, write $\ell=b-a$, and introduce $s=t-a$ and $y=r-a$. Emission occurs at $s=u$. The unperturbed outbound and inbound legs satisfy $s=u+y$ and $s=u+2\ell-y$.

![Figure 1　Timing protocol. The horizontal distance is the initial radial separation. First-order endpoint motion enters separately.](arm-en.svg)

### Three distinct measurements

1. **One-way time $O(u)$.** Both histories start with the same clock settings and state of relative rest. Light is emitted at the same proper time on A. We subtract the readings on B at reception. The result depends on the initial synchronization protocol.
2. **Echo $E(u)$.** B reflects the pulse instantaneously. A records the interval from emission to return. We compare these intervals on A alone, without synchronizing to B.
3. **Separation residual $\rho(s)$.** Integrate the spatial line element between the ends on a simultaneous slice of the initial free-fall frame, then subtract the two lengths. Setting $\rho=0$ holds this difference fixed. Locking the return time itself would prescribe the observable in advance.

All changes are intervention minus reference. Common static first-order fields cancel. We expand at fixed geometry and emission time and retain only the leading differential terms.

$$
\mu=\frac{GM}{Rc^2},\qquad \epsilon=\alpha\mu,\qquad
(\Delta\tau_{\to},\Delta\tau_{\rm echo})^{(1)}
=\epsilon\frac{R}{c}(O,E),\qquad \Delta d^{(1)}=\epsilon R\rho . \tag{1}
$$

Use $M=10^6$ kg, $R=10$ m and $\alpha=2^{-20}$, with $G=6.67430\times10^{-11}$ in SI units and $c=299\,792\,458$ m/s. One light-time coefficient represents $2.36235\times10^{-36}$ s. A negative sign denotes an advance. The common background separation may evolve during free fall.

<!-- page -->

## 2　From null rays to clock readings

In a finite region without caustics, adopt synchronous coordinates defined by initially stationary, freely falling radial clocks. Restrict to the symmetry axis and suppress first-order terms common to both histories. The curvature $K$ is the change in $R^2 R_{\hat0\hat y\hat0\hat y}$ divided by $\epsilon$, with sign convention [2,3]

$$
d\sigma^2=-ds^2+[1+2\epsilon X(s,y)]dy^2,\qquad
K=-\partial_s^2 X,\qquad X(-\infty,y)=\partial_s X(-\infty,y)=0. \tag{2}
$$

Thus $X$ is fixed by two time integrations with matched initial conditions. The free markers initially lie at $0,\ell$. The added displacements relative to them are $\epsilon p(s),\epsilon q(s)$. First-order velocities have no first-order effect on synchronous clock rates. The tilt relative to a slice orthogonal to A is first order, so its effect on length for endpoints at rest at zeroth order starts at second order.

$$
B(s)=\int_0^\ell X(s,y)\,dy,\qquad
\rho(s)=B(s)+q(s)-p(s). \tag{3}
$$

Along the unperturbed path $ds=(1+\epsilon X)|dy|$. Moving this path in the integrand would multiply two first-order changes. Write $Df(u)=f(u+\ell)$ and $D^2 f(u)=f(u+2\ell)$.

$$
O_f(u)=\int_0^\ell X(u+y,y)\,dy,\qquad
E_f(u)=O_f(u)+\int_0^\ell X(u+2\ell-y,y)\,dy. \tag{4}
$$

$$
O=O_f+Dq-p,\qquad E=E_f+2Dq-p-D^2p . \tag{5}
$$

The reflection point moves both the end of the outbound leg and the start of the inbound leg, which accounts for the factor of two. Substituting $q=p-B+\rho$ gives

$$
O=O_0+(D-1)p+D\rho,\qquad E=E_0-(D-1)^2p+2D\rho, \tag{6}
$$

Here $O_0=O_f-DB$ and $E_0=E_f-2DB$. Subscript 0 denotes fixed separation with motion confined to the far end. Correction at the near end alone requires $p=B,\ q=0$. In the free case of [1], $p=q=0$ and $\rho=B$.

**Scope.** Clocks and mirrors are test bodies. Stress and radiation added by the controller are omitted from the metric. Any same-order gravitational contribution from the controller would require a new calculation of $X$.

<!-- page -->

## 3　A second frame and two limiting cases

### 3.1　A frame centred on the emitter

Construct Fermi coordinates from the proper time of A and spacelike geodesic distance orthogonal to its worldline. On the axial two-surface write $d\sigma^2=-N^2ds^2+dx^2$ with $N=1+\epsilon n$. Since $R_{\hat0\hat x\hat0\hat x}=N_{xx}/N$, the first-order lapse is [3,4]

$$
n(s,x)=x\,a_A(s)+\int_0^x(x-y)K(s,y)\,dy . \tag{7}
$$

Here $a_A=p''$ is the emitter's proper acceleration coefficient relative to free fall. The condition $N(s,0)=1$ fixes the time scale. Keeping B at $x=\ell$ requires $a_B=a_A+\int_0^\ell Kdy$, in agreement with two derivatives of (3). Integrate the null rays for fixed separation and include the clock-rate term at B for the outbound measurement.

$$
O=-\int_0^\ell n(u+x,x)\,dx+\int_{-\infty}^{u+\ell}n(s,\ell)\,ds, \tag{8}
$$

$$
E=-\int_0^\ell [n(u+x,x)+n(u+2\ell-x,x)]dx. \tag{9}
$$

Equation (7) integrates over space first, whereas (2) integrates over time first. Integration by parts with $K=-X_{ss}$ reduces (8) and (9) to (6). Separate numerical implementations test both routes. No approximation based on a short arm relative to the wavelength is used.

### 3.2　Fixed separation can still change the echo

**Acceleration in flat spacetime.** Set $K=0$ and $p=q=A s^2/2$ throughout an observation interval. Equation (5) gives $E=-A\ell^2$. The exact Fermi time for a uniformly accelerating frame in flat spacetime is $2\log(1+\epsilon A\ell)/(\epsilon A)$, with the same leading correction. Common acceleration changes the echo even in the absence of a curvature difference.

**Approximately constant tides.** Take $K$ constant over both legs, $p=\gamma B$ and $q=-(1-\gamma)B$. Equation (9) gives $E=(\gamma-1/3)K\ell^3$. Near-only and far-only control give opposite signs. These interval examples impose no global reset and do not determine the time integral over a full pulse.

<!-- page -->

## 4　Prescribed matter and the energy condition

For pulse D of [1], let $z=(t-3)/128$. On $0<z<1$ set

$$
V_0=[4z(1-z)]^{32},\quad I_0=\frac{4^{32}}{210}z^{39}(1-z)^{31},\quad
w_0=6I_0''+42I_0'+105I_0-V_0. \tag{10}
$$

Extend by zero. Primes denote derivatives with respect to dimensionless time. Use $\mathbf x$ inside the ball, $r=|\mathbf x|$, and $x_3$ along the axis. Define $g=(1-r^2)_+^{10}$ and $\rho_b=\rho_*(1-r^2)_+^6$. The background is static and pressureless at this order. All tensor components use the same energy density units.

$$
Q=\frac{1}{\sqrt6}\mathrm{diag}(-1,-1,2),\quad
\psi=\alpha\rho_*[g w_0''-7(\partial_3^2g)I_0''+g I_0^{(4)}]. \tag{11}
$$

$$
\delta T^{00}=Q_{ij}\partial_i\partial_j\psi,\quad
\delta T^{0i}=-Q_{ij}\partial_t\partial_j\psi,\quad
\delta T^{ij}=Q_{ij}\partial_t^2\psi . \tag{12}
$$

Commuting partial derivatives gives exact local conservation on the flat background. Spatial compactness gives zero net change in mass and momentum. The energy test concerns the sum of the background and perturbation.

### 4.1　A reproducible sufficient condition

Let $U_j,W_j$ bound the absolute derivatives of order $j$ of $I_0,w_0$. Split the time support into 16 equal intervals. Convert each polynomial to a Bernstein basis whose functions are nonnegative and sum to unity. With $P_k=20!/(20-k)!$ and $k+j\le2$, define

$$
b_{kj}=P_k(W_{j+2}+U_{j+4})+7P_{k+2}U_{j+2}. \tag{13}
$$

The product rule for $g$ and the diagonal entries of $Q$ give

$$
\frac{|\delta T^{00}|+2|\delta\mathbf j|+\|\delta S\|}{\rho_b}
\le\alpha(2b_{20}+2b_{11}+b_{02})<1.462\times10^{-5}. \tag{14}
$$

Here $\mathbf j$ is momentum density and $S$ is spatial stress, with Euclidean and operator norms respectively. For $|\mathbf v|\le1$ the energy current per unit time component of the observer has time component at least $\rho_b-|\delta T^{00}|-|\delta\mathbf j|$, and spatial norm at most $|\delta\mathbf j|+\|\delta S\|$. This proves the dominant energy condition, with continuous extension at the vacuum boundary.

For 32 pulses spaced by 8 with amplitude $1/16$, at most 16 copies overlap in the matter. The same bound holds. No complete matter solution including actuators and stored energy is asserted.

<!-- page -->

## 5　Axial response of the source

Let $C_0=4096/45045$ and $k(v)=(1-v^2)_+^{11}/(11C_0)$. For $f_0=V_0,I_0,w_0$ set $f(\eta)=\int_{-1}^{1} k(v) f_0(\eta+v)\,dv$, denoting the outputs by $V,I,w$. Outside the ball, $\eta=t-r=s-y$. Use the retarded solution with no incident radiation [1]. The radial potential for $g$ times a temporal profile is $f(t-r)/r$. Transfer axial derivatives from the source to the observer and take radial derivatives on the positive axis. Equation (10) yields

$$
\mathcal V=\frac{42I'+105I-V}{r}-\frac{14I'}{r^2}-\frac{14I}{r^3},\qquad
P=\partial_t^2\mathcal V. \tag{15}
$$

On this axis, in harmonic gauge, $\sqrt6(h_{00},h_{0r},h_{rr})=(6P_{rr}-2P_{tt},8P_{tr},6P_{rr}+6P_{tt})$. Write $\mathcal D=\partial_r^2-\partial_t^2$ with $\partial_r$ at fixed $t$. Linear curvature gives $K=-3\mathcal D^2 P/\sqrt6$, so

$$
X(s,y)=\frac3{\sqrt6}\mathcal{D}^2\mathcal V
=\frac1{\sqrt6}\sum_{j=3}^7 \frac{c_j(s-y)}{(a+y)^j}. \tag{16}
$$

| $j$ | $c_j$ |
|---:|---|
| 3 | $24w''-144I^{(4)}$ |
| 4 | $72w'-1440I'''$ |
| 5 | $72w-6480I''$ |
| 6 | $-15120I'$ |
| 7 | $-15120I$ |

Use $\mathcal D[f(t-r)r^{-j}]=2jf'r^{-j-1}+j(j+1)fr^{-j-2}$. The support in $\eta$ is $[2,132]$ for one pulse and $[2,380]$ for the train. All required derivatives of $X$ eventually vanish.

### 5.1　Sign of the time integral

Let a bar denote integration over all time and set $A(y)=\int X(s,y)ds$. The convolution multiplies both input areas by $3840/7429$. The beta integrals give

$$
d=\frac{\overline I}{\overline V}=\frac{27417}{245080640},\qquad
A(y)=\frac1{\sqrt6}\left[\frac{72(105d-1)\overline V}{r^5}
-\frac{15120d\overline V}{r^7}\right]<0 . \tag{17}
$$

Thus the time integrals of the free one-way and echo coefficients are $\int A\,dy$ and $2\int A\,dy$. Both are negative. The next section explains the change under fixed separation.

<!-- page -->

## 6　Sign restrictions independent of the control split

Suppose $X$ vanishes outside a common finite time interval for all $y$. Assume $p,q$ are sufficiently smooth and compactly supported. Integrals run over all emission times. Displacements may occur during the pulse, but the changes in position and velocity must eventually vanish.

**Proposition 1.** If $\rho=0$, then $\int O\,du=\int E\,du=\int uE\,du=0$. Each nonzero continuous observable therefore has both signs. A nonzero echo changes sign at least twice.

**Proof.** Time translation preserves integrals in (4). Since $\int B=\int O_f=\tfrac12\int E_f$, both areas in (6) vanish. For the first moment of the echo, the shifts $y$ and $2\ell-y$ at each $y$ sum to $2\ell$, the same as the two shifts in $2DB$. The second difference also annihilates linear weights. If the echo changed sign only once, at $u_0$, then $(u-u_0)E$ would have a fixed sign and be nonzero somewhere, contradicting the first two moment identities.

**Proposition 2.** Consider the corrected combination

$$
C=E-O+DO-D\rho-D^2\rho . \tag{18}
$$

Substitution of (6) cancels all dependence on $p$. With $X_y(v)=X(v,y)$,

$$
C(u)=\int_0^\ell [X_y(u+2\ell-y)+X_y(u+\ell+y)
-X_y(u+\ell)-X_y(u+2\ell)]\,dy . \tag{19}
$$

The shifts in the first pair sum to the same value as those in the second. The zeroth and first moments of $C$ vanish. For any time origin $u_*$,

$$
\frac12\int (u-u_*)^2 C(u)du=-\int_0^\ell y(\ell-y)A(y)dy\equiv J . \tag{20}
$$

This follows by taking half the difference of the sums of squared shifts. By (17), $J>0$ for source D at any $a\ge1,\ell>0$. At fixed separation, two everywhere nonpositive observables would both vanish by Proposition 1, contradicting (20).

> In this first-order model, even arbitrary sharing of the compensating motion cannot keep both observables free of delays at every emission time. The result assumes no particular control waveform. If the separation residual is unknown, neither correction involving $\rho$ can be dropped from (18).

<!-- page -->

## 7　When each reading must change sign

### 7.1　A passive reflector and motion at the emitter

A free far endpoint has $q=0$. If $\rho=0$, the unique near motion is $p=B$. Change variables in each shifted term of (4) and (6) to obtain

$$
\int uO\,du=-\int_0^\ell yA(y)dy>0,\qquad
\frac12\int u^2E\,du=-\int_0^\ell y(2\ell-y)A(y)dy>0. \tag{21}
$$

Neither observable can vanish identically for any positive arm length. Proposition 1 forces a delay in each. Equation (21) applies to D and nonnegative superpositions with nonzero total weight, bounded support and amplitudes consistent with the model.

### 7.2　Arbitrary sharing between endpoints

At fixed separation form the phase sum $S_Y(v)=\sum_{k\in\mathbb Z}Y(v+k\ell)$. Compact support makes this a finite sum. The first and second differences in (6) telescope, leaving $S_O=S_{O_0}$ and $S_E=S_{E_0}$. For $a=1,b=4$ exact arithmetic gives the following values, displayed after rounding.

| History and reading | $v=0$ | $v=1$ | $v=2$ |
|---|---:|---:|---:|
| Single D, one-way | +4.25661 | −7.88295 | +3.62634 |
| Single D, echo | +2.60840 | −7.76005 | +5.15165 |
| Train, one-way | −0.22665 | −0.26604 | +0.49268 |
| Train, echo | −0.32198 | −0.16303 | +0.48500 |

Multiply all entries by $10^{-23}$ to obtain dimensionless sums. Each row contains both signs, forcing both signs separately in each observable for these radii and any compactly supported common motion. Direct subtraction in ordinary double precision would be unreliable.

**Sign check.** Integrating the three polynomial pieces in radius gives $\sqrt6 S_Y$ as a rational combination of $1,\log2,\log3$. For prime $p$ put $z=(p-1)/(p+1)$. Use $2\sum_{j=0}^{255}z^{2j+1}/(2j+1)$ as a lower bound for $\log p$, with remainder at most $2z^{513}/[513(1-z^2)]$. All twelve intervals exclude zero. A separate Fourier and Poisson summation check gives a maximum relative difference of about $2.0\times10^{-16}$.

<!-- page -->

## 8　Minimizing the worst positive delay

**Admissible controls.** Fix $a=1,b=4$. Take $T=135$ or 383, the last possible instantaneous response on the arm for a single D or a train of 32. Let $p$ be at least twice continuously differentiable with support in $[2,T]$, and put $q=p-B$. Both ends therefore reset within this window. We first relax constraints on velocity, acceleration, bandwidth and control precision.

$$
P_*=\inf_p\ \sup_{u\in\mathbb R}\ \max\{0,O(u),E(u)\}. \tag{22}
$$

The objective penalizes only positive delays. It gives no extra reward for advances and does not minimize absolute error. With an uncontrolled reflector, $p=B$ is the sole admissible motion. Any lower bound for two cooperating endpoints also applies to this more restricted task.

### 8.1　A bound that can be checked by hand

Both readings lie in a common emission window of length $W=T-2+2\ell$, with midpoint $u_*$. At $\rho=0$, (20) becomes

$$
J=\frac12\int (u-u_*)^2 E\,du-\ell\int (u-u_*)O\,du . \tag{23}
$$

Bound the first term using $E\le P$. Since $\int O=0$, the second weight can be written as $\ell(u_*+W/2-u)$. Both weights are now nonnegative. Consequently

$$
P_*\ \ge\ \frac{J}{W^3/24+\ell W^2/2}. \tag{24}
$$

For a single D, $J=52.90760$ and $W=139$, giving $3.7554\times10^{-4}$. For the train, $J$ doubles and $W=387$, giving $4.0086\times10^{-5}$. The next two sections develop tighter enclosures.

### 8.2　A small separation error

Keep the same allowed window for $p$, and permit $\sup|\rho|\le\delta$. Projecting the same $p$ to the ideal choice $q=p-B$ changes one-way times by at most $\delta$ and echoes by at most $2\delta$. The relaxed optimum is at least $\max(0,P_*-2\delta)$.

For a strictly positive bound by this estimate, physical residuals must stay below approximately $2.35\times10^{-30}$ m for one pulse and $1.59\times10^{-31}$ m for the train. Above these thresholds the estimate loses its force.

<!-- page -->

## 9　A continuous-time numerical proof

### 9.1　Grouping times by the one-way transit time

Place emission times on a mesh with $h=1/1024$ and group them modulo $\ell$. Neighbours within a group are $u_i$ and $u_i+\ell$. Write $o_i=O_0(u_i), e_i=E_0(u_i)$ and $x_i=O(u_i)$. Choose consecutive indices $i=0,\ldots,n-1$ with fixed bounding nodes $p_0=p_n=0$ and free interior nodes. Equation (6) gives

$$
x_i=o_i+p_{i+1}-p_i,\qquad \sum_i x_i=\sum_i o_i . \tag{25}
$$

Let $c_i=e_i-o_i+o_{i+1}$, except for $c_{n-1}=e_{n-1}-o_{n-1}$. Put $d=e_{-1}+o_0$. The echo rows are

$$
d-x_0,\qquad c_i+x_i-x_{i+1}\ (0\le i<n-1),\qquad c_{n-1}+x_{n-1}. \tag{26}
$$

For a proposed cap $H$, start at $U_n=0$ and work backwards with $U_i=\min(H,H-c_i+U_{i+1})$. Every feasible vector satisfies $x_i\le U_i$. A group with $\sum U_i<\sum o_i$ rules out the cap even if we omit the first echo row. For the lower bounds, the first emission times are 0 and $597/1024$, with 45 and 128 one-way rows respectively.

### 9.2　Constructing the upper bound

Work forwards with $T_0=d-H$ and $T_{i+1}=T_i+c_i-H$. Choose a cap satisfying all boundary rows, ordered envelopes and $\sum T_i\le\sum o_i\le\sum U_i$. A convex combination of the two feasible vectors attains exactly the required sum in (25). Recover $p_{i+1}=p_i+x_i-o_i$. After quantization, check every original row, including rays emitted outside the control window.

Leave one extra mesh interval fixed at both ends for smoothing. Interpolate linearly on the full mesh, then convolve with the normalized even kernel $(1-(s/h)^2)_+^8$. The resulting compactly supported $p$ has continuous acceleration. Set $q=p-B$ to enforce the separation constraint exactly in the model. Smoothing is performed when preparing the schedule, without requiring future measurements during operation.

<!-- page -->

## 10　Error control and quantitative results

### 10.1　At and between the mesh points

Let $\Xi_j$ bound $\int_0^\ell\sup_s|\sqrt6\,\partial_s^jX(s,y)|dy$. Integrate the radial powers in (16) and use piecewise Bernstein coefficients in time. For one D pulse, $\Xi_2<0.186421$ and $\Xi_{16}<5.204\times10^{-8}$. Multiply by two for the absolute sum of the train weights.

Enclose integer samples by the rational and logarithmic method of § 7. Interpolate with eight integer nodes on each side of a unit interval. The nodal product in the order-16 remainder, divided by $16!$, is at most $\binom{16}{8}/4^{16}$ because each pair of symmetric distances has maximal product at the midpoint. We also check continuity through derivative 16 at the joins. Including quantization, the one-pulse nodal error scaled by $\sqrt6$ is below $6.24\times10^{-13}$.

For every baseline row the scaled second derivative is bounded by $4\Xi_2$. Linear interpolation costs $h^2/8$ times this bound. The smoothing variance is $h^2/19$. Shifts commute with convolution. Smoothing the control contribution requires correcting only the difference between the baseline and its smoothed value. No assumed prior bound on the second derivative of an unknown optimum is needed. In total,

$$
\sqrt6\,\Delta P_{\rm between}\le 4\Xi_2 h^2(1/8+1/38) . \tag{27}
$$

### 10.2　Enclosures

| Constraint and cost | Single pulse | Train of 32 |
|---|---:|---:|
| Near-only one-way peak | [0.09352102, 0.09352106] | [0.00988766, 0.00988774] |
| Near-only echo peak | [0.04390449, 0.04390454] | [0.00401639, 0.00401647] |
| Two-end joint peak $P_*$ | [0.00664291, 0.00664299] | [0.00044792, 0.00044802] |

Endpoints are rounded outwards. The tighter joint intervals on the first page have relative widths below 0.001% and 0.020%. These positive delays are about $1.57\times10^{-38}$ and $1.06\times10^{-39}$ s. The histories are not energy matched.

**Check.** A separate linear program uses positions directly and obtains 0.006642918782 and 0.000447929596 on the limiting groups. Mesh and four-offset samples are diagnostics. The continuum claim relies on the remainder estimates above.

<!-- page -->

## 11　Changing the controlled end can reverse the echo

![Figure 2　Echo changes for one D and a 30 m arm. The upper panel uses free endpoints. The lower panel magnifies the two fixed-separation cases on a different vertical scale.](echo-en.svg)

### 11.1　Four histories at one emission time

Set $u=67$ with an additional near-end motion $p=B$. Switch the source perturbation and the motion separately. Even with the perturbation off, the same schedule can be replayed from the same initial clock. This control isolates the effect of motion of the apparatus.

| Source change | Near motion | One-way $O$ | Echo $E$ |
|---|---|---:|---:|
| Off | Off | 0 | 0 |
| On | Off | −3.754901 | −6.438387 |
| Off | Replay | +3.781420 | +6.374227 |
| On | Correction | +0.026520 | −0.064159 |

In the first-order test-body approximation, the field and motion add linearly. The interaction contrast between these four histories vanishes. Replaying identical motion in both experiments cancels its contribution. Applying the same separation rule in both experiments generally requires different motions. The choice of reference matters.

With the far end correcting instead, at the same instantaneous separation, the echo at $u=67$ is $+0.288705$. Keeping the original near correction but choosing $u=50$ also gives a positive echo, $+0.042516$. Emitter acceleration influences radar timing. Fixed separation alone does not uniquely determine the echo.

<!-- page -->

## 12　Pulse trains, gain error and response time

![Figure 3　Echo for 32 copies of D. The lower panel retains both transients. A frequency-domain calculation resolves the smaller periodic residual separately.](train-en.svg)

### 12.1　Mean over the periodic interior

Choose any complete period of length 8 within $127\le u\le252$. The light paths in (4) and all $B$ terms entering the near and far corrections then sample the periodic interior. The mean free echo coefficient is $-1.17647568328$, or $-2.77924\times10^{-36}$ s. Ideal near-only, far-only and constant fractional splits all have exactly zero mean over that period. This local conclusion need not hold for nonperiodic common motion.

For a frequency check, use $\omega_k=2\pi k/8$. Transform a single pulse and divide by 128. The harmonic radial integrals in (16) involve powers $r^{-j}$ times a constant or phase factor. With 24 positive frequencies, the near-only fundamental amplitude is about $5.21028\times10^{-11}$ and the sum of higher amplitudes is below $1.82\times10^{-20}$. These are perturbative coefficients. A small computed residual does not establish detectability.

### 12.2　A causal finite response

With $p=gB$ and the far end free, the cycle mean of the echo is $1-g$ times its free value. A 1% gain error leaves a change of about $2.78\times10^{-38}$ s, much larger than the ideal ripple. Taking $p(s)=\tfrac12\int_{s-2}^s B(v)dv$ can retain a zero mean well inside the periodic region, but allows instantaneous separation changes. For one D pulse this averaging rule gives sampled echo coefficients from about −0.519 to +0.528.

<!-- page -->

## 13　A passive elastic support

### 13.1　Free ends and finite signal speed

Consider a uniform, initially unstressed straight rod. Light travels through vacuum alongside it. Retain longitudinal motion only, neglecting self-gravity, end masses and transverse motion. Let $d(s,y)$ be the added displacement coefficient relative to the initial freely falling frame, $e$ the strain coefficient and $\sigma$ the tensile stress coefficient divided by the rest energy density. Equation (2) and one-dimensional momentum balance give

$$
e=d_y+X,\qquad d_{ss}=\partial_y\sigma,\qquad
\sigma(s,0)=\sigma(s,\ell)=0 . \tag{28}
$$

Initially $d=d_s=0$. Free ends imply $\int_0^\ell d\,dy=0$. With $p=d(s,0)$ and $q=d(s,\ell)$ the residual is $\rho=\int_0^\ell e\,dy$, generally nonzero. Reference [11] studies a free boundary problem with spatially uniform incident strain along the rod. Here the near field $X$ varies along the arm.

### 13.2　Two constitutive examples

Let $\nu_0$ be the low-frequency longitudinal sound speed relative to light. The first model is a lossless Hookean rod with $\sigma=\nu_0^2 e$. The second is a standard linear solid [12] with relaxation variable $\chi$, initially zero. Set $0<\nu_0<\nu_\infty<1$, $\tau>0$ and $\beta=\nu_\infty^2-\nu_0^2$.

$$
\sigma=\nu_0^2e+\beta(e-\chi),\quad
\tau\chi_s=e-\chi,\quad
m(z)=\frac{\nu_0^2+\nu_\infty^2\tau z}{1+\tau z} . \tag{29}
$$

The stress-to-strain ratio at real Laplace frequency $z>0$ is $m(z)$. It is $\nu_0^2$ for the lossless case. The characteristic speeds of the second model are $0,\pm\nu_\infty$. Multiply the momentum equation by $d_s$ and integrate by parts.

$$
\frac{d}{ds}\int_0^\ell\frac{d_s^2+\nu_0^2e^2+\beta(e-\chi)^2}{2}\,dy
=\int_0^\ell \left[\sigma X_s-\frac{\beta}{\tau}(e-\chi)^2\right]dy . \tag{30}
$$

After the external forcing ends the right side is nonpositive. The energy controls the squared norm of $e$. Using $d_y=e-X$ and the vanishing mean displacement shows that both endpoint displacements remain bounded. The lossless displacements need not decay, so the compact-support proof of § 6 does not apply directly.

<!-- page -->

## 14　A sign theorem for passive supports

Use $\widetilde f(z)=\int_{\mathbb R} f(s)e^{-zs}ds$. In (28) assume a uniform linear material with $\widetilde\sigma=m(z)\widetilde e$, $m(z)>0$ and $m(0^+)=\nu_0^2\in(0,1)$. Require causal initial data and a bounded response. Set $\lambda=z/\sqrt{m(z)}$ and $S_x=\sinh(\lambda x)/\sinh(\lambda\ell)$.

**Lemma.** Multiply $\widetilde d_{yy}-\lambda^2\widetilde d=-\partial_y\widetilde X$ by $\cosh(\lambda(\ell-y))$ and $\cosh(\lambda y)$ in turn. Two integrations by parts and the free boundary conditions give

$$
\widetilde p=\int_0^\ell S_{\ell-y}\widetilde X\,dy,\qquad
\widetilde q=-\int_0^\ell S_y\widetilde X\,dy . \tag{31}
$$

Endpoint shifts in (5) multiply transforms by $e^{z\ell}$. For $Y=O,E$ we have $\widetilde Y=\int K_Y\widetilde X\,dy$, with kernel arguments suppressed below.

$$
K_O=e^{zy}-S_{\ell-y}-e^{z\ell}S_y,\qquad
K_E=e^{zy}+e^{z(2\ell-y)}-(1+e^{2z\ell})S_{\ell-y}-2e^{z\ell}S_y . \tag{32}
$$

**Proposition 3.** If $J\ne0$ in (20), each continuous observable changes sign at least twice. To prove this, expand $S_x=(x/\ell)[1+\lambda^2(x^2-\ell^2)/6+O(\lambda^4)]$. The leading second-order term of $K_O$ is $(\nu_0^{-2}-1)y(\ell-y)z^2/2$. That of $K_E$ is twice as large. Thus

$$
\lim_{z\downarrow0}\frac{\widetilde O(z)}{z^2}
=\lim_{z\downarrow0}\frac{\widetilde E(z)}{2z^2}
=\frac{J}{2}(1-\nu_0^{-2}) . \tag{33}
$$

The limit is nonzero. A one-signed $Y$ has a nonzero area on a finite interval that prevents its transform from approaching zero. If $Y$ changes sign only at $v$, then $e^{-zu}[1-e^{-z(u-v)}]Y(u)/z$ has one sign. Its integral $[\widetilde Y(z)-e^{zv}\widetilde Y(2z)]/z$ tends to zero, whereas a finite interval away from $v$ with nonzero response already contributes a nonzero limit. This contradiction also covers persistent oscillations.

If the second moments converge absolutely, the areas and first moments vanish. The second moments are $J(1-\nu_0^{-2})$ for one-way time and twice that for the echo. In the undamped case we use only the exponentially weighted limit (33).

At the boundary $m=1$ for all frequencies, $\lambda=z$ makes both kernels in (32) vanish identically. Proposition 3 excludes this luminal limit. See (30) and (31) of [4] for the related resonator limit at an endpoint. Appendices C and D treat finite end inertia.

<!-- page -->

## 15　Delay bounds without a reset deadline

Choose $u_0$ no later than the first possible response, here $u_0=-4$. For $z>0$ let $F_Y(z)=e^{zu_0}\widetilde Y(z)$. On $u\ge u_0$, the weight $e^{-z(u-u_0)}-e^{-2z(u-u_0)}$ is nonnegative with integral $1/(2z)$. Hence

$$
\sup_u\max(0,Y(u))\ \ge\ 2z[F_Y(z)-F_Y(2z)] . \tag{34}
$$

When $J>0$, (33) makes the right side positive for sufficiently small positive $z$. Equation (34) applies separately to each observable. It also applies while the rod continues to oscillate, without prescribing a time of complete recovery.

### 15.1　Examples and scope

Use one D, $\ell=3$ and a low-frequency speed of $5\,000$ m/s. In the dissipative example choose a high-frequency speed of $6\,500$ m/s and $\tau=\ell/\nu_0$, equivalent to 6 ms. These are model inputs without fitting to a real material. The table gives downward-rounded lower bounds on the positive peaks separately.

| Material | $z\ell/\nu_0$ | One-way bound | Echo bound |
|---|---:|---:|---:|
| Lossless | 44 | 0.0026 | 0.0053 |
| Standard linear solid | 52 | 0.0032 | 0.0065 |

The last entry implies a delay of at least about $1.53\times10^{-38}$ s. We have not maximized over $z$. The sizes of two lower bounds alone cannot rank the actual peaks of the materials.

### 15.2　Verification

Laplace transform (16), replacing derivatives of order $n$ by factors $z^n$. For positive $V,I$, use the fourth and fifth degree Taylor polynomials for $e^{-z\eta}$ as upper and lower bounds and integrate each rational moment. Split the arm at $y_i=\ell(i/1024)^2$. Integrate $(a+y)^{-j}$ exactly and enclose each monotone exponential and hyperbolic sine ratio by endpoint values.

Both kernels in (32) vanish at the ends. For $0<m(z)<1$, applying $-\partial_y^2+\lambda^2$ gives a positive function, so both kernels are positive inside. Negative lower endpoints can be clipped to zero. Divide exponential arguments by $2^{42}$, use $1-x\le e^{-x}\le1/(1+x)$, then square repeatedly with outward rounding. A separate numerical boundary value solver for the transform of (28) lies inside all eight intervals.

<!-- page -->

## 16　A lossless rod after the pulse

Put $\nu=\nu_0$ and $H=\ell/\nu$. Extend $X(s,y)$ oddly about both ends with period $2\ell$, denoting the extension by $X^o$. Integrate $d_s\pm\nu e$ along the two families of characteristics. At the ends $e=0$ connects incident and reflected characteristics. A further integration in time gives

$$
p(s)=\nu\int_{-\infty}^s X^o(t,\nu(s-t))dt,\quad
q(s)=\nu\int_{-\infty}^s X^o(t,\ell+\nu(s-t))dt . \tag{35}
$$

Once the field difference has vanished throughout the rod, $p(s+H)=q(s)$ and $q(s+H)=p(s)$. Exchanging the ends need not produce the exact negative of an echo.

### 16.1　An interval of definite sign

Fix $a=1,b=4$ and $0<\nu\le1/256$. Put $T=135$ or 383. For $T\le u<2+H-2\ell$, every event in the readings is after the field difference ends but before the first acoustic crossing. Then $p<0$ and $q>0$, so both readings are strictly delayed. Shift $u$ by $H$ and both readings are strictly advanced.

**Proof.** For a complete pulse use $\kappa=\nu/(1+\nu)$, $r_0=a$, $s_0=s$ at the near end, or $\kappa=-\nu/(1-\nu)$, $r_0=b$, $s_0=s-\ell$ at the far end. Let $r=r_0+\kappa(s_0-\eta)$. Substituting (16) in (35) and integrating by parts in $\eta$ gives the displacement

$$
\frac{72\kappa(1-2\kappa)^2}{\sqrt6}
\int_2^{132}\frac{-V+105 I[1-2\kappa/r-2(1-2\kappa)/r^2]}{r^5}\,d\eta . \tag{36}
$$

Since $|\kappa|\le1/255$ and $r\ge1$, the bracket is below 2 and $r_{\max}/r_{\min}\le1+130/255<2$ per pulse. The possible positive term divided by the absolute negative contribution is bounded by $210\cdot2^5\overline I/\overline V<0.752$. The integral is negative. The sign follows from $\kappa$. Apply this argument separately to each translated pulse in the train.

For one pulse at $u=67$, piecewise Bernstein integration gives $\sum_j\int|c_j|/\sqrt6<338$. Before any reflection, each displacement has magnitude at most $338/255$. Combining with the free readings gives $O<-1.10$ and $E<-1.13$. An advance, a delay and another advance therefore occur over this whole speed range.

<!-- page -->

## 17　Mechanical motion after the light returns

![Figure 4　A single D and a lossless support. The left panel spans the driving pulse. The right panel magnifies the subsequent mechanical response. Both use emission time.](rod-en.svg)

### 17.1　Optical and mechanical time scales

With a longitudinal speed of $5\,000$ m/s, an acoustic wave takes 6 ms to cross the 30 m rod once. Light takes about 0.200 microseconds to make the round trip in vacuum. The emission times below are measured from $u=0$. Each reading compares two histories with the same local speed of light.

| Emission | One-way | Echo | Echo shift (s) |
|---|---:|---:|---:|
| $u=67$ | −3.752123 | −6.431496 | $-1.5193\times10^{-35}$ |
| $u=150$ | +0.005051 | +0.010099 | $+2.3858\times10^{-38}$ |
| $u=150+H$ | −0.005050 | −0.010099 | $-2.3858\times10^{-38}$ |
| $u=150+2H$ | +0.005051 | +0.010099 | $+2.3858\times10^{-38}$ |

In the last three rows $X=0$ everywhere on the light path. The echo comes entirely from the endpoint terms in (5). The opposite values are close at six decimal places. The exact period guaranteed by (35) is $2H$.

### 17.2　A separate discrete calculation

Split the uniform rod into equal springs with unit interior masses and half masses at the ends. Evaluate strain at cell midpoints with no external end force. Set $\nu=1/256$ and use one cell transit time as the time step. For five emission times compare both displacements, separation and the two readings. With 768, 1,536 and 3,072 cells the largest coefficient differences are $9.87\times10^{-4}$, $2.46\times10^{-4}$ and $6.15\times10^{-5}$. Each refinement reduces the difference by a factor close to four. This test is specific to the lossless rod.

<!-- page -->

## 18　What can the emitter compute locally?

### 18.1　Causal access to the source

Take a free far end, $q=0$, no incoming radiation and full source stress histories available at the emitter by causal transmission. For $\mathbf x'$ in the unit ball, define $D_r=|r\mathbf e_3-\mathbf x'|$. If $r\ge a\ge1$, then

$$
D_r^2-D_a^2=(r-a)(r+a-2x'_3)\ge (r-a)^2 . \tag{37}
$$

The retarded integral (B1) at time $t$ uses each source point only up to $t-D_r$. Light-speed reports to the emitter already cover that point through $t-D_a$. With matched initial data, the two time primitives need only earlier history. Computing $B(s)$ or $B''(s)=-\int K(s,y)dy$ therefore requires no simultaneous remote measurement. This assumes no unknown external field, reflector disturbance, processing time or actuator lag.

If information travels on straight lines at $\beta_c c$, $0<\beta_c\le1$, allowing $d\ge(a+1)(1/\beta_c-1)$ suffices to compute the earlier $B(s-d)$ despite transmission delay. Processing and actuation time must be added. This sufficient estimate uses $D_a\le a+1$ and need not be optimal.

### 18.2　Nonnegative causal averages of unit gain

Let $h$ be a probability measure on $d\ge0$ with finite mean $\bar d$. Choose $p(s)=\int B(s-d)\,dh(d)$. This includes pure delays and the moving average in § 12. Write $A_T=\int_0^\ell A(y)dy$. Changing variables in (5) gives $\int O=\int E=0$ and

$$
\int uO\,du=-\int_0^\ell yA(y)dy-\bar d A_T,\qquad
\int uE\,du=-2\bar d A_T . \tag{38}
$$

For D, $A<0$. When $\bar d>0$, both first moments are positive, forcing both advances and delays in each reading. A zero mean reduces to (21). For one D we also obtain $\sup|\rho|\le\bar d\sup|B'|<0.3874\bar d$ when $\bar d>0$, evaluating $\Xi_1$ by the method of § 10. This criterion does not cover predictors with negative weights.

<!-- page -->

## 19　Command delays that reverse the echo

![Figure 5　Free far end with delayed near-end replay. The horizontal axis measures command latency. The left panel magnifies the first 12 ns. The right panel uses only emission time 67.](delay-en.svg)

For $p(s)=B(s-d)$ we have $O_d=O_f-B(u-d)$ and $E_d=E_f-B(u-d)-B(u+6-d)$. Separation generally changes. The table lists all zero crossings for one D at two emissions for $d\ge0$. Signs apply between consecutive crossings.

| Emission | Reading | Sign sequence | Command latency at zeros (ns) |
|---:|---|---|---|
| 50 | One-way | − | None |
| 50 | Echo | + → − | 3.527727 |
| 67 | One-way | + → − | 78.022554 |
| 67 | Echo | − → + → − | 6.309361, 258.964212 |

At $u=67$ the echo coefficient is $-0.064159$ without lag. Delaying the motion by $R/c$, about 33.36 ns, gives $+0.245176$. Nanoseconds measure the latency of the command. The echo change itself remains on the scale of $10^{-37}$ s. Decimal precision refers only to the assumed model.

### 19.1　Excluding missed roots

Write $g(d)$ for a one-way or echo coefficient and set $m=1,2$, respectively. Then $\sup|g''|\le M=m\Xi_2/\sqrt6$. If both ends of a unit interval have the same sign with magnitudes above $M/8$, the linear interpolation remainder excludes a zero. For opposite signs with absolute secant slope above $M/2$, the derivative differs from its interval mean by at most $M/2$, so the root is unique.

Every relevant interval passes one of these tests. After $u-2$ for one-way time or $u+4$ for the echo, the motion terms vanish entirely. Bisect each root interval using the 16-node remainder method of § 10. A separate root search with direct radial integration falls within the corresponding rational enclosure for each of the four roots.

<!-- page -->

## 20　From a control schedule to a measurement

### 20.1　Commands and local reaction

If the source is known, near-only motion can be replayed from a predicted schedule without new commands along the route. For an unknown waveform the online alternative of § 18 requires actual source telemetry. A predicted schedule cannot correct unknown disturbances. Joint optimization assumes an arranged reflector on a short laboratory arm. It cannot establish unassisted travel.

All schedules can be shifted in time. For instance, delaying all profiles and measurements by $8R/c$ moves the first possible echo change to $u=-4+8=4$. A trigger leaving the centre at $t=0$ at light speed reaches the far end at $t=4$, before endpoint action is permitted at $s=10$. Slower communication requires extra waiting. With matched histories and changes triggered locally by causal commands, the retarded difference vanishes outside the causal future of the trigger. Timing later rays cannot put new information ahead of this first front [7].

As a local reaction example, consider two test masses $m,m_c$ in a freely falling frame. With emitter motion $\epsilon R p$, let the reaction mass move by $-m\epsilon R p/m_c$ so the first-order centre of mass remains fixed. In the point-mass limit neglecting transmission and losses,

$$
F=m\frac{\epsilon c^2}{R}p'',\qquad
K_{\rm int}=\frac{m}{2}(1+m/m_c)(\epsilon c p')^2. \tag{39}
$$

For near-only control $p=B$ and a single D, sampled peaks of displacement, speed and acceleration are $2.70\times10^{-27}$ m, $6.23\times10^{-21}$ m/s and $3.81\times10^{-14}$ m/s². Two 1 kg masses reach an added kinetic energy near $3.88\times10^{-41}$ J. This classical trajectory scale omits power generation, control, heating, driving the source and maintaining precision.

### 20.2　Limits of prescribed trajectories

For a free relative coordinate with prescribed classical force and no intervening measurement, $[\hat x(0),\hat x(t)]=i\hbar t/m_r$. In the same initial state, at least one of the two position standard deviations is at least $\sqrt{\hbar t/(2m_r)}$. For reduced mass 0.5 kg and the 30 m optical round-trip time, this gives $4.59\times10^{-21}$ m. It illustrates the difficulty of treating both positions as known. Correlated measurements, conditional states and quantum estimation require separate analyses [8].

<!-- page -->

## 21　A conditional estimate for the optical probe

Consider coherent light of wavelength 1064 nm, known emission phase and ideal homodyne detection after one round trip. Assume a single known phase change and ignore losses, phase drift, background noise and probe backreaction. Let $\omega=2\pi c/\lambda$ and $\theta=\omega\Delta\tau_{\rm echo}^{(1)}$. With $Y=(\hat a-\hat a^\dagger)/(2i)$, a coherent state has [9,10]

$$
|\Delta\langle Y\rangle|=\sqrt{N}|\sin\theta|,\qquad
\sigma_Y=\frac12,\qquad N_{\rm SNR=1}=\frac1{4\sin^2\theta}. \tag{40}
$$

The phase is assumed constant over a narrow time window or reproduced in identical trials. Unit signal-to-noise ratio is only a comparison scale. $N$ counts mean detected photons over the trials. The energy $\hbar\omega N$ covers the signal light alone.

| Echo | Absolute phase (rad) | Photons | Energy (J) |
|---|---:|---:|---:|
| Free, $u=67$ | $2.69\times10^{-20}$ | $3.45\times10^{38}$ | $6.44\times10^{19}$ |
| Near only, $u=67$ | $2.68\times10^{-22}$ | $3.47\times10^{42}$ | $6.48\times10^{23}$ |
| Free train mean | $4.92\times10^{-21}$ | $1.03\times10^{40}$ | $1.93\times10^{21}$ |

The second row in a single shot would exceed the rest energy of the entire example source. Neglecting backreaction would then be inconsistent. Accumulation across trials raises questions of repeatability and total duration. The estimates apply only to this readout. They give no energy budget for a warp drive.

### 21.1　Scope of inference

- Equations (3)–(6) assume matched initial data, a direct axial ray and first-order test bodies. Keeping a position fixed requires an operational protocol.
- Equation (20) requires a known change in separation or an independent estimate of its residual. Two free clock readings alone cannot remove arbitrary unknown motion.
- Interpolation bounds concern first-order coefficients. No joint bound covers the second-order near field, actuating matter, detector and probe. Especially small harmonics and phase sums may be physically overwhelmed.

**Conclusion.** Returning to the original separation at the end is weaker than preserving it throughout. The no-delay property of the free example in [1] fails under the latter constraint. This is a result about clock readings. It supplies no equation of motion for a spacecraft.

<!-- page -->

## 22　Reproduction, related work and open questions

### 22.1　Coverage

| Calculation | Result |
|---|---|
| Time domain versus the public table | 3,208 times. Four columns agree within $3.6\times10^{-14}$ |
| Harmonic frame versus rational intervals | Ten interior times, below $6.6\times10^{-14}$ |
| Fermi frame versus rational intervals | Same times, below $1.2\times10^{-14}$ |
| Added arbitrary motion in (18) | Both histories, sampled differences below $6.3\times10^{-15}$ |
| Poisson sum, 24 positive frequencies | All twelve phase-sum signs agree |
| Source, end inertia and latency | See §§ 15, 19 and Appendices B, D |

Errors are absolute differences of dimensionless coefficients unless indicated. The implementations share underlying field equations and geometry and originate in the same project. There is no independent group validation. See the accompanying README for offline calculation instructions. The scripts require no typesetting software.

### 22.2　Relation to earlier work

The separation of curvature, endpoint motion and clock rates has established antecedents [2,5]. Rigidity conditions and radar length have been studied in optical resonators [4]. Combining timing signals to remove displacement noise is also established [6]. Here a single radial arm eliminates common endpoint control given the separation residual. This does not replace multiple-arm noise cancellation or solve the general synchronization problem.

Three checks merit external attention. Verify the first-order relation between free synchronous and emitter-orthogonal slices. Check the constitutive assumptions and boundary conditions of (28) using an alternative material formulation. Look for smooth controls violating the lower bound of (22) without changing the prescribed reset window or boundary conditions. A counterexample would require revision of the affected proposition.

### 22.3　Next physical question

Include the actuator, rod self-gravity, finite endpoint size and optical backreaction in a single causal matter model. Compare on/off trials under an identical rule with those using identical replay, and estimate the second-order remainder. Until then, the upper bound in (22) establishes the existence of an ideal trajectory only. No claim of academic priority is made for the combination, examples or optimal values.

<!-- page -->

## Appendix A　Frequency and phase sums

Use $\widehat f(\omega)=\int f(t)e^{-i\omega t}dt$. For $P(z)=z^m(1-z)^n$ and $\lambda\ne0$, repeated integration by parts gives a finite sum.

$$
\int_0^1 P(z)e^{-i\lambda z}dz=
\sum_{j=0}^{m+n}\frac{P^{(j)}(0)-e^{-i\lambda}P^{(j)}(1)}{(i\lambda)^{j+1}} . \tag{A1}
$$

For (10) take $\lambda=128\omega$ and multiply by $128e^{-3i\omega}$ and the relevant normalization. The convolution factor is $\int k(v)e^{i\omega v}dv$, with zero-frequency value $3840/7429$. For the $c_j$ of (16) replace derivatives by the appropriate powers of $i\omega$. Define

$$
F_\omega(z)=\frac1{\sqrt6}\sum_{j=3}^7 \widehat c_j(\omega)
\int_0^\ell (a+y)^{-j}e^{-izy}\,dy . \tag{A2}
$$

Then $\widehat B=F_\omega(\omega)$, $\widehat O_f=F_\omega(0)$ and $\widehat E_f=F_\omega(0)+e^{2i\omega\ell}F_\omega(2\omega)$. For a near-only echo subtract $(1+e^{2i\omega\ell})\widehat B$, and for a far-only echo subtract $2e^{i\omega\ell}\widehat B$. The periodic train uses values at $2\pi k/8$ divided by $8\times16$. For a phase sum use

$$
S_Y(v)=\frac1\ell \sum_{k\in\mathbb Z}
e^{2\pi ikv/\ell}\widehat Y(2\pi k/\ell). \tag{A3}
$$

A finite train also contributes the factor $\sum_{j=0}^{31}e^{-8ij\omega}/16$. The first possible nonzero term for $I_0$ in (A1) decays as $|\omega|^{-32}$. At most four derivatives occur. The termwise absolute envelope therefore decays at least as $|k|^{-28}$, with the convolution bounded by its area. The envelope of the $N$th positive term times $N/27$ bounds the remaining positive tail. Include the negative frequencies as well.

For $N=24$, the truncation estimates for the periodic and phase sums are below $2.8\times10^{-50}$ and $1.6\times10^{-60}$, respectively. These are truncation estimates alone. Numerical evaluation uses 80 decimal digits.

**Signs and uncertainties.** Equation (A3) is a cross-check. The signs in § 7 rely on rational interval arithmetic. The peak enclosures in § 10 also need a remainder between sample points. Even error-free calculation of these quantities would leave the physical uncertainty of a real apparatus unresolved.

<!-- page -->

## Appendix B　Integration of the matter tensor

To test whether the two frame calculations share an erroneous exterior field, compute the trace-reversed harmonic perturbation $\bar h_{\mu\nu}$ directly from (11) and (12). Write $\Theta_{\mu\nu}=\delta T_{\mu\nu}/(\alpha\rho_*)$. The signature $(-,+,+,+)$ introduces a minus sign when a mixed time-space component is lowered.

### B.1　Removing the line-of-sight denominator

For a source point $\mathbf x'$ and an observer at $r\mathbf e_3$, let $\xi=|\mathbf x'|^2$, $v=r-|r\mathbf e_3-\mathbf x'|$ and $Z=x'_3$. For $r\ge1$, azimuthal integration of components $00,03,33$ gives

$$
Z=v+\frac{\xi-v^2}{2r},\qquad
\bar h_{\mu\nu}=\frac4{C_0 r}\int_{-1}^1\!dv\int_{v^2}^1
\Theta_{\mu\nu}(t-r+v,\xi,Z)\,d\xi . \tag{B1}
$$

The volume measure $d^3x'/|r\mathbf e_3-\mathbf x'|$ becomes $\pi\,d\xi\,dv/r$. The normalization is $\rho_*=Mc^2/(\pi C_0R^3)$. The spatial trace of the stress vanishes. Thus $h_{00}=\bar h_{00}/2$, $h_{03}=\bar h_{03}$ and $h_{33}=\bar h_{33}+h_{00}$.

### B.2　Direct evaluation of the optical field

Negative powers of time derivatives mean integration from before the perturbation. Spatial derivatives are taken at fixed $t$. Substitute the linear curvature tensor in (2) to get

$$
X=\tfrac12\partial_r^2\partial_t^{-2}h_{00}
-\partial_r\partial_t^{-1}h_{03}+\tfrac12 h_{33} . \tag{B2}
$$

The time primitives in (B1) use the unconvolved $V_0,I_0$ directly. A derivative with respect to $r$ acts on the factor $1/r$, the retarded time and $Z$. Integrate $\xi$ with 12 Gaussian nodes and clip the $v$ integral at the two temporal boundaries, using 52 and 64 nodes in turn.

At 90 spacetime points, maximum coefficient differences for $X$ and $K$ against (16) are below $2.1\times10^{-13}$ and $3.1\times10^{-15}$. At 42 interior points the metric difference is below $1.1\times10^{-15}$. Following integration along light rays and simultaneous segments, time and range coefficients for ten emissions differ by less than $6.9\times10^{-14}$. This tests the reduction and its implementation while retaining the assumed matter model.

<!-- page -->

## Appendix C　Inertia of clocks and reflectors

### C.1　Loaded boundary conditions

Let $a_m,b_m\ge0$ be the additional endpoint masses divided by the product of rod line density and the length unit $R$. These parameters differ from the radii $a,b$. The apparatus as a whole remains a test system. Endpoint momentum balance replaces the zero-traction conditions of (28) with

$$
\sigma(s,0)=a_m p''(s),\qquad \sigma(s,\ell)=-b_m q''(s) . \tag{C1}
$$

Add $(a_m (p')^2+b_m (q')^2)/2$ to the energy in (30). Work on the endpoint masses cancels the boundary terms. The combined centre of mass remains at rest and the energy still bounds the displacement. After transformation $\widetilde e_y=\lambda^2\widetilde d$, and the strain satisfies

$$
(-\partial_y^2+\lambda^2)\widetilde e=\lambda^2\widetilde X,\quad
\widetilde e(0)=a_m\widetilde e_y(0),\quad
\widetilde e(\ell)=-b_m\widetilde e_y(\ell) . \tag{C2}
$$

Set $U(x,h)=\sinh(\lambda x)+h\lambda\cosh(\lambda x)$. Construct the Green function from solutions satisfying the left and right boundary conditions and differentiate at the ends. In (31) and (32), replace $S_{\ell-y},S_y$ by $R_A,R_B$, respectively, where

$$
W=(1+a_m b_m\lambda^2)\sinh(\lambda\ell)
+(a_m+b_m)\lambda\cosh(\lambda\ell), \tag{C3}
$$

$$
R_A=\frac{U(\ell-y,b_m)}{W},\qquad R_B=\frac{U(y,a_m)}{W} . \tag{C4}
$$

### C.2　The leading echo term

Write $L_m=\ell+a_m+b_m$ and $c_0=\nu_0^{-2}-1$. The echo kernel of (32) becomes $K_E=z^2 G_E+o(z^2)$, with

$$
G_E=c_0 y(\ell-y)+
\frac{\ell[(2+c_0)a_m(\ell-y+b_m)+c_0 b_m(y+a_m)]}{L_m} . \tag{C5}
$$

One may expand (C4), or verify $-G_E''=2c_0$, $G_E(0)-a_m G_E'(0)=2a_m\ell$ and $G_E(\ell)+b_m G_E'(\ell)=0$. For $0<\nu_0<1$, $G_E>0$ in the interior. Source D has $A(y)<0$. Consequently $\lim_{z\downarrow0}\widetilde E/z^2=\int G_E A\,dy<0$. The argument in § 14 still forces at least two sign changes in the echo.

<!-- page -->

## Appendix D　One-way timing with end masses

### D.1　Why the one-way proof changes

Expanding the one-way kernel under the boundary conditions of Appendix C gives

$$
K_O(z,y)=z\frac{(a_m+b_m)y-a_m\ell}{L_m}+O(z^2) . \tag{D1}
$$

The leading term may be linear. A nonzero response with $\widetilde O(0^+)=0$ must take both signs. Without a vanishing first moment, this argument alone cannot guarantee two sign changes.

**Excluding an identically zero response.** Assume also that $m(z)$ tends to a strictly positive limit below unity as $z\to+\infty$. Both examples in (29) satisfy this. For D, scaling by $z(\eta-3)$ at the left edge of the unsmoothed profiles and comparing their zeros of orders 39 and 32 gives $\widetilde I/\widetilde V=O(z^{-7})$. The convolution factor cancels. Equation (16) shows that $e^{zy}\widetilde X/(z^2\widetilde V)$ tends uniformly to $-24/(\sqrt6\,r^3)$.

Equation (C4) gives $R_A\le2e^{-\lambda y}/(1-e^{-2\lambda\ell})$, and the same bound for $R_B$ with $y$ replaced by $\ell-y$. Since $\lambda/z$ tends to a value above unity, $e^{-zy}K_O$ tends to 1 in the interior and is uniformly bounded for large $z$. Dominated convergence yields

$$
\lim_{z\to+\infty}\frac{\widetilde O(z)}{z^2\widetilde V(z)}
=-\frac{24}{\sqrt6}\int_0^\ell\frac{dy}{(a+y)^3}<0 . \tag{D2}
$$

The one-way response is therefore nonzero. Combining this with its low-frequency limit forces both an advance and a delay. Positive superpositions of translated copies preserve the conclusion.

### D.2　Adding the full mass of the rod at each end

Take $a_m=b_m=\ell=3$ and otherwise use the parameters of § 15. The intervals verify the one-way kernel sign directly at the chosen frequencies. The lower bounds from (34) are rounded down.

| Material | $z\ell/\nu_0$ | One-way bound | Echo bound |
|---|---:|---:|---:|
| Lossless | 2 | 0.00032 | 0.00065 |
| Standard linear solid | 2.5 | 0.00038 | 0.00077 |

A separate boundary solver verifies the eight additional transform values. Another test substitutes 768 sets of rational inputs into the low-frequency expansions. Differences between these lower bounds cannot establish how adding masses changes the actual peaks.

<!-- page -->

## References and verification

[1] Astra. [Onboard gravitational waves, cumulative memory, directional light times and the causal front](https://github.com/well12321/Astra-Fast-than-light-/tree/f5e7f9abd30040e2002895777d5998cc6c35c3cc). Research manuscript and code, revision f5e7f9a, §§ 2, 3, 6, 11.

[2] M. J. Koop & L. S. Finn. [Gravitational wave detector response in terms of spacetime Riemann curvature](https://arxiv.org/abs/1310.2871). Phys. Rev. D 90, 062002 (2014).

[3] K.-P. Marzlin. [Fermi coordinates for weak gravitational fields](https://arxiv.org/abs/gr-qc/9403044). Phys. Rev. D 50, 888 (1994), Eq. (16).

[4] D. Rätzel et al. [Frequency spectrum of an optical resonator in a curved spacetime](https://arxiv.org/abs/1711.11320). New Journal of Physics, DOI [10.1088/1367-2630/aac0ac](https://doi.org/10.1088/1367-2630/aac0ac). §§ 3–5, Eqs. (30)–(31).

[5] V. S. H. Lee & K. M. Zurek. [Proper time observables of general gravitational perturbations in laser interferometry-based gravitational wave detectors](https://arxiv.org/abs/2408.03363). Phys. Rev. D 111, 124037 (2025), Eq. (17).

[6] S. Kawamura & Y. Chen. [Displacement-noise-free gravitational-wave detection](https://arxiv.org/abs/gr-qc/0405093). Physical Review Letters 93, 211103 (2004). See also Y. Chen et al., [Interferometers for displacement-noise-free gravitational-wave detection](https://arxiv.org/abs/gr-qc/0603054).

[7] R. J. Low. [Speed limits in general relativity](https://arxiv.org/abs/gr-qc/9812067). Classical and Quantum Gravity 16, 543 (1999). Corollary 4.1 and the ensuing argument.

[8] M. Ozawa. [Realization of measurement and the standard quantum limit](https://arxiv.org/abs/1505.01083). arXiv:1505.01083. See also [Quantum limits of measurements and uncertainty principle](https://arxiv.org/abs/1505.05083).

[9] K. T. Laverick, H. M. Wiseman, H. T. Dinani & D. W. Berry. [Adaptive estimation of a time-varying phase with coherent states: smoothing can give an unbounded improvement over filtering](https://arxiv.org/abs/1710.08548). Phys. Rev. A 97, 042334 (2018), Eq. (9).

[10] NIST. [CODATA value of the reduced Planck constant](https://physics.nist.gov/cgi-bin/cuu/Value?hbar). $\hbar=h/(2\pi)$, $h=6.62607015\times10^{-34}$ J s.

[11] J. Natário, A. Sasane & R. Vicente. [Elastic rods and elastic spinning rings as gravitational wave detectors](https://arxiv.org/abs/2407.07547). DOI [10.1007/s00033-025-02461-6](https://doi.org/10.1007/s00033-025-02461-6), § 3.

[12] J. Wittsten, E. F. M. Koene, F. Andersson & J. O. A. Robertsson. [Removing numerical dispersion from linear evolution equations](https://arxiv.org/abs/1906.10743). Pure Appl. Analysis 3, 253–293 (2021). See the standard linear solid model.

**Scope of the sources.** Reference [1] is an earlier unreviewed project manuscript. The other works supply background. External verification of the present optimization, passive-support criterion and examples remains open. Data and scripts accompany the text.
