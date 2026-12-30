# Echo bounds for local sources with delayed control

### How mass concentration affects a round-trip clock reading

**Abstract**　We compare two conserved stress histories satisfying the dominant energy condition in first-order perturbation theory about Minkowski space. The source stays inside a ball of radius $R$. It need not be spherical, slowly varying or drawn from a particular waveform family. A clock near the source times a round trip to a freely falling reflector.

When the perturbation of the simultaneous separation is cancelled, the echo difference is a weighted integral of curvature during a single flight. This gives a bound independent of the time since activation. At the surface of the ball, fixed total energy alone gives no uniform bound on the normalized coefficient. We exhibit positive-energy configurations that concentrate matter next to the clock.

**Results**　Let $d$ be the gap between clock and ball divided by $R$. The middle column gives the order of the worst absolute response at fixed arm length and emission time in our examples and bounds. At the surface the last column assumes a uniform spatial $L^p$ bound on energy density at each time.

| Emitter protocol | As $d\downarrow0$ | Sufficient at the surface |
|---|---:|---:|
| Exact separation control | $d^{-1}$ | $p>3/2$ |
| Free fall | $d^{-2}$ | $p>3$ |
| Replay with a fixed positive lag | $d^{-2}$ | $p>3$ |

Examples defeat each endpoint exponent. Linear extrapolation from two old records cancels the leading dependence on accumulated velocity. An unannounced change gives a lower bound for every rule subject to the specified information delay.

> **Scope**　The observable is the echo of a later pulse. The bounds apply to a first derivative in gravitational strength. Both endpoints are test bodies. The paper supplies no closed model of a material controller, propulsion system or measurement apparatus.

<!-- page -->

## 1　Geometry, clocks and commands

Use $R,R/c$ as units and signature $(-,+,+,+)$. Both histories have total energy $\mathcal E$. In a common rest frame each symmetric stress tensor $\mathcal T$, measured in units of $\mathcal E/R^3$, is at least $C^3$, supported in the unit ball, conserved on the flat background and subject to the dominant energy condition. Total momentum vanishes and $\int\rho\,d^3x=1$. The histories agree for $t\le0$. Use the retarded solution with no incoming free field. Delays have positive sign.

$$
\mu=\frac{G\mathcal E}{Rc^4},\qquad Y=\frac{c^5}{G\mathcal E}\Delta\tau_{\rm echo}^{(1)},\qquad g_{\alpha\beta}^{(1)}=\mu h_{\alpha\beta}. \tag{1}
$$

Here $g^{(1)}$ denotes the first-order metric difference. We factor out $\mu$ but retain the source amplitude removed in the main paper. The endpoints start at radii $a=1+d$ and $b=a+L$ on the positive $z$ axis, with $d\ge0$, $L>0$. Emission and return have unperturbed times $T\ge0$, $H=T+2L$. Match the initial clocks, emit at the same proper time and reflect instantly at the far end [1].

Put $y=r-a$. In synchronous coordinates of initially comoving geodesics, the radial spatial metric changes by $2\mu X(t,y)$, with $X,X_t$ initially zero. The radial curvature difference divided by $\mu$ is

$$
K=\partial_t\partial_r h_{0z}-\frac12(\partial_r^2h_{00}+\partial_t^2h_{zz})=-\partial_t^2 X,\qquad B(t)=\int_0^L X(t,y)\,dy . \tag{2}
$$

Transverse displacements and ray bending give no first variation of the straight background length. With extra near-end displacement $\mu p(t)$ along the axis, the test-clock calculation in the main paper yields

$$
Y_f=\int_0^L[X(T+y,y)+X(H-y,y)]\,dy,\qquad Y[p]=Y_f-p(T)-p(H). \tag{3}
$$

The separation changes by $\mu(B-p)$. We aim to match the two histories in simultaneous length. Denote ideal compensation, delayed replay and linear extrapolation by

$$
Y_c=Y[B],\qquad Y_\tau=Y[B(t-\tau)],\qquad Y_{\rm lin}=Y[2B(t-\tau)-B(t-2\tau)]. \tag{4}
$$

<!-- page -->

## 2　How much of the past affects an echo

Subtract $B(T)+B(H)$ in (3). At each $y$ the remaining four values of $X$ form the negative of a mixed finite difference with steps $y$ and $2L-y$. Since $K=-X_{tt}$,

$$
Y_c=\int_0^Ldy\int_0^ydv\int_0^{2L-y}dw\,K(T+v+w,a+y). \tag{5}
$$

Grouping the two integration variables by their sum gives a nonnegative weight,

$$
Y_c=\int_0^{2L}dv\int_0^Ldy\,\min(y,\omega(v))K(T+v,a+y),\qquad\omega(v)=\min(v,2L-v). \tag{6}
$$

Thus ideal compensation gives zero echo difference whenever the radial curvature difference vanishes during this flight, even with earlier displacement or velocity memory. A constant $K$ gives $Y_c=2L^3K/3$. An arbitrary field obeys $|Y_c|\le2L^3\sup|K|/3$. The endpoint protocol matters [2,3].

### Moving derivatives onto the weight

In the next two equations a time argument $v$ stands for $T+v$. Set $\sigma=\omega'(v)=\pm1$ and $k=(1,\sigma\mathbf e_z)$. Its value at the turn is immaterial. Integrating (2) by parts gives

$$
2Y_c=\int_0^{2L}\left[h_{kk}(v,a+\omega)-h_{00}(v,a)-2\sigma h_{0z}(v,b)-\omega\partial_b h_{00}(v,b)\right]dv-Z . \tag{7}
$$

$$
Z=\int_a^b[h_{zz}(0,r)+h_{zz}(2L,r)]\,dr . \tag{8}
$$

The spatial derivative of the weight is one on $0<y<\omega$ and zero elsewhere. Integrating the $h_{00,rr}$ term twice gives the far derivative, the near clock and the value on the ray. Changes of time slope at $v=y$ and $2L-y$ produce $h_{zz}$ on the ray and the two subtracted spatial slices. The mixed derivative contributes $2\sigma$ times the difference of $h_{0z}$ on the ray and at the far end.

Equation (7) equals (6) in every linear gauge. A pure coordinate change must give zero in the sum, even if the individual terms are large.

<!-- page -->

## 3　Direct bounds with a density envelope

Set $D_r=|r\mathbf e_z-\mathbf x|$, $\boldsymbol{\nu}=(r\mathbf e_z-\mathbf x)/D_r$. In harmonic gauge use the retarded field [4]. Let $\Delta$ subtract the reference from the intervention. Write $\mathcal T^{00}=\rho,\mathcal T^{0i}=j_i,\mathcal T^{ij}=P_{ij}$ in each history.

$$
S_{\alpha\beta}=\mathcal T_{\alpha\beta}-\tfrac{1}{2}\eta_{\alpha\beta}\mathcal T^\gamma{}_\gamma,\qquad h_{\alpha\beta}=4\int\frac{\Delta S_{\alpha\beta}(t-D_r,\mathbf x)}{D_r}\,d^3x . \tag{9}
$$

The dominant energy condition implies nonnegative contraction with any two future causal vectors [5]. Use the time basis and both axial null signs, with $S_{00}=(\rho+\mathrm{tr}P)/2$, to obtain

$$
|j_i|,\,|P_{ij}|\le\rho,\qquad -\rho\le S_{00},S_{zz}\le2\rho,\qquad0\le\mathcal T_{kk}\le4\rho . \tag{10}
$$

Denote the integrated far terms in (7) by $\mathcal F$. Differentiate the kernel and integrate the source time derivative against $\omega$, which vanishes at both ends. The source time in the result is $T+v-D_b$.

$$
\mathcal F=4\int_0^{2L}dv\int\frac{d^3x}{D_b}\left[2\sigma\Delta j_z+\nu_z\left(\frac{\omega}{D_b}-\sigma\right)\Delta S_{00}\right] . \tag{11}
$$

Suppose $\rho\le\kappa f(\mathbf x)$ in both histories, with $f$ nonnegative, radial, supported in the unit ball and of unit integral. Then $\int f/D_r=1/r$. At any point $|\Delta\mathcal T_{kk}|\le4\kappa f$ and both trace-reversed diagonal differences are bounded by $3\kappa f$. Pair $v$ with $2L-v$. Since $0\le\omega/D_b\le1$, the two values of $|\omega/D_b-\sigma|$ sum to 2. Hence

$$
|Y_c|\le \kappa\left[28\log\frac ba+12\frac La+28\frac Lb\right] . \tag{12}
$$

A bound on the actual change gives a second estimate, using the Euclidean operator norm.

$$
|\Delta\rho|+2|\Delta\mathbf j|+\|\Delta P\|_{\rm op}\le\zeta f\quad\Longrightarrow\quad |Y_c|\le\zeta\left[10\log\frac ba+6\frac La+8\frac Lb\right] . \tag{13}
$$

Indeed $|\Delta\mathcal T_{kk}|\le\zeta f$ and $|\Delta S_{00}|,|\Delta S_{zz}|\le1.5\zeta f$. For $x=\omega/D_b$, the sum of the two absolute brackets in (11), in units of $\zeta f$, is at most $\max(1,1.5(1-x))+1.5(1+x)\le4$.

<!-- page -->

## 4　Bounds from local energy concentration

Take the largest fraction of energy in a ball about the unperturbed emitter, maximizing over both histories and all times. Define

$$
m(s)=\sup_{i,t}\int_{D_a\le s}\rho_i(t,\mathbf x)\,d^3x,\qquad P_j=\int_0^\infty\frac{j\,m(s)}{s^{j+1}}\,ds\quad(j=1,2). \tag{14}
$$

At a common time and $r\ge a$ we have $D_r\ge D_a$. Express $D_r^{-j}$ as an integral of layers from $D_r$ to infinity. This gives $\int\rho D_r^{-j}\,d^3x\le P_j$. A positive gap gives $P_j\le d^{-j}$ without a pointwise density bound.

Suppose $\|\rho_i\|_{L^p}\le M_p$ on each slice. By Hölder's inequality with $C=M_p(4\pi/3)^{1-1/p}$, splitting the integral at $s=C^{-1/\alpha}$ yields

$$
m(s)\le\min(1,Cs^\alpha),\quad\alpha=3(1-1/p),\qquad P_j\le\frac{\alpha}{\alpha-j}C^{j/\alpha}\quad(\alpha>j). \tag{15}
$$

A uniform bound on $P_1$ follows for $p>3/2$, and on $P_2$ for $p>3$. These are spatial norms at a common time. The density on a retarded surface cannot simply be integrated as a simultaneous mass.

### Proposition 1　Estimates for arbitrary allowed histories

For $0\le\tau\le1$ the following bounds apply to (3) and (4). The constants facilitate verification and have not been optimized.

$$
W=2L+2,\quad U=8(\sqrt L+\sqrt{L+1})^2+6W,\quad C_c=U+24W+24b . \tag{16}
$$

$$
|Y_c|\le C_c P_1,\qquad |Y_f|\le (U+56H)P_1+12H^2P_2 . \tag{17}
$$

$$
|Y_\tau|\le (C_c+56H+48b)P_1+24\tau H P_2 . \tag{18}
$$

$$
|Y_{\rm lin}|\le[C_c+64(H+\tau)+96b]P_1+64\tau^2P_2 . \tag{19}
$$

The bound under ideal compensation contains no $H$. The three other estimates use a finite observation horizon. Lag and accumulated history enter the two control rules differently.

<!-- page -->

## 5　Concentration on a retarded surface

Fix a history and a direction $\sigma$. Define a conserved current, its flux density on a past light cone and the rate of change of retarded time along the ray,

$$
J^\alpha=\mathcal T^{\alpha0}-\sigma\mathcal T^{\alpha z},\qquad A=J^0-\boldsymbol{\nu}\cdot\mathbf{J},\qquad\theta=1-\sigma\nu_z . \tag{20}
$$

The dominant energy condition makes $J$ future causal or zero, with $J^0\le2\rho$. Apply the divergence theorem to the past cone of $(t,r\mathbf e_z)$ cut at time $t-s$. The graph $t-D_r$ has spatial gradient $\boldsymbol{\nu}$. Excise the vertex and take the limit. This gives

$$
\int_{D_r\le s} A(t-D_r,\mathbf x)\,d^3x=\int_{D_r\le s}J^0(t-s,\mathbf x)\,d^3x\le2m(s). \tag{21}
$$

It follows that $\int A/D_r\le2P_1$. Resolve $\mathbf J$ along $\boldsymbol{\nu}$ and its orthogonal plane. Since $|\mathbf J|\le J^0$, the transverse magnitude is at most $\sqrt{2AJ^0}$. Use $1-\nu_z^2\le2\theta$ to get

$$
\mathcal T_{kk}=J^0-\sigma J^z\le(\sqrt A+\sqrt{\theta J^0})^2 . \tag{22}
$$

Follow the round trip with $r=a+\omega(v)$. At each source point $s=T+v-D_r$ is nondecreasing and $ds=\theta\,dv$. The image lies in $[T-a-1,H-a+1]$, of width $W$. Both legs share one monotone map. Flat portions carry zero weight. The current switches direction at reflection, but $J^0\le2\rho$ throughout. Thus

$$
\int dv\int\frac{A}{D_r}\,d^3x\le4LP_1,\qquad \int dv\int\frac{\theta J^0}{D_r}\,d^3x\le2WP_1 . \tag{23}
$$

Apply Cauchy–Schwarz to the cross term in (22). The result for one history is

$$
\int_0^{2L}dv\int\frac{\mathcal T_{kk}(T+v-D_r,\mathbf x)}{D_r}\,d^3x\le4(\sqrt L+\sqrt{L+1})^2 P_1 . \tag{24}
$$

Each ray integral is nonnegative, so the absolute difference obeys the same upper bound. Replacing the retarded density integral by total energy would miss the flux factor in (21).

<!-- page -->

## 6　Spatial slices, endpoints and free motion

At the emitter the elapsed source-time range after changing variables spans at most $W$. Equation (10) gives $\tfrac12|\int h_{00}dv|\le6WP_1$. Together with (24) this gives $UP_1$. In (11), $|\omega/D_b-\sigma|\le2$. The absolute bracket for a single history is at most six times its density. For the difference $|\mathcal F|/2\le24WP_1$.

On a spatial slice change variables to $s=D_r$, so $dr/D_r=ds/(r-x_z)$. Since $2r(r-x_z)=D_r^2+r^2-|\mathbf x|^2\ge D_r^2$, we have

$$
\int_a^bdr\int \frac{\rho(t-D_r,\mathbf x)}{D_r}\,d^3x\le\int_0^\infty\frac{2b\,m(s)}{s^2}ds=2bP_1. \tag{25}
$$

Here $D_a\le s$ and every source point in one layer is evaluated at the same $t-s$. Using $S_{zz}\in[-\rho,2\rho]$ gives $|Z|/2\le24bP_1$ for (8). This proves the first estimate in (17). At the surface one can use a limit from $a>1$ or omit the measure-zero vertex in the integrals.

### Free clocks

Let $\xi_r$ denote the axial displacement coefficient of a free endpoint in harmonic coordinates, with initially vanishing position and velocity differences. Ray propagation, emitter clock rate and endpoint motion give

$$
2Y_f=\int_0^{2L}[h_{kk}(T+v,a+\omega)-h_{00}(T+v,a)]\,dv+4\xi_b(T+L)-2\xi_a(T)-2\xi_a(H) . \tag{26}
$$

$$
\xi_r(t)=-\int_0^t h_{0z}(v,r)\,dv+\frac12\partial_r\int_0^t(t-v)h_{00}(v,r)\,dv,\quad B=\xi_b-\xi_a+\frac12\int_a^b h_{zz}\,dr . \tag{27}
$$

Equation (27) follows from the linear geodesic equation and the length of the initially matched spatial segment. Substituting $p=B$ leaves a second time difference of the far displacement, giving the far terms in (7). This also follows directly from the kernel on the next page.

<!-- page -->

## 7　Commands based on old observations

Interchange the time and space integrals in (27). Write $s\ge0$ for source time. With $t$ held fixed,

$$
\partial_r\frac{(t-D_r-s)_+}{D_r}=-\nu_z\left[\frac{\mathbb{1}_{s<t-D_r}}{D_r}+\frac{(t-D_r-s)_+}{D_r^2}\right] . \tag{28}
$$

The first term in (27) contributes at most $8HP_1$. In the other term $-\rho\le S_{00}\le2\rho$ bounds either sign of the difference by $2\rho_1+\rho_0$ or $\rho_1+2\rho_0$. Thus $|\xi_r|\le14HP_1+3H^2P_2$. Equation (26) gives the second estimate in (17).

Write $\nabla_\tau f(t)=f(t)-f(t-\tau)$, extending differences by zero before activation. A first difference of a positive part is at most $\tau$, so $|\nabla_\tau\xi_r|\le14HP_1+6\tau HP_2$. The spatial term is bounded by $12bP_1$ on each slice. Use $Y_\tau-Y_c=\nabla_\tau B(T)+\nabla_\tau B(H)$ and (25) to obtain (18).

### Removing the accumulated velocity

Take second differences instead. A unit step gives two intervals with magnitude at most one. A positive part gives a tent of height $\tau$ and width $2\tau$. Expand $D_r^{-2}$ in layers. In layer $z$ the points satisfy $D_a\le D_r\le z$ and source time lies in $[t-z-2\tau,t]$. Hence

$$
\int ds\int\frac{\rho(s,\mathbf x)}{D_r^2}\mathbb{1}_{0\le t-s-D_r\le2\tau}\,d^3x\le\int_0^\infty\frac{2m(z)(z+2\tau)}{z^3}\,dz=2P_1+2\tau P_2 . \tag{29}
$$

Taking absolute values in each history bounds the step terms by $16HP_1$ in all and the tent term by $8\tau$ times the right side of (29). Thus

$$
|\nabla_\tau^2\xi_r|\le16(H+\tau)P_1+16\tau^2P_2 . \tag{30}
$$

Sum over both clock times, both endpoints and the four absolute slice weights. Since $Y_{\rm lin}-Y_c=\nabla_\tau^2 B(T)+\nabla_\tau^2 B(H)$, this gives (19) and completes the proof.

<!-- page -->

## 8　Concentrating a fraction of the energy

Take $0<\lambda\le1/8$ and put mass fraction $0<\beta\le1/2$ in a ball of radius $\lambda$ about $z_c=1-2\lambda$. Let $\mathbf u=(\mathbf x-z_c\mathbf e_z)/\lambda$. Use one normalization for two profiles,

$$
f_j(\mathbf u)=\frac{(1-|\mathbf u|^2)_+^j}{N_6},\quad N_6=\frac{4096\pi}{45045},\quad I=\int f_8\,d^3u=\frac{224}{323}. \tag{31}
$$

![Figure 1　Axial section. The distance from the emitter to the patch surface is d + λ and to its centre is d + 2λ.](patch-en.svg)

Use the static density $\rho_0=\beta\lambda^{-3}f_6$. Put an equal static mirror patch on the opposite side and distribute the remaining $1-2\beta\ge0$ with profile $f_6(\mathbf x)$. Let $F$ be the cumulative distribution of $2772s^5(1-s)^5$ on $[0,1]$, extended by zero and one. Set $G(t)=F((t-t_0)/\lambda)-F((t-24)/\lambda)$ with $t_0=2$ or the time in Section 11. Add only on the positive side

$$
\Psi=\beta e\lambda^{-1} f_8(\mathbf u)G(t),\quad(\delta\rho,\delta j_z,\delta P_{zz})=(\partial_z^2,-\partial_t\partial_z,\partial_t^2)\Psi . \tag{32}
$$

All other independent entries vanish. Commutation of derivatives gives local conservation. Spatial integration by parts gives zero changes in mass, mass dipole and total momentum. Choose $e=\pm1/512$. The first two axial derivatives of $f_8$ are bounded in magnitude by $16f_6,240f_6$. Since $\lambda|G'|<3,\lambda^2|G''|<55$,

$$
|\delta\rho|+2|\delta j_z|+|\delta P_{zz}|\le (240+96+55)|e|\rho_0\le\frac{391}{512}\rho_0 . \tag{33}
$$

For any future causal input the energy flux is future causal or zero. The total source satisfies the dominant energy condition, which by itself allows a large static concentration in the patch.

<!-- page -->

## 9　Exact first-order field outside a patch

For this example only, $r$ denotes axial radius relative to the patch centre. Move axial source derivatives to the observation point. In the angular integral of the radial scalar potential on each spherical shell, the distance from the field point ranges between its extreme values. The distance factor in the measure cancels the potential denominator, giving

$$
V(t,r)=\frac{\Lambda(t-r)}{r},\quad\Lambda(v)=\int f_8(\mathbf u)G(v+\lambda u_z)d^3u,\quad A=d+2\lambda,\quad B_*=A+L . \tag{34}
$$

The local endpoint radii are $A,B_*$. Equations (9) and (32) give the axial metric difference due to the patch,

$$
h_{00}=h_{zz}=2\beta e\lambda^2(V_{rr}+V_{tt}),\qquad h_{0z}=4\beta e\lambda^2 V_{tr}. \tag{35}
$$

Let $\Lambda_{-1},\Lambda_{-2}$ denote the first two primitives from the infinite past. In (27) the mixed and time derivative terms combine into $-3\partial_r V$. Add $\partial_r^3(\Lambda_{-2}/r)$ and multiply by $\beta e\lambda^2$ to obtain

$$
\xi_r=\beta e\lambda^2\left[\frac{2\Lambda'}r-\frac{6\Lambda_{-1}}{r^3}-\frac{6\Lambda_{-2}}{r^4}\right] . \tag{36}
$$

All terms on the right are evaluated at $t-r$. When $t_0+2\lambda\le t-r\le24-\lambda$, the entire patch is seen on its plateau. There

$$
w=t-r-t_0-\lambda/2,\quad \Lambda=I,\quad \Lambda_{-1}=Iw,\quad \Lambda_{-2}=\tfrac{I}{2}(w^2+\chi\lambda^2),\quad \chi=\frac1{52}+\frac1{21} . \tag{37}
$$

The rising ramp equals $I$ times the cumulative distribution of $t_0+\lambda(U-u_z)$. Here $U$ has the density of Section 8 and $\mathbf u$ independently follows $f_8/I$. Their respective coordinate means are $1/2,0$ and variances $1/52,1/21$, as follows by elementary integration.

> Only the auxiliary scalar profile is spherical. The density change contains two axial derivatives. A static multipole field remains during the plateau. This example distinguishes the local gravitational field from radiation propagating in the far zone.

<!-- page -->

## 10　Three echoes for the same source

Fix $T=10,L=3,t_0=2,0\le d\le1/2$. The whole light path samples the plateau. Set $Z_i=Y_i/(\beta e I)$, using subscripts to distinguish this from the slice term in (8). Here $F$ denotes the normalized static field and $J$ its integral along the arm. Equations (7) and (26) give

$$
F(r)=\frac{4\lambda^2}{r^3},\qquad J=2\lambda^2(A^{-2}-B_*^{-2}),\qquad Z_c=J-LF(A)-\tfrac{1}{2} L^2 F'(B_*). \tag{38}
$$

$$
Z_f=2J-LF(A)+2x_{B_*}(T+L)-x_A(T)-x_A(H),\quad x_r=\frac{\xi_r}{\beta e I}. \tag{39}
$$

For delayed replay the spatial term of (27) is unchanged. Expanding the two endpoint quadratics gives

$$
Z_\tau=Z_c+Q\tau(22-\lambda-\tau),\qquad Q=6\lambda^2(A^{-4}-B_*^{-4}). \tag{40}
$$

Let $A=k\lambda$ with $k\ge2$ and fix $0<\tau\le1$. Then

$$
\lambda Z_c\longrightarrow-\frac{12}{k^3},\qquad\lambda^2 Z_f\longrightarrow\frac{780}{k^4},\qquad\lambda^2 Z_\tau\longrightarrow\frac{6\tau(22-\tau)}{k^4} . \tag{41}
$$

At $k=2$ the emitter lies on the bounding sphere. At $k=3$ the gap is $d=\lambda$. For $e>0$ ideal compensation yields an advance. Free fall and delayed replay yield delays at small enough $\lambda$. Reversing $e$ reverses all three signs and preserves the energy condition.

### Predictable histories

Equation (40) holds here up to lag 3. Old records spaced by $\tau\le1$ thus satisfy

$$
Z_{\rm lin}=2Z_\tau-Z_{2\tau}=Z_c+2Q\tau^2,\quad 3Z_\tau-3Z_{2\tau}+Z_{3\tau}=Z_c . \tag{42}
$$

The first crossing occurs at $\tau\sim k\lambda/11$ for replay and $\tau\sim\sqrt{k\lambda}$ for linear extrapolation. A third old record exactly reconstructs this quadratic separation history. This success relies on the plateau during the extrapolation window. We next change the switch time.

<!-- page -->

## 11　After the last available observation

**Information assumption.** Measure lag $\tau$ in units of $R/c$. The extra action $p(t)$ can use at most the source records that have causally reached the emitter by $t-\tau$. A rule must return the same $p(t)$ for the same available records and side information. Denote this class by $\mathcal A_\tau$. Memory, nonlinear rules and unlimited computation are allowed. No advance report of the next unknown branch is supplied. A passive device that senses the instantaneous field directly need not obey this information restriction.

Keep $T=10,L=3$. Two branches agree through $t_0=H-\tau$, then take opposite signs of $e$. Neither emission nor reception permits a different action based on the branch. The difference in controlled readings equals that of free readings. We assume identical available records. Hidden choices in prescribed stress histories do not give two evolutions from the same complete deterministic Cauchy data.

Let $0<\tau\le1$ and $A+2\lambda\le\tau$. The change cannot reach the emission or reflection event, but it is already on the plateau at reception. Only the return leg contributes. From (35), $h_{kk}=4\beta e\lambda^2(\partial_t-\partial_r)^2 V$. Integration gives an endpoint derivative. In units of $\beta e I$ the ray term is $2\lambda^2/A^2$ and the clock term is $-2\lambda^2(1/A^2+w/A^3)$. Subtracting $x_A$ at reception from (36) gives the free echo coefficient

$$
Z_*=\lambda^2\left[\frac{4w}{A^3}+\frac{3(w^2+\chi\lambda^2)}{A^4}\right],\qquad w=\tau-A-\lambda/2 . \tag{43}
$$

Consequently

$$
\frac{\lambda^2Z_*}{\tau^2}\longrightarrow\frac{3}{k^4}\qquad ( A=k\lambda,\quad\lambda/\tau\longrightarrow0 ) . \tag{44}
$$

For a common reference the absolute difference of the two controlled readings is $2\beta|e| I Z_*$. At least one must have absolute value at least $\beta|e| I Z_*$. This bound concerns unannounced changes and does not rule out improvements from feedback.

<!-- page -->

## 12　How lag may scale with the gap

**Proposition 2　Worst-case scaling.** Fix $T=10,L=3$ and take $d\downarrow0$. Assume full source records transmitted at light speed and allow unannounced branches. With the information convention above and $0\le\tau(d)\le1$,

$$
\left(\exists\,p_d\in\mathcal A_{\tau(d)}\quad\sup_{\rm sources}|Y[p_d]|=O(d^{-1})\right)\quad\Longleftrightarrow\quad\tau(d)=O(\sqrt d) . \tag{45}
$$

**Sufficiency.** Every point in the ball is at least as far from any part of the arm as from the emitter. Hence the complete records received by $t-\tau$ suffice for $B(t-\tau)$ and older values in (9) and (27). Use the linear predictor (19) with $P_j\le d^{-j}$.

**Necessity.** If $\tau/\sqrt d$ is unbounded, take a subsequence tending to infinity. In (43) fix $0<\beta\le1/2$ and set $\lambda=d$, $k=3$. Then $\lambda/\tau\to0$. At least one branch has $d|Y|$ diverging as $\tau^2/d$, whatever the rule.

![Figure 2　Lower bound from unannounced branches. The vertical axis shows log₂(dZ∗). Gaps decrease to the right for four lag laws.](threshold-en.svg)

For a physical gap $g=dR$ this scale is $\sqrt{gR}/c$. It controls the growth order of a worst-case bound over the prescribed source class. It gives neither a device-specific timing tolerance nor a guarantee that extrapolation maintains exact separation.

<!-- page -->

## 13　Failure at the two critical exponents

At $d=0$ one patch suffices to show the weakness of a total energy constraint. To test a spatial norm as well, superpose patches of different sizes. Take $j=1$ for ideal compensation and $j=2$ for free fall, positive fixed replay lag or the unannounced branches of Section 11. For a positive integer $m$, put

$$
p_j=\frac3{3-j},\quad n=m^3,\quad\lambda_i=\lambda_1 4^{1-i},\qquad\beta_i=\frac{\lambda_i^j}{m^{3-j}}\quad(1\le i\le n). \tag{46}
$$

Choose $\lambda_1\le1/8$, with $\lambda_1\le\tau/8$ as well for late switching. Relative to the emitter, patch $i$ occupies axial distances $[\lambda_i,3\lambda_i]$. The patches are disjoint. Add static mirror images on the opposite side. Since $\sum\beta_i\le1/6$, a positive common background can supply the remainder. The sum remains conserved and satisfies the dominant energy condition.

### Controlling all slices simultaneously

The density in each active patch is at most twice its static background. Thus on any slice the $p_j$ power of the $L^{p_j}$ norm of all positive-side patches is at most a constant times the expression on the left below. The mirrors obey the same estimate. Add the common background by the triangle inequality.

$$
\sum_{i=1}^n\beta_i^{p_j}\lambda_i^{-3(p_j-1)}=\frac{n}{m^3}=1,\qquad\sum_{i=1}^n\beta_i\lambda_i^{-j}=m^j . \tag{47}
$$

Yet (41) or (44) gives a response per unit mass fraction equal to a nonzero constant times $\lambda_i^{-j}$ plus lower orders. The signs agree at all sufficiently fine scales. The right side of (47) diverges even if finitely many coarse scales are omitted. For an arbitrary admissible rule, compare the two unannounced histories with all signs positive and all signs negative.

**Conclusion.** A bounded critical norm is compatible with unbounded timing coefficients across a family. Lower exponents $p\ge1$ fail too, since the unit ball has finite volume. Together with (15)–(19) this gives the thresholds of the abstract. Each individual smooth source may still have a finite reading.

<!-- page -->

## 14　A one-nanosecond change in an echo

Take $R=10$ m, $\mathcal E=10^6\,{\rm kg}\,c^2$, endpoint radii of 10 m and 40 m, a free reflector and exact near-end separation control. Apply (12) and (13) separately. The estimates apply at all emission times and to all waveforms meeting the corresponding conditions in this geometry. Numbers below are rounded.

| Additional condition | Bound on $|Y_c|$ | Absolute time change |
|---|---:|---:|
| Each density at most $2f_6$ | 191.6325 | $4.747\times10^{-28}$ s |
| (13) with $\zeta=1.462\times10^{-5}$ and $f=f_6$ | $5.536\times10^{-4}$ | $1.372\times10^{-33}$ s |

Here $f_6$ from (31) applies to the entire unit ball. Both the main paper's D source and its specified train relative to their static background meet the second condition. At $u=67$ in the main paper, the ideally compensated echo change is approximately $-1.52\times10^{-37}$ s. Its coordinate $u=T-a$ differs from the $T$ used here.

### Energy interpretation

The first row requires a total source energy of at least approximately $1.89\times10^{41}$ J in each history for a 1 ns change. The corresponding mass is about $2.11\times10^{24}$ kg. No construction approaching the bound is known from this argument. This energy need not be expended as fuel.

For the second row, (13) gives the necessary condition

$$
\mu\zeta\ge\frac{c\,10^{-9}\,{\rm s}}{R(10\log4+24)}\simeq7.92\times10^{-4}\quad (R=10\,{\rm m}). \tag{48}
$$

At the stated change amplitude this formally requires $\mu\ge54.15$, outside the weak-field regime. Waiting for more cycles or changing only the waveform cannot yield a nanosecond in this model with that amplitude and geometry. The first-order formula cannot predict a strong-field reading.

<!-- page -->

## 15　Reproducible checks and possible refutations

| Test | Comparison |
|---|---|
| Polynomial basis for (6) and (7) | 1,521 rational identities and 1,014 pure-gauge inputs with exactly vanishing response |
| Main paper D pulse at 10 times | Curvature window, boundary and reference within $1.5\times10^{-15}$ absolute in main-paper units |
| Truncated cones in (21) | For 90 time-dependent tests, flux and equal-time current agree within $2.3\times10^{-16}$ absolute |
| 8 plateau volume calculations | Largest relative residual below $5.1\times10^{-13}$ across fixed, free, replay and boundary formulas |
| 16 late-switch volume calculations | With 52 ray nodes the largest relative residual is below $4.8\times10^{-14}$ for the total and $5.3\times10^{-13}$ for individual terms |

The polynomial tests use three arm lengths and time and space degrees 0 through 12 each. Volume integration uses density, momentum and stress in (32) directly. Each volume element splits the return leg at both ends of the retarded ramp. Increasing ray quadrature from 28 to 52 nodes reduces the largest relative residual for the ray term from about $4.19\times10^{-10}$ to $5.24\times10^{-13}$. These are local numerical residuals, with no rigorous error guarantee for arbitrary data.

### Priorities for independent review

1. Derive (7), (26) and (27) from free geodesics and an accelerated clock without the supplied code. Check the slice and far-gradient signs.
2. Attempt to violate (21) or (29) with near-null energy flux. Check whether any equal-time bound was incorrectly moved to a null cone.
3. For (45), verify equality of the two available records. Advance warning, instantaneous mechanical response or an active far endpoint would call for a different proposition.

Run code/run.py in the supplement directory. The proofs and implementations come from one project. They lack independent group validation.

<!-- page -->

## 16　Literature and limitations

Earlier work covers curvature response [2], acceleration and elasticity in optical cavities [3], and retarded timing by local sources [6]. We examine a single arm, near-end action and bounds over specified source classes. Static spherical travel times [7] and global time-delay theorems [8] employ other event identifications and boundary assumptions. We do not transfer those conclusions to later pulses or claim priority.

**Order of limits.** Fix the source, geometry and control before taking the first derivative at $\mu=0$. Only then decrease the gap or increase the patch count. At fixed nonzero energy, local field strength, accumulated motion, material stresses or higher orders can invalidate the approximation first. Divergent coefficients do not imply unlimited advances. Conservation and the dominant energy condition cannot supply causal material equations for the prescribed stresses. No thrust, superluminal travel or communication ahead of the causal front is established.

### References

[1] V. S. H. Lee & K. M. Zurek. [Proper time observables of general gravitational perturbations in laser interferometry-based gravitational wave detectors](https://arxiv.org/abs/2408.03363). arXiv:2408.03363.

[2] M. J. Koop & L. S. Finn. [Gravitational wave detector response in terms of spacetime Riemann curvature](https://arxiv.org/abs/1310.2871). Phys. Rev. D 90, 062002 (2014).

[3] D. Rätzel et al. [Frequency spectrum of an optical resonator in a curved spacetime](https://arxiv.org/abs/1711.11320). arXiv:1711.11320.

[4] S. M. Carroll. [Lecture notes on general relativity](https://arxiv.org/pdf/gr-qc/9712019#page=163). Eq. (6.74).

[5] H. Maeda & C. Martínez. [Energy conditions in arbitrary dimensions](https://arxiv.org/abs/1810.02487). arXiv:1810.02487.

[6] S. M. Kopeikin, G. Schäfer, C. R. Gwinn & T. M. Eubanks. [Astrometric and timing effects of gravitational waves from localized sources](https://arxiv.org/abs/gr-qc/9811003). arXiv:gr-qc/9811003.

[7] B. Cabrera Palmer & D. Marolf. [On fast travel through spherically symmetric spacetimes](https://arxiv.org/abs/gr-qc/0211045). arXiv:gr-qc/0211045.

[8] S. Gao & R. M. Wald. [Theorems on gravitational time delay and related issues](https://arxiv.org/abs/gr-qc/0007021). arXiv:gr-qc/0007021.

AI assisted the derivation, writing and calculations. There was no hardware experiment. The main paper and code accompany this note. References provide background methods. The bounds and counterexamples here await independent review.
