# 局域引力源的回波上界与控制延迟

### 物质能集中到多近，决定了总质能能约束什么

**摘要**　在平直背景的一阶引力微扰中，比较两份初态匹配、守恒且满足主导能量条件的物质历史。指定源局限于半径 $R$ 的球内，不要求球对称、缓慢变化或特定波形。以球外近端钟读出的往返光时差为观测量，远端反射器始终自由落体。

消除两端之间的瞬时间距差以后，回波差可写为一次往返期间的曲率积分。由此得到与启动多久无关的上界。若发射钟在球的边界，单给总质能不能限制归一化的一阶系数。我们构造了总质能不变的正能量例子，说明还需要控制局部物质集中程度。

**主要结论**　令 $d$ 为发射钟到包围球的间隙除以 $R$。表中增长阶指固定光臂、固定发射时刻下，允许物质越来越接近发射钟时最坏绝对值的量级。右列的 $p$ 用于限制各时刻空间能量密度的 $L^p$ 范数。

| 近端的操作 | $d\downarrow0$ 时 | 边界上足够的指数 |
|---|---:|---:|
| 理想保持间距差为零 | $d^{-1}$ | $p>3/2$ |
| 和远端一起自由落体 | $d^{-2}$ | $p>3$ |
| 延后固定时间执行旧指令 | $d^{-2}$ | $p>3$ |

三个临界等号均有反例。信息存在延迟时，用两份旧数据作线性外推，可以消去已积累的相对速度带来的首项。对于无法预知的新变化，本文给出任何符合信息限制的控制器都必须面对的下界。

> **研究边界**　只研究一次后发光束的计时。所估计的是关于引力强度的一阶导数。发射钟和反射端按测试物处理，未求解完整的材料、推进和读出系统。本文是待复核的理论补充稿。

<!-- page -->

## 1　时空、钟与控制量

以 $R,R/c$ 为单位，号差为 $(-,+,+,+)$。两次实验各有总质能 $\mathcal E$。在同一静止系中，以 $\mathcal E/R^3$ 为单位的对称物质张量 $\mathcal T$ 至少三次连续可微，支集在单位球内，满足平直守恒、主导能量条件、总动量零及 $\int\rho\,d^3x=1$。两份历史在 $t\le0$ 相同。只取推迟解，不加自由入射场。正号代表延误。

$$
\mu=\frac{G\mathcal E}{Rc^4},\qquad Y=\frac{c^5}{G\mathcal E}\Delta\tau_{\rm echo}^{(1)},\qquad g_{\alpha\beta}^{(1)}=\mu h_{\alpha\beta}. \tag{1}
$$

这里 $g^{(1)}$ 只记两次度规的一阶差，$h$ 已除以 $\mu$。主稿把指定源的相对振幅也除掉，本稿保留它。光臂位于正 $z$ 轴，近端与远端初始半径为 $a=1+d$ 和 $b=a+L$，$d\ge0$，$L>0$。发射及回波的零阶时刻为 $T\ge0$、$H=T+2L$。比较初始状态一致、近端同一固有时发射、远端瞬时反射的实验 [1]。

记 $y=r-a$。在初态匹配的同步自由落体系中，径向空间度规差为 $2\mu X(t,y)$，$X,X_t$ 在开机前为零。沿直达光路有

$$
K=\partial_t\partial_r h_{0z}-\frac12(\partial_r^2h_{00}+\partial_t^2h_{zz})=-\partial_t^2 X,\qquad B(t)=\int_0^L X(t,y)\,dy . \tag{2}
$$

式中 $K$ 为线性径向曲率差除以 $\mu$。一般扰动下，非径向位移或光路弯曲对平直直线路程无一阶贡献。按主稿的测试钟推导，额外的近端轴向位移为 $\mu p(t)$ 时，

$$
Y_f=\int_0^L[X(T+y,y)+X(H-y,y)]\,dy,\qquad Y[p]=Y_f-p(T)-p(H). \tag{3}
$$

间距差为 $\mu(B-p)$。只要求两次历史相减后间距一致。分别记理想补偿、延后重放和线性外推的读数为

$$
Y_c=Y[B],\qquad Y_\tau=Y[B(t-\tau)],\qquad Y_{\rm lin}=Y[2B(t-\tau)-B(t-2\tau)]. \tag{4}
$$

<!-- page -->

## 2　一次回波需要哪一段历史

在式 (3) 中减去 $B(T)+B(H)$。对每个 $y$，剩下的四个 $X$ 值恰是时间跨度 $y$ 与 $2L-y$ 的混合差分，带一个负号。由 $K=-X_{tt}$ 得

$$
Y_c=\int_0^Ldy\int_0^ydv\int_0^{2L-y}dw\,K(T+v+w,a+y). \tag{5}
$$

以两个积分变量之和重新分组，得到非负权重

$$
Y_c=\int_0^{2L}dv\int_0^Ldy\,\min(y,\omega(v))K(T+v,a+y),\qquad\omega(v)=\min(v,2L-v). \tag{6}
$$

因此在这段时间内若径向曲率差为零，理想补偿下的回波差也为零。无需假定更早时刻没有积累过速度或位移。恒定 $K$ 的检验给出 $Y_c=2L^3K/3$。任意场则有 $|Y_c|\le 2L^3\sup|K|/3$。测量中的端点条件很重要 [2,3]。

### 把导数移到权重上

以下两式把实参 $v$ 简写为 $T+v$。置 $\sigma=\omega'(v)=\pm1$，$k=(1,\sigma\mathbf e_z)$。在 $v=L$ 的单点不必规定其值。由式 (2) 分部积分得

$$
2Y_c=\int_0^{2L}\left[h_{kk}(v,a+\omega)-h_{00}(v,a)-2\sigma h_{0z}(v,b)-\omega\partial_b h_{00}(v,b)\right]dv-Z . \tag{7}
$$

$$
Z=\int_a^b[h_{zz}(0,r)+h_{zz}(2L,r)]\,dr . \tag{8}
$$

权重对 $y$ 的斜率在 $0<y<\omega$ 为 1，其余为零。对 $h_{00,rr}$ 积分两次得到远端梯度和近端、光路上的值。时间斜率在 $v=y$ 和 $2L-y$ 改变，给出光路上的 $h_{zz}$ 和两个等时切片的扣除项。混合导数给出 $2\sigma$ 乘以光路与远端的 $h_{0z}$ 之差。

式 (7) 在任意线性规范中都与式 (6) 相等。对纯坐标变化，单项可以很大，总和必须为零。

<!-- page -->

## 3　给定密度包络时的直接上界

令 $D_r=|r\mathbf e_z-\mathbf x|$，$\boldsymbol{\nu}=(r\mathbf e_z-\mathbf x)/D_r$。采用调和规范的推迟解 [4]。$\Delta$ 表示干预减参照。每份源分别记作 $\mathcal T^{00}=\rho,\mathcal T^{0i}=j_i,\mathcal T^{ij}=P_{ij}$。

$$
S_{\alpha\beta}=\mathcal T_{\alpha\beta}-\tfrac{1}{2}\eta_{\alpha\beta}\mathcal T^\gamma{}_\gamma,\qquad h_{\alpha\beta}=4\int\frac{\Delta S_{\alpha\beta}(t-D_r,\mathbf x)}{D_r}\,d^3x . \tag{9}
$$

主导能量条件保证未来因果向量的双线性收缩非负 [5]。代入时间基和正负轴向零向量，利用 $S_{00}=(\rho+\mathrm{tr}P)/2$ 等式，可得

$$
|j_i|,\,|P_{ij}|\le\rho,\qquad -\rho\le S_{00},S_{zz}\le2\rho,\qquad0\le\mathcal T_{kk}\le4\rho . \tag{10}
$$

式 (7) 中两项远端贡献之和记作 $\mathcal F$。对 $D_b$ 求导后，把源的时间导数移到 $\omega$ 上。端点 $\omega=0$，所以在推迟时刻 $T+v-D_b$ 有

$$
\mathcal F=4\int_0^{2L}dv\int\frac{d^3x}{D_b}\left[2\sigma\Delta j_z+\nu_z\left(\frac{\omega}{D_b}-\sigma\right)\Delta S_{00}\right] . \tag{11}
$$

若各历史 $\rho\le\kappa f(\mathbf x)$，$f$ 球对称、非负、支集在单位球且积分为 1，则 $\int f/D_r=1/r$。同一空间点上，两份 $\mathcal T_{kk}$ 之差至多 $4\kappa f$，两份 $S_{00}$ 或 $S_{zz}$ 之差至多 $3\kappa f$。把去程 $v$ 与回程 $2L-v$ 配对。因 $0\le\omega/D_b\le1$，两段的 $|\omega/D_b-\sigma|$ 之和为 2。得

$$
|Y_c|\le \kappa\left[28\log\frac ba+12\frac La+28\frac Lb\right] . \tag{12}
$$

若直接知道物质变化幅度，设算子范数取欧氏空间范数，则另有

$$
|\Delta\rho|+2|\Delta\mathbf j|+\|\Delta P\|_{\rm op}\le\zeta f\quad\Longrightarrow\quad |Y_c|\le\zeta\left[10\log\frac ba+6\frac La+8\frac Lb\right] . \tag{13}
$$

这里 $|\Delta\mathcal T_{kk}|\le\zeta f$，$|\Delta S_{00}|,|\Delta S_{zz}|\le1.5\zeta f$。式 (11) 括号除以 $\zeta f$ 后，去回程模之和至多为 $\max(1,1.5(1-x))+1.5(1+x)\le4$，其中 $x=\omega/D_b$。

<!-- page -->

## 4　不用密度包络，改为限制局部集中

对两份历史和全部时刻取上确界。以发射钟的零阶位置为球心，记半径 $s$ 内最多能有多少份额的质能。定义两个带权积分

$$
m(s)=\sup_{i,t}\int_{D_a\le s}\rho_i(t,\mathbf x)\,d^3x,\qquad P_j=\int_0^\infty\frac{j\,m(s)}{s^{j+1}}\,ds\quad(j=1,2). \tag{14}
$$

对每个时刻和 $r\ge a$，有 $D_r\ge D_a$。将 $D_r^{-j}$ 写成从 $D_r$ 到无穷的层积分，得到 $\int\rho D_r^{-j}\,d^3x\le P_j$。若 $d>0$，直接有 $P_j\le d^{-j}$。此时无需任何点态密度界。

若每一时刻 $\|\rho_i\|_{L^p}\le M_p$，由 Hölder 不等式，令 $C=M_p(4\pi/3)^{1-1/p}$，在 $s=C^{-1/\alpha}$ 分段积分即得

$$
m(s)\le\min(1,Cs^\alpha),\quad\alpha=3(1-1/p),\qquad P_j\le\frac{\alpha}{\alpha-j}C^{j/\alpha}\quad(\alpha>j). \tag{15}
$$

故 $p>3/2$ 保证 $P_1$ 有统一上界，$p>3$ 还保证 $P_2$ 有统一上界。这里是同一时刻的空间范数。推迟面上的密度不能直接当成同一时刻的密度积分。

### 命题 1　对任意允许历史的估计

以下系数为方便复核而取，未优化常数。取 $0\le\tau\le1$，对式 (4) 各协议有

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

理想补偿的界没有 $H$。其余三条使用有限的观察时长。延迟大小和已知历史在控制中起不同作用。

<!-- page -->

## 5　为何推迟面没有漏掉集中通量

先固定一份历史和一个方向 $\sigma$。定义守恒流、通过过去光锥的通量密度、以及沿光线的推迟时刻变化率

$$
J^\alpha=\mathcal T^{\alpha0}-\sigma\mathcal T^{\alpha z},\qquad A=J^0-\boldsymbol{\nu}\cdot\mathbf{J},\qquad\theta=1-\sigma\nu_z . \tag{20}
$$

主导能量条件使 $J$ 为未来因果流或零流，且 $J^0\le2\rho$。将散度定理用于以 $(t,r\mathbf e_z)$ 为顶点、在 $t-s$ 截止的过去光锥。锥面写成图 $t-D_r$ 时，空间梯度为 $\boldsymbol{\nu}$。去掉顶点小邻域再取极限，得到

$$
\int_{D_r\le s} A(t-D_r,\mathbf x)\,d^3x=\int_{D_r\le s}J^0(t-s,\mathbf x)\,d^3x\le2m(s). \tag{21}
$$

故 $\int A/D_r\le2P_1$。另一方面，由 $|\mathbf J|\le J^0$，把 $\mathbf J$ 分解到 $\boldsymbol{\nu}$ 方向和正交平面，横向模至多为 $\sqrt{2AJ^0}$。又 $1-\nu_z^2\le2\theta$，所以

$$
\mathcal T_{kk}=J^0-\sigma J^z\le(\sqrt A+\sqrt{\theta J^0})^2 . \tag{22}
$$

现在沿两程取 $r=a+\omega(v)$。对每个源点，$s=T+v-D_r$ 随 $v$ 不减，$ds=\theta\,dv$。其值均在 $[T-a-1,H-a+1]$ 内，长度为 $W$。两程连在一起，平坦段的权重为零。即使 $J$ 在折返点换方向，也始终有 $J^0\le2\rho$。于是

$$
\int dv\int\frac{A}{D_r}\,d^3x\le4LP_1,\qquad \int dv\int\frac{\theta J^0}{D_r}\,d^3x\le2WP_1 . \tag{23}
$$

对式 (22) 的交叉项用 Cauchy–Schwarz 得

$$
\int_0^{2L}dv\int\frac{\mathcal T_{kk}(T+v-D_r,\mathbf x)}{D_r}\,d^3x\le4(\sqrt L+\sqrt{L+1})^2 P_1 . \tag{24}
$$

每份光路积分非负，故两份之差的绝对值仍由同一上界控制。只看总质能而直接替换推迟面密度积分，会漏掉式 (21) 中的通量因子。

<!-- page -->

## 6　同时切片、端点与自由运动

近端钟速项在固定半径上积分。换为源时刻后，区间总长不超过 $W$。式 (10) 给出 $\tfrac12|\int h_{00}dv|\le6WP_1$。与式 (24) 合并得 $UP_1$。在式 (11) 中用 $|\omega/D_b-\sigma|\le2$。对每单位密度，单一历史的括号绝对值至多为 6。两份合计有 $|\mathcal F|/2\le24WP_1$。

对固定时刻的空间积分，令 $s=D_r$，则 $dr/D_r=ds/(r-x_z)$。由 $2r(r-x_z)=D_r^2+r^2-|\mathbf x|^2\ge D_r^2$ 得

$$
\int_a^bdr\int \frac{\rho(t-D_r,\mathbf x)}{D_r}\,d^3x\le\int_0^\infty\frac{2b\,m(s)}{s^2}ds=2bP_1. \tag{25}
$$

因为此时 $D_a\le s$，同一层上的源时刻均为 $t-s$。用 $S_{zz}\in[-\rho,2\rho]$ 即得式 (8) 的 $|Z|/2\le24bP_1$。这证明式 (17) 左边的界。边界情形可从 $a>1$ 取极限，或在各积分中去掉零测度的顶点。

### 自由钟

调和坐标里 $\xi_r$ 是自由端点沿轴的位移系数。令其初值和初速差为零。两程零线积分、近端钟速修正和端点位移给出

$$
2Y_f=\int_0^{2L}[h_{kk}(T+v,a+\omega)-h_{00}(T+v,a)]\,dv+4\xi_b(T+L)-2\xi_a(T)-2\xi_a(H) . \tag{26}
$$

$$
\xi_r(t)=-\int_0^t h_{0z}(v,r)\,dv+\frac12\partial_r\int_0^t(t-v)h_{00}(v,r)\,dv,\quad B=\xi_b-\xi_a+\frac12\int_a^b h_{zz}\,dr . \tag{27}
$$

第二式来自线性测地线方程及初态匹配的空间长度。将 $p=B$ 代回，位移的二阶时间差分给出式 (7) 的远端项。这也可直接由下页的核计算。

<!-- page -->

## 7　控制器手里只有旧数据时

交换式 (27) 的时间和空间积分，源时刻记为 $s\ge0$。在 $t$ 固定下，

$$
\partial_r\frac{(t-D_r-s)_+}{D_r}=-\nu_z\left[\frac{\mathbb{1}_{s<t-D_r}}{D_r}+\frac{(t-D_r-s)_+}{D_r^2}\right] . \tag{28}
$$

式 (27) 第一项产生 $8HP_1$。第二项用 $-\rho\le S_{00}\le2\rho$，差量的两个符号分别受 $2\rho_1+\rho_0$ 或 $\rho_1+2\rho_0$ 控制。故 $|\xi_r|\le14HP_1+3H^2P_2$。代回式 (26) 得式 (17) 右边的界。

记 $\nabla_\tau f(t)=f(t)-f(t-\tau)$，干预前差量置零。式 (28) 的阶跃经一次差分后仍非负。由于正部函数的一次差分至多为 $\tau$，相同方法得 $|\nabla_\tau\xi_r|\le14HP_1+6\tau HP_2$。切片项每次至多 $12bP_1$。由 $Y_\tau-Y_c=\nabla_\tau B(T)+\nabla_\tau B(H)$ 及式 (25) 得式 (18)。

### 线性外推消去旧速度

把一次差分换成二次差分。单位阶跃变为绝对值不超过 1 的两段函数，正部函数变为高 $\tau$、底宽 $2\tau$ 的三角形。对固定 $r$，将 $D_r^{-2}$ 写成层积分。第 $z$ 层中 $D_a\le D_r\le z$，源时刻在 $[t-z-2\tau,t]$ 内，因此

$$
\int ds\int\frac{\rho(s,\mathbf x)}{D_r^2}\mathbb{1}_{0\le t-s-D_r\le2\tau}\,d^3x\le\int_0^\infty\frac{2m(z)(z+2\tau)}{z^3}\,dz=2P_1+2\tau P_2 . \tag{29}
$$

对每一份历史分别取绝对值。阶跃项的系数共不超过 $16HP_1$，三角形项不超过式 (29) 右侧乘以 $8\tau$。从而

$$
|\nabla_\tau^2\xi_r|\le16(H+\tau)P_1+16\tau^2P_2 . \tag{30}
$$

对发射和接收两个时刻分别计入两个端点，并对切片项用系数绝对值之和 4，用 $Y_{\rm lin}-Y_c=\nabla_\tau^2 B(T)+\nabla_\tau^2 B(H)$ 得式 (19)。命题 1 证毕。

<!-- page -->

## 8　把少量物质放到发射钟附近

以下给出能检验各个指数的规定源。令 $0<\lambda\le1/8$，把质量份额 $0<\beta\le1/2$ 放进半径 $\lambda$、球心 $z_c=1-2\lambda$ 的小球。$\mathbf u=(\mathbf x-z_c\mathbf e_z)/\lambda$。用同一个归一化常数定义两个剖面

$$
f_j(\mathbf u)=\frac{(1-|\mathbf u|^2)_+^j}{N_6},\quad N_6=\frac{4096\pi}{45045},\quad I=\int f_8\,d^3u=\frac{224}{323}. \tag{31}
$$

![图 1　沿轴截面示意。小球表面到发射钟的距离为 d + λ，小球心到发射钟为 d + 2λ。](patch-zh.svg)

以 $\rho_0=\beta\lambda^{-3}f_6$ 为静止背景。在另一侧放等质量的静止镜像小球，其余份额 $1-2\beta\ge0$ 按 $f_6(\mathbf x)$ 静止分布。定义 $F$ 为密度 $2772s^5(1-s)^5$ 在 $[0,1]$ 上的累积分布，向外延拓为 0 或 1。令 $G(t)=F((t-t_0)/\lambda)-F((t-24)/\lambda)$，取 $t_0=2$ 或第 11 节的时刻。仅在正侧加入

$$
\Psi=\beta e\lambda^{-1} f_8(\mathbf u)G(t),\quad(\delta\rho,\delta j_z,\delta P_{zz})=(\partial_z^2,-\partial_t\partial_z,\partial_t^2)\Psi . \tag{32}
$$

未列分量为零，张量对称。偏导可交换，故逐点守恒。空间积分分部给出质量、质量分布的一阶矩与总动量的变化均为零。取 $e=\pm1/512$。以 $f_6$ 作参照，$f_8$ 的一、二阶轴向导数的模至多为 $16f_6,240f_6$。又 $\lambda|G'|<3,\lambda^2|G''|<55$，从而

$$
|\delta\rho|+2|\delta j_z|+|\delta P_{zz}|\le (240+96+55)|e|\rho_0\le\frac{391}{512}\rho_0 . \tag{33}
$$

对任意未来因果输入，能流的时间分量至少等于空间分量的模。总源满足主导能量条件。小球中静止密度很大时，主导能量条件本身不限制其集中程度。

<!-- page -->

## 9　小球外的精确一阶场

仅在计算这个例子时，$r$ 改指从小球心量起的轴向半径。给定局域源的轴向导数可移到场点。先做球对称标量势的角积分。对固定壳层，推迟距离在两端之间变化，测度中的距离因子约去势核的分母，得到

$$
V(t,r)=\frac{\Lambda(t-r)}{r},\quad\Lambda(v)=\int f_8(\mathbf u)G(v+\lambda u_z)d^3u,\quad A=d+2\lambda,\quad B_*=A+L . \tag{34}
$$

其中 $A,B_*$ 是两端到小球心的距离。由式 (9)、(32)，局域变化导致的轴上度规差为

$$
h_{00}=h_{zz}=2\beta e\lambda^2(V_{rr}+V_{tt}),\qquad h_{0z}=4\beta e\lambda^2 V_{tr}. \tag{35}
$$

定义 $\Lambda_{-1},\Lambda_{-2}$ 为从负无穷起的一次和二次原函数。把式 (35) 代入式 (27) 后，混合项和时间导数项先合成 $-3\partial_r V$，再加上 $\partial_r^3(\Lambda_{-2}/r)$，整体乘以 $\beta e\lambda^2$。结果为

$$
\xi_r=\beta e\lambda^2\left[\frac{2\Lambda'}r-\frac{6\Lambda_{-1}}{r^3}-\frac{6\Lambda_{-2}}{r^4}\right] . \tag{36}
$$

右边各项在 $t-r$ 求值。当 $t_0+2\lambda\le t-r\le24-\lambda$ 时，整个小球的推迟时刻都处于恒定区。此时

$$
w=t-r-t_0-\lambda/2,\quad \Lambda=I,\quad \Lambda_{-1}=Iw,\quad \Lambda_{-2}=\tfrac{I}{2}(w^2+\chi\lambda^2),\quad \chi=\frac1{52}+\frac1{21} . \tag{37}
$$

这是因为上升过程等于随机变量 $t_0+\lambda(U-u_z)$ 的累积分布乘以 $I$。这里 $U$ 具有上一节的密度，$\mathbf u$ 独立地按 $f_8/I$ 分布。二者在相应坐标上的均值为 $1/2,0$，方差为 $1/52,1/21$，可以直接积分核对。

> 球对称的只是所用的标量核。实际密度扰动含二阶轴向导数。恒定区的场有静态多极成分，所以此算例也提醒人们区分近区引力场和远区传播的辐射。

<!-- page -->

## 10　同一物质源的三种回波

固定 $T=10,L=3,t_0=2,0\le d\le1/2$。整段光路都在上节的恒定区。以下 $Z_i=Y_i/(\beta e I)$，用不同下标区别于式 (8) 的切片项。本节改用 $F$ 表示归一化静场，$J$ 为沿臂积分。式 (7) 与式 (26) 分别给出

$$
F(r)=\frac{4\lambda^2}{r^3},\qquad J=2\lambda^2(A^{-2}-B_*^{-2}),\qquad Z_c=J-LF(A)-\tfrac{1}{2} L^2 F'(B_*). \tag{38}
$$

$$
Z_f=2J-LF(A)+2x_{B_*}(T+L)-x_A(T)-x_A(H),\quad x_r=\frac{\xi_r}{\beta e I}. \tag{39}
$$

延后执行近端指令时，式 (27) 中的空间积分不变。展开端点处两个二次式，得

$$
Z_\tau=Z_c+Q\tau(22-\lambda-\tau),\qquad Q=6\lambda^2(A^{-4}-B_*^{-4}). \tag{40}
$$

所以令 $A=k\lambda$，保持 $k\ge2$ 及 $0<\tau\le1$ 不变，有

$$
\lambda Z_c\longrightarrow-\frac{12}{k^3},\qquad\lambda^2 Z_f\longrightarrow\frac{780}{k^4},\qquad\lambda^2 Z_\tau\longrightarrow\frac{6\tau(22-\tau)}{k^4} . \tag{41}
$$

$k=2$ 对应发射钟在包围球边界，$k=3$ 对应 $d=\lambda$。当 $e>0$ 时，理想补偿会给出提前，自由释放和延后重放在足够小的 $\lambda$ 下都给出延误。取相反 $e$ 会同时翻转这些符号，仍满足能量条件。

### 可预测与不可预测的差别

式 (40) 在这里对 $0\le\tau\le3$ 仍然成立。使用间隔 $\tau\le1$ 的旧数据可以直接检验

$$
Z_{\rm lin}=2Z_\tau-Z_{2\tau}=Z_c+2Q\tau^2,\quad 3Z_\tau-3Z_{2\tau}+Z_{3\tau}=Z_c . \tag{42}
$$

第一次过零所需的延迟，重放为 $\tau\sim k\lambda/11$，线性外推为 $\tau\sim\sqrt{k\lambda}$。第三个旧样本可以精确复原本例的二次间距历史。这个成功依赖于外推窗口内的平稳场。下一节改变开机时刻。

<!-- page -->

## 11　控制器最后一次收到数据以后

**信息假设。** 延迟 $\tau$ 以 $R/c$ 为单位。近端额外动作 $p(t)$ 至多依赖到 $t-\tau$ 为止能因果抵达近端的一切源记录。若这些记录及先验资料相同，所有符合规则的控制器在两次实验中必须给出相同的 $p(t)$。记这类规则为 $\mathcal A_\tau$。它们可以有记忆、非线性和任意计算能力。不给它们关于下一次未知分支的预报。直接感受即时外场的无延迟机械响应不受此信息假设约束。

仍取 $T=10,L=3$。两份分支在 $t_0=H-\tau$ 以前相同，随后分别取正负 $e$。控制器在发射与接收时都来不及依据分支做不同动作。故两次回波之差等于自由读数之差。这里相同的是可用记录。规定源可以有未报告的内部选择，并没有从同一组完整确定性初值推导两个未来。

设 $0<\tau\le1$ 且 $A+2\lambda\le\tau$。场到不了发射及反射事件，但在接收事件已进入恒定区。只需计算回程。由式 (35) 得 $h_{kk}=4\beta e\lambda^2(\partial_t-\partial_r)^2 V$。沿回程积分变成端点一阶导数。除以 $\beta e I$ 后，光路项为 $2\lambda^2/A^2$，钟速项为 $-2\lambda^2(1/A^2+w/A^3)$。再减去式 (36) 中接收时的 $x_A$，自由回波系数为

$$
Z_*=\lambda^2\left[\frac{4w}{A^3}+\frac{3(w^2+\chi\lambda^2)}{A^4}\right],\qquad w=\tau-A-\lambda/2 . \tag{43}
$$

从而

$$
\frac{\lambda^2Z_*}{\tau^2}\longrightarrow\frac{3}{k^4}\qquad ( A=k\lambda,\quad\lambda/\tau\longrightarrow0 ) . \tag{44}
$$

对同一参照实验，两次带控制的读数相差 $2\beta|e| I Z_*$ 的绝对量。至少一次的绝对值不小于 $\beta|e| I Z_*$。这是预报信息不足带来的限制。反馈仍可减小部分误差。

<!-- page -->

## 12　间隙缩小时，延迟应缩短多快

**命题 2　最坏情形的量级。** 固定 $T=10,L=3$，令 $d\downarrow0$。所有规则使用同一信息假设。假设近端能取得以光速传回的完整源记录，未获告知的分支也属于允许源。则对 $0\le\tau(d)\le1$ 有

$$
\left(\exists\,p_d\in\mathcal A_{\tau(d)}\quad\sup_{\rm sources}|Y[p_d]|=O(d^{-1})\right)\quad\Longleftrightarrow\quad\tau(d)=O(\sqrt d) . \tag{45}
$$

**充分性。** 球内每点到光臂上任意位置的距离都不小于到近端的距离。由式 (9)、(27)，截至 $t-\tau$ 已抵达近端的完整记录可计算 $B(t-\tau)$ 及更旧量。用式 (19) 的线性外推，代入 $P_j\le d^{-j}$ 即得所需量级。

**必要性。** 若延迟除以 $\sqrt d$ 无界，取其趋于无穷的子列。在式 (43) 取固定 $0<\beta\le1/2$、$\lambda=d$、$k=3$，则 $\lambda/\tau\to0$。至少一条分支的 $d|Y|$ 随 $\tau^2/d$ 发散，任何规则都无法维持所需上界。

![图 2　未知分支对任意控制器的下界。纵轴取 log₂(dZ∗)。各线对应不同延迟规律，越往右间隙越小。](threshold-zh.svg)

换成实际长度 $g=dR$，此尺度是 $\sqrt{gR}/c$。它约束的是整个规定源集合的最坏情形随间隙的增长阶。它没有给出某台设备必须达到的纳秒指标，也不保证外推后间距严格不变。

<!-- page -->

## 13　为什么两个临界指数不能取等号

在 $d=0$ 处，单一小球可以表明总质能控制不足。若还限制密度的空间范数，须叠加不同尺度的小球。取 $j=1$ 对应理想补偿，$j=2$ 对应自由运动、正延迟重放或第 11 节的未知分支。令 $m$ 为正整数，

$$
p_j=\frac3{3-j},\quad n=m^3,\quad\lambda_i=\lambda_1 4^{1-i},\qquad\beta_i=\frac{\lambda_i^j}{m^{3-j}}\quad(1\le i\le n). \tag{46}
$$

取 $\lambda_1\le1/8$，晚开机时还令 $\lambda_1\le\tau/8$。相对于发射钟，第 $i$ 个球的轴向范围在 $[\lambda_i,3\lambda_i]$。各球互不相交。另一侧各放静止镜像，因 $\sum\beta_i\le1/6$，余额可作公共背景。各块相加仍守恒且满足主导能量条件。

### 同时约束所有时刻

第 $i$ 块的密度绝对值至多为其静止背景的两倍。因此在任一时刻，各正侧小球相加后的 $L^{p_j}$ 范数的 $p_j$ 次方至多为常数乘以下式左边。镜像部分同理，再用三角不等式加上公共背景。

$$
\sum_{i=1}^n\beta_i^{p_j}\lambda_i^{-3(p_j-1)}=\frac{n}{m^3}=1,\qquad\sum_{i=1}^n\beta_i\lambda_i^{-j}=m^j . \tag{47}
$$

但由式 (41) 或式 (44)，每单位份额的回波系数为非零常数乘以 $\lambda_i^{-j}$ 加低阶项。符号对所有充分小的尺度一致。式 (47) 右边发散，略去有限个最粗的尺度不影响结论。对于任意受信息限制的规则，选所有小球同时取正号或同时取负号的两份未知分支，比较二者之差即可。

**结论。** 存在一致有界的临界范数和无界的计时系数。单位球体积有限，更低的 $p\ge1$ 也不足。结合式 (15) 至 (19)，得到摘要的指数分界。这里说的是整个源集合的统一界。特定光滑源当然可以有有限读数。

<!-- page -->

## 14　要让回波改变 1 纳秒

取 $R=10$ 米、$\mathcal E=10^6\,{\rm kg}\,c^2$，两端半径 10 米与 40 米，远端自由，近端精确维持间距差为零。分别对两类源应用式 (12) 与式 (13)。下表对同一几何、所有发射时刻和满足相应假设的所有时变波形有效。数字作近似显示。

| 附加条件 | $|Y_c|$ 上界 | 对应时差绝对值 |
|---|---:|---:|
| 两份密度分别不超过 $2f_6$ | 191.6325 | $4.747\times10^{-28}$ 秒 |
| 式 (13) 取 $\zeta=1.462\times10^{-5}$ 及 $f=f_6$ | $5.536\times10^{-4}$ | $1.372\times10^{-33}$ 秒 |

这里 $f_6$ 按式 (31) 定义在整个单位球上。主稿指定源 D 和指定脉冲列相对于静止背景的变化均满足第二行的条件。主稿 $u=67$ 的理想近端回波差约 $-1.52\times10^{-37}$ 秒。主稿用 $u=T-a$，不能把 $u$ 与本稿的 $T$ 混用。

### 能量条件的解释

第一行给出的必要条件是，若要达到 1 纳秒，每次历史的源总质能必须至少约 $1.89\times10^{41}$ 焦耳，质量当量约 $2.11\times10^{24}$ 千克。未证明存在接近这个界的物质构造。这个量也不能当作燃料消耗。

第二行约束不同。要达到同一目标，式 (13) 要求

$$
\mu\zeta\ge\frac{c\,10^{-9}\,{\rm s}}{R(10\log4+24)}\simeq7.92\times10^{-4}\quad (R=10\,{\rm m}). \tag{48}
$$

取表中变化幅度，形式上必须有 $\mu\ge54.15$，已远超弱场适用范围。因而在该扰动强度与几何下，等待更多周期或只换波形不足以在这个模型里实现 1 纳秒。不能用这一阶式去预测强场真实读数。

<!-- page -->

## 15　可复算的检查与推翻条件

| 检查 | 对照结果 |
|---|---|
| 式 (6) 与 (7) 的多项式基 | 1,521 次有理数恒等检验。另有 1,014 个纯规范输入精确为零 |
| 主稿 D 源的 10 个时刻 | 曲率窗口、边界项、主稿参考值的最大绝对差小于 $1.5\times10^{-15}$，按主稿系数计 |
| 式 (21) 的部分光锥 | 90 组非静态积分，通量与等时球内电流积分的最大绝对差小于 $2.3\times10^{-16}$ |
| 恒定区 8 组体积分 | 固定、自由、重放以及边界计算的最大相对差小于 $5.1\times10^{-13}$ |
| 晚开机 16 组体积分 | 52 节点路径积分的总量最大相对差小于 $4.8\times10^{-14}$，单项小于 $5.3\times10^{-13}$ |

多项式测试取三种臂长，时间和空间次数各从 0 到 12。体积分直接使用式 (32) 的密度、动量和应力。晚开机时，对每个体元在推迟上升段的两端拆开回程光线。将路径求积由 28 节点改为 52 节点，单独光路项的最大相对差由约 $4.19\times10^{-10}$ 降为约 $5.24\times10^{-13}$。这里列出的是本机残差，不是对任意输入的误差证明。

### 建议的独立复核

1. 不用主稿程序，从自由测地线和加速发射端的固有钟重新推式 (7)、(26)、(27)，特别核对同时切片和远端梯度的符号。
2. 尝试用接近光速的能流破坏式 (21) 或式 (29)。检查是否把时间切片的密度错误移到了光锥上。
3. 对式 (45)，明确两个分支可被控制器取得的数据是否真的相同。若允许预报、即时机械反应或远端主动干预，须重新建立命题。

复算入口为本补充稿目录中的 code/run.py。解析过程与数值实现都来自同一研究项目，尚无独立团队验证。

<!-- page -->

## 16　文献位置与适用边界

探测器曲率响应 [2]、光腔的加速度和弹性影响 [3]、局域源的推迟计时 [6] 已有相应研究。本文针对的是单臂、近端独立补偿、给定源集合的统一上界及其反例。静态球对称信号时间 [7] 与整体几何中的引力时间延迟定理 [8] 使用不同的事件识别及边界条件。本文没有将这些结论移植到后发光束，也没有提出学术优先权主张。

**极限的先后。** 固定每个源的几何、历史和控制，再在 $\mu=0$ 取一阶系数，最后才缩小间隙或增加小球数。固定非零质能时，局部场强、累积位移、材料强度或高阶余项可能先失去控制。反例的发散不能解释为可获得无限时间提前。主导能量条件和守恒不能单独保证存在实现指定应力的因果材料方程。没有得到推进力、超光速航行或先于因果前沿传递信息的办法。

### 参考文献

[1] V. S. H. Lee & K. M. Zurek. [Proper time observables of general gravitational perturbations in laser interferometry-based gravitational wave detectors](https://arxiv.org/abs/2408.03363). arXiv:2408.03363.

[2] M. J. Koop & L. S. Finn. [Gravitational wave detector response in terms of spacetime Riemann curvature](https://arxiv.org/abs/1310.2871). Phys. Rev. D 90, 062002 (2014).

[3] D. Rätzel et al. [Frequency spectrum of an optical resonator in a curved spacetime](https://arxiv.org/abs/1711.11320). arXiv:1711.11320.

[4] S. M. Carroll. [Lecture notes on general relativity](https://arxiv.org/pdf/gr-qc/9712019#page=163). Eq. (6.74).

[5] H. Maeda & C. Martínez. [Energy conditions in arbitrary dimensions](https://arxiv.org/abs/1810.02487). arXiv:1810.02487.

[6] S. M. Kopeikin, G. Schäfer, C. R. Gwinn & T. M. Eubanks. [Astrometric and timing effects of gravitational waves from localized sources](https://arxiv.org/abs/gr-qc/9811003). arXiv:gr-qc/9811003.

[7] B. Cabrera Palmer & D. Marolf. [On fast travel through spherically symmetric spacetimes](https://arxiv.org/abs/gr-qc/0211045). arXiv:gr-qc/0211045.

[8] S. Gao & R. M. Wald. [Theorems on gravitational time delay and related issues](https://arxiv.org/abs/gr-qc/0007021). arXiv:gr-qc/0007021.

本文由 AI 辅助推导、编写和复算。无实物实验。主稿《端点约束下的单程光时与回波》及程序随研究包提供。文献链接用于指出背景方法，各个界与反例均为本文中待复核的推导。
