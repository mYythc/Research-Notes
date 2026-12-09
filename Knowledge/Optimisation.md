# Optimisation

## 1. Convexity and compactness

<a name="convexity"></a>

### Convexity and concavity（凸性与凹性）

在凸定义域上，若任意 $x,y$ 和 $\theta\in[0,1]$ 满足

$$
f(\theta x+(1-\theta)y)\leq \theta f(x)+(1-\theta)f(y),
$$

则 $f$ 为凸函数；凹函数的不等号方向相反。对二阶可微函数，Hessian 半正定对应凸性，半负定对应凹性。在凸可行域上最小化凸函数或最大化凹函数时，局部最优解也是全局最优解。

一个在 DRO 中有用的性质：若固定 $y$ 时 $f(x,y)$ 关于 $x$ 凹，且 $Y$ 与 $x$ 无关，则 $V(x)=\inf_{y\in Y}f(x,y)$ 仍为凹函数。原因是对每个 $y$ ，

$$
f(\theta x_1+(1-\theta)x_2,y)\geq\theta V(x_1)+(1-\theta)V(x_2),
$$

再对左侧取下确界，右侧不变。Lanzetti 的鲁棒收益就是一族关于自身混合策略的线性函数的逐点最小值。

<a name="compactness"></a>

### Compactness（紧性）

在有限维欧氏空间，紧集等价于闭且有界的集合。 $[0,60]$ 是紧集， $(0,60)$ 不闭， $[0,+\infty)$ 无界。Weierstrass 定理保证连续函数在非空紧集上取得最大值和最小值。例如 $\max_{x\in(0,60)}x$ 只能无限接近 60，而 $\max_{x\in[0,60]}x$ 能在 60 处取得最优值。单个优化问题有解仍不足以保证整个博弈存在均衡，参见 [Fixed Point](Game-Theory.md#fixed-point)。

<a name="lp-duality"></a>

## 2. Linear Programming Duality（线性规划对偶）

<a name="construction-of-bounds"></a>

### 2.1 Construction of bounds：对偶问题如何产生？

对偶的核心是**利用约束构造目标函数的界，再优化约束的权重，找到最紧的界**。考虑本科运筹学的生产问题：

$$
\begin{aligned}
\max\quad &z=5x_1+4x_2\cr
\text{s.t.}\quad &x_1+x_2\leq6,\cr
&2x_1+x_2\leq8,\cr
&x_1,x_2\geq0.
\end{aligned}
$$

暂时不知道最优解，先通过约束推导上界：

| 两个约束的权重 | 加权后的不等式 | 对原目标函数的上界 |
|---|---|---:|
| $(5,0)$ | $5x_1+5x_2\leq30$ | 30 |
| $(2,2)$ | $6x_1+4x_2\leq28$ | 28 |
| $(3,1)$ | $5x_1+4x_2\leq26$ | 26 |

前两行成立是因为 $x_1,x_2\geq0$ ，所以加权后较大的系数能够覆盖原目标函数的系数。最后一行恰好得到原目标函数。

既然不同的权重产生不同的上界，就令 $y_1,y_2$ 成为决策变量。原约束分别乘以非负权重，再相加：

$$
(y_1+2y_2)x_1+(y_1+y_2)x_2\leq6y_1+8y_2.
$$

希望对任何非负 $x_1,x_2$ ，都有

$$
5x_1+4x_2\leq(y_1+2y_2)x_1+(y_1+y_2)x_2\leq6y_1+8y_2.
$$

因此加权后的系数必须满足 $y_1+2y_2\geq5$ 、 $y_1+y_2\geq4$ 。为了使上界尽可能小，得到对偶问题：

$$
\begin{aligned}
\min\quad&6y_1+8y_2\cr
\text{s.t.}\quad&y_1+2y_2\geq5,\cr
&y_1+y_2\geq4,\cr
&y_1,y_2\geq0.
\end{aligned}
$$

权重 $(3,1)$ 给出上界 26；原问题可行解 $(2,4)$ 恰好达到 26。因此两个解分别最优。

<a name="primal-dual-formulation"></a>

### 2.2 Primal–dual formulation：为什么不等号和变量符号这样对应？

对一般 Max 型 LP，以上推导写成矩阵形式：

$$
\begin{aligned}
(P):\quad &\max_{x\geq0}\ c^Tx,\quad Ax\leq b,\cr
(D):\quad &\min_{y\geq0}\ b^Ty,\quad A^Ty\geq c.
\end{aligned}
$$

整个原理就是

$$
\boxed{c^Tx\leq y^TAx\leq b^Ty.}
$$

右边的不等式来自 $Ax\leq b$ 乘以非负权重 $y$ ；左边来自 $A^Ty\geq c$ 乘以非负变量 $x$ 。原问题的每个约束对应一个权重（对偶变量），每个原变量的系数比较对应一条对偶约束，因此出现矩阵转置 $A^T$ 。

不必背符号规则：构造上界时，要把原约束统一成“加权左侧不超过加权右侧”。原约束若为 $\geq$ ，便乘以非正权重反转方向；等式乘正数或负数均成立，所以权重自由。对原变量的系数比较也是一样：若 $x_j\leq0$ ，乘它会反转方向，要求 $(A^Ty)_j\leq c_j$ ；若 $x_j$ 可正可负，只有系数完全相等才对所有取值成立。

若原问题是 Min，则希望构造**下界**，再将下界最大化。例如

$$
\min_{x\geq0}\lbrace c^Tx:Ax\geq b\rbrace
\quad\longleftrightarrow\quad
\max_{y\geq0}\lbrace b^Ty:A^Ty\leq c\rbrace .
$$

此时不等式链反过来： $b^Ty\leq y^TAx\leq c^Tx$ 。这就是 Lanzetti 中将内层 Min 转化为 Max 的出发点。

<a name="weak-duality"></a>

### 2.3 Weak duality（弱对偶）

对任何一对原、对偶可行解 $(x,y)$ ，Max 型原问题满足 $c^Tx\leq b^Ty$ 。若最优值分别为 $z^{\ast},w^{\ast}$ ，则

$$
c^Tx\leq z^{\ast}\leq w^{\ast}\leq b^Ty.
$$

原问题当前可行值是最优值的下界，对偶当前可行值是最优值的上界。Min 型原问题正好相反。弱对偶不要求当前解最优。

<a name="strong-duality"></a>

### 2.4 Strong duality and duality gap（强对偶与对偶间隙）

若 LP 具有有限最优解，则其对偶也有最优解，且 $z^{\ast}=w^{\ast}$ 。也就是说，上述通过约束构造的界能够恰好达到原问题的最优值。

对于 Max 型原问题，任意原、对偶可行解之间的间隙为

$$
G(x,y)=b^Ty-c^Tx\geq0.
$$

为什么 Gap 为 0 就能证明最优性？沿用第 2.1 节，可行解 $(2,4)$ 的目标值为 26，而对偶可行解 $(3,1)$ 给出的上界也是 26，于是 $26\leq z^{\ast}\leq w^{\ast}\leq26$ ，只能全部相等。

![Primal and dual bounds](../Images/Knowledge/duality-bounds.png)

**弱对偶**保证零间隙的可行解一定最优；**强对偶**进一步保证满足条件的 LP 存在这样的零间隙解。两者的作用不同。

<a name="lagrangian-duality"></a>

### 2.5 Lagrangian duality（拉格朗日对偶）

考虑 $\min_{x\in X} f(x)$ ，额外约束 $g(x)\leq0$ 。将约束乘以非负乘子放入目标函数：

$$
L(x,\lambda)=f(x)+\lambda g(x),\qquad \lambda\geq0.
$$

对原问题可行解， $\lambda g(x)\leq0$ ，因此 $L(x,\lambda)\leq f(x)$ 。放松 $g(x)\leq0$ ，在保留的集合 $X$ 上取下确界，就得到原问题最优值的下界：

$$
q(\lambda)=\inf_{x\in X}L(x,\lambda),\qquad d^{\ast}=\sup_{\lambda\geq0}q(\lambda).
$$

若强对偶成立，则 $d^{\ast}$ 等于原问题最优值。对一般非线性优化，强对偶及对偶最优解能否取得需要额外条件。

**算例：** 汽车保持原速、行人参考过马路概率为 0.2，令 $t$ 为向 Cross 转移的概率质量。原问题为 $\min_{0\leq t\leq0.1}(-2-60t)$ ，最优运输量为 0.1、最坏收益为 $-8$ 。

将 $t\leq0.1$ 放入目标函数，保留 $t\geq0$ ：

$$
L(t,\lambda)=-2-60t+\lambda(t-0.1)
=-2-0.1\lambda+(\lambda-60)t.
$$

固定 $\lambda$ ，求 $q(\lambda)=\inf_{t\geq0} L(t,\lambda)$ ：

| 乘子 | 放松后的函数关于 $t$ 的性质 | 对偶函数 |
|---|---|---|
| $0\leq\lambda\lt 60$ | 单调递减， $t\to\infty$ 时无下界 | $-\infty$ |
| $\lambda=60$ | 常数，任意 $t\geq0$ 均最优 | $-8$ |
| $\lambda\gt 60$ | 单调递增，最小值在 $t=0$ | $-2-0.1\lambda$ |

因此对偶问题为 $\max_{\lambda\geq60}(-2-0.1\lambda)$ ，取 $\lambda^{\ast}=60$ 得到 $-8$ 。

这里取 $t=0$ 只是为了计算**放松后的对偶函数**。原问题的最优运输量仍然为 0.1；当 $\lambda=60$ 时拉格朗日函数与 $t$ 无关，所以 0 和 0.1 都能取得其下确界。

在 Lanzetti 中，固定汽车混合策略后得到的内层问题形如 $\min_{0\leq t\leq0.1}(A-Bt)$ ，其中 $B\geq0$ 。同样的推导得到

$$
\min_{0\leq t\leq0.1}(A-Bt)=\max_{\lambda\geq B}(A-0.1\lambda).
$$

因此可以与外层最大化合并，得到单层优化。完整策略 LP 参见[论文 Section 3.1](../Papers/Strategically%20Robust%20Game%20Theory%20via%20Optimal%20Transport.md#31-reformulation-of-strategically-robust-best-response)。

<a name="complementary-slackness"></a>

## 3. Complementary Slackness and KKT（互补松弛与最优性条件）

### 3.1 Complementary slackness（互补松弛）

对第 2.2 节的 Max 型原、对偶问题，原约束松弛量 $s=b-Ax\geq0$ 表示剩余资源；对偶约束松弛量 $r=A^Ty-c\geq0$ 表示加权后的系数超过原系数的部分。

从对偶间隙推导：

$$
\begin{aligned}
b^Ty-c^Tx&=y^T(b-Ax)+x^T(A^Ty-c)\cr
&=\sum_i y_i s_i+\sum_j x_j r_j.
\end{aligned}
$$

每个乘积均非负，要使总间隙为 0，每一项都必须为 0。于是得到两组互补松弛条件：

$$
\boxed{y_i(b_i-A_{i:}x)=0\quad\forall i,\qquad
x_j((A^Ty)_j-c_j)=0\quad\forall j.}
$$

资源有剩余（ $s_i\gt 0$ ）时，相应权重必须为 0，否则会产生多余的上界间隙；权重 $y_i\gt 0$ 时，资源约束必须恰好取等号。类似地，若产品实际生产（ $x_j\gt 0$ ），加权资源价值必须恰好等于其单位利润。允许变量及其对应松弛量同时为 0。

原、对偶可行性加上上述互补条件即能验证 LP 最优性。

<a name="shadow-price"></a>

### 3.2 Shadow price（影子价格）

对偶变量可以表示资源的边际价值。考虑

$$
\begin{aligned}
\max\quad&3x_1+2x_2\cr
\text{s.t.}\quad&x_1+x_2\leq4,\cr
&2x_1+x_2\leq6,\cr
&x_1,x_2\geq0.
\end{aligned}
$$

原最优解 $(2,2)$ 的两个变量都为正，因此由互补松弛， $y_1+2y_2=3$ 、 $y_1+y_2=2$ ，得到 $y_1=y_2=1$ ；原、对偶值均为 10。

将第一种资源增加一单位，新的最优解为 $(1,4)$ ，利润变成 11。因此在最优基不变的范围内， $\Delta z^{\ast}=y_i^{\ast}\Delta b_i$ 。影子价格只代表局部边际价值，不保证大幅改变资源后仍保持不变。

Min 型运输问题中，预算右端项增加意味着最坏收益下降。例如汽车原速的 $\lambda^{\ast}=60$ 对应预算每增加 0.01，最坏收益降低 0.6（在原最优结构不变的范围内）。

<a name="kkt"></a>

### 3.3 KKT conditions（KKT 最优性条件）

对一般可微问题 $\min_x f(x)$ ，满足 $g_i(x)\leq0$ 、 $h_j(x)=0$ ，构造

$$
L(x,\lambda,\nu)=f(x)+\sum_i\lambda_i g_i(x)+\sum_j\nu_jh_j(x).
$$

| 条件 | 数学形式 | 含义 |
|---|---|---|
| Primal feasibility | $g_i(x)\leq0,\ h_j(x)=0$ | 原约束成立 |
| Dual feasibility | $\lambda_i\geq0$ ， $\nu_j$ 自由 | 乘子合法 |
| Stationarity | $\nabla_xL=0$ | 目标与约束的边际影响平衡 |
| Complementary slackness | $\lambda_i g_i(x)=0$ | 未紧约束的乘子为零 |

对 LP，KKT 是最优性的充要条件；一般可微凸问题中，满足 KKT 足以保证全局最优，必要性通常还需约束资格条件（例如 Slater 条件）。

**算例：** 继续求解运输问题 $\min(-2-60t)$ ，写成 $t-0.1\leq0$ 、 $-t\leq0$ ，对应非负乘子 $\lambda,\mu$ ：

$$
L(t,\lambda,\mu)=-2-60t+\lambda(t-0.1)-\mu t.
$$

KKT 系统为

$$
\begin{cases}
0\leq t\leq0.1,\quad\lambda,\mu\geq0,\cr
-60+\lambda-\mu=0,\cr
\lambda(t-0.1)=0,\quad\mu t=0.
\end{cases}
$$

由驻点条件， $\lambda=60+\mu\gt 0$ ；由互补松弛， $t=0.1$ ；又因 $t\gt 0$ ，得到 $\mu=0$ ，所以 $\lambda=60$ 。由此无需直接求 Min，即可用一组条件恢复最优解。多个玩家的 LP 最优性条件因此可以联合求解。

<a name="linear-complementarity"></a>

### 3.4 Linear complementarity problem (LCP)

记号 $0\leq a\perp b\geq0$ 表示 $a,b\geq0$ 且 $ab=0$ 。例如上一节的预算约束可以写成 $0\leq\lambda\perp(0.1-t)\geq0$ 。

标准 LCP 为：

$$
w=Mz+q,\qquad w,z\geq0,\qquad w^Tz=0.
$$

由于非负性，最后一项等价于逐分量 $w_jz_j=0$ 。变量关系虽为线性，互补约束包含乘积，故 LCP 一般并非普通 LP。参见[均衡求解](Game-Theory.md#equilibrium-computation)。

<a name="optimisation-under-uncertainty"></a>

## 4. Optimisation under uncertainty（不确定性下的优化）

下表均采用收益最大化的单阶段基本模型；实际问题还可能有多阶段决策、概率约束等结构。

| 方法 | 典型目标 | 不确定性描述 |
|---|---|---|
| Stochastic Optimisation | $\max_{x\in X}\mathbb E_{\xi\sim P}[f(x,\xi)]$ | 给定概率分布 $P$ |
| Robust Optimisation | $\max_{x\in X}\min_{\xi\in\mathcal U}f(x,\xi)$ | 参数可能取值的集合 $\mathcal U$ |
| Distributionally Robust Optimisation (DRO) | $\max_{x\in X}\min_{Q\in\mathcal P}\mathbb E_Q[f(x,\xi)]$ | 一组可能的概率分布 $\mathcal P$ |

<a name="stochastic-optimisation"></a>
<a name="robust-optimisation"></a>
<a name="distributionally-robust-optimisation"></a>

### 4.1 Distributionally Robust Optimisation（DRO）

DRO 的两层不确定性是随机变量的实际取值以及它的概率分布。固定自己的决策后，先计算不同分布下的期望收益，再选择最低的一个作为风险评估；最后最大化这个收益下界。

例如行人过马路概率 $q\in[0,0.1]$ ：

| 汽车行动 | $q=0$ | $q=0.05$ | $q=0.1$ | 最坏期望收益 |
|---|---:|---:|---:|---:|
| 原速 | 10 | 7 | 4 | 4 |
| 减速 | 9 | 8.3 | 7.6 | 7.6 |
| 停车 | 0 | 0 | 0 | 0 |

汽车不能控制 $q$ ，但能选择自己的策略。减速的最坏期望收益 7.6 高于原速的 4 和停车的 0，故选择减速（在此例中允许混合策略也不改善最坏收益，因为所有行动共享 $q=0.1$ 这一最坏分布）。注意期望收益的下界与单次收益的下界不同：保持原速的最坏期望收益为 4，而单次遇到行人过马路的收益仍为 $-50$ 。

不确定性集合的一种构造方式是 [Wasserstein ambiguity set](Optimal-Transport.md#wasserstein-ambiguity-set)。

<a name="decision-dependent-ambiguity-set"></a>

### 4.2 Decision-dependent ambiguity sets

通常 DRO 的不确定性集合是给定的。若其中心或形状依赖决策，则需要同时考虑该依赖关系。在战略鲁棒博弈中，玩家 $i$ 的集合 $\mathcal B_\varepsilon^i(p^{-i})$ 随其他玩家的策略变化；求自己的 best response 时将其他策略固定，但求整个均衡时所有策略均未知。这构成相互耦合的 DRO，而不是固定外部状态分布的普通 DRO。参见 [SRE](Game-Theory.md#strategically-robust-equilibrium)。

<a name="regularization"></a>

## 5. Regularization（正则化）

正则化通过在目标函数中加入惩罚项，引导优化选择具有期望性质的解：最大化 $f(x)-\lambda R(x)$ 或最小化 $f(x)+\lambda R(x)$ ，其中 $\lambda\geq0$ 控制惩罚力度， $R(x)$ 可以衡量参数大小、模型复杂度或对不确定性的敏感性。

例如 $\max_{x\geq0}(10x-x^2)$ 的最优解为 5；加入 $4x$ 的惩罚后， $\max_{x\geq0}(10x-x^2-4x)$ 的最优解变为 3。机器学习中常见 $R(w)=\lVert w\rVert _1$ 或 $R(w)=\lVert w\rVert _2^2$ 。

<a name="robustness-and-regularization"></a>

### Robustness and regularization

鲁棒优化有时自然产生正则化项。设参数参考值 $\bar\xi$ ，实际参数为 $\bar\xi+\delta$ ，收益对偏差具有线性结构：

$$
f(x,\bar\xi+\delta)=f(x,\bar\xi)+v(x)^T\delta.
$$

若允许 $\lVert \delta\rVert _2\leq\varepsilon$ ，由 Cauchy–Schwarz 不等式， $v^T\delta\geq-\varepsilon\lVert v\rVert _2$ ，取 $\delta=-\varepsilon v/\lVert v\rVert _2$ （ $v\ne0$ ）即可达到下界。因此

$$
\min_{\lVert \delta\rVert _2\leq\varepsilon}f(x,\bar\xi+\delta)
=f(x,\bar\xi)-\varepsilon\lVert v(x)\rVert _2.
$$

同样的等式适用于以 Dirac 分布为参考的欧氏 $W_2$ DRO，只要该最坏确定性偏差可行；理由见 [Dirac distribution and Wasserstein moments](Optimal-Transport.md#dirac-distribution)。惩罚项衡量收益对外部偏差的敏感度。

例如企业利润 $u^1(a^1,a^2)=-(a^1)^2-a^1a^2+60a^1$ ，给定对手参考产量 20，实际产量为 $20+\delta$ ，则

$$
\begin{aligned}
u^1(a^1,20+\delta)
&=-(a^1)^2+40a^1-a^1\delta\cr
&=u^1(a^1,20)-a^1\delta.
\end{aligned}
$$

若 $a^1\geq0$ 且 $\mathbb E[\delta^2]\leq25$ ，最大可能的 $\mathbb E[\delta]$ 为 5（确定性偏差 5 达到），所以最坏期望利润为 $u^1(a^1,20)-5a^1$ 。正则化项由 DRO 推导而来，并非额外实际生产成本。一般非线性收益或额外行动约束下不能直接套用这一精确等式。

**相关论文：** [Strategically Robust Game Theory via Optimal Transport — Sections 3.1, 3.3, 4.3](../Papers/Strategically%20Robust%20Game%20Theory%20via%20Optimal%20Transport.md)


<a name="subgradient"></a>

## 6. Subgradient and loss linearisation（次梯度与损失线性化）

对凸函数 $f:\mathbb R^d\to\mathbb R$ ，若 $g\in\mathbb R^d$ 满足

$$
f(y)\geq f(x)+g^T(y-x),\qquad \forall y\in\mathbb R^d,
$$

则 $g$ 是 $x$ 处的次梯度（Subgradient），所有次梯度组成次微分 $\partial f(x)$ 。几何上，右侧是经过 $(x,f(x))$ 的全局支撑超平面。可微时 $\partial f(x)=\lbrace \nabla f(x)\rbrace$ ；次梯度不是二阶导数。二阶可微函数的 Hessian 半正定可用于判断凸性。

例如 $f(x)=\lvert x\rvert$ 在零点不可微，但 $\lvert y\rvert \geq gy$ 对任意 $y$ 成立当且仅当 $g\in[-1,1]$ 。所以 $\partial f(0)=[-1,1]$ 。

<a name="loss-linearisation"></a>

### Loss linearisation（损失线性化）

在线学习希望控制 $f(x)-f(u)$ 。由于比较决策的损失前面是负号，要构造遗憾上界，就需要 $f(u)$ 的下界。代入支撑超平面：

$$
f(x)-f(u)\leq f(x)-[f(x)+g^T(u-x)]=g^T(x-u).
$$

例如 $f(x)=x^2/2$ ，当前决策 $x=0.8$ ，比较决策 $u=0.2$ ，梯度 $g=0.8$ 。真实损失差为 $0.30$ ，线性化上界为 $0.48$ 。这里的上界来自凸性，而非近似等式；进一步的次线性遗憾界需要具体算法证明。参见 [Regret](Online-Learning.md#regret)。

<a name="euclidean-projection"></a>

## 7. Euclidean projection（欧氏投影）

对非空闭凸集 $C\subseteq\mathbb R^d$ ，定义

$$
\mathrm{Proj}_C(z)=\arg\min_{x\in C}\lVert x-z\rVert _2^2.
$$

最优点唯一。若 $C$ 为单位球，则投影为 $z/\max(1,\lVert z\rVert _2)$ 。例如 $z=(1.6,1.2)^T$ 的范数为 2，投影为 $(0.8,0.6)^T$ 。

对二次正则化子问题，给定累计梯度 $G\in\mathbb R^d$ 和学习率 $\eta\gt 0$ ：

$$
G^Tx+\frac{\lVert x\rVert _2^2}{2\eta}
=\frac{\lVert x+\eta G\rVert _2^2}{2\eta}-\frac{\eta\lVert G\rVert _2^2}{2}.
$$

最后一项与 $x$ 无关，所以约束最优解为 $\mathrm{Proj}_C(-\eta G)$ 。负号来自最小化问题的驻点条件，而不是构造线性损失时预先取负梯度。参见 [FTRL](Online-Learning.md#ftrl)。

<a name="mahalanobis-regularization"></a>

## 8. Mahalanobis regularization（马氏正则化）

对对称正定矩阵 $A\in\mathbb R^{N\times N}$ 和决策矩阵 $X\in\mathbb R^{N\times d}$ ，定义 $\lVert X\rVert _A^2=\mathrm{Tr}(X^TAX)$ 。迹是对角元素之和； $X^TAX$ 为 $d\times d$ 矩阵，最终结果为标量。

取 $A=(N+1)I_N-\mathbf1_N\mathbf1_N^T$ ，其中 $\mathbf1_N$ 为全 1 列向量，则

$$
\begin{aligned}
\lVert X\rVert _A^2
&=(N+1)\sum_i\lVert X_{i:}\rVert _2^2-\left\lVert \sum_i X_{i:}\right\rVert _2^2\cr
&=\sum_i\lVert X_{i:}\rVert _2^2+\sum_{i\lt j}\lVert X_{i:}-X_{j:}\rVert _2^2.
\end{aligned}
$$

第二个等号由展开平方得到。第一项限制决策大小，第二项惩罚任务差异。公共方向 $\mathbf1_N$ 的特征值为 1，正交补上的特征值为 $N+1$ ，所以差异方向受到更强的惩罚。二维等值线由圆变为沿公共方向拉长的椭圆。

对于两个一维任务， $A=\begin{pmatrix}2&-1\cr-1&2\end{pmatrix}$ 。若累计梯度为 $(-1,0)^T$ ，最小化 $\eta(-x_1)+x_1^2+x_2^2-x_1x_2$ 的无约束解为 $(2\eta/3,\eta/3)^T$ ，因为驻点条件为 $2x_1-x_2=\eta$ 和 $2x_2-x_1=0$ 。即使任务 2 未直接收到梯度，其决策也会受到任务 1 的影响；这不意味着共享信息一定有利。

**相关论文：** [Multitask Online Learning: Listen to the Neighborhood Buzz](https://arxiv.org/abs/2310.17385)。
