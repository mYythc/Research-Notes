# Optimal Transport

## 1. Ground metric and transportation cost

<a name="ground-metric"></a>

Optimal Transport (OT) 研究如何以最小成本将一个概率分布转换成另一个概率分布。把概率理解为可移动的质量， $d(x,y)$ 表示原始空间中两个位置（或行动）的距离，即 Ground Metric。标准度量满足非负性、同一性 $d(x,y)=0\iff x=y$ 、对称性 $d(x,y)=d(y,x)$ 和三角不等式。

例如行人只有 Wait (W) 和 Cross (C) 两个行动，可以定义距离矩阵

$$
D=\begin{pmatrix}0&1\cr 1&0\end{pmatrix}.
$$

对角线为 0，因为质量留在原位置没有运输成本；从 W 移到 C 与从 C 移到 W 的单位距离均为 1。数值 1 是人为设定的，正反方向相等则是 Metric 的对称性要求。在更一般的 OT 中也可指定不对称成本，如 $c(W,C)=1,c(C,W)=3$ ，运输优化仍然成立，但最优成本一般不再是标准 Wasserstein Distance。

<a name="discrete-optimal-transport"></a>

## 2. Discrete optimal transport（离散最优传输）

给定源分布 $P=(p_1,\ldots,p_m)$ 和目标分布 $Q=(q_1,\ldots,q_n)$ ，定义 $\gamma_{jk}\geq0$ 为从原位置 $j$ 运输到目标位置 $k$ 的概率质量， $c_{jk}$ 为单位运输成本。

$$
\boxed{\begin{aligned}
\min_{\gamma\geq0}\quad&\sum_{j=1}^m\sum_{k=1}^n c_{jk}\gamma_{jk}\cr
\text{s.t.}\quad&\sum_k\gamma_{jk}=p_j,\quad\forall j,\cr
&\sum_j\gamma_{jk}=q_k,\quad\forall k.
\end{aligned}}
$$

这就是本科运筹学中的运输 LP：每一行的和是源位置的供给，每一列的和是目标位置的需求。

<a name="coupling"></a>

### 2.1 Coupling and marginal distributions（耦合与边缘分布）

$\gamma$ 本身是定义在源位置与目标位置上的联合概率分布，两个边缘分布分别为 $P,Q$ ，因此也称为 Coupling。所有可行的运输方案构成 $\Gamma(P,Q)$ 。边缘分布通过对另一个变量求和或积分获得，并不要求两个变量独立。不同的 coupling 可以具有完全相同的边缘分布，参见[独立与相关分布](Game-Theory.md#correlated-strategies)。

### 2.2 Worked example：如何求最优运输方案？

沿用 Lanzetti 的行人例子，源分布 $P=(0.8,0.2)$ ，目标分布 $Q=(0.7,0.3)$ 。取单位离散距离，运输变量 $\gamma_{WC}$ 表示从 Wait 转到 Cross 的概率质量，其余变量类似。总成本的系数为 0、1、1、0，来自上面的距离矩阵，而非优化结果：

$$
\begin{aligned}
\min\quad &0\gamma_{WW}+1\gamma_{WC}+1\gamma_{CW}+0\gamma_{CC}\cr
\text{s.t.}\quad&\gamma_{WW}+\gamma_{WC}=0.8,\cr
&\gamma_{CW}+\gamma_{CC}=0.2,\cr
&\gamma_{WW}+\gamma_{CW}=0.7,\cr
&\gamma_{WC}+\gamma_{CC}=0.3,\cr
&\gamma_{WW},\gamma_{WC},\gamma_{CW},\gamma_{CC}\geq0.
\end{aligned}
$$

Wait 少了 0.1，Cross 多了 0.1，所以直观上将 Wait 的 0.1 直接移至 Cross 即可。最优方案为

$$
\gamma^{\ast}=\begin{pmatrix}0.7&0.1\cr 0&0.2\end{pmatrix}.
$$

![Optimal transport plan](../Images/Knowledge/transport-plan.png)

为什么最优？由供需约束， $\gamma_{WC}-\gamma_{CW}=0.1$ ，所以总成本为 $\gamma_{WC}+\gamma_{CW}=0.1+2\gamma_{CW}$ 。由于后者非负，取 $\gamma_{CW}=0$ 即达到最低成本 0.1。其他方案如 $\begin{pmatrix}0.55&0.25\cr 0.15&0.05\end{pmatrix}$ 也满足供需约束，但产生额外的双向运输，成本为 0.4。

<a name="wasserstein-distance"></a>

## 3. Wasserstein distance

对于定义在度量空间、具有有限 $s$ 阶矩的两个概率分布， $s\geq1$ ，Wasserstein 距离定义为

$$
\boxed{W_s(P,Q)=\left(\inf_{\gamma\in\Gamma(P,Q)}\int d(x,y)^s\,\mathrm d\gamma(x,y)\right)^{1/s}.}
$$

离散情况下，积分改为求和：

$$
W_s(P,Q)=\left(\min_{\gamma\in\Gamma(P,Q)}\sum_{j,k}d_{jk}^{s}\gamma_{jk}\right)^{1/s}.
$$

$W_1$ 直接使用距离作为单位成本， $W_2$ 使用距离平方并对最小总成本开平方。上一节算例得到 $W_1=0.1$ 。注意 Ground Metric 衡量的是两个具体行动之间的距离，Wasserstein Distance 衡量的是两个概率分布之间的距离，而 Optimal Transport 提供计算它的优化框架。

<a name="ground-geometry"></a>

### Geometry of the action space

考虑三个汽车行动（原速 M、减速 D、停车 S）。源分布 $P=(1,0,0)$ ，两个目标分布 $Q_1=(0.8,0.2,0)$ 和 $Q_2=(0.8,0,0.2)$ 。

直接计算概率向量欧氏距离得到 $\lVert P-Q_1\rVert _2=\lVert P-Q_2\rVert _2=\sqrt{0.08}$ 。但原速到停车的实际行为偏离可能大于原速到减速。定义

$$
D=\begin{pmatrix}0&1&2\cr 1&0&1\cr 2&1&0\end{pmatrix},
$$

则 $W_1(P,Q_1)=0.2\times1=0.2$ ， $W_1(P,Q_2)=0.2\times2=0.4$ 。因此 OT 可以同时考虑移动的概率质量及移动距离，把行动空间的几何结构纳入分布比较。

<a name="wasserstein-ambiguity-set"></a>

## 4. Wasserstein ambiguity sets（Wasserstein 不确定性集合）

给定名义分布 $P$ 与半径 $\varepsilon\geq0$ ：

$$
\boxed{\mathcal B_\varepsilon(P)=\lbrace Q:W_s(P,Q)\leq\varepsilon\rbrace .}
$$

例如参考行人策略 $P=(0.8,0.2)$ ，目标策略 $Q=(1-q,q)$ ，采用单位离散距离和 $s=1$ 。两个分布之间至少需要移动 $|q-0.2|$ 的质量，直接移动即可达到该成本，故

$$
W_1(P,Q)=|q-0.2|,\qquad W_1(P,Q)\leq0.1\iff q\in[0.1,0.3].
$$

这就解释了论文中行人过马路概率区间如何由 OT 严格构造出来。半径越大，允许的概率分布越多；半径为 0 时只包含参考分布。

在 DRO 中，目标分布 $Q$ 也是未知量。给定决策 $x$ ，要解的是 $\min_{Q\in\mathcal B_\varepsilon(P)}\mathbb E_Q[f(x,\xi)]$ 。对于有限行动，可以通过直接优化运输方案来寻找 $Q$ ：

$$
\begin{aligned}
\min_{\gamma\geq0}\quad &\sum_{j,k}f(x,\xi_k)\gamma_{jk}\cr
\text{s.t.}\quad &\sum_k\gamma_{jk}=p_j,\quad\forall j,\cr
&\sum_{j,k}d_{jk}^s\gamma_{jk}\leq\varepsilon^s.
\end{aligned}
$$

这里源分布已知、目标分布未知，因此只固定行和，列和 $q_k=\sum_j\gamma_{jk}$ 给出目标分布。只要存在预算内的运输方案，最小运输成本必不超过预算；反之有限空间中的最优运输方案可取得，所以该重构是等价的。注意 Wasserstein 距离半径为 $\varepsilon$ ，相应运输成本预算为 $\varepsilon^s$ 。

相关知识：[DRO](Optimisation.md#distributionally-robust-optimisation)、[LP duality](Optimisation.md#lp-duality)。

<a name="dirac-distribution"></a>

## 5. Dirac distribution and Wasserstein moments

Dirac Distribution $\delta_a$ 表示全部概率质量集中在单点 $a$ （随机变量以概率 1 取值 $a$ ）。当源分布 $P=\delta_a$ ，所有质量都从同一个位置出发，具有指定目标边缘分布的 coupling 唯一。所以

$$
W_s^s(\delta_a,Q)=\mathbb E_{X\sim Q}[d(a,X)^s].
$$

特别地，使用欧氏距离、 $s=2$ ，定义实际行动与参考行动之差为 $\delta=X-a$ ，则

$$
\boxed{W_2(\delta_a,Q)=\sqrt{\mathbb E_Q[\lVert \delta\rVert _2^2]}.}
$$

因此距离限制 $W_2(\delta_a,Q)\leq\varepsilon$ 等价于 $\mathbb E_Q[\lVert \delta\rVert _2^2]\leq\varepsilon^2$ 。这里的 $\delta_a$ 是点质量分布，而 $\delta$ 是偏差随机变量，两者不要混淆。

**算例：** 参考产量为 20，目标分布以概率 0.3、0.4、0.3 分别取 16、20、24，则

$$
W_2(\delta_{20},Q)=\sqrt{0.3(-4)^2+0.4(0)^2+0.3(4)^2}=\sqrt{9.6}\approx3.10.
$$

Wasserstein-2 的半径限制的是平均平方偏差，而非每一次偏差都必须小于半径；例如概率很低的较大偏差也可能属于集合。

### Connection to regularization

假设在一维中 $\mathbb E[\delta^2]\leq25$ 。根据方差非负性：

$$
\mathrm{Var}(\delta)=\mathbb E[\delta^2]-(\mathbb E[\delta])^2\geq0.
$$

故 $|\mathbb E[\delta]|\leq\sqrt{\mathbb E[\delta^2]}\leq5$ 。确定性偏差 $\delta=5$ 若可行，恰好能够达到上界。允许随机偏差也无法获得更大的平均偏差。因此，对线性偏差收益 $f(x,\bar\xi)-x\delta$ （ $x\geq0$ ），最坏期望收益为 $f(x,\bar\xi)-5x$ 。

高维情况由 Cauchy–Schwarz 不等式得到对应的范数惩罚，详见 [Robustness and regularization](Optimisation.md#robustness-and-regularization)。

**相关论文：** [Strategically Robust Game Theory via Optimal Transport — Sections 2.2, 3.1, 4.3](../Papers/Strategically%20Robust%20Game%20Theory%20via%20Optimal%20Transport.md)
