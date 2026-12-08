# Strategically Robust Game Theory via Optimal Transport

**Authors:** Nicolas Lanzetti, Sylvain Fricker, Saverio Bolognani, Florian Dörfler, Dario Paccagnan (2025)
**Paper:** [arXiv:2507.15325](https://arxiv.org/abs/2507.15325) · [PDF](https://arxiv.org/pdf/2507.15325)
**Keywords:** Game Theory, Distributionally Robust Optimisation (DRO), Optimal Transport (OT), Equilibrium Computation

## 1. Introduction

### 1.1 Motivation and research question

传统 Nash Equilibrium (NE) 中，每个玩家针对其他玩家的均衡策略进行最优决策。当其他玩家由于信息不完整、有限理性或计算能力等原因偏离均衡时，NE 所对应的收益可能迅速下降。另一种极端是 Security Strategy：针对所有可能的对手行为最大化最坏期望收益，代价是可能过于保守。

论文提出 **Strategically Robust Equilibrium (SRE)**：每个玩家只针对其他玩家均衡策略附近的一组可能行为进行最坏情况优化。核心问题是如何定义这种行为偏差、证明新均衡存在，以及能否有效计算它。与普通 DRO 的关键区别是，不确定性集合的中心就是需要共同求解的均衡策略。

### 1.2 Illustrative example: Pedestrian Game

汽车选择原速 (M)、减速 (D) 或停车 (S)，行人选择等待 (W) 或过马路 (C)。原文 Figure 1 的收益矩阵如下，第一个数字为汽车收益，第二个为行人收益。

| 汽车 / 行人 | Wait | Cross |
|---|---:|---:|
| Maintain | (10, −1) | (−50, −100) |
| Decelerate | (9, −1) | (−5, −10) |
| Stop | (0, −1) | (0, 10) |

该博弈存在两个纯策略 NE： $(M,W)$ 、 $(S,C)$ ，以及一个混合策略 NE。以 $(M,W)$ 为例，给定行人等待，汽车原速收益最高；给定汽车原速，行人等待收益最高，因此双方都不愿单方面偏离。

设行人过马路概率为 $q$ ，则汽车三种行动的期望收益为：

$$
\begin{aligned}
U^1(M,q)&=10(1-q)-50q=10-60q,\cr
U^1(D,q)&=9(1-q)-5q=9-14q,\cr
U^1(S,q)&=0.
\end{aligned}
$$

当 $q\gt 1/46\approx2.17\%$ 时，减速的收益超过原速。若完全不相信对方的行为，汽车三种纯策略的最坏收益分别为 $-50,-5,0$ ，故选择停车；行人选择等待。Security Strategies $(S,W)$ 导致双方无法前进。SRE 则有可能在适当鲁棒程度下支持 $(D,W)$ 。

![Pedestrian game payoff curves](../Images/Lanzetti2025/pedestrian-payoffs.png)

*根据 Figure 1 的收益矩阵绘制，展示期望收益；非原图，未包含标准差阴影。*

## 2. Strategically Robust Game Theory

### Definition 1: Strategically Robust Equilibrium

| 符号 | 含义 |
|---|---|
| $i,-i$ | 玩家 $i$ ，以及除 $i$ 外的其他玩家 |
| $\mathcal A^i,a^i$ | 玩家 $i$ 的行动空间与具体行动 |
| $p^i\in\Delta^i=\mathcal P(\mathcal A^i)$ | 玩家 $i$ 的候选混合策略（概率分布） |
| $\bar p^i,\bar p^{-i}$ | 玩家 $i$ 与其他玩家的均衡策略 |
| $\sigma^{-i}\in\mathcal P(\mathcal A^{-i})$ | 其他玩家可能采用的联合行动分布 |
| $u^i(a^i,a^{-i})$ | 一次行动组合对应的收益 |
| $U^i(p^i,\sigma^{-i})$ | 在给定策略分布下的期望收益 |
| $\mathcal B_\varepsilon^i(p^{-i})$ | 以其他玩家的策略为中心的不确定性集合 |

传统 NE 的条件是

$$
\bar p^i\in\arg\max_{p^i\in\Delta^i}U^i(p^i,\sigma_{\bar p^{-i}}),\quad \forall i.
$$

SRE 将上述期望收益替换为最坏期望收益（原文 Eq. (1)）：

$$
\boxed{\bar p^i\in\arg\max_{p^i\in\Delta^i}
\min_{\sigma^{-i}\in\mathcal B_\varepsilon^i(\bar p^{-i})}
U^i(p^i,\sigma^{-i}),\quad \forall i.}
$$

给定自身候选策略 $p^i$ ，内层 $\min$ 寻找最不利的对手概率分布，以评估能够保证的最低期望收益；外层 $\max$ 选择使该下界最大的自身策略。最坏**期望**收益仍然是一个期望值，不等于单次行动的最低收益。

例如汽车的混合策略为 $p^1=(p_M,p_D,p_S)$ ，行人策略为 $(1-q,q)$ 。双方独立随机选择行动时，原速、过马路同时发生的概率为 $p_Mq$ ，对应收益 $-50$ 。将六种行动组合的概率乘以收益并相加：

$$
\begin{aligned}
U^1(p^1,q)&=p_M[10(1-q)-50q]\cr
&\quad+p_D[9(1-q)-5q]+p_S\cdot0\cr
&=p_M(10-60q)+p_D(9-14q).
\end{aligned}
$$

假设行人参考策略为 $(0.8,0.2)$ ，允许过马路概率上下浮动 0.1，即 $q\in[0.1,0.3]$ 。汽车需满足 $p_M+p_D+p_S=1$ ，且三者非负。由于 $U^1$ 关于 $q$ 单调不增，最坏分布可以取 $q=0.3$ ，从而

$$
\max_{p^1\in\Delta^1}\min_{q\in[0.1,0.3]}U^1(p^1,q)
=\max_{p^1\in\Delta^1}(-8p_M+4.8p_D+0p_S).
$$

最优解为 $(0,1,0)$ ，即减速；最坏期望收益为 4.8。这只是给定行人策略时汽车的鲁棒最优响应，尚不是整个博弈的均衡。

#### Coupling and fixed point

行人也要求解自己的 DRO，而其不确定性集合又依赖汽车的均衡策略。定义鲁棒最优响应（原文 Eq. (5)）：

$$
r^i_{\mathrm{SR}}(p^{-i})=\arg\max_{p^i\in\Delta^i}\min_{\sigma^{-i}\in\mathcal B_\varepsilon^i(p^{-i})}U^i(p^i,\sigma^{-i}).
$$

双人博弈需要同时满足 $\bar p^1\in r^1_{\mathrm{SR}}(\bar p^2)$ 与 $\bar p^2\in r^2_{\mathrm{SR}}(\bar p^1)$ 。所有玩家的最优性条件共同构成不动点问题 $\bar p\in r_{\mathrm{SR}}(\bar p)$ 。单个玩家的优化问题有解，并不能直接保证存在共同均衡。

多人情况下，其他玩家的名义联合分布为独立乘积分布 $\sigma_{p^{-i}}=\bigotimes_{j\ne i}p^j$ ，而 $\sigma^{-i}$ 可以是集合内的相关联合分布。例如两个玩家各自的 A、B 概率均为 0.5，独立时四种行动组合各占 0.25；相关时则可能仅有 AA、BB 各占 0.5。两者具有相同边缘分布，但联合行为不同。

相关知识：[Nash Equilibrium](../Knowledge/Game-Theory.md#nash-equilibrium) · [Fixed Point](../Knowledge/Game-Theory.md#fixed-point) · [DRO](../Knowledge/Optimisation.md#distributionally-robust-optimisation)

### 2.1 Existence of Strategically Robust Equilibria

**Assumption 1:** 所有行动空间均为有限集合 (1.A)，或者行动空间均为欧氏空间中的紧集且收益函数连续 (1.B)。后者用于连续行动，例如汽车速度可以取 $[0,60]$ 内任意值。紧性与连续性保证单个连续优化问题能够取得最值；均衡存在还需要进一步条件。

**Assumption 2:** 映射 $p^{-i}\mapsto\mathcal B_\varepsilon^i(p^{-i})$ 非空、紧值、上下半连续 (upper and lower hemicontinuous)。直观上，集合随参考策略变化应平稳变化。例如参考过马路概率由 0.20 变为 0.21 时，允许区间从 $[0.10,0.30]$ 变为 $[0.11,0.31]$ 。

**Theorem 1:** 若 Assumptions 1–2 成立，则给定鲁棒程度 $\varepsilon\geq0$ ，SRE 存在。证明的关键是定义

$$
V^i(p^i,p^{-i})=\min_{\sigma^{-i}\in\mathcal B_\varepsilon^i(p^{-i})}U^i(p^i,\sigma^{-i}).
$$

利用 Berge's Maximum Theorem 证明 $V^i$ 的连续性；由于对固定对手分布，收益关于自身混合策略是线性的，其逐点最小值是凹函数。因此鲁棒 best response 具备适合使用 Glicksberg 不动点定理的性质，得到均衡存在。这里仅保留证明框架，不展开 Appendix A。

### 2.2 Strategically Robust Equilibria via Optimal Transport

将策略间的偏差定义为概率分布间的距离。原文 Eq. (2)–(3) 的 Wasserstein 距离一般形式为

$$
W_s(P,Q)=\left(\min_{\gamma\in\Gamma(P,Q)}\int d(x,y)^s\,\mathrm d\gamma(x,y)\right)^{1/s},\quad s\geq1.
$$

其中 $\Gamma(P,Q)$ 是边缘分布分别为 $P,Q$ 的运输方案集合， $d(x,y)$ 为行动空间中的 ground metric。离散情形下积分变成求和，内层为运输 LP。

例如 $P=(0.8,0.2)$ 、 $Q=(0.7,0.3)$ ，Wait 与 Cross 的距离为 1，相同行动距离为 0，则

$$
D=\begin{pmatrix}0&1\cr 1&0\end{pmatrix},\qquad
\gamma^{\ast}=\begin{pmatrix}0.7&0.1\cr 0&0.2\end{pmatrix}.
$$

行和为 $P$ ，列和为 $Q$ 。将 0.1 的概率质量从 Wait 转移到 Cross 即可完成运输，因此 $W_1(P,Q)=0.1$ 。Ground metric 具有对称性；系数 1 是该例的设定。相比直接比较概率向量，OT 还能够反映行动本身的距离：原速到停车与原速到减速可以具有不同运输成本。

由此定义论文 Eq. (4)：

$$
\boxed{\mathcal B_\varepsilon^i(p^{-i})=\lbrace \sigma^{-i}\in\mathcal P(\mathcal A^{-i}):W_s(\sigma_{p^{-i}},\sigma^{-i})\leq\varepsilon\rbrace .}
$$

例如前面的行人参考策略 $(0.8,0.2)$ 、单位距离以及 $s=1$ 给出 $W_1(P,(1-q,q))=|q-0.2|$ 。令 $\varepsilon=0.1$ ，恰好得到 $q\in[0.1,0.3]$ ，即前面 DRO 示例中人为设定的区间。

OT 集合的优势是能够包含参考分布原本未使用的行动，随半径单调扩大，并能连接 NE 与 Security Strategies。 $\varepsilon=0$ 时集合退化为名义分布；当半径覆盖整个分布空间时，玩家的问题相互独立，退化为 Security Strategy。

**Lemma 1 & Corollary 1:** 在 Assumption 1 对行动空间的条件下，论文的 OT ambiguity set 满足 Assumption 2；结合 Theorem 1 即可得到 SRE 存在。因此引入 OT 后，混合策略 SRE 的存在条件与经典混合策略 NE 一致。

相关知识：[Wasserstein Distance](../Knowledge/Optimal-Transport.md#wasserstein-distance) · [Wasserstein Ambiguity Set](../Knowledge/Optimal-Transport.md#wasserstein-ambiguity-set)

## 3. Static N-Player Games with Finite Action Spaces

### 3.1 Reformulation of Strategically Robust Best Response

单个玩家的鲁棒最优响应包含外层策略优化、内层最坏分布优化，以及不确定性约束中的 OT。作者的计算思路是先把 OT 并入内层 LP，再用强对偶把内层 Min 转化为 Max，最后合并两个 Max。

固定其他玩家的策略。设 $P_j$ 为名义联合分布在行动组合 $j$ 上的概率， $d_{jk}$ 为组合 $j,k$ 之间的距离，定义固定自身策略 $p^i$ 时面对目标组合 $k$ 的期望收益：

$$
r_k(p^i)=\sum_\ell p^i(a^i_\ell)u^i(a^i_\ell,a^{-i}_k).
$$

最坏分布问题等价于以下运输 LP：

$$
\begin{aligned}
\min_{\gamma\geq0}\quad&\sum_{j,k}r_k(p^i)\gamma_{jk}\cr
\text{s.t.}\quad&\sum_k\gamma_{jk}=P_j,\quad\forall j,\cr
&\sum_{j,k}d_{jk}^{s}\gamma_{jk}\leq\varepsilon^s.
\end{aligned}
$$

与计算两个已知分布的 OT 不同，目标分布在这里未知，由列和 $\sigma_k=\sum_j\gamma_{jk}$ 决定。运输预算保证它属于 ambiguity set。只要存在预算内的运输方案，该目标分布的最优运输成本就不会超过预算；因此不必再单独求解一次 OT。

**Proposition 1 (Eq. (6))**：对偶化内层分布优化，得到有限行动上的最小值和非负对偶乘子。再引入辅助变量 $\xi_j$ 表示这些最小值，得到原文 Eq. (7) 的 LP 形式：

$$
\boxed{\begin{aligned}
\max_{p^i,\lambda^i,\xi}\quad&\sum_j P_j\xi_j-\lambda^i\varepsilon^s\cr
\text{s.t.}\quad&\xi_j\leq r_k(p^i)+\lambda^i d_{jk}^{s},\quad\forall j,k,\cr
&p^i\in\Delta^i,\quad\lambda^i\geq0.
\end{aligned}}
$$

$\lambda^i$ 是运输预算的对偶变量， $\xi_j$ 无符号限制。约束来自运输 LP 的对偶：对每个可能的目的地 $k$ ，从出发点 $j$ 得到的下界不得超过对应收益与运输惩罚之和。由于 $P_j\geq0$ ，最大化目标值会使有正权重的 $\xi_j$ 达到这些上界中的最小值。这样便消除了嵌套 Min。

#### Pedestrian Game: 简化对偶推导

回到行人参考策略 $(0.8,0.2)$ 、 $\varepsilon=0.1$ 的例子。令 $t$ 为向 Cross 转移的质量，则 $q=0.2+t$ 。因为汽车收益随 $q$ 增大而不增，只考虑 $0\leq t\leq0.1$ 足以求得最坏收益。

$$
\max_{p^1\in\Delta^1}\min_{0\leq t\leq0.1}(A-Bt),\quad
A=-2p_M+6.2p_D,\quad B=60p_M+14p_D.
$$

放松预算约束 $t-0.1\leq0$ ，保留 $t\geq0$ 。其拉格朗日函数为

$$
L(t,\lambda)=A-Bt+\lambda(t-0.1)=A-0.1\lambda+(\lambda-B)t,\quad\lambda\geq0.
$$

计算 $g(\lambda)=\inf_{t\geq0}L(t,\lambda)$ 时，若 $\lambda\lt B$ ，则下确界为 $-\infty$ ；若 $\lambda\geq B$ ，则可以取 $t=0$ 得到 $g(\lambda)=A-0.1\lambda$ 。这里 $t=0$ 是**放松后用于求对偶函数**的最小化解，而非原问题的最优运输量。

强对偶给出：

$$
\min_{0\leq t\leq0.1}(A-Bt)=\max_{\lambda\geq B}(A-0.1\lambda).
$$

于是合并两个最大化问题：

$$
\begin{aligned}
\max_{p_M,p_D,p_S,\lambda}\quad&-2p_M+6.2p_D-0.1\lambda\cr
\text{s.t.}\quad&\lambda\geq60p_M+14p_D,\cr
&p_M+p_D+p_S=1,\cr
&p_M,p_D,p_S,\lambda\geq0.
\end{aligned}
$$

目标中 $\lambda$ 的系数为负，故最优时取允许的最小值 $\lambda=60p_M+14p_D$ ，目标化为 $-8p_M+4.8p_D$ 。最终 $p^{1*}=(0,1,0)$ ， $\lambda^{\ast}=14$ ，最坏期望收益 4.8，与直接求解一致。该算例是我们阅读时对原文一般方法的简化推导。

相关知识：[LP Duality](../Knowledge/Optimisation.md#lp-duality) · [Strong Duality](../Knowledge/Optimisation.md#strong-duality) · [Lagrangian Duality](../Knowledge/Optimisation.md#lagrangian-duality)

### 3.2 Computational Complexity

**Theorem 2:** 有限行动博弈中，计算近似 SRE 属于 PPAD。作者将鲁棒博弈在多项式时间内重构为凹博弈，并利用已有复杂度结果证明这一结论。它说明求解近似 SRE 没有超出近似混合策略 NE 的复杂度类；不表示 SRE 在实际运行时间上总与 NE 相同，也不保证通用多项式时间算法。

当 $\varepsilon$ 足够大时，所有玩家的 Security Strategy 可以独立通过 LP 求解。因此作者提出开放问题：增加战略鲁棒性是否有可能降低均衡计算的难度？

### 3.3 The Computation of Strategically Robust Equilibria

每个玩家的鲁棒最优响应虽然已转为 LP，但 LP 的系数 $P_j$ 仍然依赖其他玩家的未知均衡策略。作者将各 LP 替换为其 KKT 最优性条件，再联合求解所有条件。

互补松弛的典型形式是 $0\leq\lambda\perp s\geq0$ ，即 $\lambda s=0$ 。例如运输预算约束的松弛量为 $s=0.1-t$ ，若 $\lambda\gt 0$ ，则 $t=0.1$ 。此处需要的是原、对偶可行性、驻点条件及互补松弛共同保证 LP 最优性，而不仅是互补条件本身。

**Proposition 2 (Eq. (8)–(9))**：SRE 与联合 KKT 系统的解等价。双人情形下 $P_j$ 是另一个玩家的策略概率，故得到 Linear Complementarity Problem (LCP)；多人情形中 $P_j$ 是其他玩家概率的乘积，故一般得到 Multilinear Complementarity Problem。LCP 包含互补约束，不等于普通 LP。论文用 PATH 求解器计算双人博弈的 SRE。

相关知识：[Complementary Slackness](../Knowledge/Optimisation.md#complementary-slackness) · [KKT](../Knowledge/Optimisation.md#kkt) · [LCP](../Knowledge/Optimisation.md#linear-complementarity)

### 3.4 Example: Pedestrian Game

原文 Figure 4 使用单位离散距离（ $W_1$ ，即 total variation 距离）。随着 $\varepsilon$ 增大，作者数值上观察到原速等待被减速等待替代，继而 $(S,C)$ 与混合均衡消失；较高鲁棒程度下 $(S,W)$ 成为均衡。图中约 0.03、0.11、0.65 附近出现转换，这些是数值展示的近似分界，不应当视作精确解析阈值。

手算验证：取 $\varepsilon=0.1$ ，假设汽车减速、行人等待。汽车最坏期望收益为 $M:4,\ D:7.6,\ S:0$ ，所以减速是最优响应。行人等待时收益恒为 $-1$ ；过马路时最不利分布是将汽车减速的 0.1 概率转移到原速，其收益为 $0.9(-10)+0.1(-100)=-19$ ，故等待最优。两个玩家各自的行动具有共同的最坏分布，混合策略也无法进一步改善最坏收益。因此 $(D,W)$ 是一组 SRE（此处没有声称唯一）。

### 3.5 Coordination via Robustification Effect in Examples

**Free-rider Problem (Figure 5b)**：两个人决定是否参与公共设施建设。只要至少一位参与，双方获得公共收益 1，参与者承担成本 0.4。

| 玩家 1 / 玩家 2 | Contribute (C) | Not Contribute (NC) |
|---|---:|---:|
| C | (0.6, 0.6) | (0.6, 1) |
| NC | (1, 0.6) | (0, 0) |

设对方参与概率为 $q$ 。自己的参与收益为 $U(C,q)=0.6$ ，不参与的收益为 $U(NC,q)=q$ 。因此对称混合 NE 要求两行动收益相等，得到 $p=q=0.6$ ，名义收益均为 0.6（此外还存在两个非对称纯策略 NE）。

在单位离散距离、 $s=1$ 的 Wasserstein 集合中，对手最少以 $\max(q-\varepsilon,0)$ 的概率参与，因此两个行动的鲁棒收益为

$$
V(C,q)=0.6,\qquad V(NC,q)=\max(q-\varepsilon,0).
$$

两行动具有共同的最坏分布，故内部混合均衡仍要求二者相等，得到对称 SRE 的参与概率 $p^{\ast}(\varepsilon)=\min(0.6+\varepsilon,1)$ 。将它代入名义收益，当 $0\leq\varepsilon\leq0.4$ 时：

$$
U(\varepsilon)=0.6p^{\ast}+(1-p^{\ast})p^{\ast}=0.6+0.4\varepsilon-\varepsilon^2.
$$

![Free-rider nominal payoffs](../Images/Lanzetti2025/free-rider.png)

*根据原文收益矩阵自行推导的对称均衡收益曲线，对应 Figure 5(b) 的中心趋势。*

在 $\varepsilon=0.2$ 时，两人参与概率均为 0.8，名义收益均从 0.60 提高至 0.64。每个人担心对方不参与，因而增加自己的参与概率；但过度鲁棒导致重复贡献过多，收益又回落。作者称这种策略交互产生的协调现象为 Coordination via Robustification。

原文 Figure 5(a) 的 Inspection Game 也显示适度鲁棒性改善员工与监督者的名义收益；Figure 6–7 的 Braess Paradox 则显示鲁棒性可能降低交通博弈最坏均衡下的出行成本。它们是算例现象，并非对所有博弈的普遍保证。

关键区别：固定所有玩家的策略时，扩大 ambiguity set 必然使最坏期望收益单调不增；当所有玩家重新优化、均衡策略随 $\varepsilon$ 改变后，其名义收益却可能增加。必须区分**固定策略的最坏收益**与**新均衡的名义收益**。

## 4. Concave Games

### 4.1 Existence of Pure Strategically Robust Equilibria

**Definition 2:** Concave Game 中各玩家的行动空间为紧凸集，收益函数连续，并在给定对方行动时关于自身行动为凹函数。

**Theorem 3:** 上述凹博弈存在纯策略 SRE。不同于有限博弈中的混合策略，这里的均衡可以由确定行动 $\bar a^i$ 表示（Eq. (10)）：

$$
\bar a^i\in\arg\max_{a^i\in\mathcal A^i}\min_{\sigma^{-i}\in\mathcal B_\varepsilon^i(\delta_{\bar a^{-i}})}\mathbb E_{a^{-i}\sim\sigma^{-i}}[u^i(a^i,a^{-i})].
$$

$\delta_{\bar a^{-i}}$ 表示其他玩家均衡行动所对应的点质量策略。纯策略均衡仍然防范对方任意可行的混合策略偏差。

### 4.2 The Computation of Strategically Robust Equilibria

纯策略使自身决策成为有限维向量，但内层最坏分布仍然是无限维问题。**Proposition 3** 使用 DRO 对偶将 SRE 等价为扩展行动空间上的凹博弈，新的收益函数为

$$
\begin{aligned}
\tilde u^i_\varepsilon((a^i,\lambda^i),(a^{-i},\lambda^{-i}))
&=\min_{\hat a^{-i}\in\mathcal A^{-i}}\lbrace u^i(a^i,\hat a^{-i})\cr
&\qquad+\lambda^i d^{-i}(a^{-i},\hat a^{-i})^s\rbrace -\lambda^i\varepsilon^s.
\end{aligned}
$$

当 $\varepsilon\gt 0$ ，原文将 $\lambda^i$ 限制在有界非负区间；求扩展博弈的 NE 即可恢复原博弈的纯策略 SRE。**Corollary 2** 在收益与运输距离的相应凸性条件下，进一步通过凸对偶得到可计算的重构。一般近端求解方法的收敛性留待后续研究。

### 4.3 Quadratic Games: Regularization of Games

论文考虑二次收益函数：

$$
u^i(a^i,a^{-i})=(a^i)^TQ^ia^i+(a^i)^TB^ia^{-i}+(q^i)^Ta^i.
$$

$Q^i$ 控制自身二次收益项， $B^i$ 描述策略之间的交互， $q^i$ 为自身线性项。原文 Eq. (12) 给出约束情形的锥规划重构。采用欧氏 $W_2$ ，并在内层无约束的情形下，鲁棒收益可以简化为

$$
\boxed{V^i(a^i,a^{-i})=u^i(a^i,a^{-i})-\varepsilon\lVert (B^i)^Ta^i\rVert _2.}
$$

下面是阅读时补充的推导。令对方实际行动 $\hat a^{-i}=a^{-i}+\delta$ ， $v=(B^i)^Ta^i$ 。代入原始收益函数得

$$
u^i(a^i,a^{-i}+\delta)=u^i(a^i,a^{-i})+v^T\delta.
$$

参考分布是 Dirac 分布，所有概率质量从同一个名义行动出发，所以运输方案唯一， $W_2^2=\mathbb E\lVert \delta\rVert _2^2$ 。距离约束等价于 $\mathbb E\lVert \delta\rVert _2^2\leq\varepsilon^2$ 。由 Cauchy–Schwarz 不等式得到

$$
\mathbb E[v^T\delta]\geq-\lVert v\rVert _2\sqrt{\mathbb E\lVert \delta\rVert _2^2}\geq-\varepsilon\lVert v\rVert _2.
$$

当 $v\ne0$ 且最坏偏离方向可行时，确定性偏差 $\delta^{\ast}=-\varepsilon v/\lVert v\rVert _2$ 恰好达到下界； $v=0$ 时惩罚为零。因此最坏期望收益等于原收益减去正则化项。该精确形式要求上述线性偏差结构与可行性，不能直接推广至任意非线性收益或任意行动约束。

这里的正则化（Regularization）是通过修改目标函数，引导优化选择具有期望性质的解。因为 $\nabla_{a^{-i}}u^i=(B^i)^Ta^i$ ，惩罚项衡量收益对其他玩家行动的敏感度：自身决策越容易受到对方行为偏差影响，惩罚越大。它由 DRO 自然推导，而不是额外人为指定的实际成本。

相关知识：[Dirac Distribution](../Knowledge/Optimal-Transport.md#dirac-distribution) · [Regularization](../Knowledge/Optimisation.md#regularization)

### 4.4 Coordination via Robustification in the Cournot Competition

原文研究 $N$ 家企业在 $T$ 个市场中竞争。市场 $t$ 的逆需求函数为 $P_t=\alpha_t-\beta_t\sum_j a_t^j$ ，企业 $i$ 的单位成本为 $c^i$ ，并受总产量上限约束。企业利润取决于自身产量以及其他企业对市场价格的影响。

为了理解 Figure 8 的机制，采用阅读时的双企业、单市场、无产量上限简化算例： $P=100-a^1-a^2$ ，单位成本为 40，故企业 1 的利润为

$$
u^1(a^1,a^2)=60a^1-(a^1)^2-a^1a^2.
$$

普通 NE 对自身产量求导：

$$
\begin{cases}60-2a^1-a^2=0,\cr 60-a^1-2a^2=0.\end{cases}
$$

得到 $a^1=a^2=20$ ，市场价格为 60，各企业名义利润为 400。

引入 $\varepsilon=15$ ，企业 1 担心竞争对手产量偏离。给定对方参考产量 $a^2$ ，代入实际产量 $a^2+\delta$ ： $u^1(a^1,a^2+\delta)=u^1(a^1,a^2)-a^1\delta$ 。因自身产量非负，且 $\mathbb E[\delta^2]\leq\varepsilon^2$ ，最坏分布可取确定性偏差 $\delta=15$ （非负产量下可行）。所以鲁棒利润为 $\tilde u^1=u^1-15a^1$ 。企业 2 同理。重新联立双方一阶最优性条件：

$$
\begin{cases}45-2a^1-a^2=0,\cr 45-a^1-2a^2=0.\end{cases}
$$

得到 SRE $a^1=a^2=15$ 。市场价格为 70，原单位成本仍为 40，故各企业名义利润为 $15(70-40)=450$ 。

| | NE | SRE |
|---|---:|---:|
| 每家企业产量 | 20 | 15 |
| 市场价格 | 60 | 70 |
| 每家企业名义利润 | 400 | 450 |

普通 NE 下，若只有一家企业减产，其利润从 400 降为 375，因此没有单方面减产的动力；双方共同减产却能提高双方利润。适度鲁棒性改变了每家企业的最优响应，使共同减产成为均衡。

对任意 $\varepsilon\geq0$ ，本简化模型的对称均衡产量与名义利润为

$$
a^{\ast}(\varepsilon)=\max\lbrace 0,(60-\varepsilon)/3\rbrace ,\qquad U(\varepsilon)=a^{\ast}(\varepsilon)(60-2a^{\ast}(\varepsilon)).
$$

![Cournot nominal profit](../Images/Lanzetti2025/cournot.png)

*阅读算例的解析曲线，而非原文多市场实验数据。*

原文将该效应解释为鲁棒化等价于提高用于决策的边际成本 $c^i+\varepsilon\beta$ 。企业利润同时提升并不意味着消费者福利或社会总福利也提升。

## 5. Main Results and Open Questions

| 原文结果 | 核心结论 |
|---|---|
| Theorem 1, Lemma 1, Corollary 1 | 一般 SRE 存在；OT 集合满足所需正则性条件 |
| Proposition 1, Eq. (7) | 有限行动下的鲁棒最优响应可重构为 LP |
| Theorem 2 | 计算近似 SRE 属于 PPAD |
| Proposition 2 | 联合 LP 最优性条件形成互补问题，双人情形为 LCP |
| Theorem 3, Proposition 3, Corollary 2 | 凹博弈存在纯策略 SRE；扩展凹博弈和凸对偶重构 |
| Sections 3.5, 4.3–4.4 | 适度鲁棒性可能改善名义均衡收益；特定二次博弈具有正则化解释 |

原文明确提出的开放问题包括：战略鲁棒性是否可以降低均衡计算难度（Section 3.2）；战略鲁棒性与 Price of Anarchy 的关系（Section 3.5）；一般近端均衡算法的收敛性质（Section 4.2）。

