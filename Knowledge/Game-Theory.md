# Game Theory

<a name="game-formulation"></a>

## 1. Basic game formulation

普通优化问题只有一个决策者 $\max_{x\in X}f(x)$ 。博弈中，玩家 $i$ 的收益 $u^i(a^i,a^{-i})$ 同时取决于自己的行动 $a^i$ 和其他人的行动 $a^{-i}$ 。设共有 $N$ 个玩家， $\mathcal A^i$ 为玩家 $i$ 的行动空间，联合行动空间为 $\mathcal A=\prod_{i=1}^N\mathcal A^i$ 。

每个玩家只控制自身行动，因此他的最优解取决于对其他人行为的判断。均衡研究的是所有玩家的最优决策能否同时成立。

<a name="mixed-strategy"></a>

## 2. Pure and mixed strategies（纯策略与混合策略）

Pure Strategy 表示确定性选择一个行动；Mixed Strategy 表示给每个行动分配概率并随机选择。对汽车， $\mathcal A^1=\lbrace M,D,S\rbrace $ ，混合策略为 $p^1=(p_M,p_D,p_S)$ ，其可行集合为概率单纯形：

$$
\Delta^1=\lbrace p^1\in\mathbb R^3:p_M+p_D+p_S=1,\ p_M,p_D,p_S\geq0\rbrace .
$$

例如 $(0.3,0.5,0.2)$ 代表以 30% 的概率原速、50% 减速、20% 停车。纯策略 $(1,0,0)$ 也是混合策略的特殊情况。

<a name="expected-payoff"></a>

## 3. Expected payoff（期望收益）

若各玩家独立随机选择行动，联合行动的概率为 $\prod_jp^j(a^j)$ ，因此

$$
U^i(p^1,\ldots,p^N)=\sum_{a\in\mathcal A}u^i(a)\prod_{j=1}^N p^j(a^j).
$$

对于汽车和行人的 Pedestrian Game，每个格子依次为汽车和行人的单次收益：

| 汽车 / 行人 | Wait | Cross |
|---|---:|---:|
| Maintain | (10, −1) | (−50, −100) |
| Decelerate | (9, −1) | (−5, −10) |
| Stop | (0, −1) | (0, 10) |

设行人过马路概率为 $q$ ，等待概率必为 $1-q$ 。如果 $q\in[0.1,0.3]$ ，则 $1-q\in[0.7,0.9]$ ，这两个概率相互绑定而非独立选择。汽车原速且行人过马路的概率为 $p_Mq$ ，对期望收益的贡献为 $p_Mq(-50)$ 。将所有行动组合对应的概率乘以收益并相加：

$$
\begin{aligned}
U^1(p^1,q)&=10p_M(1-q)-50p_Mq\cr
&\quad+9p_D(1-q)-5p_Dq+0p_S\cr
&=p_M(10-60q)+p_D(9-14q).
\end{aligned}
$$

![Expected payoffs by pedestrian crossing probability](../Images/Lanzetti2025/pedestrian-payoffs.png)

<a name="correlated-strategies"></a>

### Independent and correlated strategies（独立与相关策略）

两个玩家各自均以 50% 概率选择 A、B。若独立行动，其联合分布为左侧矩阵；若总是选择相同行动，则为右侧矩阵：

$$
P=\begin{pmatrix}0.25&0.25\cr 0.25&0.25\end{pmatrix},\qquad
Q=\begin{pmatrix}0.5&0\cr 0&0.5\end{pmatrix}.
$$

两个矩阵的行和与列和完全相同，但联合行为不同。所以边缘分布无法单独确定联合分布，除非附加独立性等条件。在 Lanzetti 中，其他玩家的名义联合分布是乘积分布 $\sigma_{p^{-i}}=\bigotimes_{j\ne i}p^j$ ，而 ambiguity set 中的 $\sigma^{-i}$ 可以包含相关分布。这允许玩家防范其他玩家之间相关性的变化。

<a name="best-response"></a>

## 4. Best response and Nash equilibrium

给定其他人的策略 $p^{-i}$ ，定义玩家 $i$ 的最优响应（Best Response）：

$$
BR^i(p^{-i})=\arg\max_{p^i\in\Delta^i}U^i(p^i,\sigma_{p^{-i}}).
$$

$\arg\max$ 返回使目标函数最大化的策略集合，因此 Best Response 一般为集合值映射。

<a name="nash-equilibrium"></a>

### 4.1 Nash equilibrium（纳什均衡）

Nash Equilibrium 是一组所有玩家都对其他人的策略作出最优响应的策略：

$$
\boxed{\bar p^i\in BR^i(\bar p^{-i}),\quad\forall i.}
$$

也就是说，其他人的策略保持不变时，任何玩家都无法通过单方面改变策略提高自己的期望收益。例如 $(M,W)$ 是纯策略 NE：行人等待时，汽车原速收益 10 高于减速 9 和停车 0；汽车原速时，行人等待收益 $-1$ 高于过马路 $-100$ 。同理， $(S,C)$ 也是 NE。NE 不保证社会收益最大，也可能不唯一。

有限博弈中，固定对手策略后，自己的期望收益是关于混合策略的线性函数。因此在一个混合策略 NE 中，所有以正概率使用的行动均达到最大期望收益；否则可以将概率从较差行动移到较优行动。注意鲁棒 best response 中的收益通常是凹函数而非线性函数，因此这一纯策略比较方法不能直接用于所有 SRE。

<a name="fixed-point"></a>

### 4.2 Fixed point（不动点）

双人博弈的均衡需要同时满足

$$
\begin{cases}
\bar p^1\in BR^1(\bar p^2),\cr
\bar p^2\in BR^2(\bar p^1).
\end{cases}
$$

汽车的最优响应依赖行人的策略，行人的最优响应又依赖汽车的策略。定义联合最优响应 $BR(p)=BR^1(p^2)\times BR^2(p^1)$ ，则整个均衡就是寻找一个不动点： $\bar p\in BR(\bar p)$ 。也就是输入一组策略、双方分别作出最优响应后，原来的策略仍然可以被选择。

单个玩家的优化问题有解不能保证存在共同均衡。常用的存在性工具是 Kakutani 或 Glicksberg 等不动点定理。其基本思想是：在适当的非空紧凸定义域上，如果集合值最优响应具有非空凸紧值及上半连续等性质，就能保证存在不动点。存在性也不意味着反复更新 Best Response 一定收敛。

<a name="security-strategy"></a>

## 5. Security strategy and strategic robustness

### 5.1 Security strategy（安全策略）

最大化对手所有可能行为下的最坏收益：

$$
\max_{p^i\in\Delta^i}\min_{\sigma^{-i}\in\mathcal P(\mathcal A^{-i})}U^i(p^i,\sigma^{-i}).
$$

对汽车而言，三个纯策略最坏收益为 $-50,-5,0$ ；由于共同的最坏对手行动为 Cross，停车是安全策略。行人等待恒得 $-1$ ，过马路可能得 $-100$ ，因此等待是其安全策略。双方最终停在原地，体现了完全鲁棒的保守性。

<a name="strategically-robust-equilibrium"></a>

### 5.2 Strategically robust equilibrium (SRE)

SRE 介于普通 NE 和完全鲁棒之间。给定其他玩家的策略 $p^{-i}$ ，玩家只考虑其附近的一组可能联合分布 $\mathcal B_\varepsilon^i(p^{-i})$ 。定义 Robust Best Response：

$$
r_{\mathrm{SR}}^i(p^{-i})=\arg\max_{p^i\in\Delta^i}\min_{\sigma^{-i}\in\mathcal B_\varepsilon^i(p^{-i})}U^i(p^i,\sigma^{-i}).
$$

当所有玩家均满足 $\bar p^i\in r_{\mathrm{SR}}^i(\bar p^{-i})$ 时，就得到 SRE。与普通 NE 相比，作者将固定对方策略下的期望收益替换为不确定性集合中的最坏期望收益。

内层 Min 是对自身候选策略的风险评估，外层 Max 选择最好的收益下界。由于其他人的均衡策略本身未知，每个玩家的 DRO 相互耦合；给定某人的参考策略求出另一个人的鲁棒最优响应，尚不能说明找到整个均衡。

Wasserstein 半径为 0 时，集合只含名义联合分布，退化为 NE；半径足够大覆盖所有可能分布时，每人可以独立求解安全策略。适度半径可使均衡与两者均不同。例如取单位离散距离和 $\varepsilon=0.1$ ，汽车减速、行人等待构成一组 SRE：汽车防范行人最多 10% 的过马路概率，减速的最坏收益为 7.6，原速为 4，停车为 0；行人等待恒得 $-1$ ，过马路的最坏收益为 $0.9(-10)+0.1(-100)=-19$ 。两方都存在对各自所有纯策略共同的最坏分布，因此混合策略也不能进一步改善结果。

相关知识：[DRO](Optimisation.md#distributionally-robust-optimisation)、[Wasserstein ambiguity sets](Optimal-Transport.md#wasserstein-ambiguity-set)。

<a name="concave-games"></a>

## 6. Concave games（凹博弈）

凹博弈的一类标准条件是：玩家行动空间非空、紧且凸，收益函数连续，并在固定其他玩家行动时关于自身行动凹。在内部最优解处可以利用一阶条件 $\nabla_{a^i}u^i(a^i,a^{-i})=0$ ，有边界约束时使用相应的 KKT 条件。

例如双企业 Cournot 博弈中，企业 1 的利润 $u^1(a^1,a^2)=60a^1-(a^1)^2-a^1a^2$ ，固定 $a^2$ 时有 $\partial^2u^1/\partial(a^1)^2=-2$ ，因此关于自身产量严格凹。对企业 2 同理。Lanzetti 在凹博弈条件下证明纯策略 SRE 存在，此时每个玩家选择一个确定的行动，但仍防范其他玩家的混合策略偏差。

相关知识：[Convexity](Optimisation.md#convexity)、[KKT](Optimisation.md#kkt)、[Dirac distribution](Optimal-Transport.md#dirac-distribution)。

<a name="equilibrium-computation"></a>

## 7. Equilibrium computation（均衡求解）

在每个玩家的 best response 都可表示为 LP 时，可将所有 LP 替换为各自的原、对偶可行性及互补最优性条件，并联合求解。因为每人的 LP 依赖其他人的策略，不能直接把它们当成相互独立的问题。Lanzetti 中双人有限行动博弈的联合条件可重构为 Linear Complementarity Problem (LCP)；多人情形涉及其他玩家概率的乘积，一般成为多线性互补问题。

相关知识：[LP duality](Optimisation.md#lp-duality)、[Complementary slackness](Optimisation.md#complementary-slackness)、[LCP](Optimisation.md#linear-complementarity)。

<a name="social-efficiency"></a>

## 8. Social efficiency（社会效率）

### Pareto improvement（帕累托改进）

从策略组合 $p$ 改变为 $q$ ，若所有玩家收益不下降且至少一个玩家收益严格增加，即 $U^i(q)\geq U^i(p)$ 对所有 $i$ 成立，且至少一个为严格不等式，则称为 Pareto improvement。若只关注企业利润，不代表对所有社会参与者都产生了帕累托改进。

<a name="price-of-anarchy"></a>

### Price of anarchy (PoA)

衡量个体自主决策造成的均衡效率损失。对社会成本最小化且社会最优成本严格为正的博弈，常用定义为

$$
\mathrm{PoA}=\frac{\sup_{a\in\mathrm{NE}}C(a)}{\inf_{a\in\mathcal A}C(a)},
$$

其中 $C(a)$ 为社会总成本。PoA 比较最坏均衡下的社会成本与集中决策的最优成本。对收益最大化问题通常采用相反的比率，并需注意目标值的正性等条件。

<a name="coordination-via-robustification"></a>

### Coordination via robustification

固定所有人的策略时， $\varepsilon$ 越大，ambiguity set 越大，最坏期望收益 $V^i(p;\varepsilon)$ 单调不增。但均衡策略本身随半径变化，新的均衡名义收益 $U^i(\bar p(\varepsilon))$ 可能提高。

搭便车问题中，玩家担心对手不贡献而提高自身参与概率，从而可能提高双方名义收益；Cournot 竞争中，企业担心对手过度生产而共同减产，从而可能提高双方利润。两者均是策略之间的间接协调效应，而非固定策略下的鲁棒收益提高。现有算例展示了这一现象，不意味着对所有博弈都成立。

**相关论文：** [Strategically Robust Game Theory via Optimal Transport](../Papers/Strategically%20Robust%20Game%20Theory%20via%20Optimal%20Transport.md)（Section 2 的均衡建模、Section 3 的计算和协调现象、Section 4 的凹博弈与 Cournot 竞争）。
