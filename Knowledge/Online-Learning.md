# Online Learning

<a name="online-convex-optimisation"></a>

## 1. Online Convex Optimisation（在线凸优化）

离线优化开始时已知目标函数；在线学习则在第 $t$ 轮先选择 $x_t\in C\subseteq\mathbb R^d$ ，再获得凸损失 $\ell_t(x_t)$ 及次梯度 $g_t\in\partial\ell_t(x_t)$ 。决策只能利用当时可获得的信息。损失序列可以是对抗性的，并不要求独立同分布；在线优化和随机优化不是同义词。

<a name="regret"></a>

## 2. Regret and no-regret learning（遗憾值与无遗憾学习）

给定固定比较决策（Comparator） $u\in C$ ，定义

$$
R_T(u)=\sum_{t=1}^T[\ell_t(x_t)-\ell_t(u)].
$$

$T$ 是总轮数， $x_t,u$ 是 $d$ 维决策，遗憾值为标量。通常比较对象取事后最优固定解 $u^\ast\in\arg\min_{u\in C}\sum_t\ell_t(u)$ ，但理论也可对任意固定 $u$ 成立。

**算例：** 三轮真实观测为 120、140、160，使用平方损失。在线预测 100、120、130 的累计损失为 1700；固定预测 140 的累计损失最小，为 800，故遗憾为 900。比较对象不能每轮事先知道真实值并重新选择最优决策。在线决策也可能优于所有固定决策，所以遗憾不一定非负。

<a name="sublinear-regret"></a>

### Sublinear regret（次线性遗憾）

若 $R_T(u)\leq CT^\alpha$ ，其中 $C$ 与 $T$ 无关且 $0\leq\alpha\lt 1$ ，则

$$
\frac{R_T(u)}{T}\leq\frac{C}{T^{1-\alpha}}\to0.
$$

因此 $\limsup_{T\to\infty}R_T(u)/T\leq0$ 。No-regret 表示长期平均损失不劣于比较决策，并不保证每轮最优、损失趋于零或迭代点收敛。

<a name="regret-bounds"></a>

### Upper and lower bounds（上下界）

上界是对具体算法在所有满足假设的实例上的性能保证；下界说明对任意合法算法，都存在困难实例使其遗憾达到某个量级。对随机算法通常需要明确是期望遗憾还是高概率保证。若同一问题类别的最坏情况上下界均为 $\sqrt T$ 量级，则算法具有相应的 Minimax Optimality（极小极大最优性），但不表示每个实例上都最优。实验可检验实际表现，不能替代普遍性的证明。

<a name="ftrl"></a>

## 3. FTL and FTRL（跟随历史最优与正则化）

FTL（Follow the Leader）选择历史损失最小的决策：

$$
x_t\in\arg\min_{x\in C}\sum_{s\lt t}\ell_s(x).
$$

历史全局最优不保证下一轮最优。即使损失为凸函数，FTL 仍可能因历史累计梯度变号而在可行域两端跳动。例如在 $[-1,1]$ 上累计线性损失从 $\delta x$ 变成 $-\delta x$ ，任意小的正数 $\delta$ 都可能导致最优解从 -1 跳到 1。

FTRL（Follow the Regularized Leader）增加正则化，控制决策敏感性。用实际观察到的梯度构造线性损失（见 [Loss linearisation](Optimisation.md#loss-linearisation)），采用二次正则化时：

$$
x_t=\arg\min_{x\in C}\left\lbrace \left(\sum_{s\lt t}g_s\right)^Tx+\frac{\lVert x\rVert _2^2}{2\eta}\right\rbrace .
$$

学习率 $\eta\gt 0$ 。无约束时令梯度为零得到 $x_t=-\eta\sum_{s\lt t}g_s$ ，有闭凸约束时通过[配方及欧氏投影](Optimisation.md#euclidean-projection)求解。梯度为负并不矛盾：例如 $g=-1$ ，最小化线性损失 $-x$ 应向正方向移动；构造目标时不预先取负号。FTRL 使用累计梯度直接选择决策，不等同于一般的梯度下降。

### Why a square-root regret bound?（平方根上界从何而来）

在 $0\in C$ 、固定学习率、 $\lVert u\rVert _2\leq D$ 、 $\lVert g_t\rVert _2\leq L$ 的条件下，二次 FTRL 有标准界

$$
R_T(u)\leq\frac{D^2}{2\eta}+\frac{\eta L^2T}{2}.
$$

第一项随学习率增大而减小，第二项相反。对右侧求导并令导数为零，取 $\eta=D/(L\sqrt T)$ （ $D,L\gt 0$ ），得到 $R_T(u)\leq DL\sqrt T$ 。这是提前知道 $T$ 的固定学习率版本；未知轮数可采用其他学习率策略，常数可能变化。此处引用标准 FTRL 界，并非证明该界本身。

<a name="multitask-learning"></a>

## 4. Multitask learning（多任务学习）

设 $N$ 个智能体各有 $d$ 维任务，每轮只激活 $i_t$ ，比较矩阵 $U\in\mathbb R^{N\times d}$ 的第 $i$ 行是任务 $i$ 的固定比较决策。多任务遗憾为

$$
R_T(U)=\sum_{t=1}^T[\ell_t(x_t)-\ell_t(U_{i_t:})].
$$

若各任务独立运行具有 $2\sqrt{T_i}$ 上界的算法，且 $\sum_iT_i=T$ ，则由 Cauchy–Schwarz 不等式，

$$
R_T(U)\leq2\sum_i\sqrt{T_i}\leq2\sqrt{NT}.
$$

其中 $T_i$ 是任务 $i$ 的激活次数。任务相似时，共享信息有机会改善对 $N$ 的依赖；任务不同则不应强制共用一个决策。

<a name="task-variance"></a>

### Task variance（任务方差）

对 $N\geq2$ ，定义平均比较决策 $\bar u=N^{-1}\sum_iU_{i:}$ ，及

$$
\sigma^2(U)=\frac{1}{N-1}\sum_i\lVert U_{i:}-\bar u\rVert _2^2.
$$

单任务时定义为零。这里平均的是不同任务的固定比较决策，不是同一任务随时间变化的预测。例：三个一维比较决策为 0.2、0.4、0.6，均值为 0.4，方差为 0.04。对通信图的闭邻域同样可以定义局部方差。

<a name="task-coupling"></a>

### Task coupling（任务耦合）

在多任务 FTRL 中使用 [Mahalanobis regularization](Optimisation.md#mahalanobis-regularization)，同时惩罚决策大小和任务差异。只有任务 1 获得梯度时，耦合仍可能改变任务 2 的决策；这是信息共享的数学机制。共享是否有利取决于任务之间的关系，不能单凭耦合保证。

<a name="hedge"></a>

## 5. Expert learning and Hedge（专家学习与指数加权）

当最佳参数（例如任务方差）未知时，可以并行运行多个候选算法，再根据历史表现组合预测。设专家 $k$ 在第 $t$ 轮提供预测 $x_t^{(k)}$ ，累计线性损失为 $L_t^{(k)}=\sum_{s=1}^t g_s^Tx_s^{(k)}$ ，则 Hedge 的一种权重形式为

$$
p_{t+1}^{(k)}=\frac{\exp(-\lambda L_t^{(k)})}{\sum_j\exp(-\lambda L_t^{(j)})},\qquad \lambda\gt 0.
$$

实际预测是 $\sum_k p_t^{(k)}x_t^{(k)}$ 。权重非负且和为 1，损失越小权重越大。这里的专家是算法，不是智能体。可变学习率版本需采用相应的更新和分析。

**算例：** 两个专家的累计线性损失为 $-1/6,-1/3$ ，取 $\lambda=1$ ，更新权重约为 0.4584、0.5416。负线性损失是合法的，并不表示真实非负损失为负。

指数加权也可看作带负熵正则化的 FTRL：

$$
\min_{p\in\Delta_M}\left\lbrace \sum_kp_kL_k+\lambda^{-1}\sum_kp_k\ln p_k\right\rbrace ,
$$

其中 $\Delta_M$ 为 $M$ 个非负权重且和为 1 的集合，约定 $0\ln0=0$ 。由等式约束的拉格朗日乘子法，内部最优点满足 $L_k+\lambda^{-1}(1+\ln p_k)+\mu=0$ 。求出指数形式后归一化，即得到 Hedge 权重。参见 [KKT](Optimisation.md#kkt)。

<a name="dynamic-regret"></a>

## 6. Static and dynamic regret（静态与动态遗憾）

Static regret 使用不随时间变化的比较决策；Dynamic regret 则允许 $u_t$ 随时间变化：

$$
R_T^{\mathrm{dyn}}=\sum_{t=1}^T[\ell_t(x_t)-\ell_t(u_t)],\qquad
P_T=\sum_{t=2}^T\lVert u_t-u_{t-1}\rVert _2.
$$

$P_T$ 为比较序列的路径长度。若未来变化完全不可预测，一般无法保证次线性动态遗憾。因此需要限制环境变化程度，或利用额外的预测信息。静态无遗憾并不意味着能够追踪每轮最优点。

**相关论文：** [Multitask Online Learning: Listen to the Neighborhood Buzz](https://arxiv.org/abs/2310.17385)；[Adaptive Online Learning in Dynamic Environments](https://arxiv.org/abs/1810.10815)。动态遗憾与本文局部多任务学习结合的创新性尚未验证。
