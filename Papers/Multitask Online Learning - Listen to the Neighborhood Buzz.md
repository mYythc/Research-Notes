# Multitask Online Learning: Listen to the Neighborhood Buzz

**Authors:** Juliette Achddou, Nicolò Cesa-Bianchi, Pierre Laforgue (2023; v2, 2024-04-08)  
**Paper:** [arXiv:2310.17385](https://arxiv.org/abs/2310.17385) · [Full text (v2)](https://arxiv.org/html/2310.17385v2)  
**Keywords:** Online Convex Optimisation, Multitask Learning, Communication Graphs, FTRL, Regret Analysis

## 1. Introduction

### Research motivation and gap

多个智能体分别学习自己的任务，例如预测不同地区的温度。独立学习不能利用邻居的信息，而共享同一个模型又会忽略任务差异。本文研究如何在没有中央协调者、只能与直接邻居通信的条件下，实现多任务学习。

| 已有研究 | Regret bound（主要量级） | 限制 |
|---|---|---|
| Independent FTRL | $\sqrt{NT}$ | 不共享信息 |
| Cesa-Bianchi et al. (2020) | $\sqrt{\alpha(G)T}$ | 相同任务；相应随机激活设定 |
| Cesa-Bianchi et al. (2022) | $\sqrt{1+\sigma^2(N-1)}\sqrt T$ | 完全通信图 |
| 本文 | 依赖局部任务方差和图结构 | 任意固定无向图、不同任务 |

**核心贡献：** 构造 MT-CO₂OL，将任意通信图上的学习归约为多个局部完全图上的学习，再利用已有 MT-FTRL 理论分析全局性能。这里的研究缺口来自同时放宽通信结构和任务相同性限制，而不是重新发明基础优化算法。

## 2. Problem Setting

通信图 $G=(V,E)$ 有 $N$ 个节点。闭邻域 $\mathcal N_i=\lbrace i\rbrace \cup\lbrace j:(i,j)\in E\rbrace$ 包含节点自身， $N_i=\lvert \mathcal N_i\rvert$ 。每轮只有一个智能体 $i_t$ 被激活：获取邻居预测、作出决策、获得次梯度、反馈信息。激活序列可以是对抗性的，也可以是独立随机的。

| 符号 | 含义 |
|---|---|
| $x_t\in\mathcal X\subseteq\mathbb R^d$ | 第 $t$ 轮实际决策（列向量） |
| $\ell_t(x_t)$ ， $g_t\in\partial\ell_t(x_t)$ | 损失及其次梯度 |
| $U\in\mathbb R^{N\times d}$ | 固定比较决策矩阵，第 $i$ 行对应任务 $i$ |
| $T_i$ ， $T$ | 任务 $i$ 的激活次数、总轮数， $\sum_iT_i=T$ |

原文采用单位欧氏球、凸损失和有界次梯度 $\lVert g_t\rVert _2\leq1$ 。评价指标为 Multitask Regret（Eq. 1）：

$$
R_T(U)=\sum_{t=1}^T[\ell_t(x_t)-\ell_t(U_{i_t:})].
$$

每个任务与自己的固定比较决策比较，而非与每轮最优决策比较。独立 FTRL 的基准上界（Eq. 2）为 $R_T(U)\leq2\sum_i\sqrt{T_i}\leq2\sqrt{NT}$ 。

**Loss linearisation：** 要控制两个函数值之差，只需找到被减函数值的下界。凸性提供全局支撑超平面，因此

$$
\ell_t(x_t)-\ell_t(u)\leq\langle g_t,x_t-u\rangle.
$$

这让算法只需当前梯度即可控制非线性损失的遗憾，并使后续分解成为可能。下文内积中将矩阵行视为对应的决策向量。

### MT-FTRL (Algorithm 1, Theorem 1)

已有算法用任务交互矩阵 $A=(N+1)I_N-\mathbf1_N\mathbf1_N^\top$ 构造 Mahalanobis regularizer：

$$
\lVert X\rVert _A^2=\mathrm{Tr}(X^\top AX)
=\sum_i\lVert X_{i:}\rVert _2^2+\sum_{i\lt j}\lVert X_{i:}-X_{j:}\rVert _2^2.
$$

第一项稳定决策，第二项惩罚任务差异。任务方差 $\sigma^2(U)=\frac1{N-1}\sum_i\lVert U_{i:}-\bar u\rVert _2^2$ ，其中 $\bar u=\frac1N\sum_iU_{i:}$ ，衡量固定比较决策的离散程度（单任务时取零）。

真实方差事先未知，因此并行运行多个专家 $\xi\in\Xi=\lbrace 1/N,\ldots,1\rbrace$ 。每个专家使用不同方差约束和学习率：

$$
X_t^{(\xi)}=\arg\min_{X\in\mathcal U,\;\sigma^2(X)\leq\xi}
\left\lbrace \eta_{t-1}^{(\xi)}\left\langle\sum_{s\lt t}G_s,X\right\rangle+\frac12\lVert X\rVert _A^2\right\rbrace .
$$

其中 $G_s=e_{i_s}g_s^\top$ 仅在激活任务对应行非零； $\mathcal U$ 为所有行均可行的矩阵集合； $\eta_{t-1}^{(\xi)}=N\sqrt{1+\xi(N-1)}/\beta_{t-1}$ 。专家预测通过 Hedge 混合，权重正比于 $\exp(-\sqrt{\ln N}\,L_{t-1}^{(\xi)}/\beta_{t-1})$ ， $L_{t-1}^{(\xi)}$ 是该专家的累计线性损失。历史表现较好的专家获得更大权重。

Theorem 1（引用已有研究）：完全图上取 $\beta_{t-1}=\sqrt t$ ，可得 $R_T(U)=\widetilde{\mathcal O}(\sqrt{1+\sigma^2(U)(N-1)}\sqrt T)$ 。波浪号表示隐藏关于 $N$ 的对数因子。算法不需要事先知道比较决策方差。

## 3. Algorithm and Analysis

### 3.1 MT-CO₂OL (Algorithm 2)

对于路径图 `1 — 2 — 3`，节点 2 在内部同时维护任务 1、2、3 的模型；节点 1 和 3 无需直接通信。这种局部算法中的完全图称为 Virtual Clique。每个节点 $j$ 运行一个局部 AlgoClique（例如 MT-FTRL），维护 $Y_t^{(j)}\in\mathbb R^{N_j\times d}$ 。

一轮算法只有三个核心操作：

1. Fetch & Predict：激活节点 $i_t$ 获取邻居对自身任务的预测，计算

   $$
   x_t=\sum_{j\in\mathcal N_{i_t}}w_{i_tj}[Y_t^{(j)}]_{i_t:},\qquad
   \sum_{j\in\mathcal N_i}w_{ij}=1,\quad w_{ij}\geq0.
   $$

2. Feedback：观察 $g_t$ ，向邻居 $j$ 发送任务编号及加权梯度 $w_{i_tj}g_t$ 。
3. Update：各邻居使用收到的线性损失更新自己的局部 MT-FTRL；只需要局部计时。邻居内部的耦合使信息能够间接影响其他任务。

#### Worked example — 信息共享与更新

仍考虑三个节点的路径图，决策为标量。假设节点 2 被激活，三个局部算法对任务 2 的预测为 $0.4,0.5,0.7$ ，均匀权重下实际预测为 $8/15\approx0.5333$ 。若损失为 $\ell(x)=-0.6x$ ，则梯度为 $-0.6$ ，三个局部算法各收到 $-0.2$ 。

观察节点 1 内部的两个任务。若单独考虑这条梯度的影响，令历史累计梯度为零、教学学习率为 $\eta=1$ ，则新的局部 FTRL 子问题为

$$
\min_{a,b\in[-1,1]}-0.2b+a^2+b^2-ab.
$$

$a,b$ 分别对应任务 1、2。令两个偏导为零，得到 $2a-b=0$ 、 $2b-a=0.2$ ，所以 $a=1/15$ 、 $b=2/15$ 。该解满足两个任务的候选方差约束。虽然只有任务 2 收到梯度，任务 1 的模型也发生变化。若去掉耦合项，任务 1 的更新为零。

此处预测、学习率与零历史更新均为独立的教学设定，后半段是隔离单条梯度作用的算例，而非原文 Algorithm 2 的连续运行轨迹。

### 3.2 Regret Decomposition (Lemma 2)

将加权预测代入线性化遗憾，并利用权重和为 1，得到

$$
\begin{aligned}
R_T(U)&\leq\sum_t\langle g_t,x_t-U_{i_t:}\rangle\cr
&=\sum_j\sum_{t:i_t\in\mathcal N_j}
\langle w_{i_tj}g_t,[Y_t^{(j)}]_{i_t:}-U_{i_t:}\rangle\cr
&=\sum_j R_T^{(j)}(U^{(j)}).
\end{aligned}
$$

$U^{(j)}$ 是全局比较矩阵中邻域对应的行， $R_T^{(j)}$ 是局部算法在加权线性损失上的遗憾。凸性提供不等式，内积线性性提供分解。发送加权梯度而非原梯度，正是为了使局部损失与全局预测权重一致。

以上例取任务 2 的比较决策 $u=0.8$ ，全局遗憾为 $0.16$ ，三个局部线性遗憾分别为 $0.08,0.06,0.02$ ，总和恰为 $0.16$ （线性损失取等号）。

### 3.3 Main regret bounds (Theorem 3, Corollary 4, Theorems 5–6)

令 $\sigma_j^2$ 为邻域 $\mathcal N_j$ 内比较决策的方差， $\sigma_{\max}^2=\max_j\sigma_j^2$ ， $S_j=\sum_{i\in\mathcal N_j}T_i$ 。

**Adversarial activations (Theorem 3)：** 局部 MT-FTRL 的学习率以最大权重和局部计时设定。主要上界为

$$
R_T(U)=\widetilde{\mathcal O}\left(\sum_j\max_{i\in\mathcal N_j}w_{ij}\sqrt{1+\sigma_j^2(N_j-1)}\sqrt{S_j}\right).
$$

均匀权重 $w_{ij}=1/N_i$ 下，若图为 $K$ -正则图（每个节点有 $K$ 个其他邻居），Corollary 4 化简为

$$
R_T(U)=\widetilde{\mathcal O}\left(\sqrt{1+K\sigma_{\max}^2}\sqrt{\frac{NT}{K+1}}\right).
$$

**Stochastic activations (Theorem 5)：** 令 $q_i$ 为激活概率， $Q_j=\sum_{i\in\mathcal N_j}q_i$ 。局部算法可以用条件概率 $q_i/Q_j$ 对梯度平方进行加权，而非只考虑最坏权重。采用 $w_{ij}=q_j/Q_i$ 及相应学习率时，得到

$$
\mathbb E[R_T(U)]=\widetilde{\mathcal O}\left(\sqrt{1+\sigma_{\max}^2(N_{\max}-1)}\sqrt{\alpha(G)T}\right).
$$

$N_{\max}=\max_j N_j$ ， $\alpha(G)$ 为最大独立集大小。概率未知时，原文 Remark 2 提出先估计再学习的两阶段策略。

**Lower bounds (Theorem 6)：** 对任意遵循通信协议的算法，存在困难的激活及梯度序列；在某些正则图上，下界与上界的主要量级匹配。下界是问题最坏情况下的难度，不是每次运行的损失下限。上界则是特定算法在相应假设下的性能保证，并不意味着实际误差必然达到该值。

## 4. A Private Variant

梯度可能泄露原始数据，例如平方损失 $\ell(x)=(x-z)^2/2$ 给出 $z=x-g$ 。作者以树形聚合发布带噪累计统计量，构造 DPMT-CO₂OL（Algorithm 3, Theorems 7–8）。额外隐私代价随 $T$ 多对数增长，但更严格的隐私要求会增大噪声。这是信息共享与隐私保护之间的权衡。

## 5. Experiments

原文 Figures 1、3 使用合成数据：30 个节点，Erdős–Rényi 图连边概率 0.9，48 次独立图采样，均匀随机激活，Figure 3 的总轮数为 150,000。观测为 $z_t\sim\mathcal N(U_{i_t:},10^{-4}I_d)$ ，损失为 $\lVert x-z_t\rVert _2^2/2$ 。通过图拉普拉斯控制任务相关性。实验采用 Krichevsky–Trofimov 自适应变体（Appendix C），而非直接使用 Hedge 版本。

| 任务相似程度 | 实验中占优的方法 |
|---|---|
| 非常相似 | ST-FTRL（单任务共享） |
| 中间范围 | MT-CO₂OL（多任务共享） |
| 差异较大 | i-FTRL（独立学习） |

[原文实验与图表](https://arxiv.org/html/2310.17385v2#S5)。结果支持适度共享的价值，但不能证明在实际工业数据或稀疏通信图上也有同样优势。ST-FTRL 还拥有损失函数 oracle，而本文仅需实际预测处的梯度。

## 6. Conclusion & Research Exploration

### Research Problem & Idea — 研究问题与核心思想

通过虚拟完全图、加权预测及反馈，把任意网络的多任务在线学习归约为已有局部优化问题。最有启发性的是先设计可分解结构，再证明算法性能。

### Research Gap & Potential Directions — 研究缺口与潜在方向

本文采用固定比较决策与固定通信图。作者提出时变通信图、个性化隐私和更严格的消息约束等方向。我们重点保留 R1：历史最优不代表未来最优，能否在局部通信及任务差异随时间变化的条件下控制 Dynamic Regret？已有动态遗憾与去中心化优化研究，具体创新性尚未验证。

### Personal Interest — 个人研究兴趣

P3 比 P0 更容易理解，尤其是研究缺口的形成与算法构造；对复杂遗憾界证明的兴趣较低。目前尚不确定这是数学理解难度造成的，还是自身研究偏好。暂不锁定方向。
