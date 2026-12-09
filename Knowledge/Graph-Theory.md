# Graph Theory

<a name="communication-graph"></a>

## 1. Communication graph（通信图）

无向图 $G=(V,E)$ 由节点集合 $V=[N]=\lbrace 1,\ldots,N\rbrace$ 和边集合 $E$ 组成。若 $\lbrace i,j\rbrace \in E$ ，则节点 $i,j$ 可以双向直接通信。本文讨论简单无向图，不把自环计入边集合。

<a name="closed-neighborhood"></a>

### Closed neighborhood（闭邻域）

$$
\mathcal N_i=\lbrace i\rbrace \cup\lbrace j\in V:\lbrace i,j\rbrace \in E\rbrace ,\qquad N_i=\lvert \mathcal N_i\rvert .
$$

闭邻域包含节点自身， $\lvert \cdot\rvert$ 表示集合的元素数量，因此 $N_i$ 等于节点度数加 1。定义 $N_{\min}=\min_i N_i$ 、 $N_{\max}=\max_i N_i$ 。

**算例：** 路径图 $1-2-3-4$ 的闭邻域分别为 $\lbrace 1,2\rbrace$ 、 $\lbrace 1,2,3\rbrace$ 、 $\lbrace 2,3,4\rbrace$ 、 $\lbrace 3,4\rbrace$ ，故 $N_{\min}=2,N_{\max}=3$ 。节点知道自己的邻域，不代表知道完整图结构。理论分析可以使用全局图参数，但去中心化算法不能默认每个节点都能获取这些参数。

<a name="complete-graph"></a>

## 2. Complete graph and regular graph（完全图与正则图）

Complete Graph $K_N$ 中任意两个不同节点直接相连；Empty Graph 不含任何边。Clique（团）是任意两个不同节点均直接相连的节点子集。

<a name="regular-graph"></a>

$K$ -regular Graph 指每个节点均具有 $K$ 个直接邻居，故 $N_i=K+1$ 。例如六节点环形图为 2-regular graph，完全图 $K_N$ 为 $(N-1)$ -regular graph。Union of Cliques 表示图由若干互不相连的完全图组成。

<a name="virtual-clique"></a>

### Virtual clique（虚拟完全图）

在 MT-CO₂OL 中，每个节点 $j$ 在自己的设备上维护覆盖 $\mathcal N_j$ 的多任务学习算法。局部算法可以联合优化邻域内全部任务，即使两个邻居之间没有直接通信边。虚拟完全图是计算结构，不是新增真实通信连接。

例如路径图 $1-2-3$ 中，节点 2 可以同时维护三个任务的模型。节点 1 的梯度可通过节点 2 内部的[任务耦合](Online-Learning.md#task-coupling)影响任务 3 的模型，节点 3 之后被激活时再获取该预测；不需要在一轮内进行多跳通信。

<a name="independence-number"></a>

## 3. Independence number（独立数）

Independent Set 是任意两个不同节点之间均无边的节点子集 $S\subseteq V$ 。独立数为最大独立集的大小：

$$
\alpha(G)=\max\lbrace \lvert S\rvert :S\subseteq V,\ \forall i\ne j\in S,\ \lbrace i,j\rbrace \notin E\rbrace .
$$

例如五节点路径图的最大独立集之一是 $\lbrace 1,3,5\rbrace$ ，故 $\alpha(G)=3$ 。空图的独立数为 $N$ ，完全图为 1。独立数描述无法直接相互通信的节点集合的最大规模；不代表它们之间不存在间接通信。

<a name="two-independence-number"></a>

### Two-independence number（二阶独立数）

二阶独立集要求不同节点的图距离至少为 3（不连通时距离为无穷），等价于其闭邻域两两不相交。最大此类集合大小记为 $\alpha_2(G)$ 。例如六节点路径图中 $\lbrace 2,5\rbrace$ 的闭邻域不重叠，且无法选择三个满足条件的节点，因此 $\alpha_2(G)=2$ 。它可用于构造局部信息互不共享的困难实例和遗憾下界。

<a name="domination-number"></a>

## 4. Domination number（支配数）

Dominating Set 是满足 $\bigcup_{j\in S}\mathcal N_j=V$ 的节点集合 $S$ 。最小支配集的大小为

$$
\gamma(G)=\min\lbrace \lvert S\rvert :S\subseteq V,\ \bigcup_{j\in S}\mathcal N_j=V\rbrace .
$$

例如六节点路径图中， $\mathcal N_2=\lbrace 1,2,3\rbrace$ ， $\mathcal N_5=\lbrace 4,5,6\rbrace$ ，故 $\lbrace 2,5\rbrace$ 是支配集。单个节点最多覆盖三个节点，所以 $\gamma(G)=2$ 。

独立集关心选中的节点是否直接相邻；支配集关心选中的节点能否覆盖整个网络，两者的优化目标不同。寻找一般图的最小支配集是 NP-hard 问题，因此依赖全局最小支配集的权重方案不一定便于去中心化实现。

**相关论文：** [Multitask Online Learning: Listen to the Neighborhood Buzz](https://arxiv.org/abs/2310.17385)。
