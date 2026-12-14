# Robust Markov Decision Processes（鲁棒马尔可夫决策过程）

**Reference:** Suilen, Badings, Bovy, Parker & Jansen, *Robust Markov Decision Processes: A Place Where AI and Formal Methods Meet* (2024), [arXiv:2411.11451v2](https://arxiv.org/html/2411.11451v2).

**Scope:** MDP 与动态规划、RMDP 的不确定性结构及求解、MEMDP、POMDP、统计学习。以下按知识依赖组织；数值算例为学习时构造。

<a name="mdp"></a>

## 1. Markov Decision Process (MDP)

MDP 描述序贯决策：决策者观察当前状态，选择动作，获得即时奖励，环境再产生下一状态。

$$
M=(S,s_\iota,A,P,R).
$$

| Symbol | Meaning |
|---|---|
| $S$ | State space，状态集合 |
| $s_\iota$ | Initial state，初始状态 |
| $A(s)$ | 状态 $s$ 下可用动作集合 |
| $P(s,a,s')$ | 在 $s$ 执行 $a$ 后转移至 $s'$ 的概率 |
| $R(s,a)$ | Immediate reward，即时奖励 |

对每个合法状态—动作对，$P(s,a,\cdot)$ 是一个概率分布，故 $\sum_{s'}P(s,a,s')=1$ 。

**Markov property（马尔可夫性质）：** 给定当前状态与动作，下一状态的分布不再依赖此前历史。

$$
\Pr(s_{t+1}\mid s_0,a_0,\ldots,s_t,a_t)=P(s_t,a_t,s_{t+1}).
$$

### Policy vs. action（策略与动作）

Action 是一次具体选择；Policy 是根据状态或历史决定动作的规则。

| Policy type | Definition |
|---|---|
| Stationary deterministic | $a_t=\pi(s_t)$ |
| Stationary randomized | $a_t\sim\pi(\cdot\mid s_t)$ |
| History-dependent | $a_t\sim\pi(\cdot\mid h_t)$ |

固定确定性策略后，给定状态即可确定动作；固定随机策略后，只确定动作分布。无论哪种，下一状态仍由环境随机产生。

$$
s_t\xrightarrow{\pi}a_t\xrightarrow{P}s_{t+1}.
$$

### Induced DTMC（诱导离散时间马尔可夫链）

为什么需要诱导链？MDP 尚未确定动作，因此单凭当前状态不能唯一确定下一状态分布。固定平稳策略之后，动作选择可以通过全概率公式边缘化：

$$
P_\pi(s,s')=\sum_{a\in A(s)}\pi(a\mid s)P(s,a,s').
$$

$$
R_\pi(s)=\sum_{a\in A(s)}\pi(a\mid s)R(s,a).
$$

给定策略与转移模型后，原决策问题变成概率过程的评估问题。固定策略但模型仍未知时，则诱导一族可能的 DTMC。

**算例：** 机器正常时，维护后保持正常的概率为 0.9，不维护为 0.6。若策略以 0.6 的概率维护、0.4 的概率不维护，则

$$
P_\pi(N,N)=0.6\times0.9+0.4\times0.6=0.78.
$$

一般历史依赖策略需要将充分的历史纳入诱导链状态；若策略依赖过去动作，仅保留状态序列不一定充分。

<a name="dynamic-programming"></a>

## 2. Classical Dynamic Programming（经典动态规划）

### Value function and action-value function

- $V_\pi(s)$ ：从状态 $s$ 出发始终遵循策略 $\pi$ 的期望累计收益。
- $Q_\pi(s,a)$ ：从 $s$ 出发第一步强制采取 $a$ ，之后遵循 $\pi$ 的期望累计收益。
- $V^{\ast},Q^{\ast}$ ：后续采用最优策略时对应的价值。

对于无折扣累计奖励，

$$
Q_\pi(s,a)=R(s,a)+\sum_{s'}P(s,a,s')V_\pi(s').
$$

当前动作由固定策略决定时，

$$
V_\pi(s)=\sum_{a\in A(s)}\pi(a\mid s)Q_\pi(s,a).
$$

若当前也采用最优决策，则

$$
V^{\ast}(s)=\max_{a\in A(s)}Q^{\ast}(s,a).
$$

$\max$ 返回最大价值；$\arg\max$ 返回实现最大值的动作（并列时选取其中一个）。

### Objectives and initialization（目标与初始化）

| Objective | 优化目标 | 边界值与初始化 |
|---|---|---|
| Reach-reward | 到达目标前累计奖励 | 目标集合 $T$ 为 0；按奖励语义预处理无穷值；其余初始化 0 |
| Reachability | 到达 $T$ 的概率 | $T$ 为 1；无法到达 $T$ 的状态为 0；其余初始化 0 |
| Discounted reward | 折扣累计奖励 | 全部初始化 0；折扣因子 $0\leq\gamma\lt1$ |

原综述采用 PRISM reach-reward 语义：若正概率永远不到达目标，则该策略的期望到达奖励记为无穷大。因此最大化问题可预先确定

$$
S^\infty=\{s:\exists\pi,\ \Pr_s^\pi(\mathrm{reach}\ T)\lt1\}.
$$

这些状态最优价值为无穷大；剩余待更新集合为 $S^?=S\setminus(T\cup S^\infty)$ 。注意这里是存在某个策略，而非所有策略；最大化可达性时不能直接沿用这个集合作为零值集合。

三种目标的 Bellman 更新（只更新非边界状态）：

$$
V^{(n+1)}(s)=\max_{a\in A(s)}
\left[R(s,a)+\sum_{s'}P(s,a,s')V^{(n)}(s')\right].
$$

$$
V^{(n+1)}(s)=\max_{a\in A(s)}
\sum_{s'}P(s,a,s')V^{(n)}(s').
$$

$$
V^{(n+1)}(s)=\max_{a\in A(s)}
\left[R(s,a)+\gamma\sum_{s'}P(s,a,s')V^{(n)}(s')\right].
$$

### Value iteration vs. policy iteration

Value iteration 从价值估计出发，每轮比较所有动作，更新所有状态的价值；收敛后提取策略。Policy iteration 从一套策略出发，先固定策略求其价值，再用该价值改进策略。

策略评估可以用 Bellman 迭代，亦可在诱导链上求值；确定性策略下只需计算被指定动作。策略改进用旧策略的完整价值评价所有可用动作：

$$
\pi_{\mathrm{new}}(s)\in\arg\max_a Q_\pi(s,a).
$$

在折扣等标准条件下，精确评估与贪心改进给出最优策略；一般无折扣问题需检查相应终止与收敛条件。

<a name="rmdp"></a>

## 3. Robust MDP (RMDP)

普通 MDP 已知转移函数；RMDP 只知道允许的转移模型集合 $\mathcal P$ 。

$$
M=(S,s_\iota,A,\mathcal P,R).
$$

以静态模型不确定性、累计奖励为例，目标为

$$
\sup_\pi\inf_{P\in\mathcal P}
\mathbb E_{\pi,P}\left[\sum_{t=0}^{H-1}R(s_t,a_t)\right].
$$

Agent 选择策略以最大化收益；Nature 是表示最不利模型选择的数学角色，不一定是现实中的对手。鲁棒价值保证的是最坏模型下的**期望**收益，而非每次随机执行的实际收益。

### Rectangularity（矩形性）

矩形性描述不同转移概率分布的可选集合是否能够分解，而不是随机变量的概率独立性。

考虑三个未知参数 $x,y,z$ ，分别属于 $(s_0,a),(s_0,b),(s_2,a)$ 三个状态—动作对；每个分布其余概率为对应参数的补数。

| Type | Example | Independent units |
|---|---|---|
| $(s,a)$-rectangular | $x,y,z\in[0.1,0.9]$ | 每个状态—动作对 |
| $s$-rectangular | $x\in[0.1,0.4],y=2x,z\in[0.1,0.9]$ | 每个状态 |
| Non-rectangular | $x\in[0.1,0.4],y=2x,z=x$ | 存在跨状态约束 |

形式上，状态—动作矩形性要求

$$
\mathcal P=\prod_{(s,a)}\mathcal P(s,a).
$$

状态矩形性只要求 $\mathcal P=\prod_s\mathcal P(s)$ ，允许同一状态的动作之间耦合。前者是后者的特例。

**为什么非矩形性不能直接逐状态取最坏值？** 假设两阶段收益分别为 $10x$ 与 $10(1-z)$ ，$x,z\in[0.1,0.4]$ 。独立最小化得到 $1+6=7$ ；若必须满足 $z=x$ ，则

$$
\min_x[10x+10(1-x)]=10.
$$

独立取最坏值会拼接一个不合法的模型。这个例子说明可分解性失效，并非声称所有非矩形问题都不能使用任何动态规划。

### Uncertainty semantics（不确定性语义）

| Assumption | Question |
|---|---|
| Static uncertainty | Nature 选择的参数是否必须在后续保持一致？ |
| Dynamic uncertainty | 是否允许访问时重新选取概率分布？ |
| Last-action observability | Nature 是否知道 Agent 本轮实际抽取的动作？ |
| Graph preservation | 所有候选模型是否具有相同的正概率边？ |

矩形性描述跨状态、动作的约束；静态/动态描述跨时间的约束。两者不能混淆。综述 Lemma 1 在其状态—动作矩形与平稳策略等条件下给出静态、动态鲁棒价值的一致性；不能推广到任意非矩形或部分可观测模型。

最近动作可观测性算例：令两个动作的期望收益为 $100-50x$ 与 $50+50x$ ，$x\in[0.1,0.9]$ 。Nature 若看到实际动作，可分别选取不利端点，价值为 55；若只能知道随机策略而看不到此次动作，各以一半概率选择两个动作可保证期望 75，而 $x=0.5$ 给出相同上界。随机化在动作耦合时可能具有价值。

<a name="robust-dynamic-programming"></a>

## 4. Robust Dynamic Programming（鲁棒动态规划）

在适合局部鲁棒 Bellman 更新的状态—动作矩形模型中，

$$
\underline Q^{(n+1)}(s,a)=R(s,a)+
\inf_{p\in\mathcal P(s,a)}\sum_{s'}p(s')\underline V^{(n)}(s').
$$

$$
\underline V^{(n+1)}(s)=\max_{a\in A(s)}\underline Q^{(n+1)}(s,a).
$$

内层 inf 选择最不利转移分布，外层 max 选择价值最大的动作。折扣目标在未来价值项前乘 $\gamma$ 。若内层取上确界，则为 optimistic dynamic programming。

### Complete worked example（完整算例）

三个状态 $s_0,s_1,s_2$ ，其中 $s_2$ 是终止状态。所有转移与奖励如下，$p,q$ 可以独立选取。

| State | Action | Reward | Probability to $s_1$ | Probability to $s_2$ |
|---|---|---:|---|---|
| $s_0$ | $a$ | 2 | $p\in[0.6,0.8]$ | $1-p$ |
| $s_0$ | $b$ | 5 | $q\in[0.1,0.3]$ | $1-q$ |
| $s_1$ | $c$ | 10 | 0 | 1 |
| $s_2$ | 结束 | 0 | — | — |

目标：最大化最坏期望累计收益。最多两次动作即终止。

### Robust value iteration（鲁棒价值迭代）

初始化 $\underline V^{(0)}=(0,0,0)$ 。采用同步更新，即本轮所有状态均使用上一轮的价值。

第一轮只看到一步奖励：

$$
\begin{aligned}
Q^{(1)}(s_0,a)&=2+\min_p[p\cdot0+(1-p)\cdot0]=2,\cr
Q^{(1)}(s_0,b)&=5+\min_q[q\cdot0+(1-q)\cdot0]=5,\cr
V^{(1)}(s_0)&=\max(2,5)=5,\cr
V^{(1)}(s_1)&=10+0=10,\qquad V^{(1)}(s_2)=0.
\end{aligned}
$$

第二轮开始考虑从 $s_1$ 获得的未来奖励：

$$
\begin{aligned}
Q^{(2)}(s_0,a)&=2+\min_{p\in[0.6,0.8]}10p=8,\cr
Q^{(2)}(s_0,b)&=5+\min_{q\in[0.1,0.3]}10q=6,\cr
V^{(2)}(s_0)&=\max(8,6)=8,\cr
V^{(2)}(s_1)&=10,\qquad V^{(2)}(s_2)=0.
\end{aligned}
$$

第三轮再次使用 $(8,10,0)$ ，得到相同结果。

| Iteration | $Q(s_0,a)$ | $Q(s_0,b)$ | $V(s_0)$ | $V(s_1)$ | $V(s_2)$ |
|---:|---:|---:|---:|---:|---:|
| 0 | — | — | 0 | 0 | 0 |
| 1 | 2 | 5 | 5 | 10 | 0 |
| 2 | 8 | 6 | 8 | 10 | 0 |
| 3 | 8 | 6 | 8 | 10 | 0 |

达到不动点后提取策略：

$$
\pi^{\ast}(s_0)=a,\qquad\pi^{\ast}(s_1)=c.
$$

第一轮动作 $b$ 看起来更好，第二轮未来价值传递到 $s_0$ 后才发现 $a$ 更好。

### Robust policy iteration（鲁棒策略迭代）

使用完全相同的模型。初始化确定性策略 $\pi_0(s_0)=b,\pi_0(s_1)=c$ 。

**第一次评估：** 固定策略，不允许比较其他动作。

$$
V_{\pi_0}^{(n+1)}(s)=R(s,\pi_0(s))+
\inf_{p\in\mathcal P(s,\pi_0(s))}
\sum_{s'}p(s')V_{\pi_0}^{(n)}(s').
$$

从零初始化：

| Evaluation iteration | $V_{\pi_0}(s_0)$ | $V_{\pi_0}(s_1)$ | $V_{\pi_0}(s_2)$ |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1 | 5 | 10 | 0 |
| 2 | 6 | 10 | 0 |
| 3 | 6 | 10 | 0 |

第二轮 $V_{\pi_0}(s_0)=5+0.1\times10=6$ ，第三轮确认收敛。

**第一次改进：** 使用评估完成的旧策略价值 $V_{\pi_0}=(6,10,0)$ 计算所有动作，第一步可改变，之后仍遵循旧策略。

$$
Q_{\pi_0}(s_0,a)=2+0.6\times10=8,\qquad
Q_{\pi_0}(s_0,b)=5+0.1\times10=6.
$$

因此新策略 $\pi_1(s_0)=a,\pi_1(s_1)=c$ 。

**第二次评估：** 固定新策略。为展示完整过程重新从零开始（也可以在适当条件下使用旧值初始化）。

| Evaluation iteration | $V_{\pi_1}(s_0)$ | $V_{\pi_1}(s_1)$ | $V_{\pi_1}(s_2)$ |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1 | 2 | 10 | 0 |
| 2 | 8 | 10 | 0 |
| 3 | 8 | 10 | 0 |

第二轮 $V_{\pi_1}(s_0)=2+0.6\times10=8$ 。

**第二次改进：** 再比较两个动作，仍得到 8 与 6，因此 $\pi_2=\pi_1$ ，策略稳定并结束。

随机平稳策略的评估在此矩形设定下可写作

$$
V_\pi^{(n+1)}(s)=\sum_a\pi(a\mid s)
\left[R(s,a)+\inf_{p\in\mathcal P(s,a)}\sum_{s'}p(s')V_\pi^{(n)}(s')\right].
$$

不能将该逐动作最小化直接推广到动作耦合且 Nature 看不到抽取动作的模型。

| | Robust VI | Robust PI |
|---|---|---|
| Initialization | 价值 | 策略 |
| Action comparison | 每轮更新 | 改进阶段 |
| Fixed-policy evaluation | 不单独进行 | 精确评估后改进 |
| Result in example | $(8,10,0)$ | $(8,10,0)$ |

### Planning vs. execution（求解与执行）

上述两种算法都只是数学计算。更新 $V(s_0)$ 并不是系统从 $s_0$ 转移到其他状态。得到策略之后才实际执行动作。

假设真实 $p=0.7$ （Agent 不知道），从 $s_0$ 执行 $a$ 获得 2，随后以 0.7 概率进入 $s_1$ 再执行 $c$ 获得 10；以 0.3 概率直接结束。单次实际收益为 12 或 2，真实期望为 9。

$$
\min_{p\in[0.6,0.8]}[12p+2(1-p)]=8.
$$

所以 8 是最坏期望收益，不是每次至少获得 8 的逐轨迹保证。迭代编号 $n$ 与实际交互时间 $t$ 必须区分。

<a name="uncertainty-sets"></a>

## 5. Typical uncertainty sets（典型不确定性集合）

### Interval MDP

每个转移概率具有上下界 $\check P(s,a,s')\leq P(s,a,s')\leq\hat P(s,a,s')$ ，且分布必须归一化。

对固定状态—动作对，内层最小化为线性规划：先分配所有下界，再按下一状态价值从小到大分配剩余概率，直至达到总和 1 或相应上界。

| Next state | Value | Lower | Upper | Worst probability |
|---|---:|---:|---:|---:|
| $s_1$ | 10 | 0.1 | 0.5 | 0.5 |
| $s_2$ | 20 | 0.2 | 0.6 | 0.4 |
| $s_3$ | 50 | 0.1 | 0.7 | 0.1 |

初始分配 $(0.1,0.2,0.1)$ ，剩余 0.6；先给 $s_1$ 增加 0.4，再给 $s_2$ 增加 0.2。最坏未来期望价值为 $5+8+5=18$ 。

### L1-MDP

给定参考分布 $\widetilde P$ 与半径 $d(s,a)$ ，要求

$$
\lVert P(s,a)-\widetilde P(s,a)\rVert_1\leq d(s,a).
$$

仍需满足非负与概率归一化约束。Nature 将概率质量从高价值状态转到低价值状态；转移质量 $m$ 消耗 $2m$ 的 L1 距离预算。

例如价值为 $(10,20,50)$ ，参考概率 $(0.3,0.3,0.4)$ ，$d=0.4$ 。从第三个状态向第一个转移 0.2，得到 $(0.5,0.3,0.2)$ ，价值由 29 降为 21。

<a name="memdp"></a>

### Multi-Environment MDP (MEMDP)

$$
M=(S,s_\iota,A,\{P_i\}_{i\in I},R).
$$

有限个候选环境共享状态、动作和奖励结构，但转移函数不同。真实环境编号 $i$ 未知且固定。

| Parameter | Environment 1 | Environment 2 |
|---|---:|---:|
| $P(s_0,a,s_1)$ | 0.6 | 0.8 |
| $P(s_0,b,s_1)$ | 0.3 | 0.1 |

不能把第一个环境的 0.6 和第二个环境的 0.1 拼成一个新的真实环境。因此有限候选模型通常是非矩形的（并非必然）。历史观测可提供环境身份的信息，故历史依赖策略可能优于只看物理状态的策略。

<a name="pomdp"></a>

## 6. POMDP and Robust POMDP（部分可观测决策）

| Model | Physical state observed? | Transition model known? |
|---|---|---|
| MDP | Yes | Yes |
| RMDP | Yes | No |
| POMDP | Partially | Yes |
| Robust POMDP | Partially | No |

POMDP 中决策者只能获得观测 $o_t$ ，可用历史信息形成 Belief State：

$$
b_t(s)=\Pr(s_t=s\mid h_t).
$$

在固定已知概率模型下，信念可以用贝叶斯公式递归更新。MEMDP 可以嵌入一个 POMDP：扩展真实状态为 $(s_t,i)$ ，只观察 $s_t$ ，隐藏编号 $i$ 固定不变。

给定正先验 $b_t(i)$ ，观测下一状态后的更新为

$$
b_{t+1}(i)=
\frac{b_t(i)P_i(s_t,a_t,s_{t+1})}
{\sum_j b_t(j)P_j(s_t,a_t,s_{t+1})}.
$$

例如两个环境先验各为 0.5，执行 $a$ 后进入 $s_1$ ，第二个环境后验为 $0.8/(0.6+0.8)=4/7$ 。信念是关于真实环境的认知，而不是改变真实环境本身。

贝叶斯平均收益与逐模型最坏收益是不同目标；将 MEMDP 表述为普通 POMDP 并不自动解决鲁棒优化问题。部分可观测时静态与动态不确定性的价值一般不能直接视为等价。

<a name="learning"></a>

## 7. Learning under uncertainty（不确定性下的学习）

Aleatoric uncertainty 是给定真实模型后仍然存在的系统随机性；Epistemic uncertainty 是由于信息不足产生的模型不确定性。探索可以在适当可识别性条件下减少后者。

### Confidence sets（置信集合）

对固定状态—动作对，若有 $n$ 次独立伯努利观测，样本均值为 $\hat p$ ，真实概率为 $p^{\ast}$ ，Hoeffding 不等式给出

$$
\Pr(\lvert\hat p-p^{\ast}\rvert\geq\epsilon)\leq2e^{-2n\epsilon^2}.
$$

令右边等于 $\delta$ ，可得半径 $\epsilon=\sqrt{\log(2/\delta)/(2n)}$ ，置信区间为 $[\hat p-\epsilon,\hat p+\epsilon]\cap[0,1]$ 。这是固定样本数的保证，不自动适用于任意自适应停止时刻。多个转移分量同时覆盖需要联合置信控制。Weissman 等界可用于整个分布的 L1 置信区域。

**PAC (Probably Approximately Correct)：** 以至少 $1-\delta$ 的概率达到精度 $\epsilon$ 。例如学习策略的价值与真实最优价值之差不超过 $\epsilon$ 。Sample complexity 描述达到指定保证所需的样本数量。

有限候选模型的研究也可以构造对整个模型的序贯置信集合，而非分别估计每一条转移概率。这样能够保留原始模型之间的非矩形耦合。

<a name="steering"></a>

## 8. Connection to steering（与智能体引导的联系）

Huang et al. 的外层引导过程：

$$
\pi_{t+1}\sim f^{\ast}(\cdot\mid\pi_t,r+u_t).
$$

| MDP concept | Steering counterpart |
|---|---|
| State $s_t$ | Agents 的当前联合策略 $\pi_t$ |
| Action $a_t$ | Mediator 的激励 $u_t$ |
| Policy | Mediator 的引导策略 $\psi$ |
| Transition model $P_i$ | 候选学习动力学 $f_i$ |
| Hidden environment | 固定真实动力学 $f^{\ast}$ |

有限状态动作情形可借助 MEMDP 描述；真实动力学在整个引导过程中固定，故不能直接将每一步的局部最坏转移拼接为全局最坏模型。实际模型可能具有更一般的连续策略空间。

综述第六节提出进一步利用 MEMDP 固定隐藏环境结构，研究定量目标及高效求解方法；这是 2024 年综述的展望，不代表后续文献尚无成果。

**Further reading:** [Huang et al., ICLR 2025](../Papers/Learning%20to%20Steer%20Markovian%20Agents%20under%20Model%20Uncertainty.md)；[Multi-Environment POMDPs](https://arxiv.org/abs/2510.23744)。

