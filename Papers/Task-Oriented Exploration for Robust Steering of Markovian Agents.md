# Task-Oriented Exploration for Robust Steering of Markovian Agents

**Status:** Preliminary research idea, 2026-12-11  
**Base paper:** [Huang et al., ICLR 2025](Learning%20to%20Steer%20Markovian%20Agents%20under%20Model%20Uncertainty.md)  
**Keywords:** Task-Oriented Exploration, Robust Optimization, Model Identification, Sample Complexity, Optimal Stopping

## 1. Research motivation

原始想法：Huang 优化候选学习动力学上的平均净收益，但关注最坏 Steering Gap。是否可以直接优化最坏情况，或者在最坏 Gap 约束下优化平均净收益？

进一步文献比较显示，Minimax MDP、Constrained POMDP 和任务导向探索已有大量成果。因此研究重心从单纯改变目标函数，转为研究实现鲁棒引导究竟需要多少模型信息。

**Research question:** Can we achieve robust steering with less exploration by identifying only the model information relevant to the steering task?

核心直觉：Huang 的 FETE 先估计真实模型，再选择引导策略。我们希望在已经能够找到共同有效策略时，不再为了识别模型而继续探索。注意 Huang 的 belief-state 方法本身并不要求先识别模型，因此研究不能将完全识别说成所有现有方法的必要条件。

## 2. Robust steering formulations

简写 $L(\psi,f)=\beta\Delta_{\psi,T}(f)+C_{\psi,T}(f)$ ，$K=|\mathcal F|$ 。

### P1: Average optimization (Huang)

$$
\min_{\psi\in\Psi}\frac1K\sum_{f\in\mathcal F}L(\psi,f).
$$

### P2: Minimax steering

$$
\min_{\psi\in\Psi}\max_{f\in\mathcal F}L(\psi,f).
$$

初步推导（不是 Huang 的定理）：若存在 $\bar\psi$ 满足所有模型下 $\Delta_{\bar\psi,T}(f)\leq\epsilon$ ，且 $0\leq C_{\psi,T}(f)\leq C_{\max}$ ，则任何达到最小值的 $\psi_R^{\ast}$ 满足

$$
\begin{aligned}
\beta\max_f\Delta_{\psi_R^{\ast},T}(f)
&\leq\max_f L(\psi_R^{\ast},f)\cr
&\leq\max_f L(\bar\psi,f)\cr
&\leq\beta\epsilon+C_{\max}.
\end{aligned}
$$

因此最坏 Gap 不超过 $\epsilon+C_{\max}/\beta$ 。相比原文的充分界没有显式 $K$ 因子，但目标已改变，不能据此断言平均收益更好。

### P3: Average optimization with robust constraints

$$
\begin{aligned}
\min_{\psi\in\Psi}\quad&\sum_{f\in\mathcal F}q_f L(\psi,f)\cr
\mathrm{s.t.}\quad&\Delta_{\psi,T}(f)\leq\epsilon,\quad
\forall f\in\mathcal F.
\end{aligned}
$$

$q_f$ 为归一化的名义权重。可取均匀权重，亦可研究后验权重。鲁棒性代价 (Price of Robustness) 是 P3 与相同权重下无约束问题的最优值差。

有限模型、有限状态动作情形下，这些问题可归入 ME-POMDP 或 constrained POMDP。特别地，令隐藏模型按正权重 $q_f$ 初始化，定义终端损失 $g_f=\mathbf 1_{\{f^{\ast}=f\}}(M-\eta^{\mathrm{goal}}(\pi_{T+1}))/q_f$ ，则 $\mathbb E[g_f]=\Delta_{\psi,T}(f)$ 。故逐模型约束可转为期望约束。这一归约本身不是拟主张的创新。

## 3. Task-oriented exploration

### 3.1 State-dependent common feasible strategies

设已经执行 $m$ 次干预，历史为 $h_m$ ，当前策略为 $\pi_{m+1}$ ，剩余时间为 $T-m$ 。$\mathcal F_m(h_m)$ 为置信模型集合。定义

$$
\mathcal S_{\epsilon,B}(f;h_m)=
\{\psi:\Delta^{\mathrm{rem}}_\psi(f;h_m)\leq\epsilon,
\ C^{\mathrm{rem}}_\psi(f;h_m)\leq B\}.
$$

这里 Gap 和成本是给定历史的后续条件期望，$B$ 为剩余期望成本限额，而非逐轨迹硬预算。

共同可行性条件：

$$
\bigcap_{f\in\mathcal F_m(h_m)}
\mathcal S_{\epsilon,B}(f;h_m)\neq\varnothing.
$$

有共同策略即允许停止探索，但不表示立即停止一定最优。继续探索可能降低引导成本，也可能消耗时间并把状态推离目标。

### 3.2 Illustrative workflow

以下是人为构造的有限、确定性教学例子，不是实验结果。

1. 初始候选模型为 $f_1,f_2,f_3,f_4$ 。提供 2 元补贴后，前三个模型预测合作概率为 30%，第四个预测为 10%。真实观测为 30%，故确定性例子中排除第四个模型。
2. 利用模拟器测试剩余模型下的备选策略（未在真实系统执行）。

| Steering strategy | $f_1$ Gap | $f_2$ Gap | $f_3$ Gap |
|---|---:|---:|---:|
| A | 0.3 | 0.5 | 2.5 |
| B | 0.8 | 0.7 | 1.8 |
| C | 2.0 | 1.6 | 0.2 |

要求 Gap 不超过 1，在所测试的方案中没有共同可行方案。需要优先区分 $f_3$ 与前两个模型。

| Next exploration | $f_1$ predicted cooperation | $f_2$ | $f_3$ |
|---|---:|---:|---:|
| 3 元补贴 | 40% | 50% | 40% |
| 5 元补贴 | 60% | 60% | 20% |

选择第二种探索并观测到 60%，在此确定性例子中排除 $f_3$ 。剩余模型 $f_1,f_2$ 不必继续区分。

3. 从新的当前状态与剩余时间出发，重新计算引导方案。

| Strategy | $f_1$ Gap | $f_2$ Gap | Worst Gap | Average cost |
|---|---:|---:|---:|---:|
| A | 0.1 | 1.5 | 1.5 | 10 |
| B | 1.8 | 0.2 | 1.8 | 12 |
| C | 0.4 | 0.6 | 0.6 | 15 |
| D | 0.8 | 0.9 | 0.9 | 8 |

取 $\beta=10$ 、均匀模型权重，C 的损失为 20，D 的损失为 16.5。两者均满足最坏 Gap 约束，因此选择 D。直到任务结束也无需知道真实模型是 $f_1$ 还是 $f_2$ 。

### 3.3 Statistical guarantee (elementary conditional bound)

若自适应停止时刻 $\tau$ 的模型集合以至少 $1-\delta$ 的概率包含真实模型，并且在所有保留真实模型的停止历史上，共同策略的条件期望 Gap 不超过 $\epsilon$ ，其他情况下的 Gap 由 $G_{\max}$ 界定，则由全期望公式

$$
\max_{f\in\mathcal F}\Delta_{\mathrm{total}}(f)
\leq\epsilon+\delta G_{\max}.
$$

应保证算法在有限 horizon 内具有明确定义的后续策略，包括未达到停止条件的情况。该界不等于逐轨迹保证，也没有证明停止时间或探索效率优势。

## 4. Literature review and comparison matrices

Legend: ✓ = explicit treatment; △ = partial/related setting; — = not the main result identified; ○ = proposed, not established. 矩阵为阶段性阅读记录，横线不表示已有理论无法推广。不能按勾号数量直接判断创新性。

### 4.1 Problem settings

| Work | Dynamics / setting | Source of uncertainty | State-changing exploration | Finite horizon or sample budget | Incentive steering |
|---|---|---|:---:|:---:|:---:|
| [Javdani et al. 2014, AISTATS](https://proceedings.mlr.press/v33/javdani14.html) | Bayesian hypothesis testing | Hidden hypothesis | — | △ | — |
| [Degenne & Koolen 2019, NeurIPS](https://arxiv.org/abs/1902.03475) | Bandit | Unknown arm distributions | — | △ | — |
| [Buchholz & Scheftelowitsch 2019, COR](https://doi.org/10.1016/j.cor.2019.04.004) | MDP | Uncertain model parameters | △ | △ | — |
| [Wagenmaker et al. 2021, ICML](https://proceedings.mlr.press/v139/wagenmaker21a.html) | Linear dynamical systems | Unknown system parameters | ✓ | ✓ | — |
| [Huang et al. 2025, ICLR](https://arxiv.org/abs/2407.10207) | Markovian agent learning | Fixed unknown learning dynamics | ✓ | ✓ | ✓ |
| [Widmer et al. 2025, AISTATS](https://proceedings.mlr.press/v258/widmer25a.html) | Mean-field game, no-regret agents | Unknown game model | ✓ | ✓ | ✓ |
| [Canyakmaz et al. 2025, L4DC](https://proceedings.mlr.press/v283/canyakmaz25a.html) | Game learning dynamics | Unknown dynamics | ✓ | ✓ | ✓ |
| [Bovy et al. 2025, NeurIPS](https://arxiv.org/abs/2510.23744) | ME-POMDP | Finite candidate environments | ✓ | △ | — |
| [Brice et al. 2026, preprint](https://arxiv.org/abs/2605.07537) | Finite-horizon MEPOMDP | Adversarial unknown initial environment/state | ✓ | ✓ | — |
| **Ours (planned)** | Markovian agent learning | Fixed unknown learning dynamics | ✓ | ✓ | ✓ |

### 4.2 Methodological contributions

| Work | Task-oriented information | No full identification required | Task-specific exploration bounds | Decision-region stopping | Worst-case optimization | Terminal gap + incentive cost |
|---|:---:|:---:|:---:|:---:|:---:|:---:|
| Javdani 2014 | ✓ | ✓ | △ | ✓ | — | — |
| Degenne 2019 | ✓ | ✓ | ✓ | ✓ | — | — |
| Buchholz 2019 | — | △ | — | — | ✓ | — |
| Wagenmaker 2021 | ✓ | △ | ✓ | △ | — | — |
| Huang 2025 | △ | △ | — | — | △ | ✓ |
| Widmer 2025 | △ | △ | △ | — | — | △ |
| Canyakmaz 2025 | △ | △ | — | — | — | △ |
| Bovy 2025 | — | ✓ | — | — | ✓ | — |
| Brice 2026 | — | ✓ | — | — | ✓ | — |
| **Ours (planned)** | ○ | ○ | ○ | ○ | ○ | ○ |

Huang 有完整模型识别的探索上界，但不等于任务相关探索上界；Widmer 的 cumulative gap/regret 与本文 terminal gap 不同；POMDP 允许把多智能体系统整体建模，不能仅凭多智能体设定声称更一般。

### 4.3 Core references and implications

- Javdani et al., *Near Optimal Bayesian Active Learning for Decision Making*: overlapping decision regions and Hyperedge Cutting. 共同可行策略与停止条件的直接前驱。
- Degenne & Koolen, *Pure Exploration with Multiple Correct Answers*: 多个正确答案下的纯探索复杂度。
- Wagenmaker et al., *Task-Optimal Exploration in Linear Dynamical Systems*: 任务与实例相关的样本复杂度，以及 TOPLE 算法。最重要的探索理论参考。
- Bovy et al., *Multi-Environment POMDPs*: 固定候选环境下鲁棒策略的精确与近似求解。
- Brice et al., *Multi-Environment POMDPs with Finite-Horizon Objectives*: 一般有限时间 MEPOMDP 问题的 PSPACE-completeness 与求解算法。
- [Emmenegger et al., Likelihood Ratio Confidence Sets for Sequential Decision Making, 2023](https://arxiv.org/abs/2311.04402): 序贯置信集合工具。
- [Walraven & Spaan, Column Generation Algorithms for Constrained POMDPs, 2018](https://doi.org/10.1613/JAIR.1.11216): 约束 POMDP 求解工具。
- [Monahan, Optimal Stopping in a Partially Observable Markov Process with Costly Information, 1980](https://doi.org/10.1287/opre.28.6.1319): 信息获取成本与最优停止的经典背景。

## 5. Main theoretical target

研究能否放宽 Huang Example 4.4 的全模型可区分性条件。

设四个模型中 $f_1,f_2$ 共享可行策略，$f_3,f_4$ 共享另一策略。教学示例：组内平方 Hellinger 距离为 0.001 和 0.002，组间最小距离为 0.3。完整识别可能受组内距离限制，而任务导向探索可能不需要区分组内模型。

拟研究的复杂度形式：

$$
T_{\mathrm{task}}=O\left(
\frac1{\zeta_{\mathrm{task}}}\log\frac{K}{\delta}
\right).
$$

这是待证明的目标，不是已有结果。不能简单将两两不兼容作为唯一判据：三个可行集合可能两两相交但整体交集为空。还必须处理随状态、剩余时间与成本变化的可行区域，以及共同探索激励是否存在。仅比较两个充分上界也不能证明真实样本复杂度的严格优势，需要下界或构造具体分离实例。

## 6. Reviewer questions and research plan

| Reviewer question | Required research |
|---|---|
| Novelty | 区分已有 DRD、task-optimal exploration、dual control 和 ME-POMDP；寻找 steering 特有的理论结果 |
| Exploration efficiency | 给出任务相关充分条件、复杂度上界及分离例子或下界 |
| Computational tractability | 研究有限状态动作下的求解与近似；报告运行时间 |
| Optimal stopping | 比较继续探索的信息价值与成本、状态变化、剩余时间 |
| Statistical validity | 使用适用于自适应采样与停止的模型置信集合 |
| Empirical evaluation | 与 FETE、belief-state、纯 minimax、oracle 及已有任务导向方法比较 |

实验指标：探索轮次、运行时间、平均净收益、最坏期望 Gap、累计激励成本。比较时使用一致的 horizon、初始状态、候选模型与激励约束。

优先顺序：先在有限候选模型与小型状态动作空间构造可验证例子，再研究复杂度理论，最后算法与实验。核心贡献不应只是将已有任务导向探索和鲁棒优化组合。

## 7. Summary outline

2–3 页英文 research summary，先用中文梳理：

1. Background and Motivation：为什么未知动力学下的激励引导困难。
2. Existing Work：Huang 的模型、目标函数、理论与 FETE。
3. Research Gap：完全识别可能获取不影响引导决策的信息；对照相关文献。
4. Research Question and Proposed Approach：任务导向探索、共同可行性、鲁棒引导及其理论目标。
5. Expected Contributions：可识别性条件、探索复杂度、算法与实验计划。

当前为研究构想，不宣称已经获得复杂度定理、实证优势或确定的原创成果。文献矩阵尚需逐篇核对完整定理和假设。
