# Learning to Steer Markovian Agents under Model Uncertainty

**Authors:** Jiawei Huang, Vinzenz Thoma, Zebang Shen, Heinrich H. Nax, Niao He (ICLR 2025)  
**Paper:** [arXiv:2407.10207](https://arxiv.org/abs/2407.10207) · [Full text (v3)](https://arxiv.org/html/2407.10207v3)  
**Keywords:** Multi-Agent Learning, Steering, Model Uncertainty, Non-Episodic RL, POMDP

## 1. Introduction

Mediator 通过额外奖励影响自主学习的 agents，而不能直接指定其策略。真实学习机制未知，现实交互只有一条有限时间轨迹，不能重置系统重新尝试。因此需要权衡信息获取、终端目标与激励成本。

例如政府希望两家企业合作，但企业根据自身利润学习。政府可以选择补贴规则，却不能选择企业的学习机制。

## 2. Problem formulation (Sections 2–3)

| Symbol | Meaning |
|---|---|
| $N,H$ | 智能体数量、内层博弈的 horizon |
| $T,t$ | 外层引导总轮数、当前轮次 |
| $\pi_t\in\Pi$ | 当前联合策略 (joint policy) |
| $r$ | 原始奖励 |
| $u_t\in\mathcal U$ | 额外奖励 (steering reward) |
| $f^{\ast}\in\mathcal F$ | 固定但未知的真实学习动力学；候选模型集合已知 |
| $\psi\in\Psi$ | Mediator 的历史依赖决策规则 |
| $U_{\max}$ | 单个额外奖励的上界 |
| $\eta^{\mathrm{goal}}$ | 终端目标函数 |
| $\eta^{\mathrm{cost}}$ | 单轮引导成本 |
| $\beta$ | 终端目标与成本的权衡系数 |

### Markovian agents (Definition 3.1)

$$
\pi_{t+1}\sim f^{\ast}(\cdot\mid\pi_t,r+u_t).
$$

$$
u_t\sim\psi_t(\cdot\mid\pi_1,u_1,\ldots,\pi_t).
$$

**Learning dynamics vs. steering strategy:** $f$ 决定系统如何响应干预，$\psi$ 决定引导者如何选择干预。候选模型不是候选方案。

### Expected steering cost and gap

令 $M=\max_{\pi\in\Pi}\eta^{\mathrm{goal}}(\pi)$ 。

$$
C_{\psi,T}(f)=\mathbb E_{\psi,f}
\left[\sum_{t=1}^T\eta^{\mathrm{cost}}(\pi_t,u_t)\right].
$$

$$
\Delta_{\psi,T}(f)=M-\mathbb E_{\psi,f}
[\eta^{\mathrm{goal}}(\pi_{T+1})].
$$

在非负有界激励下，$0\leq C_{\psi,T}(f)\leq C_{\max}=U_{\max}NHT$ 。Gap 衡量最终期望表现距理想目标的差距，并非成本。

**Worst-case steering gap:** $\max_{f\in\mathcal F}\Delta_{\psi,T}(f)$ 。这里先对固定模型下的随机轨迹求期望，再对模型取最坏值，不是对单条随机轨迹取最坏值。

例如理想收益为 10，三个模型下的期望收益为 9、8、3，则 Gap 分别为 1、2、7，平均 Gap 为 10/3，最坏 Gap 为 7。

### Objective (1)

$$
\max_{\psi\in\Psi}\frac{1}{|\mathcal F|}
\sum_{f\in\mathcal F}\mathbb E_{\psi,f}
\left[\beta\eta^{\mathrm{goal}}(\pi_{T+1})
-\sum_{t=1}^T\eta^{\mathrm{cost}}(\pi_t,u_t)\right].
$$

去掉常数 $\beta M$ 后等价于

$$
\min_{\psi\in\Psi}\frac1K\sum_{f\in\mathcal F}
[\beta\Delta_{\psi,T}(f)+C_{\psi,T}(f)],
\qquad K=|\mathcal F|.
$$

内层期望处理 trajectory uncertainty，外层算术平均处理 model uncertainty。

## 3. Main theoretical results

### Proposition 3.3: Justification of the objective

定义

$$
\Psi^\epsilon=\{\psi\in\Psi:
\max_{f\in\mathcal F}\Delta_{\psi,T}(f)\leq\epsilon\}.
$$

原文结论：精确优化 Objective (1) 得到的策略具有 Pareto optimality；若 $\Psi^{\epsilon/K}\neq\varnothing$ 且

$$
\beta\geq\frac{C_{\max}K}{\epsilon'},
$$

则 $\psi^{\ast}\in\Psi^{\epsilon+\epsilon'}$ 。

推导直觉：设比较策略 $\bar\psi\in\Psi^{\epsilon/K}$ ，由最优性及非负成本，

$$
\begin{aligned}
\beta\max_f\Delta_{\psi^{\ast},T}(f)
&\leq\beta\sum_f\Delta_{\psi^{\ast},T}(f)\cr
&\leq\sum_f[\beta\Delta_{\psi^{\ast},T}(f)+C_{\psi^{\ast},T}(f)]\cr
&\leq\beta\epsilon+KC_{\max}.
\end{aligned}
$$

因此最坏 Gap 不超过 $\epsilon+KC_{\max}/\beta$ 。这解释了为什么平均优化可以间接保证最坏表现，也说明该充分界为何含有 $K$ 。

### Theorem 4.2: Known dynamics

对于满足论文假设的 Natural Policy Gradient (NPG) dynamics、Lipschitz goal function 与允许的初始策略，充分大的时间和激励上限保证存在任意精度的引导策略。这是存在性结果，不是最低成本结果。

### Definition 4.3 and Example 4.4: Model identification

通过探索轨迹构造最大似然估计：

$$
\hat f\in\arg\max_{f\in\mathcal F}
\sum_{t=1}^{m}\log f(\pi_{t+1}\mid\pi_t,r+u_t).
$$

完全识别要求存在探索策略，使每个真实候选模型下的正确识别概率至少为 $1-\delta$ 。

Example 4.4 的单步可区分性条件：每个当前状态存在一个激励，使所有不同模型对的平方 Hellinger 距离至少为 $\zeta>0$ 。其充分探索长度为

$$
T_{\mathcal F}^{\delta}
=O\left(\frac1\zeta\log\frac{K}{\delta}\right).
$$

这里是上界而非必要下界；不同模型必须排除相同模型对，否则距离为零。

### Theorem 4.5: Unknown dynamics

核心机制是先高概率识别，再利用剩余时间完成引导。论文给出了结合可识别性和探索后状态可引导性的充分条件；具体集合与索引沿用原文 Section 4.2，不能将其误作完全识别的必要性定理。

## 4. Algorithms (Section 5)

- **Belief-state approach:** 将未知模型视为隐藏状态，根据观测更新模型概率，并依据信念与当前策略选择激励。无需先完全识别；模型数量增大时信念空间求解困难。
- **FETE (First-Explore-Then-Exploit):** 预设探索长度，训练探索策略以最大化平均正确识别概率；在真实轨迹上使用 MLE 选出单个模型，再从当前状态出发针对该模型优化剩余时间的引导。近似方法不自动继承精确求解 Objective (1) 的全部保证。

## 5. Research extension

见独立研究笔记：[Task-Oriented Exploration for Robust Steering of Markovian Agents](Task-Oriented%20Exploration%20for%20Robust%20Steering%20of%20Markovian%20Agents.md)。

核心问题：是否能够仅获取引导任务所需的信息，而非完整识别动力学，从而降低探索资源消耗？
