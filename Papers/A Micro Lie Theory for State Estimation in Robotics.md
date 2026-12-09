# A Micro Lie Theory for State Estimation in Robotics

**Authors:** Joan Solà, Jeremie Deray, Dinesh Atchuthan (2018; v9, 2021-12-08)  
**Paper:** [arXiv:1812.01537](https://arxiv.org/abs/1812.01537) · [PDF (v9)](https://arxiv.org/pdf/1812.01537v9)  
**Keywords:** Lie Groups, Lie Algebra, Manifold Optimisation, Jacobians, State Estimation, SLAM  
**Implementation:** [manif (C++)](https://github.com/artivis/manif)  
**Background knowledge:** [Lie Theory（李理论）](../Knowledge/Lie-Theory.md)

## 1. Introduction

### Research motivation and contribution

机器人状态包含位置、姿态等变量，其中旋转矩阵必须满足正交性与行列式约束。普通向量加减可能破坏这些约束。因此，本文研究如何借助李理论，在具有非线性几何结构的状态空间中进行求导、积分、不确定性传播和状态估计。

**核心思想：** 在切空间中计算误差与更新量，再将结果映射回合法的状态空间。作者并未提出新的李群定理，而是筛选已有理论、统一计算记号、整理雅可比公式，展示机器人应用并提供 C++ 实现。原文有意省略李括号等抽象理论。

## 2. A Micro Lie Theory

### 2.1 Lie group, group action and identity (II-A–B)

相关知识：[ Group and Lie group ](../Knowledge/Lie-Theory.md#lie-group)。

Lie Group（李群）是同时具有光滑流形结构与群结构的空间，群乘法与求逆是光滑的。群运算满足封闭性、结合律、单位元和逆元。Identity Element（单位元） $E$ 满足 $EX=XE=X$ ，不一定是坐标原点。

二维旋转可用单位复数 $z=e^{i\theta}=\cos\theta+i\sin\theta$ 或旋转矩阵表示：

$$
R(\theta)=\begin{pmatrix}\cos\theta&-\sin\theta\cr\sin\theta&\cos\theta\end{pmatrix}.
$$

单位复数满足 $\lvert z\rvert ^2=1$ ，不是 $z^2=1$ 。单位元为 $1+0i$ ，即单位圆上的点 $(1,0)$ ；旋转矩阵群的单位元为 $I_2=R(0)$ 。

$SO(2)$ 是所有二维旋转矩阵组成的群（矩阵乘法），并不是单个矩阵。Group Action（群作用） $Rv$ 将普通向量 $v$ 旋转，而 $R_1R_2$ 是群元素的复合。两者需要区分。

### 2.2 Tangent space and Lie algebra (II-C, Eq. 8–11)

相关知识：[ Tangent space, tangent bundle and Lie algebra ](../Knowledge/Lie-Theory.md#tangent-space)。

Tangent Space（切空间） $T_X\mathcal M$ 是状态 $X$ 处所有可能瞬时速度组成的线性空间。Lie Algebra（李代数） $\mathfrak g=T_EG$ 是单位元处的切空间，并带有李括号结构。

**阅读疑问：切空间就是切线吗？所有切向量是什么形状？**

单位圆上 $p(\theta)=(\cos\theta,\sin\theta)^\top$ ，求导得到

$$
p'(\theta)=(-\sin\theta,\cos\theta)^\top,\quad
T_{p(\theta)}S^1=\lbrace a p'(\theta):a\in\mathbb R\rbrace .
$$

在单位元 $(1,0)$ 处，切空间由向量 $(0,a)^\top$ 组成；画在原位置的切线则为 $x=1$ 。两者区别在于线性向量空间与仿射直线。

- 将所有切线直接叠放在二维平面上，看起来像太阳，而且不同切线会相交；例如经过 $(1,0)$ 和 $(0,1)$ 的切线都经过 $(1,1)$ ，却对应不同切向量。
- Tangent Bundle（切丛）保留切点和切向量两个信息，即 $(p,v)$ ，其中 $v\in T_p S^1$ 。单位圆的切丛 $TS^1\cong S^1\times\mathbb R$ ，可表示为无限圆柱面：周向表示切点，纵向表示有向切向量大小。不是切线真的弯成了圆柱。这是阅读时补充的几何知识。

**阅读疑问：为什么不同位置的切空间能统一到单位元？**

不是因为旋转的周期性，而是因为群平移光滑可逆。左平移 $L_X(Y)=XY$ 的微分将单位元切空间线性同构到 $X$ 处的切空间。对矩阵李群可写成

$$
v_X=Xv_E,\qquad v_E=X^{-1}v_X.
$$

例如单位圆上的 $(0,2)^\top$ 是 $(1,0)$ 处的切向量；同时将切点与切向量逆时针旋转 90°，得到新切点 $(0,1)$ 与切向量 $(-2,0)^\top$ 。两个切空间方向不同，但可逆对应。普通实数加法群也有这一性质，虽然没有周期性。

### 2.3 Hat and Vee (Eq. 10–11, Example 3)

相关知识：[ Hat and Vee ](../Knowledge/Lie-Theory.md#hat-vee)。

Hat / Vee（帽映射 / 反帽映射）是普通向量坐标与李代数元素之间互逆的线性映射，不是求导或乘方。

对二维旋转矩阵求导，在单位元处得到生成元：

$$
B=R'(0)=\begin{pmatrix}0&-1\cr1&0\end{pmatrix},\qquad
\mathfrak{so}(2)=\lbrace aB:a\in\mathbb R\rbrace .
$$

所以 $a^\wedge=aB$ ， $(aB)^\vee=a$ 。二维旋转只有一个自由度，不必用四个矩阵元素进行线性计算。

三维旋转有三个自由度，其李代数由反对称矩阵构成。对 $R^\top R=I$ 求导可知 $R^\top\dot R$ 反对称。原文 Example 3 定义

$$
\omega=\begin{pmatrix}\omega_x\cr\omega_y\cr\omega_z\end{pmatrix}
\xrightarrow{\mathrm{Hat}}
\omega^\wedge=\begin{pmatrix}0&-\omega_z&\omega_y\cr\omega_z&0&-\omega_x\cr-\omega_y&\omega_x&0\end{pmatrix}.
$$

Vee 从矩阵读回三个独立参数。Hat 的结果不是旋转矩阵，只是切向量的矩阵表示。

### 2.4 Exponential and logarithmic maps (II-D, Eq. 12–24)

相关知识：[ Exponential and logarithmic maps ](../Knowledge/Lie-Theory.md#exponential-logarithmic-maps)。

Exponential Map（指数映射）将李代数中的增量转换为群元素。矩阵群中，恒定局部速度满足 $\dot X=X\omega^\wedge$ ，其解为 $X(t)=X(0)\exp(t\omega^\wedge)$ 。令 $\tau=t\omega$ ，则

$$
\mathrm{Exp}(\tau)=\exp(\tau^\wedge),\qquad
\mathrm{Log}(X)=\log(X)^\vee.
$$

小写 exp 从李代数出发，大写 Exp 从普通向量坐标出发。Log 需要选定分支：例如 0° 和 360° 得到相同旋转，指数映射不是全局一一对应。

#### Worked example — 矩阵指数为何得到旋转矩阵？

令 $\theta=\pi/2$ ， $A=\theta B$ 。由于 $B^2=-I$ 、 $B^3=-B$ 、 $B^4=I$ ，矩阵指数的幂级数可以分为偶次项与奇次项：

$$
\begin{aligned}
\exp(\theta B)&=I+\theta B+\frac{\theta^2B^2}{2!}+\cdots\cr
&=I\left(1-\frac{\theta^2}{2!}+\cdots\right)+B\left(\theta-\frac{\theta^3}{3!}+\cdots\right)\cr
&=I\cos\theta+B\sin\theta=R(\theta).
\end{aligned}
$$

因此从旋转增量到真实运动的完整过程为

$$
\frac{\pi}{2}\xrightarrow{\mathrm{Hat}}
\begin{pmatrix}0&-\pi/2\cr\pi/2&0\end{pmatrix}
\xrightarrow{\exp}
\begin{pmatrix}0&-1\cr1&0\end{pmatrix}.
$$

将该旋转矩阵作用于 $(2,1)^\top$ 得到 $(-1,2)^\top$ 。矩阵指数不是逐元素取指数。原文 Example 4 用类似方法推导三维 Rodrigues 公式；这里保留阅读时的二维简化推导。

### 2.5 Plus and Minus operators (II-E, Eq. 25–28)

相关知识：[ Plus and Minus ](../Knowledge/Lie-Theory.md#plus-minus)。

Plus / Minus（加减算子）分别用于状态更新及计算相对增量。原文默认采用右版本（局部坐标）：

$$
Y=X\oplus\tau_l=X\mathrm{Exp}(\tau_l),\qquad
\tau_l=Y\ominus X=\mathrm{Log}(X^{-1}Y).
$$

左版本（全局坐标）为 $Y=\mathrm{Exp}(\tau_g)X$ ， $\tau_g=\mathrm{Log}(YX^{-1})$ 。三维旋转一般不可交换，故乘法顺序不能任意改变。

二维例子：从 $R(90^\circ)$ 再旋转 90° 得到 $R(180^\circ)=-I_2$ ，而不是两个旋转矩阵相加。这里角度是便于理解的简写，实际 Exp 输入弧度。Minus 只能在选定的 Log 分支内恢复相对增量。

### 2.6 Adjoint (II-F, Eq. 29–34)

相关知识：[ Adjoint ](../Knowledge/Lie-Theory.md#adjoint)。

Adjoint（伴随作用）与 Adjoint Matrix（伴随矩阵）用于在局部和全局坐标之间转换同一运动增量。

**阅读疑问：为什么左右更新相等？伴随公式从哪里来？**

若要求局部增量与全局增量产生同一终点 $Y$ ，则

$$
X\mathrm{Exp}(\tau_l)=Y=\mathrm{Exp}(\tau_g)X.
$$

这不是任取两个增量都成立的恒等式。右乘逆矩阵，并利用矩阵指数的共轭性质：

$$
\begin{aligned}
\exp(\tau_g^\wedge)&=X\exp(\tau_l^\wedge)X^{-1}\cr
&=\exp(X\tau_l^\wedge X^{-1}).
\end{aligned}
$$

共轭性质来自矩阵指数级数： $(XAX^{-1})^k=XA^kX^{-1}$ 。对足够小的增量，在指数映射局部可逆的范围内取 Log 得

$$
\tau_g^\wedge=X\tau_l^\wedge X^{-1},\qquad
\tau_g=(X\tau_l^\wedge X^{-1})^\vee=\mathbf{Ad}_X\tau_l.
$$

更一般地，伴随是共轭映射在单位元处的微分。先定义 $\tau_g$ 为伴随作用的结果，则对应左右更新相等，不要求全局 Log 唯一。

#### Worked example — 如何得到伴随矩阵及其维数？

令 $R=R_z(\pi/2)$ ， $\tau_l=(a,b,c)^\top$ 。展开 Hat、矩阵乘法与 Vee：

$$
R=\begin{pmatrix}0&-1&0\cr1&0&0\cr0&0&1\end{pmatrix},\quad
R\tau_l^\wedge R^\top=\begin{pmatrix}0&-c&a\cr c&0&b\cr-a&-b&0\end{pmatrix}.
$$

取 Vee 得 $\tau_g=(-b,a,c)^\top=R\tau_l$ 。提取 $a,b,c$ 的系数得到 $\mathbf{Ad}_R=R$ 。对任意 $R\in SO(3)$ 均成立，因为旋转保持叉乘；并不是所有李群的伴随矩阵都等于群元素。

$$
\underbrace{\tau_g}_{3\times1}
=\underbrace{\mathbf{Ad}_R}_{3\times3}
\underbrace{\tau_l}_{3\times1}.
$$

局部和全局增量都是三维列向量，Hat 后才是 $3\times3$ 矩阵。例如局部绕 x 轴的增量 $(0.1,0,0)^\top$ 经伴随转换为全局绕 y 轴的增量 $(0,0.1,0)^\top$ 。实际运动相同，参考系不同。刚体运动群 $SE(3)$ 的伴随矩阵则为 $6\times6$ 。

### 2.7 Jacobians on Lie groups (II-G, Eq. 35–50)

相关知识：[ Manifold Jacobians ](../Knowledge/Lie-Theory.md#manifold-jacobian)。

Jacobian（雅可比矩阵）描述输入切空间的小扰动如何影响输出切空间。对于 $f:\mathcal M\to\mathcal N$ ，若输入、输出自由度分别为 $m,n$ ，右雅可比定义为

$$
J_f(X)=\left.\frac{\partial[f(X\oplus\tau)\ominus f(X)]}{\partial\tau}\right|_{\tau=0}\in\mathbb R^{n\times m}.
$$

先对输入加扰动，计算函数，再用减算子把输出变化转回普通向量。对比欧氏空间的 $f(x+\tau)\approx f(x)+J\tau$ ，李群上一阶近似为

$$
f(X\oplus\tau)\approx f(X)\oplus(J\tau).
$$

例如 $f(R(\theta))=R(2\theta)$ ，输入由 30° 变为 31°，输出由 60° 变为 62°，故局部雅可比为 2（维数 $1\times1$ ）。一般函数需取扰动趋近零的极限，不能直接除以向量。左、右与交叉雅可比通过伴随联系，详细公式作为查询工具。

### 2.8 Uncertainty and covariance propagation (II-H, Eq. 51–55)

相关知识：[ Covariance propagation ](../Knowledge/Lie-Theory.md#covariance-propagation)。

Uncertainty（不确定性）在切空间中用随机扰动表示：

$$
X=\bar X\oplus\tau,\qquad \tau\sim\mathcal N(0,\Sigma).
$$

$\bar X$ 为标称状态。零均值时 $\Sigma=\mathbb E[\tau\tau^\top]$ ；一般协方差定义需减去均值。三维旋转的误差协方差为 $3\times3$ ，不是 $9\times9$ 。

若 $Y=f(X)$ ，在标称点处线性化得到 $\tau_Y\approx J\tau_X$ ，因此

$$
\Sigma_Y\approx J\Sigma_XJ^\top,\qquad
\Sigma_g=\mathbf{Ad}_X\Sigma_l\mathbf{Ad}_X^\top.
$$

前者一般是一阶近似，后者是线性坐标变换的精确协方差公式。例：角度扩大两倍时，输入标准差 1° 变成 2°，方差从 1 变成 4（单位为度的平方）。

### 2.9 Discrete integration (II-I, Eq. 56)

相关知识：[ Discrete integration ](../Knowledge/Lie-Theory.md#discrete-integration)。

Discrete Integration（离散积分）将时变速度近似为分段常值，按时间顺序复合每段增量：

$$
\tau_k=\omega_k\Delta t,\qquad X_{k+1}=X_k\mathrm{Exp}(\tau_k).
$$

二维角速度依次为 20、30、10°/s，每段 1 秒，从单位元出发最终转过 60°。三维情况下，一般不能先把所有增量向量相加再取指数，因为 $\exp(A)\exp(B)\ne\exp(A+B)$ 。必须保留运动次序。

## 3. Differentiation Rules on Manifolds

Chain Rule（链式法则）仍然适用。若 $Y=f(X)$ ， $Z=g(Y)$ ，则

$$
\frac{DZ}{DX}=\frac{DZ}{DY}\frac{DY}{DX}.
$$

中间参考坐标系必须匹配。作者先整理求逆、复合、指数映射、群作用等基本雅可比模块，再通过链式法则拼接复杂导数。思想类似自动微分，不需要重新证明每个复合函数的导数。

## 4. Composite Manifolds

相关知识：[ Composite manifolds ](../Knowledge/Lie-Theory.md#composite-manifold)。

Composite Manifold（复合流形）用于将异质状态组成统一优化变量。教学例：三维位置 $p\in\mathbb R^3$ 、姿态 $R\in SO(3)$ 、速度 $v\in\mathbb R^3$ ，共 9 个自由度。

$$
(p,R,v)\ \longmapsto\ (p+\Delta p,\ R\mathrm{Exp}(\Delta\theta),\ v+\Delta v).
$$

各分块采用相应更新方式，但状态之间仍可能耦合，整体雅可比的非对角块不一定为零。原文 Example 7 比较了独立分块更新与刚体运动群上的耦合更新。

## 5. Landmark-based Localization and Mapping

本章是应用验证，不是新的数学理论。阅读时不要求掌握卡尔曼滤波与最小二乘的全部公式。

### 5.1 Error-State Kalman Filter (V-A)

二维机器人在已知地标环境中运动，姿态 $X\in SE(2)$ 有三个自由度。运动测量和地标观测均含噪声。

Prediction（预测）根据运动信息更新状态，并传播不确定性；Correction（修正）比较真实地标观测和预测观测，根据两者的不确定性决定修正量。估计误差在切空间中计算，再用 Plus 更新状态。

**算法直觉：** 一维教学例中，运动预测为 10 m（方差 4），独立传感器观测为 12 m（方差 1），融合估计为 11.6 m。更精确的信息获得更高权重。李理论的作用是使这种计算能够用于合法的旋转和刚体运动状态。原文实际采用二维模型，保留标准卡尔曼增益结构（Eq. 97–102）。

### 5.2 Graph-based smoothing and mapping (V-B)

SLAM（同时定位与建图）：机器人轨迹和地标位置均未知。原文 Figure 12 使用三个机器人姿态、三个地标、两个运动因子、五个观测因子和一个初始姿态先验。

Factor Graph（因子图）将未知状态与测量约束组织成图。不同于 P3 的 Communication Graph（通信图），这里的图描述测量依赖关系，并非智能体之间的信息共享。

算法：初始化轨迹和地图 → 计算加权测量残差 → 用雅可比线性化 → 解最小二乘子问题 → 用复合流形的加算子更新全部状态 → 重复迭代（Eq. 106–110）。与逐步滤波相比，这种平滑方法可联合修正多个历史状态。

### 5.3 Self-calibration and 3D implementation (V-C–D)

Self-calibration（自标定）在原优化变量中加入未知纵向运动偏差与旋转偏差，同时估计轨迹、地标和传感器偏差。更新总体雅可比的对应列块即可沿用原求解过程。三维推广则用 $SE(3)$ 替换 $SE(2)$ ，相应调整雅可比与协方差维数，算法高层结构不变。

## 6. Conclusion & Research Exploration

### Research Problem & Idea — 研究问题与核心思想

本文构建了面向状态估计的轻量李理论计算体系，让传统的微积分、线性代数和优化工具能够处理几何约束。最重要的是掌握「切空间计算 → 指数映射 → 群上更新」的主线，而不是背诵每个矩阵公式。

| 工具 | 需要时回忆的作用 |
|---|---|
| Lie Group / Lie Algebra | 保存合法状态 / 提供参考线性空间 |
| Hat / Vee | 在普通坐标与李代数表示间转换 |
| Exp / Log | 增量与群元素之间转换（Log 需选分支） |
| Plus / Minus | 更新状态 / 计算相对增量 |
| Adjoint | 转换局部、全局扰动坐标 |
| Jacobian | 描述扰动如何影响输出 |
| Covariance | 表示及传播随机误差 |

### Research Gap & Potential Directions — 研究缺口与潜在方向

原文明确说明没有引入新的理论材料，因此不将上述工具本身当成创新点。结合导师推荐的随机优化、MCMC 和通信图，后续可调查：

- Stochastic Optimisation on Manifolds：在几何约束下设计随机梯度算法、研究收敛性和噪声影响。例如在局部梯度坐标下，候选更新为 $X_{k+1}=X_k\mathrm{Exp}(-\eta_k g_k)$ ；具体梯度与度量需要另外定义。
- MCMC on Lie Groups：在非欧氏状态空间上构造采样过程及研究其目标测度和收敛性。
- Distributed Optimisation on Manifolds：在局部通信条件下处理多智能体的几何约束优化与状态估计。

以上是阅读后的研究延伸，而非原文提出的开放问题；尚未系统查阅相关文献，不能宣称是新的研究空白。

### Personal Interest — 个人研究兴趣

逐节推导时可以勉强跟上，但进入应用后容易遗忘前面工具的定义和公式。当前需要通过实际问题理解工具之间的联系，不需要重读所有证明。对几何约束下优化这一研究方向的兴趣仍待判断，不能仅凭数学理解难度决定是否选择该方向。

本笔记保留阅读中反复提出的疑问；单位圆切丛、二维矩阵指数、伴随矩阵数值推导及一维滤波例子均为辅助理解的补充，不是原文新增理论。附录留作日后公式查询。
