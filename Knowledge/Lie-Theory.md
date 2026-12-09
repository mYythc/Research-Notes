# Lie Theory（李理论）

**Purpose:** 从线性空间到具有几何约束的非线性空间，理解如何表示状态、误差、导数与更新量。用于机器人状态估计、流形优化及后续随机优化研究。

**Main reference:** Solà, Deray & Atchuthan, [A Micro Lie Theory for State Estimation in Robotics](https://arxiv.org/abs/1812.01537) · [P2 reading notes](../Papers/A%20Micro%20Lie%20Theory%20for%20State%20Estimation%20in%20Robotics.md)。

本文是可独立查阅的数学知识笔记，不是原论文翻译。单位圆、切丛、二维矩阵指数、伴随矩阵的展开计算、优化算例等为辅助理解的补充；采用 P2 的右扰动约定，除非特别说明。角度参与指数映射计算时均采用弧度。

## Quick reference（快速复习）

| 工具 | 需要解决的问题 |
|---|---|
| Lie Group（李群） | 状态必须满足哪些几何约束？ |
| Tangent Space（切空间） | 在当前状态附近，哪些方向允许发生瞬时变化？ |
| Lie Algebra（李代数） | 如何在单位元处建立统一的线性计算空间？ |
| Hat / Vee（帽 / 反帽映射） | 如何在普通向量与李代数矩阵之间转换？ |
| Exp / Log（指数 / 对数映射） | 如何在切增量与有限群变换之间转换？ |
| Plus / Minus（加减算子） | 如何更新当前状态或计算两个状态的相对差异？ |
| Adjoint（伴随矩阵） | 如何将同一扰动换成另一参考系的坐标？ |
| Jacobian（雅可比矩阵） | 输入发生小变化时，输出如何变化？ |
| Covariance（协方差） | 如何描述和传播随机误差？ |

计算主线：在切空间中计算增量，利用 Hat 将其写为李代数元素，利用 exp 将其转换为群元素，再通过群乘法更新当前状态。

<a name="lie-group"></a>

## 1. Group, Manifold and Lie Group（群、流形与李群）

### 1.1 Group（群）

A group is a set equipped with a binary operation satisfying closure, associativity, identity and inverse.

群是一个集合及其运算，而不是一个矩阵。设集合为 $G$ 、运算为 $\circ$ ，则任意 $X,Y,Z\in G$ 满足：

- Closure（封闭性）： $X\circ Y\in G$ 。
- Associativity（结合律）： $(X\circ Y)\circ Z=X\circ(Y\circ Z)$ 。
- Identity（单位元）：存在 $E\in G$ ，使 $E\circ X=X\circ E=X$ 。
- Inverse（逆元）：每个 $X$ 存在 $X^{-1}\in G$ ，使 $X\circ X^{-1}=X^{-1}\circ X=E$ 。

交换律不是群的必要条件。满足交换律的群称为 Abelian Group（阿贝尔群）。

| 群 | 运算 | 单位元 | 逆元 |
|---|---|---|---|
| 实数加法群 | 加法 | 0 | 相反数 |
| 非零实数乘法群 | 乘法 | 1 | 倒数 |
| 单位复数群 | 复数乘法 | $1+0i$ | 复共轭 |
| 旋转矩阵群 | 矩阵乘法 | $I$ | $R^\top$ |

**单位元不等于坐标原点。** 单位复数群的单位元是复平面上的 $(1,0)$ ，坐标原点 $(0,0)$ 不在单位圆上。单位元的含义是「不施加任何变换」。

<a name="manifold"></a>

### 1.2 Smooth manifold（光滑流形）

A smooth manifold is locally modelled on a Euclidean space, with smoothly compatible coordinate charts.

光滑流形在每个点附近都可以使用欧氏空间的局部坐标，并且坐标转换具有光滑性。全局可以是弯曲的，局部可以近似为平直空间。流形维数是局部独立坐标的个数，不等于表示它所用的环境空间维数。

例如

$$
S^1=\lbrace (x,y)^\top\in\mathbb R^2:x^2+y^2=1\rbrace .
$$

单位圆嵌入二维平面，但只需要一个角度参数 $\theta$ ，所以是 1 维流形。二维球面嵌入三维空间，但维数为 2。

Lie Group（李群）是在光滑流形上定义群结构，且群乘法与求逆均光滑。并非所有流形都是李群：普通二维球面 $S^2$ 就不能直接当成本文使用的旋转群。

<a name="rotation-groups"></a>

### 1.3 Rotation groups（旋转群）

二维旋转可以用复数表示：

$$
z(\theta)=e^{i\theta}=\cos\theta+i\sin\theta,\qquad
\lvert z\rvert ^2=z\bar z=\cos^2\theta+\sin^2\theta=1.
$$

注意 $\lvert z\rvert ^2=1$ 并不是 $z^2=1$ 。例如 $z=i$ 时模长为 1，而平方为 -1。单位复数相乘等价于旋转角度相加。

二维旋转矩阵为

$$
R(\theta)=\begin{pmatrix}\cos\theta&-\sin\theta\cr\sin\theta&\cos\theta\end{pmatrix}.
$$

Special Orthogonal Group（特殊正交群）定义为

$$
SO(n)=\lbrace R\in\mathbb R^{n\times n}:R^\top R=I_n,\ \det R=1\rbrace .
$$

正交性保证长度和夹角不变，行列式为 1 排除反射。 $SO(2)$ 是所有二维旋转矩阵的集合；每个具体 $R(\theta)$ 才是其中一个元素。

| 群 | 群元素矩阵尺寸 | 自由度 |
|---|---|---:|
| $SO(2)$ | $2\times2$ | 1 |
| $SO(3)$ | $3\times3$ | 3 |
| $SE(2)$ | $3\times3$ | 3 |
| $SE(3)$ | $4\times4$ | 6 |

$S^1$ 的单位复数乘法结构与 $SO(2)$ 同构；这不意味着任何圆形或球形流形都是旋转群。

<a name="group-action"></a>

### 1.4 Group action（群作用）

群元素作用于另一个集合 $\mathcal S$ ，满足 $E\cdot v=v$ 及 $(XY)\cdot v=X\cdot(Y\cdot v)$ 。

例： $R$ 为逆时针旋转 90° 的矩阵，作用于二维向量：

$$
\underbrace{\begin{pmatrix}0&-1\cr1&0\end{pmatrix}}_{2\times2}
\underbrace{\begin{pmatrix}2\cr1\end{pmatrix}}_{2\times1}
=\underbrace{\begin{pmatrix}-1\cr2\end{pmatrix}}_{2\times1}.
$$

区别： $R_1R_2$ 是群复合，输出仍是旋转矩阵； $Rv$ 是群作用，输出是普通向量。

<a name="tangent-space"></a>

## 2. Tangent Space, Tangent Bundle and Lie Algebra（切空间、切丛与李代数）

### 2.1 Tangent space（切空间）

The tangent space at a point consists of the possible instantaneous velocities of smooth curves through that point.

设光滑曲线 $\gamma(t)$ 满足 $\gamma(0)=p\in\mathcal M$ ，则速度 $\gamma'(0)$ 是该点的切向量。所有这样的速度组成切空间 $T_p\mathcal M$ ，其维数等于流形的维数。

**单位圆算例。** 取 $p(\theta)=(\cos\theta,\sin\theta)^\top$ ，求导得 $p'(\theta)=(-\sin\theta,\cos\theta)^\top$ ，所以

$$
T_{p(\theta)}S^1=\lbrace a(-\sin\theta,\cos\theta)^\top:a\in\mathbb R\rbrace .
$$

也可以通过约束 $p^\top p=1$ 求导，得到 $p^\top v=0$ ，即切向量必须垂直于半径。若 $p=(1,0)^\top$ ，则 $v=(0,a)^\top$ 。

区分三个对象：

- 切点： $(1,0)$ ，是流形上的一个点。
- 切线： $\lbrace (1,a):a\in\mathbb R\rbrace$ ，是经过切点的仿射直线。
- 切空间： $\lbrace (0,a):a\in\mathbb R\rbrace$ ，由速度向量组成，零向量是其线性空间的原点。绘图时常将这些向量附在切点上。

一维曲线的切空间可以直观理解为切线对应的线性空间；二维曲面的切空间则对应切平面。

<a name="tangent-bundle"></a>

### 2.2 Tangent bundle（切丛）：太阳形状与圆柱形状

切丛是所有切空间的集合，且保留每个向量所属的切点：

$$
T\mathcal M=\lbrace (p,v):p\in\mathcal M,\ v\in T_p\mathcal M\rbrace .
$$

为什么不能直接取所有切线在平面上的并集？例如单位圆在 $A=(1,0)$ 和 $B=(0,1)$ 处的切线都经过 $C=(1,1)$ ，却对应两个不同对象： $(A,(0,1)^\top)$ 与 $(B,(1,0)^\top)$ 。只记录交点 C 就丢失了切点信息。

对单位圆，每个切向量可以唯一写成 $v=a(-p_y,p_x)^\top$ 。因此映射

$$
(p,a)\longmapsto(p,a(-p_y,p_x)^\top)
$$

给出 $S^1\times\mathbb R$ 与 $TS^1$ 的光滑一一对应。其几何表示为无限圆柱面：圆周方向记录切点，纵向记录有向大小 a。不同切点对应独立的纤维（Fiber）。

太阳图是原平面中所有切线的叠放；圆柱图是保留切点信息后的切丛。不是切线发生了真实的变形。切丛属于补充知识，P2 不要求系统学习。

<a name="lie-algebra"></a>

### 2.3 Lie algebra（李代数）

The Lie algebra of a Lie group is its tangent space at the identity, equipped with a Lie bracket.

$$
\mathfrak g=T_EG.
$$

严格来说还具有李括号（Lie Bracket）结构；矩阵李群的括号为 $[A,B]=AB-BA$ 。P2 为工程应用主动省略括号，不等于李代数没有这一结构。

为什么选单位元？不是因为它是唯一存在切空间的点，也不是因为旋转有周期，而是群乘法允许把每个切空间可逆地搬到单位元。

<a name="group-translation"></a>

### 2.4 Group translation（群平移）：为什么能够统一切空间？

定义左平移 $L_X(Y)=XY$ ，其逆为 $L_{X^{-1}}$ 。它们都是光滑映射，所以微分是切空间之间的线性同构。对矩阵李群，设 $\gamma(0)=E$ 、 $\dot\gamma(0)=A$ ，则 $X\gamma(t)$ 经过 X 且速度为 $XA$ ：

$$
T_XG=\lbrace XA:A\in\mathfrak g\rbrace,\qquad
A=X^{-1}v_X.
$$

右平移同理给出 $v_X=BX$ ，其中 $B=v_XX^{-1}$ 。注意 A、B 都在单位元的李代数中，但对应同一个实际速度的不同坐标方式。

**直观算例：** 单位圆在 $(1,0)$ 的切向量 $(0,2)^\top$ ，连同切点一起旋转 90°，得到切点 $(0,1)$ 与切向量 $(-2,0)^\top$ 。前后切空间方向不同，却具有精确、可逆的线性关系。实数加法群也有这一性质，虽然没有周期性。

**易错点：** 群平移的微分在两个切空间之间搬运向量；指数映射把李代数元素转换为群元素；伴随作用则比较左右平移得到的两种单位元坐标。三者不是同一映射。

<a name="hat-vee"></a>

## 3. Hat and Vee（帽映射与反帽映射）

Hat and Vee are mutually inverse linear maps between vector coordinates and Lie algebra elements.

设李代数维数为 d，选定基矩阵 $B_1,\ldots,B_d$ ，则

$$
\tau^\wedge=\sum_{i=1}^d\tau_iB_i,\qquad
(\tau^\wedge)^\vee=\tau\in\mathbb R^d.
$$

Hat 只改变表示方式，不是指数运算、求导或乘方。Vee 将独立系数提取出来。

### 3.1 SO(2)

对旋转矩阵关于角度求导：

$$
R'(\theta)=\begin{pmatrix}-\sin\theta&-\cos\theta\cr\cos\theta&-\sin\theta\end{pmatrix},\qquad
B=R'(0)=\begin{pmatrix}0&-1\cr1&0\end{pmatrix}.
$$

任取经过单位元的角度曲线 $\theta(t)$ ， $\theta(0)=0$ ，其矩阵速度为 $R'(0)\dot\theta(0)$ 。因此所有可能速度为

$$
\mathfrak{so}(2)=\lbrace aB:a\in\mathbb R\rbrace,\qquad
a^\wedge=\begin{pmatrix}0&-a\cr a&0\end{pmatrix}.
$$

例如 a=2 时 Hat 得到矩阵四个元素 0、-2、2、0，Vee 读回 2。

### 3.2 SO(3)

由旋转约束 $R^\top R=I$ 求导：

$$
\dot R^\top R+R^\top\dot R=0
\quad\Longrightarrow\quad (R^\top\dot R)^\top=-R^\top\dot R.
$$

在单位元 $R=I$ 处，得到 $\dot R^\top=-\dot R$ 。反过来任一反对称矩阵 A 都可由曲线 $\exp(tA)$ 在 t=0 的导数得到，因此

$$
\mathfrak{so}(3)=\lbrace A\in\mathbb R^{3\times3}:A^\top=-A\rbrace .
$$

反对称矩阵对角线为零、上下三角互为相反数，所以只有三个独立参数。

$$
\underbrace{\omega=\begin{pmatrix}\omega_x\cr\omega_y\cr\omega_z\end{pmatrix}}_{3\times1}
\xrightarrow{\mathrm{Hat}}
\underbrace{\omega^\wedge=\begin{pmatrix}
0&-\omega_z&\omega_y\cr
\omega_z&0&-\omega_x\cr
-\omega_y&\omega_x&0
\end{pmatrix}}_{3\times3}.
$$

Vee 从矩阵读回 $\omega=(A_{32},A_{13},A_{21})^\top$ 。例如 $\omega=(1,2,3)^\top$ ，则

$$
\omega^\wedge=\begin{pmatrix}0&-3&2\cr3&0&-1\cr-2&1&0\end{pmatrix}.
$$

这个矩阵的乘法作用有特殊含义： $\omega^\wedge v=\omega\times v$ ，与三维向量叉乘等价。它是瞬时旋转的线性算子，而不是实际有限角度的旋转矩阵。

### 3.3 SE(3)（三维刚体运动）

Special Euclidean Group（特殊欧氏群）同时表示旋转和平移：

$$
X=\begin{pmatrix}R&t\cr0&1\end{pmatrix}\in SE(3),\quad R\in SO(3),\quad t\in\mathbb R^3.
$$

这里底行的 0 是 $1\times3$ 零向量。采用 P2 中先平移后旋转的坐标顺序，六维增量 $\tau=(\rho^\top,\phi^\top)^\top$ 的 Hat 为

$$
\tau^\wedge=\begin{pmatrix}\phi^\wedge&\rho\cr0&0\end{pmatrix}\in\mathfrak{se}(3).
$$

群矩阵为 $4\times4$ ，但李代数坐标仅为 $6\times1$ 。其他文献可能将旋转坐标放在前面，使用公式前必须核对约定。

<a name="exponential-logarithmic-maps"></a>

## 4. Exponential and Logarithmic Maps（指数与对数映射）

### 4.1 Why exponential?（为什么是指数？）

若状态 $X(t)$ 的局部速度恒定为 $\omega$ ，则矩阵群上的常微分方程为

$$
\dot X(t)=X(t)\omega^\wedge,\qquad X(0)=X_0.
$$

定义矩阵指数：

$$
\exp(A)=\sum_{k=0}^{\infty}\frac{A^k}{k!}=I+A+\frac{A^2}{2!}+\cdots .
$$

它绝不是对矩阵各元素分别取指数。由级数求导得到

$$
\frac{\mathrm d}{\mathrm dt}\exp(tA)=\exp(tA)A,
$$

因此方程的解是 $X(t)=X_0\exp(t\omega^\wedge)$ 。从单位元出发时，令 $\tau=t\omega$ ，得到 $\exp(\tau^\wedge)$ 。它将恒定局部速度积分为实际有限运动。

符号区分：

$$
\underbrace{\tau\in\mathbb R^d}_{\text{vector coordinates}}
\xrightarrow{\mathrm{Hat}}
\underbrace{\tau^\wedge\in\mathfrak g}_{\text{Lie algebra}}
\xrightarrow{\exp}
\underbrace{X\in G}_{\text{Lie group}}.
$$

大写 $\mathrm{Exp}(\tau)=\exp(\tau^\wedge)$ 合并两步；大写 $\mathrm{Log}(X)=\log(X)^\vee$ 是在选定对数分支下的反向操作。

### 4.2 Worked example（二维矩阵指数的完整计算）

取 $B=\begin{pmatrix}0&-1\cr1&0\end{pmatrix}$ ，则

$$
B^2=-I,\quad B^3=-B,\quad B^4=I,\quad B^5=B.
$$

令 $A=\theta B$ ，将其代入矩阵指数级数，合并 I 和 B 的系数：

$$
\begin{aligned}
\exp(\theta B)&=I+\theta B-\frac{\theta^2}{2!}I-\frac{\theta^3}{3!}B+\frac{\theta^4}{4!}I+\cdots\cr
&=I\left(1-\frac{\theta^2}{2!}+\frac{\theta^4}{4!}-\cdots\right)\cr
&\quad+B\left(\theta-\frac{\theta^3}{3!}+\frac{\theta^5}{5!}-\cdots\right)\cr
&=I\cos\theta+B\sin\theta\cr
&=\begin{pmatrix}\cos\theta&-\sin\theta\cr\sin\theta&\cos\theta\end{pmatrix}.
\end{aligned}
$$

因此旋转 90° 时，普通角度 $\pi/2$ 经 Hat 得到反对称矩阵，再经指数映射得到旋转矩阵：

$$
\frac{\pi}{2}\longmapsto
\begin{pmatrix}0&-\pi/2\cr\pi/2&0\end{pmatrix}
\longmapsto
\begin{pmatrix}0&-1\cr1&0\end{pmatrix}.
$$

乘以向量 $(2,1)^\top$ 得 $(-1,2)^\top$ 。单位复数的指数映射对应欧拉公式 $e^{i\theta}=\cos\theta+i\sin\theta$ ，其几何意义是沿圆周前进，而不是将切向量终点直接垂直投影到圆周。

### 4.3 Why does Exp preserve rotations?（为何保持旋转约束？）

如果 $A^\top=-A$ ，则

$$
\exp(A)^\top\exp(A)=\exp(-A)\exp(A)=I.
$$

又因为 $\det\exp(A)=\exp(\mathrm{Tr}(A))=1$ ，所以 $\exp(A)\in SO(n)$ 。这说明指数映射不仅是记号转换，还保证新状态满足几何约束。

对于 $SO(3)$ ，设 $\theta=\lVert\phi\rVert_2$ 、 $A=\phi^\wedge$ ，Rodrigues' Formula（罗德里格斯旋转公式）为

$$
\mathrm{Exp}(\phi)=I+\frac{\sin\theta}{\theta}A+\frac{1-\cos\theta}{\theta^2}A^2.
$$

$\theta=0$ 时使用连续极限。原文 Example 4 给出了其级数推导。当前阶段不需要记忆具体系数。

### 4.4 Log and conjugation（对数分支与共轭性质）

对于二维旋转，

$$
\mathrm{Log}(R)=\mathrm{atan2}(R_{21},R_{11})
$$

给出主值角度（在选定分支范围内）。旋转 0°、360°、720° 的矩阵一样，无法仅从终点判断转了几圈。因此指数映射在单位元附近局部可逆，但不保证全局一一对应。

后续伴随矩阵推导需要的性质：

$$
X\exp(A)X^{-1}=\exp(XAX^{-1}).
$$

证明： $(XAX^{-1})^k=XA^kX^{-1}$ ，代入指数级数即可。另一个重要区别是 $\exp(A)\exp(B)=\exp(A+B)$ 在 A、B 可交换时成立，一般不成立。

<a name="plus-minus"></a>

## 5. Plus and Minus Operators（加减算子）

矩阵群不一定对矩阵加法封闭。例如 $R(90^\circ)+R(90^\circ)$ 不再是正交矩阵。正确的状态更新使用群乘法。

| 运算 | Right（局部增量） | Left（全局增量） |
|---|---|---|
| Plus | $X\mathrm{Exp}(\tau_l)$ | $\mathrm{Exp}(\tau_g)X$ |
| Minus | $\mathrm{Log}(X^{-1}Y)$ | $\mathrm{Log}(YX^{-1})$ |

右版本是 P2 默认约定：

$$
Y=X\oplus\tau=X\mathrm{Exp}(\tau),\qquad
Y\ominus X=\mathrm{Log}(X^{-1}Y).
$$

Minus 的输出是普通 d 维坐标，Plus 的输出是群元素；不能将二者当作矩阵直接加减。在相应局部 Log 分支中两者互逆。

**算例：** 当前状态 $X=R(\pi/2)$ ，增量 $\tau=\pi/2$ ，则

$$
Y=X\mathrm{Exp}(\tau)=
\begin{pmatrix}0&-1\cr1&0\end{pmatrix}
\begin{pmatrix}0&-1\cr1&0\end{pmatrix}=-I_2.
$$

反过来 $X^{-1}Y=R(\pi/2)$ ，取 Log 得 $\tau=\pi/2$ 。

二维旋转可交换，所以左右版本相同；三维通常不可交换。比如对固定全局轴施加旋转，先绕 x 再绕 z 与先绕 z 再绕 x 会产生不同姿态。

<a name="adjoint"></a>

## 6. Adjoint（伴随作用与伴随矩阵）

### 6.1 Local vs global（局部与全局坐标）

局部坐标系跟随物体移动、旋转；全局坐标系固定。姿态矩阵 R 将物体局部坐标的向量转换为全局坐标向量。

设机器人已绕全局 z 轴旋转 90°，其局部 x 轴指向全局 y 轴。绕局部 x 轴旋转 0.1 rad 与绕全局 y 轴旋转 0.1 rad 描述同一实际动作，但增量坐标分别为 $(0.1,0,0)^\top$ 与 $(0,0.1,0)^\top$ 。

### 6.2 Where does the adjoint come from?（伴随公式从何而来？）

要求局部增量与全局增量产生同一终点 Y：

$$
X\mathrm{Exp}(\tau_l)=Y=\mathrm{Exp}(\tau_g)X.
$$

这不是对任意 $\tau_l,\tau_g$ 都成立的等式，而是两种表示等价的条件。右乘 $X^{-1}$ ，展开大写 Exp，再利用指数的共轭性质：

$$
\begin{aligned}
\exp(\tau_g^\wedge)&=X\exp(\tau_l^\wedge)X^{-1}\cr
&=\exp(X\tau_l^\wedge X^{-1}).
\end{aligned}
$$

对于足够小的增量，在指数局部可逆的区域内，两边取对数：

$$
\boxed{\tau_g^\wedge=X\tau_l^\wedge X^{-1}.}
$$

也可以不使用 Log：共轭映射 $C_X(Y)=XYX^{-1}$ 在单位元的微分给出 $\mathrm{Ad}_X(A)=XAX^{-1}$ 。这样定义的伴随作用对所有李代数元素成立，且转换后的左右更新相等；不要求全局 Log 唯一。

对结果使用 Vee，得到其普通坐标形式（原文 Eq. 31）：

$$
\boxed{\mathbf{Ad}_X\tau=(X\tau^\wedge X^{-1})^\vee.}
$$

因此伴随矩阵第 i 列就是 $(X B_i X^{-1})^\vee$ ，其中 $B_i=e_i^\wedge$ 为选定李代数基。这个方法对一般矩阵李群有效。

### 6.3 Worked example（如何提取 SO(3) 的伴随矩阵？）

设

$$
R=\begin{pmatrix}0&-1&0\cr1&0&0\cr0&0&1\end{pmatrix},\qquad
\tau_l=\begin{pmatrix}a\cr b\cr c\end{pmatrix}.
$$

先 Hat，再进行两次矩阵乘法（ $R^{-1}=R^\top$ ）：

$$
\begin{aligned}
R\tau_l^\wedge
&=\begin{pmatrix}0&-1&0\cr1&0&0\cr0&0&1\end{pmatrix}
\begin{pmatrix}0&-c&b\cr c&0&-a\cr-b&a&0\end{pmatrix}\cr
&=\begin{pmatrix}-c&0&a\cr0&-c&b\cr-b&a&0\end{pmatrix},\cr
R\tau_l^\wedge R^\top
&=\begin{pmatrix}-c&0&a\cr0&-c&b\cr-b&a&0\end{pmatrix}
\begin{pmatrix}0&1&0\cr-1&0&0\cr0&0&1\end{pmatrix}\cr
&=\begin{pmatrix}0&-c&a\cr c&0&b\cr-a&-b&0\end{pmatrix}.
\end{aligned}
$$

Vee 读取 $(A_{32},A_{13},A_{21})^\top$ ，得到

$$
\underbrace{\tau_g=\begin{pmatrix}-b\cr a\cr c\end{pmatrix}}_{3\times1}
=\underbrace{\begin{pmatrix}0&-1&0\cr1&0&0\cr0&0&1\end{pmatrix}}_{\mathbf{Ad}_R,\ 3\times3}
\underbrace{\begin{pmatrix}a\cr b\cr c\end{pmatrix}}_{3\times1}.
$$

所以 $\mathbf{Ad}_R=R$ 。一般情况下同样成立：旋转保持叉乘，对任意 v 有 $R(\tau\times R^\top v)=(R\tau)\times v$ ，所以 $R\tau^\wedge R^\top=(R\tau)^\wedge$ 。

对于 $SE(3)$ ，在先平移后旋转的坐标约定下，

$$
\mathbf{Ad}_X=\begin{pmatrix}R&t^\wedge R\cr0&R\end{pmatrix}\in\mathbb R^{6\times6}.
$$

这里的上右块体现平移与旋转坐标转换之间的耦合。故不能将 $SO(3)$ 的 $\mathbf{Ad}_R=R$ 套用到任意李群。

### 6.4 Dimension checklist（维数检查）

| 对象（SO(3)） | 维数 | 含义 |
|---|---|---|
| $R$ | $3\times3$ | 当前真实或估计姿态 |
| $\tau_l,\tau_g$ | $3\times1$ | 同一扰动的不同坐标 |
| $\tau_l^\wedge,\tau_g^\wedge$ | $3\times3$ | 李代数矩阵 |
| $\mathrm{Exp}(\tau_l),\mathrm{Exp}(\tau_g)$ | $3\times3$ | 有限旋转矩阵 |
| $\mathbf{Ad}_R$ | $3\times3$ | 切向量坐标转换矩阵 |

两种坐标的维数相同，区别只是参考系。伴随矩阵把 Hat、共轭及 Vee 的组合计算预先写成一个线性矩阵。

<a name="manifold-jacobian"></a>

## 7. Jacobians on Manifolds（流形上的雅可比矩阵）

### 7.1 Euclidean Jacobian（普通雅可比）

若 $f:\mathbb R^m\to\mathbb R^n$ ，则 $J_f(x)\in\mathbb R^{n\times m}$ ，第 j 列是沿输入第 j 个坐标方向的导数：

$$
[J_f(x)]_{ij}=\frac{\partial f_i}{\partial x_j}.
$$

一阶近似为 $f(x+\tau)=f(x)+J_f(x)\tau+o(\lVert\tau\rVert)$ 。雅可比是导数的矩阵表示，不是所有情况下都能直接使用分式除以向量。

### 7.2 Right Jacobian on Lie groups（李群上的右雅可比）

设 $f:G\to H$ ，输入和输出自由度分别为 m 和 n。在两个切空间中定义普通坐标函数

$$
h(\tau)=f(X\oplus\tau)\ominus f(X)\in\mathbb R^n.
$$

右雅可比是 $h$ 在零点的普通导数：

$$
J_f(X)=\left.\frac{\partial h(\tau)}{\partial\tau}\right|_{\tau=0}\in\mathbb R^{n\times m}.
$$

其第 j 列可用 $h(te_j)/t$ 在 t 趋近零时的极限计算。实际操作：先施加输入扰动、计算新函数值，再用 Minus 得到输出扰动。于是

$$
f(X\oplus\tau)\approx f(X)\oplus(J_f(X)\tau).
$$

**算例：** $f(R(\theta))=R(2\theta)$ 。当输入由 30° 变为 31°，输出由 60° 变为 62°，输出增量是输入的两倍。对于这个函数在局部分支内雅可比是 2，其维数为 $1\times1$ 。一般非线性函数不能只用一次有限扰动代替精确导数。

左雅可比采用左 Plus / Minus；还可以混合两种定义。设 $J_r$ 和 $J_l$ 分别为右和左雅可比，则

$$
J_l=\mathbf{Ad}_{f(X)}J_r\mathbf{Ad}_X^{-1}.
$$

这是先将输入全局增量转换为局部表示，再通过右雅可比传播，最后转换回输出全局表示。

### 7.3 Chain rule and elementary blocks（链式法则与基础模块）

若 $Y=f(X)$ 、 $Z=g(Y)$ ，且中间参考坐标系一致，则

$$
J_{g\circ f}(X)=J_g(Y)J_f(X).
$$

输入、输出自由度依次为 m、n、p 时，矩阵尺寸依次为 $p\times n$ 与 $n\times m$ ，相乘得 $p\times m$ 。

原文 Section III 整理了一系列可重复使用的导数。例如右扰动约定下，对 $Z=XY$ 有

$$
J_X^Z=\mathbf{Ad}_{Y^{-1}},\qquad J_Y^Z=I.
$$

对 $Z=X^{-1}$ 则有 $J_X^Z=-\mathbf{Ad}_X$ 。复合函数可以通过链式法则拼接，无需每次从定义重新求导。其余 Exp、Log 和群作用的雅可比详见 P2 原文 Section III 及附录。

<a name="covariance-propagation"></a>

## 8. Uncertainty and Covariance Propagation（不确定性与协方差传播）

在群上选择标称状态 $\bar X$ ，将随机扰动定义在局部切空间：

$$
X=\bar X\oplus\tau,\qquad \tau\sim\mathcal N(0,\Sigma).
$$

通过 Exp 得到的随机状态仍在群上。这是切空间高斯分布的推前（Pushforward），不等于矩阵元素分别服从普通高斯分布。扰动很大时还可能出现指数映射多对一的问题；局部误差模型通常适合概率质量集中在标称点附近的情况。

一般随机向量的协方差为

$$
\Sigma=\mathbb E[(\tau-\mu)(\tau-\mu)^\top],\qquad\mu=\mathbb E[\tau].
$$

零均值时才可写成 $\mathbb E[\tau\tau^\top]$ 。SO(3) 的局部误差为 $3\times1$ 向量，协方差是 $3\times3$ 。

对线性变换 $b=Ja$ ，有 $\mu_b=J\mu_a$ 。代入协方差定义：

$$
\begin{aligned}
\Sigma_b&=\mathbb E[(b-\mu_b)(b-\mu_b)^\top]\cr
&=J\mathbb E[(a-\mu_a)(a-\mu_a)^\top]J^\top\cr
&=J\Sigma_aJ^\top.
\end{aligned}
$$

因此，对于非线性群函数 $Y=f(X)$ ，利用局部线性近似得到

$$
\boxed{\Sigma_Y\approx J_f(\bar X)\Sigma_XJ_f(\bar X)^\top.}
$$

若输入自由度为 m、输出为 n，则矩阵尺寸为 $(n\times m)(m\times m)(m\times n)=n\times n$ 。对于伴随坐标转换 $\tau_g=\mathbf{Ad}_X\tau_l$ ，在 X 固定时精确成立

$$
\Sigma_g=\mathbf{Ad}_X\Sigma_l\mathbf{Ad}_X^\top.
$$

例：标量线性变换 b=2a，输入方差为 1，输出方差为 4；标准差由 1 变成 2。协方差描述的是误差分布，不是当前状态本身的大小。

<a name="discrete-integration"></a>

## 9. Discrete Integration（离散积分）

局部速度随时间变化时，将其分成长度 $\Delta t$ 的短区间，每段近似为常数 $\omega_k$ ，于是

$$
\tau_k=\omega_k\Delta t,\qquad
X_{k+1}=X_k\mathrm{Exp}(\tau_k).
$$

连续复合得到

$$
X_N=X_0\mathrm{Exp}(\tau_0)\mathrm{Exp}(\tau_1)\cdots\mathrm{Exp}(\tau_{N-1}).
$$

例如二维旋转的三个一秒区间角速度分别为 20、30、10°/s，则最终角度 60°。但三维旋转通常不可交换，不能直接把全部角度向量累加后只进行一次 Exp。

该递推在分段恒速假设下精确积分各段，对真实连续变速运动则是离散近似。减小步长通常可以减少时间离散误差。

<a name="composite-manifold"></a>

## 10. Composite Manifolds（复合流形）

将多种状态空间组成笛卡尔积，例如

$$
\mathcal M=\mathbb R^3\times SO(3)\times\mathbb R^3.
$$

状态 $X=(p,R,v)$ 包含位置、旋转与速度。虽然存储量为 3+9+3 个标量，自由度为 3+3+3=9。局部更新量 $\tau=(\Delta p,\Delta\theta,\Delta v)$ 是九维向量；分块更新为

$$
X_{\mathrm{new}}=(p+\Delta p,\ R\mathrm{Exp}(\Delta\theta),\ v+\Delta v).
$$

这与 $SE(3)$ 的群复合不同，后者满足

$$
(R_1,t_1)(R_2,t_2)=(R_1R_2,t_1+R_1t_2).
$$

因此 $SE(3)$ 的平移与旋转更新存在耦合；简单复合流形按各分块约定更新。两者可以描述相同类型的物理状态，但使用的扰动坐标、雅可比与协方差需要相应匹配。

分块雅可比矩阵可以包含非零交叉项。状态分块不意味着统计独立或优化变量彼此无关。

<a name="manifold-optimisation"></a>

## 11. Manifold Optimisation（流形优化）：将工具串起来

以下为基于 P2 数学工具补充的教学例，并非论文提出的新算法。

### 11.1 From Euclidean update to group update（从欧氏更新到群更新）

普通梯度下降为 $x_{k+1}=x_k-\eta_k g_k$ 。若 X 是旋转矩阵，直接减去一个一般矩阵可能破坏旋转约束。

在右扰动坐标中定义局部目标 $\tilde F_X(\tau)=F(X\mathrm{Exp}(\tau))$ ，其在零点的梯度 $g_k=\nabla_\tau\tilde F_{X_k}(0)$ 是普通 d 维向量。在选定的局部欧氏度量下，可以采用

$$
X_{k+1}=X_k\mathrm{Exp}(-\eta_k g_k).
$$

这保证更新状态仍在群上。若 g 是随机梯度，则成为相应的随机更新形式，但无偏性、收敛性、步长条件和度量都需要另行分析。李群指数不一定等于任意黎曼度量下的黎曼指数（Riemannian Exponential）。

### 11.2 Worked example（完整的二维旋转估计）

已知世界中的目标向量 $b=(0,1)^\top$ ，希望求一个旋转 R，使局部向量 $a=(1,0)^\top$ 尽量对准 b。目标函数为

$$
F(R)=\frac12\lVert Ra-b\rVert_2^2,\qquad R\in SO(2).
$$

初始取 $R=I$ ，右增量为 $\tau$ 。此时局部函数为

$$
\begin{aligned}
\tilde F_I(\tau)&=\frac12\lVert R(\tau)a-b\rVert_2^2\cr
&=\frac12[\cos^2\tau+(\sin\tau-1)^2]=1-\sin\tau.
\end{aligned}
$$

在零点求导得到 g=-1。若学习率 $\eta=\pi/4$ ，则切空间增量 $\delta=-\eta g=\pi/4$ 。通过 Exp 与 Plus 更新得到

$$
R_{\mathrm{new}}=I\mathrm{Exp}(\pi/4)
=\frac1{\sqrt2}\begin{pmatrix}1&-1\cr1&1\end{pmatrix}.
$$

初始损失为 1，更新后为 $1-1/\sqrt2\approx0.293$ 。真实最优旋转为 90°，此时损失为 0。这个简单例子中：

- Lie Group 规定 R 必须为合法旋转矩阵。
- Jacobian / gradient 描述微小角度变化对残差或损失的影响。
- 普通切坐标中求更新量 $\delta$ 。
- Hat、Exp 与 Plus 把增量转换为真正的旋转更新。

不需要先背完所有定义才能做优化；遇到需要的操作再查对应小节。此算例没有随机噪声、多个坐标系或其他传感器，因此不必强行使用伴随、协方差或 Kalman Filter。

### 11.3 State estimation applications（状态估计应用）

P2 Section V 展示两种典型应用：

- ESKF（Error-State Kalman Filter）：先根据运动信息预测状态及不确定性，再根据观测残差修正。误差和修正量在切空间计算，最终通过 Plus 更新姿态。
- Graph-based Smoothing（基于图的平滑优化）：在 Factor Graph（因子图）上组织运动与观测约束，同时估计轨迹、地标等变量。每轮线性化残差、解最小二乘问题、通过复合流形加算子更新。因子图表达变量与测量约束的关系，不是通信图；后者见 [Graph Theory](Graph-Theory.md)。

这些应用是理解工具用途的场景，不是本知识笔记要求独立实现的算法。详细公式和原文算例见 [P2 reading notes](../Papers/A%20Micro%20Lie%20Theory%20for%20State%20Estimation%20in%20Robotics.md)。

## Review checklist（复习自检）

1. 能否说明单位元不一定是坐标原点，以及为什么单位复数的模长为 1 而平方不一定为 1？
2. 能否区分切点、切线、切空间和切丛，并说明圆柱形表示为何保留切点信息？
3. 能否说明群平移为何与周期性无关，以及群平移、Exp 和伴随作用的区别？
4. 能否从 $B^2=-I$ 推出二维旋转矩阵的指数形式？
5. 能否解释局部与全局增量为什么可以产生同一终点，并推出伴随矩阵公式？
6. 能否检查 SO(3) 状态、扰动、Hat、Exp、伴随、协方差的维数？
7. 能否用 Plus / Minus 和雅可比解释一次流形优化更新？

当前掌握标准：能用自己的话说明各工具在什么时候使用，查阅笔记后能完成低维计算。李括号的抽象结构、复杂解析雅可比和收敛理论留待实际研究需要时深入。
