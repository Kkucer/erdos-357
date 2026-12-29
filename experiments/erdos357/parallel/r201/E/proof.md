# §202 E｜有理周期占用的同阶傅里叶值与 M

本阶段仅审 §201 E 与历史材料。下面是本人的候选证明，待非作者审查。符号按 `LONG_RUN_GOAL.md` §3。所有对数为自然对数。

## 1. E1–4 自审与本次目标

- **E1 成立**。端点闭格仅用于取最大值，重复点测度零；总变差界的常数为 $X\|C\|_2^2+2\|C\|_2\|C'\|_2\le 2+8\pi$。若 $t>\eta$，将差取正部即可。§2 已有同方向计数。
- **E2 成立**。格集合可依赖谱，$k_n$ 可以在子列外置零。双极限的两个阈值按单调性都向下取下确界，故若正量存在，同时取 $a_i=1/i,L_i=i$ 再选增长指标即可。仅在 $d\asymp1/Q$ 时等价交换两种阈值。无密度时，只在截断平方质量有固定正下界的子列由每起点至多 $2Q$ 个和小于 X 的正窗恢复密度。
- **E3 条件成立**。$|C|>t\ge2\Delta$ 蕴含 $C_0\ge|D_*|$，另一部分用 $|C^2-D_*^2|=C_0|C+D_*|$。慢增阈值尾上确界有限且趋零。仍借 §49–50 针对同一全有理好尺度、(F) 的分类和总质量结论。
- **E4 计算成立，作为新障碍撤下**。删项数上界、缩放平方误差与每格半段下界都成立；其系数超限，已被历史 §6 的有界系数 Singer 障碍覆盖。§85 末的 $\sum_{j<N}E(\alpha+j/N)\le Nd+2$ 已直接排除 E4 在 $N=Q$ 等分点上的一次和。本次不把它当作新结果。

## 2. 命题 E5（近似有理周期，按阶有界代数次数）

设 $X=nQ$ 为整数，$Q\to\infty$，$0\le I(h)\le1$ 实偶，$C=X^{-1}\sum_h w_X(h)I(h)e(h\theta)$，$w_X(h)=(1-|h|/X)_+$，且 $C\ge-d$，$0\le d\le c_0/Q$。真实合法段由滑窗平方满足这一点。结论尤其适用 $X$ 二进、$Q\ge n^{\epsilon_0},\ Q^4=o(n)$，不追加 (F) 或好尺度。下文约定 $N\le Q^A$，A 固定，$1\le N=o(X)$ 为整数，允许 $N\nmid X$。题设下可取 $A=1+1/\epsilon_0$。

令 $f:\mathbb Z/N\to[0,1]$ 为**有理值偶函数**，包括任意偶的零一占用模板，取

$$\beta_j=\frac1N\sum_{h\bmod N} f(h)e(hj/N),\qquad \mathcal O_b=\{j\bmod N:\operatorname{ord}(j)=b\}\quad(b\mid N).$$

每个 $\mathcal O_b$ 内 $\beta_j$ 取至多 K 个不同值，$K\ge1$。K 可随 n 变化。令

$$\mathcal E=\frac1X\sum_{|h|<X} w_X(h)^2\,|I(h)-f(h\bmod N)|^2.$$

沿用 `report.md` 的 $U(k,\eta)$（任选 k 个标准格的 $|C|\le\eta$ 截断平方质量最大值）。则对任意 $0\le k\le X,\eta\ge0$，充分大 n 有

$$\boxed{U(k,\eta)\ll_{A,c_0}\eta+\frac{kK^2}{Q^2}+K\left(\frac1{\log\log Q}+\mathcal E+\left(\frac N X\right)^4\right).}\tag{E5}$$

因此，**固定 K、$\mathcal E=o(1)$ 时 M 成立**，无论 (F) 成立与否。特别地，任意这种周期零一模板可先删掉 $|h|<n/2$（含零）再改 $o(X)$ 项，只要仍有 $C\ge-d$ 即适用。模板的实质条件是每阶的傅里叶值对 $\mathbb Q$ 的代数次数一致有界；不同阶可有不同的值集。例：任意依赖 $\gcd(h,N)$ 的零一函数；或在指数至多 K 的单位子群乘法下不变的偶零一函数，例如奇素数模的二次剩余占用（模数 $1\bmod 4$ 时为偶）。这些例子只说明模板条件；非负性需对具体 C 另验。

若真实正密度段在 §49 的全有理好尺度满足 (F)，E3 给某列 $\eta_n\downarrow0$ 有 $V(\eta_n)\to m_*>0$，从 E1–2 得 M 失败。故此时对每个固定 K 和上述任一 $N=o(X)$，**不存在** $\mathcal E=o(1)$ 的这类周期逼近，甚至不能在进一步子列上存在。还可直接用 (E5) 取 $k\ll Q^2/L^2$，固定充分大 L 后用 (F)，得 $\liminf \mathcal E\gg_{A,c_0}m_*/K$（固定 K）。不宣称一般松弛模型的 (F) 也能推出 $m_*>0$。

## 3. 证明

### 3.1 单位群平均的平方质量在一个小除数上集中

记 $\bar f(h)$ 为 $f(uh)$ 对所有模 N 单位 u 的均值。单位轨道恰按 $\gcd(h,N)$ 分类（逐素数幂先消公共因子，再以中国剩余定理拼接单位），所以 $\bar f$ 仅取决于这个最大公因数。其傅里叶系数 $a_j$ 正是 $\beta$ 在 $\mathcal O_b\ni j$ 上的算术平均。以下构造 $D\mid N, D\le\sqrt Q$，使

$$\sum_{\operatorname{ord}(j)\nmid D}|a_j|^2\ll_A 1/\log\log Q.\tag{1}$$

取 $R=\lfloor(\log Q)/16\rfloor$，$D=\gcd(N,\operatorname{lcm}(1,\ldots,R))$。为自足，$\psi(y)=\log\operatorname{lcm}(1,\ldots,\lfloor y\rfloor)$ 满足 $\psi(2m)-\psi(m)\le\log\binom{2m}m\le2m\log2$：每个落于 $(m,2m]$ 的素数幂在阶乘估值差中贡献 1，其他项非负。向上补二次幂再求和得 $\psi(R)\le4R\log2$，足够保证 D 的大小。

均匀取 $h\bmod N$。若 $\gcd(h,N)\ne\gcd(h,D)$，则有某个素数 p 的**首个未纳入 D 的幂** $p^v\mid N$ 整除 h。对 $p>R$，概率之和至多 $\log N/(R\log R)$；对 $p\le\sqrt R$，每项小于 $1/R$，共至多 $\sqrt R$ 项；对 $\sqrt R<p\le R$，用 $\sum_{m>\sqrt R}m^{-2}\ll R^{-1/2}$。总概率 $\ll_A1/\log\log Q$。将 $\bar f(h)$ 中决定函数值的 $\gcd(h,N)$ 换成 $\gcd(h,D)$，得到 D 周期函数，平方平均误差不超过该概率。其傅里叶支撑仅含阶整除 D 的 j，Parseval 给 (1)。此步并不要求 f 为零一。

### 3.2 从真实采样到有理模板

记 $B_X=F_X/X=X^{-1}\sum w_X(h)e(h\theta)$。设 $\mathcal B z=\sum_{j\bmod N}z_jB_X(\theta-j/N)$，则 $P=\mathcal B\beta$ 是用周期模板代替 I 的谱，$X\int|C-P|^2=\mathcal E$。对任意 z，按 h 模 N 分组，每类至多 $2X/N+1$ 项，得

$$X\int|\mathcal B z|^2\le(2+N/X)\sum_j|z_j|^2.$$

同样按余类分组、类内 Cauchy，$\sum_j|(C-P)(j/N)|^2\le(2+N/X)\mathcal E$。设 $\gamma_j=C(j/N)$，$r_j=\beta_j-\gamma_j$。采样 P 给 $\beta$ 与 $B_X(j/N)$ 的循环卷积，零项核值为 1，其他项总和 $O((N/X)^2)$，由 $0\le B_X(x)\le\min(1,(2X\|x\|)^{-2})$。故三角不等式和 $\|\beta\|_{\ell^2}\le1$ 给

$$\sum_j|r_j|^2\ll\mathcal E+(N/X)^4.\tag{2}$$

同一尾估计从离任意 $\theta$ 最近的点开始，有 $\sum_j B_X(\theta-j/N)\le1+O((N/X)^2)$。这里全程无需 N 整除 X。

### 3.3 有理性把有符号的平均变成大正值的控制

这是针对 §6 的关键限制。因 f 有理，分圆域的自同构 $\zeta_N\mapsto\zeta_N^u$ 将 $\beta_j$ 送到 $\beta_{uj}$（用标准分圆多项式不可约定理）。单位群在同阶 j 上传递；若两位置值相等，同乘 u 后也相等，故同阶内每个不同值的重数**完全相同**。于是最大正部至多 K 倍正部均值。事实上证明只需每阶最大正值出现比例至少 $1/K$；若已知此条件则可去掉有理性与代数次数假设。

固定一轨道，记平均为 $\mathbb E$，$a=\mathbb E\beta$，$e=\mathbb E|r|$。因 $\gamma\ge-d$，$\mathbb E\beta_-\le d+e$，故 $\mathbb E\beta_+\le a+d+e$。若有 $\beta_j>2Kd$，则 $\mathbb E\beta_+>2d$，$a+e>d$，从而

$$\mathbb E(\beta^2 1_{\beta>2Kd})\le K(\mathbb E\beta_+)^2\le 8K(a^2+\mathbb E|r|^2).$$

若没有这样的 j，左端为零。负侧 $\beta_j<-2Kd$ 迫使 $|\beta_j|\le2|r_j|$。乘轨道大小后在 $\operatorname{ord}(j)\nmid D$ 的轨道上求和，(1)(2) 给

$$\sum_{\operatorname{ord}(j)\nmid D,\ |\beta_j|>2Kd}\beta_j^2\ll_A K\big((\log\log Q)^{-1}+\mathcal E+(N/X)^4\big).\tag{3}$$

### 3.4 低阶取真实样值，高阶分别付幅度与平方误差

令 $S=\{j:\operatorname{ord}(j)\mid D\}$，正对应 D 等分点。由 $\gamma\ge-d$ 和 $0\le I\le1$，

$$\sum_{j\in S}|\gamma_j|\le 2Dd+\frac D X\sum_{D\mid h}w_X(h)I(h)\ll_{c_0}1.$$

此处只在 D 个点上用 §85 的等距一次界，未在全 N 个点上使用。置 $G=\mathcal B(\gamma 1_S)$，$H=\mathcal B(\beta 1_{S^c}1_{|\beta|\le2Kd})$，$Z=C-G-H$。则

$$X\int|G|\ll1,\qquad \|H\|_\infty\ll Kd,\qquad X\int|Z|^2\ll_A K\big((\log\log Q)^{-1}+\mathcal E+(N/X)^4\big).$$

最后一项来自 $C-P$、(2) 限于 S 的误差、(3) 及 $\mathcal B$ 的二范数界。低阶改用真实样值避免了 $\sqrt D\,\|r\|_2$ 的一范数损失。任取 k 格与 $|C|\le\eta$ 相交的集合 T，在 T 上

$$|C|^2\le\eta |G|+\tfrac12|C|^2+|H|^2+|Z|^2.$$

积分后用 $X|T|\le k$ 即得 (E5)，实际对任意同测度上界的可测集合也成立。

## 4. 反检、历史差别与首缺

1. §6 的 Singer 模板虽有界、傅里叶值种类少，但 f 未保证有理，且每阶最大正值不具固定出现比例。具体说 $N=q^2+q+1$，正大值仅分布在 $P\cup(-P)$ 的 $O(q)$ 个点；若所有命中阶的正大值比例都至少固定常数，则这些阶都满足 $\varphi(b)\ll q$。实际上差集按模任意 $a\mid N$ 分桶，桶大小 $t_i$ 满足 $\sum t_i(t_i-1)=N/a-1$。故落在任一阶 b 的点数至多 $2(1+\sqrt b)$（取 $a=N/b$ 的零桶，合并正负）。出现的阶无界，否则总点数有界；而 $\varphi(b)\gg b^{3/4}$，因为对充分大素数 $1-1/p\ge p^{-1/4}$，有限小素数仅损失常数。故大阶上正大值比例趋零。仅要求傅里叶值种类少而删去有理性或重数条件会破坏 §3.3。§85 单凭 $Nd+2$ 在 $N\gg Q$ 时不再一致；(E5) 可处理 $N\asymp Q^2$ 甚至 $N=o(X)$ 的上述模板。
2. 零一性本身并不保证轨道内有界次数。素数模有理 f 的两个非零频率值相等，当且仅当两者比值乘法保持 f 不变（相减的次数 $<N$ 多项式在 $\zeta_N$ 消失，只能是 $1+z+\cdots+z^{N-1}$ 的常数倍，常数项为零）。例如素数 $N>5$，$s=\lfloor N/4\rfloor$，取稠密偶零一集 $\{\pm1,\ldots,\pm s\}$。其平方和 $s(s+1)(2s+1)/3\not\equiv0\pmod N$，保持集合的单位 u 必有 $u^2=1$，故非零轨道的每个值仅出现两次。此处没有给出满足 (F) 与 M 失败的零一例子。
3. **首缺**：真实占用没有已知的这类近周期逼近；即使指定周期，少数同阶共轭值也可独占正部平方质量，(1) 只控制轨道均值。下一步可直接检验 (F) 下真实采样的大值能否集中在单位轨道的稀少位置，或用零一卷积恒等式限制这些位置。未排除一般 (F)，更未推出碰撞。E5 为条件性自然语言证明，未形式化。

**复算路径**：只需 `report.md` 的 (E)、E3，`shift_energy.md` §§1、6、49–50、85、200 审计 8；依次复算 (1) 的坏素数幂概率、(2) 的非整除采样、(3) 的等重数与末端积分。外部标准代数事实仅为分圆域自同构描述；按重数版直接假设时也不需要。未运行构建，未改共享材料。
