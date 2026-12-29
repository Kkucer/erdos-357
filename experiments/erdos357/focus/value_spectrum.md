# 步值轴的平稳过程：不要求前缀近似的谱条件

**候选必要条件。** 重查[题面](https://www.erdosproblems.com/357)、[讨论](https://www.erdosproblems.com/forum/discuss/357)、[Snively 的线性上界](https://quanalabs.com/materials/erdos-357-bounds/files/erdos-357-bounds.pdf)及题面所列下界声明，未见解决 $o(n)$ 的依据。以下改用步值集合本身。[Kanigowski–Lemańczyk 综述 §2.3](https://arxiv.org/html/2006.11616) 中有谱互奇异与平稳耦合的背景及周期开根谱型；下文直接给所需推导。

假设沿子列 $A_n=\{a_1,\ldots,a_m\}\subset[1,n]$，$m\ge\delta n$，严格递增且满足 #357。实际上以下只需**每个固定长度上界以内**出现重复和的窗口数为 $o(n)$。令 $\nu$ 是 $1_{A_n}(x+\cdot)$ 在整数 $1\le x\le n$ 均匀抽样的任意弱极限，域外补零。它是 $\{0,1\}^{\mathbb Z}$ 上移位 T 不变的概率测度，原点均值 $\ge\delta$。不假设遍历。以下频率取 $\mathbb T=\mathbb R/\mathbb Z$，0 为常频。

## 1. 共同和值和整除余数

固定大 L，令 $V\subset [L,2L]$ 为任意有限整数集，$R=|V|$。均匀抽整数 $1\le y\le 2Ln$。对所有 $v\in V$ 同时记录

$$ j_v=y\bmod v,\qquad X_v=1_{A_n}(\lfloor y/v\rfloor+\cdot).$$

取联合弱极限，y 加 1 给共同保测变换 U：每个余数加 1，回绕时相应 $X_v$ 施加一次 T。单个 v 的边缘恰为均匀余数乘 $\nu_v=(v/(2L))\nu+(1-v/(2L))\delta_{\bf0}$，由按商分组即得。

记 $H_v$ 为事件：$X_v$ 中存在连续 v 个 1（按所占位置的顺序，位置间允许 0），其位置之和为 $j_v$。指示仍记 $H_v$。这是开集，见证仅需有限区间；严格单调使见证唯一。不同 v 的 $H_v$ 两两几乎处处不交，因为同时发生有有限见证，在有限列中正是两种长度都取和值 y。且

$$ \mu_v=\mathbb E H_v=\frac1v\int X(0)\,d\nu_v(X)=\frac{\rho}{2L},\qquad \rho=\int X(0)\,d\nu\ge\delta.\tag{S1}$$

证明：在平稳样本 X 中，从每个占用点发出一个单位给从它开始的 v 窗的平均位置下取整。几乎处处每个占用点都有无穷多个后继（有末点的事件按末点平移互斥）。平均位置随起点每次增加至少 1，所以每个整数至多收一个单位。逐位移求期望，平稳性给原点收到的期望等于发出的期望。收到时仅一个余数合适，得 (S1)。此法不需把开集概率误当成连续函数。

## 2. 可反复使用的谱必须足够大

令 $\sigma$ 为 $L^2(\nu,T)$ 的有限最大谱型代表，加上原点单位原子。令 $\sigma_{[v]}$ 是取一个 $\sigma$ 频率再在其 v 个 v 次根中均分的测度，即把 $t$ 换成 $(t+j)/v$。在联合系统中 $H_v$ 的 U 谱测度 $\lambda_v$ 满足 $\lambda_v\ll\sigma_{[v]}$：$U^v$ 在 v 边缘上只移动 T，故 $t\mapsto vt$ 推前的谱受 $\sigma$ 支配，取全部根即得。取 $\Lambda=\sum_{v\in V}\sigma_{[v]}$，$D_v=\{d\sigma_{[v]}/d\Lambda>0\}$，

$$ C_v=\{0\}\cup\bigcup_{u\ne v}(D_v\cap D_u).$$

由谱定理，写 $F_v=1_{C_v}(U)H_v$ 表示对应正交投影。其余部分与所有其他边缘正交，故 $F_v$ 仍两两正交，均值仍是 $\mu_v$。由 Bessel 不等式对常函数 1，

$$ \sum_v\frac{\mu_v^2}{\lambda_v(C_v)}\le1,\qquad \sum_v\lambda_v(C_v)\ge (R\rho/(2L))^2.\tag{S2}$$

单个谱原子质量至多 $1/v^2$：投影到频率 t 可用 $N^{-1}\sum_{l<N}e(-lt)H_v\circ U^l$ 的 $L^2$ 极限，模不超过未调制平均的极限。对每个样本，每 v 个连续和值中至多一个命中，因同长相邻和至少差 v，故上界 $1/v$。这也适用于 0，不需系统遍历。

因此若所有 $C_v$ 都只有原子（忽略零测部分），至少一半的 v 各自有 $\ge R\delta^2/8$ 个共用频率，计入 0。否则 (S2) 第一式失败。若 V 取全区间整数，则至少一半的 v 需要 $\gg_\delta 1/L$ 的共用质量，与全部质量 $\lambda_v(\mathbb T)=\rho/(2L)$ 同阶。后者即使有连续谱亦成立。

## 3. 一个无需二次逼近的排除

设 $\sigma$ 的全部原子落在某个固定有限子群 $\tfrac1M\mathbb Z/\mathbb Z$，且连续部分 $\sigma_c$ 在不同大素数的乘法推前 $(t\mapsto pt)_*\sigma_c$ 两两互奇异。取 V 为 $[L,2L]$ 内的素数，则 $\sigma_{[p]}$ 和 $\sigma_{[q]}$ 的连续部分也互奇异：乘 pq 推前后恰是上述两测度（对调 p,q）。原子公共部分在 $\tfrac1{pM}\mathbb Z/\mathbb Z$ 与 $\tfrac1{qM}\mathbb Z/\mathbb Z$ 的交，即至多 M 个。由 (S2) 得 $R\le4M/\delta^2$，和素数定理矛盾。故此类步值极限不可能来自正密度合法列。更一般地，任取两两互素的 V，只要连续部分推前两两互奇异，同一个 R 界成立。

**边界。** 结果限制全部步值极限，未限制一般连续谱的重叠或无穷原子。尤其对具有 Lebesgue 谱分量的系统，单看最大谱型的交集可能没有任何损失。下一步研究 (S2) 对窗口事件自身谱的要求。本文未独审或形式化。
