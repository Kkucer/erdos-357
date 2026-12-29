# 同时对数逼近的长度上限

**候选引理，限制一种反例构造。** 存在绝对常数 C，使任意实数 $T\ge 2$ 和整数 $L\ge2$，若

$$ \|T\log n\|\le 1/(100L)\qquad (1\le n\le L),\tag{H1}$$

则 $L\le C(\log(2T))^2$。这对[指数短窗](../exponential_short.md)中的 $T=D-1$ 给出上限；该文给无穷多例子达到 $L\gg\log D$。本引理不假设 T 是整数。相关的[局部 Kronecker 逼近文献](https://arxiv.org/abs/0806.3990)讨论找到逼近的区间长度，下文直接给小误差时首次非平凡回归的下界。

## 1. 一个短整系数递推

设 $M=\lfloor L/16\rfloor$，只看充分大 L。令 $b_n$ 为 $T\log n$ 的最近整数。因误差三倍小于 1，$b_{mn}=b_m+b_n$ 对 $mn\le L$ 恒成立，且 $b_2\ne0$。

断言若 $M>C_0\log^2(2T)$ 且 $C_0$ 充分大，则存在不全为零的 $c_i\in\{-1,0,1\}$，$0\le i<M$，使

$$ \sum_i c_i=0,\qquad \sum_i c_i b_{x+i}=0\quad(2M\le x\le L-M).\tag{H2}$$

取 $K=\lceil\log_2(100MT)\rceil$，将 $\{0,\ldots,M-1\}$ 的每个子集 S 按基数及下列 K 个数各自所在的长度 $1/(100T)$ 小格分类：

$$ \sum_{i\in S}(i/M)^j,\quad 1\le j\le K.$$

类数至多 $(M+1)(100MT+1)^K$，小于 $2^M$，因 $\log^2(100MT)\ll \log^2(2T)+\log^2(100M)$，取 $C_0$ 大且 M 充分大。用同类二集的指示之差作 c。对 $x\ge2M$，展开 $\log(x+i)=\log x+\sum_{j\ge1}(-1)^{j-1}(i/M)^j(M/x)^j/j$；常数项消去，前 K 项乘 T 后总误差至多 $1/100$，尾和至多 $TM2^{-K}\le1/100$。再用 (H1)，换为 b 的总误差至多 $M/(100L)$。整数模小于 1，只能为零，得 (H2)。这里不需高次幂和精确相同。

## 2. 递推与倍增冲突

删去首尾零系数，记所得多项式为 $P(z)=\sum_{i=0}^d a_i z^i$，$1\le d<M$，$a_0 a_d\ne0$。则 $\sum a_i b_{x+i}=0$ 至少在 $3M\le x\le L-2M$ 上成立。取从 $3M$ 开始的 d 项，向前向后按 P 延拓为双向实序列 B，故 $B_x=b_x$ 在 $[3M,L-2M]$ 上成立。

写 E 为一步平移。$P(z)P(-z)=Q(z^2)$，$\deg Q=d$ 且 $Q(0)\ne0$。由 $Q(E^2)B=0$，序列 $n\mapsto B_{2n}$ 被 $Q(E)$ 消去。故

$$ Z_n=B_{2n}-B_n-b_2$$

被 $Q(E)P(E)(E-1)$ 消去，该多项式次数 $2d+1$ 且常数项非零。对 $3M\le n\le 6M$，n 和 $2n$ 都在原段内，故 $Z_n=0$。连续零超过递推阶数，逐项倒推得 $Z_0=0$，但 $Z_0=-b_2\ne0$，矛盾。只需倍增一个等式族，此步骤也只需延拓至 0。

## 3. 不能直接用相位分离替代 (H1)

[增长窗判据](growing_phase.md)给出的必要条件是**下界**。例如把 $D\log n$ 的圆周值放宽为任意完全加性 $\chi(n)$，取 $\chi(n)=\log n\pmod1$。保留双曲正弦修正，$u<t\le\sqrt D$，$\log(t/u)\le 1/10$ 时，

$$ 1/t\le \chi(t)-\chi(u)+D\log\frac{\sinh(t/(2D))/(t/(2D))}{\sinh(u/(2D))/(u/(2D))}\le 1/10+1/24+o(1) $$

用实提升计算，左边由修正单调，右边由 Taylor 展开。再加 $(t-u)/2$ 后到整数的距离仍足以通过 $1/(5t)$ 检验（可行 t 至少 11）。故在此范围内，完全加性和修正项本身容许分离。$\chi(n)$ 若来自 (H1) 的处处小误差，只能在对数平方范围内这样模拟；尚未证明分离必迫使这种模拟。不能据此宣称原列或纯指数必有长窗碰撞。未独审。

## 4. 递推冲突的 Lean 验证

[LogRecurrence.lean](LogRecurrence.lean) 中把递推首项移到等号左侧归一化。由 (H2) 可用有理数延拓 B，右侧 d 个系数和为一。`evenStep` 用奇偶抵消证明偶下标上的连续 d 个零可以向前倒推一格；`doubling` 证明若这种递推的任意连续 $2d$ 个 n 满足 $B_{2n}=B_n+b$，则 $b=0$。只形式化了给定延拓后这两步，未形式化近似幂和分箱或 #357。

根目录执行 `lake env lean experiments/erdos357/focus/LogRecurrence.lean` 成功。Lean 4.33.0（`d8b18978322de05a8f3dba51ef03cf5461676c17`），mathlib v4.33.0（`db584cd6d46c92f209a44c0f1c829460d327499d`）。

```text
'Log357.evenStep' depends on axioms: [propext, Classical.choice, Quot.sound]
'Log357.doubling' depends on axioms: [propext, Classical.choice, Quot.sound]
```
