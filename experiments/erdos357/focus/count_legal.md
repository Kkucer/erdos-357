# 原题的计数等价与一个指数上界

记 $A(n)$ 为 $[1,n]$ 内所有严格递增且非空连续和互异的有限列总数，包含空列。所有对数取自然底。以下上界依赖[逐秩候选定理](rank_lists.md)，未独审。计数等价独立于该定理。

## 1. 等价

$$ f(n)=o(n)\quad\Longleftrightarrow\quad \log A(n)=o(n).\tag{U5} $$

正向用 $A(n)\le\sum_{j\le f(n)}\binom nj$ 和 $\binom nj\le(en/j)^j$。反向对每条长度 m 的合法列取前缀 $S_i$，改为 $3S_i+b_i$，$b_0=0,b_1,\ldots,b_m\in\{0,1\}$ 任取。新步 $3a_i+b_i-b_{i-1}$ 在 $[1,3n+1]$，严格递增，因步差至少 $3-2=1$。新窗和距原窗和三倍至多 1，故不同窗仍不同。由模 3 可恢复所有 b 和原前缀，于是

$$ A(3n+1)\ge\sum_{S\text{ 合法前缀}} 2^{m(S)}\ge 2^{f(n)}. $$

同理可用 $q\ge2$ 种选择，倍率 $2q-1$，尾端放宽 $q-1$。因此只排除固定**一条**高复杂度的合法列不够；假想的任意稠密反例都会诱导指数多个合法列，包括候选集宽度仅 2 的族。

## 2. 单用候选集预算

由 (U4) 的表数和每表至多 $\prod_{i=1}^m l_i$ 种选择，对任意 $\lambda>0$ 有

$$ \limsup_n\frac{\log A(n)}n\le\lambda+\int_0^1 \max\left(0,\max_{k\ge2}\{\log k-\lambda(2k-1)/x\}\right)dx.\tag{U6}$$

确实把 $\lambda n$ 倍 (U4) 从 $\sum\log l_i$ 中扣掉，步 $a_i$ 互异，正部和可对每个整数 $1\le a\le n$ 取一次。取 $\epsilon$ 小到 $x\le\epsilon$ 时最大值为零；只有有限个 k 可能达到正值。Riemann 和即给结论。

取 $\lambda=0.18$。因 $\log(4/3)<2\lambda$，在 $x\le1$ 上 $k\ge4$ 不会胜过 $k=3$。令 $x_2=3\lambda/\log 2, x_3=2\lambda/\log(3/2)$，满足 $0<x_2<x_3<1$，则包络依次为零、$k=2$、$k=3$。右侧为

$$ \lambda+(x_3-x_2)\log 2+(1-x_3)\log 3-3\lambda\log(x_3/x_2)+5\lambda\log x_3<0.201. $$

数值不等式可用 $\log z=2\sum_{j=0}^{19}w^{2j+1}/(2j+1)+R$，$w=(z-1)/(z+1)$，$|R|\le 2|w|^{41}/(41(1-w^2))$ 逐次夹逼。

## 3. 逐项利用严格凸性

取 $\lambda=3/20$，$x\in(0,1]$。定义 $p(x)$ 为使下列不等式对所有整数 $k\ge1$ 成立的最小 $p\ge0$：

$$ \sum_{h=1}^k e^{-ph}\le e^{\lambda(2k-1)/x}. $$

只需检查 $k=2,3$，因为 $k=1$ 恒成立，$k\ge3$ 时添一项使左侧放大至多 $4/3<e^{2\lambda}$。故 p 有界连续、非降，$x\le 1/2$ 时为零，置 $p(0)=0$。则

$$ \limsup_n \frac{\log A(n)}n\le\lambda+\int_0^1 p(x)\,dx\le0.1841217.\tag{U7}$$

在 (U4) 的任意一份表中，考虑从秩 0 依次选前缀的树，仅保留通向合法列的路径。参考步为 $a_i$，某条路径步为 $a_i'$，$a'_0=0$。给第 i 步转移乘上权

$$ \exp\big(-\lambda(2l_i-1)/x_i-p(x_i)\min(a_i'-a_{i-1}',\sqrt n)\big),\qquad x_i=\max(1/2,a_i/n). $$

给定过去，至多 $l_i$ 个分支给出互异的正整数步差。因 $l_i\le 2W+1<\sqrt n$，截断后从小到大第 h 个仍至少 h。故各分支权和至多 1，全部路径乘积权和也至多 1。每条路径第一项总成本至多 $(\lambda+o(1))n$。第二项由 $|a'_i-a_i|\le 2W$、$p(x_i)=p(a_i/n)$ 和一致连续性可替换为用 $p(a_i'/n)$ 的成本，误差 $o(n)$，因正步差之和至多 n。每项只在 $(a'_{i-1},a'_i]$ 的最右至多 $\sqrt n$ 长度上计费，区间不交，一致连续性给上界 $n\int p+o(n)$。于是每条路径权至少 $\exp(-n(\lambda+\int p+o(1)))$，合计所有表得 (U7)。

右端数值由 [price_check.py](price_check.py) 用整数运算核验：在 $x=i/1000$ 处选 $p_i=j/10000$，将 $e^{p_i}$ 和右侧指数函数均用零点十二阶 Taylor 多项式下估，左侧倒数幂因而被上估。不等式通过即 $p(x)\le p_i$。单调性允许取每格右端，根目录 `python3 -B -W error experiments/erdos357/focus/price_check.py` 输出 `PRICE_OK 1841217 / 10000000 max_price 1797 / 10000`。只核验数值上界。

**缺口。** (U7) 仍允许 $\log A(n)\asymp n$。用于 (U5) 时所得线性上界弱于已有文献。独立二值扰动说明任何只排除无界候选数的论证都不够。
