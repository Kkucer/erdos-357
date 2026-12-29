# 素数对数相位：增长维数的小箱下界

**候选引理。** 存在绝对常数 $a_0,C>0$，使 $L\to\infty$，$L\le a_0\sqrt{\log X}$ 时，记 $d=\pi(L)$，$w_p=10^{-4}\log p/(L\log L)$。对每个任意指定中心 $(b_p)_{p\le L}$，有

$$ \#\{D\in[X/2,X]\cap\mathbb Z:\ \|D\log p-b_p\|\le 2w_p\ \text{对每个素数 }p\le L\}\ge X e^{-Cd}\prod_p w_p.\tag{J3}$$

在[上界](composite_sieve.md)的频率预算内做下界。不能直接用有固定概率落在小箱内的扰动，因为小箱体积远比常数小。以下先按全部频率的加权平方和截断，再逐坐标罚掉箱外点，避免每个坐标同时多付 $\log d$。

## 1. 乘积箱的三角多项式下估计

再添一个坐标 0，$b_0=0,w_0=10^{-4}/(L\log L)$；令 $r=d+1$，$V=\prod_{i}w_i$，下标 i 取 0 和所有素数。取固定光滑函数 $\psi$ 支撑于 $(-1/2,1/2)$，二范数为 1。令

$$ F(v)=\prod_i w_i^{-1/2}\psi((v_i-b_i)/w_i), $$

用居中代表。保留 $\sum_i w_i^2h_i^2\le Ar$ 的 Fourier 项得 H，其中 A 是充分大固定常数。则

$$ \|H-F\|_2^2=O(r^{-3}).\tag{J4}$$

事实上 $|\widehat F(h)|^2$ 是独立坐标的概率律。$W_i=w_i^2h_i^2$ 的前六个矩由 Parseval 和 $\psi$ 的相应导数二范数一致有界。$\sum_i(W_i-\mathbb E W_i)$ 的六阶矩为 $O(r^3)$（无单次指标，至多三个不同指标），故取 A 超过均值上界加 1 即可。又 $\|H\|_\infty\le C_1^r/\sqrt V$，由各因子的 Fourier 系数 $\ll \sqrt{w_i}(1+w_i|h_i|)^{-2}$ 取绝对和。

对每个 i 取次数 $O(\log r/w_i)$ 的非负多项式 $g_i\le2$，距中心至少 $w_i$ 时 $g_i\ge1$，距中心至多 $w_i/2$ 时 $g_i\le r^{-4}$。具体将距中心 $\ge3w_i/4$ 的指示函数乘 2，再与归一为质量 1 的核

$$ \left|N_i^{-1}\sum_{j=0}^{N_i-1}e(jx)\right|^{2s},\qquad N_i=\lceil 100/w_i\rceil,\quad s=\lceil 20\log r\rceil $$

卷积。归一前积分 $\gg1/(s N_i)$，因 $\|x\|\le1/(100sN_i)$ 时底数至少 $1-2\pi/(100s)$。距零 $\ge w_i/4$ 的尾部由 $(2N_i\|x\|)^{-2s}$ 积分，归一后 $\ll (N_iw_i/2)^{1-2s}$，足够。

令

$$ P(v)=|H(v)|^2\left(1-\sum_i g_i(v_i)\right). $$

在箱 $\|v_i-b_i\|\le w_i$ 外 $P\le0$，处处 $P\le C_1^{2r}/V$。由 $|H|^2\le 2|F|^2+2|H-F|^2$，每个罚项积分 $\le 2r^{-4}+4\|H-F\|_2^2$，故 $\int P\ge 1/2$。频率满足

$$ \sum_i w_i|h_i|\le 2\sqrt A\,r+O(\log r),\qquad w_0|h_0|\le 2\sqrt{Ar}+O(\log r).\tag{J5}$$

这是因为每个乘积只含**一个**罚项。系数绝对值至多 $1+2r$，频率个数 $\le (1+O(L^2))^r=\exp(O(L))$。

## 2. 同时检测整数和所有素数相位

取实数 z 在 $[0.6X,0.9X]$ 均匀，代入 $v_0=z, v_p=z\log p$。非零频率给 $h_0+\log\alpha$，$\alpha=\prod_p p^{h_p}$。由 (J5)，对数高度 $h(\alpha)\le\sum_p|h_p|\log p=O(L^2)$，且 $|h_0|=O(L\log L\sqrt r)=O(L^{7/4})$。若 $\alpha=1$ 则 $h_0\ne0$。否则使用 [Nesterenko–Waldschmidt, Theorem 5(2), pp. 3–4](https://arxiv.org/pdf/math/0002047)，取数域次数 1，$\beta=-h_0$，$E=L^{1/4}$，$\log A'=C_2L^2$。满足 $\log A'\ge\max(h(\alpha),\log E,|\beta|E)$。该定理给

$$ |h_0+\log\alpha|\ge \exp\left(-105500\log A'\cdot\frac{h(\beta)+\log_+\log A'+\log E}{\log E}\right)\ge \exp(-C_3L^2). $$

此处整数高度 $h(\beta)=\log\max(1,|\beta|)$，$\log_+ x=\log\max(1,x)$。因此沿 z 的均值与常频差至多 $X^{-1}\exp(O(L^2))=o(1)$，取 $a_0$ 足够小即可。由 P 的上界和箱外符号，箱内 z 的测度 $\gg XV C_1^{-2r}$。取最近整数 D，$|z-D|\le w_0$，每个 D 的原像测度至多 $2w_0$，$w_0\log p=w_p$。即得 (J3)。

**范围。** 这是非齐次的小箱计数，不能推至 $L\asymp\log X$。外部输入为上述对数逼近下界；已核对原文定理条件。未独审或形式化。
