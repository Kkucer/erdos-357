# 一般前缀：各尺度局部傅里叶能量的联合限制

## [已有严格数学证明] 有限恒等式

设 $S_0=0<S_1<\dots<S_m$ 的正差互异。任取整数 $H\ge2$，记 $e(x)=\exp(2\pi i x)$，定义
$$E_H(k)=H^{-2}\sum_{z\in\mathbb Z}\left|\sum_{z\le S_i<z+H}e(k S_i/H)\right|^2,\qquad C_H(k)=E_H(k)-(m+1)/H.$$
设 $I(d)$ 为 d 是正差的指示函数（$d>0$）。令 $w_d=(H-d)/H^2$ 对 $1\le d<H$。则
$$C_H(0)=2\sum_{d=1}^{H-1} w_d I(d)=:P_H,\quad 0\le P_H\le1-1/H,$$
$$\boxed{\sum_{k=1}^{H-1}C_H(k)^2=P_H(1-P_H)-H\sum_{d=1}^{H-1} w_dw_{H-d}(I(d)-I(H-d))^2.}\tag{1}$$
确实展开平方，差为 d 的有序点对在恰 $H-|d|$ 个平移窗中出现（$|d|<H$）。去掉对角后按模 H 合并正负差，$C_H(k)$ 是实偶函数 $b_0=0,b_d=w_d I(d)+w_{H-d}I(H-d)$ 的未归一化离散傅里叶变换。由 Parseval，全部平方和为 $H\sum b_d^2$。因 $w_d+w_{H-d}=1/H$，且 I 为零一变量，$b_d-Hb_d^2=H w_dw_{H-d}(I(d)-I(H-d))^2$。扣掉零频即得 (1)。$H$ 偶且 $d=H/2$ 时两项分别来自正负差，仍然正确。

## [已有严格数学证明] 多尺度必要条件

现在用原题严格递增性。固定 $0<\lambda<1$，记 $B_n=\sum_{i:a_i\ge\lambda n}1/a_i$。在任意 $n\ll H\ll n^2$ 且 $H/n\to\infty,H/n^2\to0$ 的尺度有
$$P_H\ge B_n-O_\lambda(n/H+H/n^2).\tag{2}$$
证明：按窗口右端点 i 计，长 t 的窗口和不超过 $ta_i$。对 $i\ge H/(\lambda n)$ 且 $a_i\ge\lambda n$，其贡献至少 $2H^{-2}\sum_{t\ge1}(H-ta_i)_+\ge1/a_i-2/H$（右端矩形和比积分至多少 H）。其余满足步长限制的早期 i 损失至多 $H/(\lambda n)^2$。所有窗口和互异，故贡献可以相加。

记 $D_H=(m+1)/H$。对于任意不重复的 $k_1,\ldots,k_r\in[1,H-1]$，即使随 n 和 H 选取，也有
$$\sum_{l=1}^r (E_H(k_l)-D_H)^2\le P_H(1-P_H),\qquad E_H(k_l)\le D_H+1-1/H-P_H.$$
后一式因为补集 $1/H-b_d$ 非负，总质量 $1-P_H$，在 d=0 处为 $1/H$；其非零频系数为 $-C_H(k)$，实部至少 $1/H-(1-P_H-1/H)$，故甚至可把 $1/H$ 换成 $2/H$。因此在每个中间尺度，局部能量超过 $D_H+\tau$ 的频率数至多 $1/(4\tau^2)$，而非随 H 增长。若调和量 $B_n\to1$，则任意这些尺度上一致有 $\max_{k\ne0} E_H(k)\to0$。这里 k 指模 H 非零。

**任意固定周期 q 的推论。** 对 $q\mid H$，设 $N_z$ 是滑窗 $[z,z+H)$ 中的前缀点数，$N_{z,r}$ 为其中模 q 等于 r 的点数。按模 q 的 Parseval，
$$\frac q{H^2}\sum_z\sum_{r\bmod q}(N_{z,r}-N_z/q)^2=\sum_{l=1}^{q-1}E_H(lH/q)\le(q-1)D_H+\sqrt{(q-1)P_H(1-P_H)}.$$
故若 $B_n\to1$，则每个固定 q 都有上述归一化局部方差趋零。式 (1) 保留了互补差占用不对称的额外扣除；(2) 的调和思想与 [已有窗口计数](rows.md) 相关。一般正密度只给 $B_n$ 的正常数下界，不能推出 $B_n\to1$，也未证明有足够多大能量频率。此为必要条件，不能推出零密度。
## [已有严格数学证明] 同一组频率的跨尺度约束

写 $V_H(z,\alpha)=\sum_{z\le S_i<z+H}e(\alpha S_i)$。相邻半窗相加即双窗，因此平行四边形恒等式给
$$E_H(k)-E_{2H}(2k)=\frac1{4H^2}\sum_z |V_H(z,k/H)-V_H(z+H,k/H)|^2\ge0.\tag{3}$$
对固定初始 H 及一组不同的非零模 H 频率 $k_l$，令 $H_s=2^sH$，$A_{s,l}=E_{H_s}(2^s k_l)-E_{H_{s+1}}(2^{s+1}k_l)$。由 (1)、(3)、三角不等式及各下降量非负，
$$\sum_{s\ge0}\sum_{l=1}^r A_{s,l}^2\le\sum_{l=1}^r\left(\sum_{s\ge0} A_{s,l}\right)^2\le\left(\sqrt{P_H(1-P_H)}+\sqrt r D_H\right)^2.$$
对每个有限序列，$E_{H_s}(2^sk_l)\le(m+1)^2/H_s\to0$，故中间量恰等于初始能量的平方和。零频也可单独使用 (3)，下降量之和为 $P_H+D_H$。在 $H/n\to\infty$ 且 $r=O((H/n)^2)$ 时，任意固定阈值以上的（尺度，频率）下降事件总数有常数上界。式 (3) 本身对任意有限点集成立，统一预算才使用差唯一性。它限制的是能量的下降，不能当作各尺度能量本身的可和性。

## 复核

[计算实验支持] `python3 -B experiments/erdos357/avoid_spectrum_check.py` 穷举 $[1,12]$ 内长度 4 的严格递增合法列，共 311 列，各检验 H=2,3,4,5,8,11,16,32，合计 2488 组。互补差恒等式的整数计数精确检查，另按平移窗口直接浮点计算全部频率并核对 (1)、(3)。覆盖 $H=2$ 自互补、奇 H 及 H 超过部分列全长等边界。

[已形式化验证] `lake env lean experiments/erdos357/AvoidSpectrum.lean` 中 `pairLoss` 是互补差逐项恒等式，`doubleWindow` 是实虚坐标平行四边形恒等式，`dropBudget` 给出下降量平方的望远镜上界。三条仅依赖 `propext, Classical.choice, Quot.sound`，尚未形式化完整傅里叶求和。
