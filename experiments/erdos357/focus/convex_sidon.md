# 原题与凸 Sidon 尺度问题的精确等价

设 $A=(a_1<\cdots<a_k)$，$S_0=0,S_j=\sum_{i\le j}a_i$。合法性正好等价于

1. $S_0<\cdots<S_k$ 是整数 Sidon 集（所有非零有向差唯一）；
2. $S_{j+1}-S_j=a_{j+1}$ 严格递增；
3. $S_k\le kn$ 且最后一个 gap $a_k\le n$。

因此若存在 $k\ge\delta n$，就得到一个有 $k+1\asymp n$ 个点、直径至多 $n^2$、且 gaps 严格递增的凸 Sidon 集。反向地，若整数集合 $S_0<\cdots<S_k\subset[0,N]$ 是凸 Sidon 集，并且 gaps 都在 $[1,n]$，则 $a_i=S_i-S_{i-1}$ 给出 #357 合法列，且 $k n$ 可换成实际直径上界。

这说明原题所要排除的是：**直径 $O(k^2)$ 的整数凸 Sidon 集，其相邻差同时受 $n\asymp k$ 的上界控制。** 普通 Sidon 计数只能给直径 $\ge k^2-O(k^{3/2})$；它与目标的 $\omega(k^2)$ 相差一个量级。凸集加法能量的现有通用界也没有给出凸 Sidon 集直径 $\omega(k^2)$：例如 2026 年的凸集结果仍把一般凸集的能量、凸集内 Sidon 子集作为独立问题处理。

事实上最后一个 gap 的条件也可去除。若凸 Sidon 集直径 $\le C k^2$，取前 $r=\lfloor k/2\rfloor$ 个 gap，因从第 r 个起至少有 $k/2$ 个不小于它，故 $a_r\le 2Ck$。截取保留全部正差单射。于是任意大的这类集合给出 $n=\lceil 2Ck\rceil$ 的正密度合法列。原题等价于所有整数凸 Sidon 集的最小直径为 $\omega(k^2)$，无需先给最大 gap 界。

## 1. 为什么普通 Sidon 估计不够

对 $S$ 使用所有正差的计数，

$$ \binom{k+1}{2}\le S_k\le kn, $$

只给 $k\le\sqrt{2kn}$，即 $k=O(n)$。更精确的整数 Sidon ruler 直径界

$$ \operatorname{diam}(S)\ge k^2-O(k^{3/2})
$$

代入 $\operatorname{diam}(S)\le n^2$ 仍只给 $k\le n+O(\sqrt n)$。严格凸性没有进入这个计数。

## 2. 与平移、倍数的关系

把所有前缀乘固定整数 C 会保留 Sidon 和凸性，但把 gaps 的上限扩大为 Cn；独立低幅度前缀扰动则给出指数多个合法列。这解释了[计数等价 (U5)](count_legal.md)：要证 $f(n)=o(n)$，等价于证明 $[1,n]$ 内合法列总数为 $\exp(o(n))$，而普通 Sidon 集的容器或直径计数没有利用 gaps 的整数凸性。

## 3. 当前可核查结论

根目录 `lake env lean experiments/erdos357/focus/Target.lean` 的 `count_iff` 已在正式 `HasDistinctSums` 定义下验证 $f(n)=o(n)\Longleftrightarrow\log A(n)=o(n)$，公理输出仅 `propext, Classical.choice, Quot.sound`。本页的凸 Sidon 归约是数学解释，尚未把“凸集合”另建成 Lean 结构。

复查 [Hegyvári–Pach–Tang §2–3](https://arxiv.org/html/2611.30462)、[凸集中的 Sidon 子集](https://link.springer.com/article/10.1007/s00493-026-00200-7)、[普通 Sidon 直径](https://arxiv.org/abs/2610.36207)，未见可引来解决上述超二次直径问题的结论。
