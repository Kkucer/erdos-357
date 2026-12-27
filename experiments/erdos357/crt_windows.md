# 多长度同时对齐：有界误差的任意实二次前缀

## [已有严格数学证明] 局部定量引理

令 $S_0,\ldots,S_m$ 为整数，全部正向窗口和互异。设实数 $a>0,b,c$ 和 $B\ge0$ 满足

$$|S_i-(ai^2+bi+c)|\le B\quad(0\le i\le m).$$

取 $k=\lfloor4B\rfloor+3$，$F=2k!$，$Q=\lceil 8k(a+1)\rceil$。存在 $h=Fq,1\le q\le Q$ 和整数 K，使 $|bh-2aK|\le1/(4k)$：对 $bF/(2a)$ 用狄利克雷逼近即可，允许 b 为负。取 $T\equiv1\pmod h$ 为不小于 $16k(h+|K|/m+1)$ 的最小整数（$m\ge1$）。令 $t_i=T+ih,0\le i<k$，$U=t_{k-1}$。则必有

$$m< 16 U^{k-1}.$$

**证明。** 反设 $m\ge16U^{k-1}$。各 $t_i$ 互素：公素因子必整除 $(j-i)h$，但 $j-i$ 的所有素因子都整除 h，且各 $t_i\equiv1\pmod h$。令

$$D_i=(t_i^2-T^2)/2+iK.$$

因 h 偶，均为整数。用中国剩余定理取 $R\equiv D_i\pmod{t_i}$ 同时成立。周期 $P=\prod_i t_i\le TU^{k-1}\le Tm/16$，可取 $Tm/3\le R\le Tm/2$。令 $x_i=(R-D_i)/t_i$。由 $U\le17T/16$，$k|K|\le Tm/16$，$U\le m/16$，有 $|D_i|\le U^2/2+k|K|<Tm/8$，故 $0\le x_i\le5m/8$，$x_i+t_i\le m$。实模型窗口和为

$$2at_i x_i+at_i^2+bt_i=2aR+aT^2+bT+i(bh-2aK).$$

故 k 个实际整数和落在长度至多 $4B+1/4$ 的同一区间，而 $k-1=\lfloor4B\rfloor+2>4B+1/4$，必有两个相等。窗口长度不同，矛盾。若不假设正差唯一，每个可选 R 都给一组碰撞，R 不同时每个长度对应的起点也不同。

## [已有严格数学证明] 对原题的推论

若步长为 $[1,n]$ 内严格递增整数，取 $l=\lfloor m/2\rfloor$。则

$$l^2\le S_{2l}-2S_l+S_0\le ln,\qquad |S_{2l}-2S_l+S_0-2al^2|\le4B.$$

固定 B，除 $m=O_B(1)$ 外 $1/4\le a\ll n/m$。由全长弦 $|b|\ll n$，$h\ll_B n/m$，$|K|\ll n h/a\ll_B n$（用 $h\ll_B a+1$）。于是 $U\ll_B n/m$，从而

$$\boxed{m\ll_B n^{1-1/k},\qquad k=\lfloor4B\rfloor+3.}$$

可以把 k 减为 $\lfloor4B\rfloor+2$，只须把步长逼近误差改为 $|bh-2aK|\le(1-\{4B\})/(2k)$，即相应增大 Q；证明对 $k=2$ 也成立。特别地 $S_i=\lfloor ai^2+bi+c\rfloor$ 时将常数项减 $1/2$ 后可取 $B=1/2,k=4$，得到 $m\ll n^{3/4}$。若 $m\ge\delta n$，则 U 有界，R 有线性多种取值，鸽巢固定两种长度仍有线性多对碰撞。这独立加强 [两长度证明](rounded.md)，无需二次极限和等分布。结论覆盖二次主项与线性项分开取整、或再有任意固定有界整数扰动（调整 B）。

**增长误差。** 固定 $\delta>0$，假定 $m\ge\delta n$，若 $B\le\log n$，则 $a\asymp_\delta1,|b|\ll_\delta n$。用未减小的 k 得 $U\ll_\delta k^2(2k!)$（此处 $2k!$ 指 $2\cdot k!$），故 $\log n\ll_\delta k^2\log(2k)$。于是正密度合法列与**任何**实二次前缀的最大偏差至少 $\gg_\delta\sqrt{\log n/\log\log n}$。这一限制尚不足以排除一般凸前缀；任意严格凸列在长区间上没有如此精细的二次逼近保证。
## [已有严格数学证明] 非互素模数使偏差下界提高到对数级除以双对数

上面可把 F 从 $2\cdot k!$ 直接降至 **2**。照取 $h=2q,T\equiv1\pmod h$，不再要求各长度互素。若 $g=\gcd(t_i,t_j)$，由 $\gcd(t_i,h)=1$ 及 $g\mid (j-i)h$ 得 $g\mid j-i$。于是

$$D_j-D_i=(j-i)\big((h/2)(t_i+t_j)+K\big)$$

是 g 的倍数。这正是广义中国剩余定理需要的相容性。逐素数取出现的最大幂所对应的余数，较小幂由两两相容自动满足，再对这些互素素数幂合并即可。周期改为最小公倍数，仍不超过乘积，起点及碰撞证明不变。

正密度假设下用 $k=\lfloor4B\rfloor+3$，现在 $h\ll_\delta k, |K|\ll_\delta kn,U\ll_\delta k^2$。因此 $\log n\ll_\delta k\log(2k)$，给出

$$\boxed{\inf_{a,b,c\in\mathbb R}\max_{0\le i\le m}|S_i-ai^2-bi-c|\gg_\delta\frac{\log n}{\log\log n}.}$$

无需假设误差同号或来自取整。对任意连续子段同样可用局部引理，其中 n 可换成该段的最大步长。另一个直接推论：正密度合法列中，若某个实二次模型在除 e 个秩外均有固定 B 误差，则 $e\gg_{B,\delta} n$。确实，从相距 $\asymp_\delta n$ 的首、中、末三个等宽小区间各取一个好点（若不能取已有结论），用相邻弦平均斜率之差除首末秩距，严格递增给 $a\ge1/2-O_\delta(B/n^2)$，上界 $a\ll_\delta1$，进而 $|b|\ll_\delta n$。于是 U 有界。每个 R 至少有一个坏端点，否则碰撞；固定秩作为某一长度的左端或右端各自唯一决定 R，所以每个坏秩至多覆盖 $2k$ 个 R，线性多个 R 给出结论。
## 复核

[计算实验支持] `python3 -B experiments/erdos357/crt_check.py`，输出 `exact rational tests 800 noncoprime 399`。按有理数精确计算对齐窗口，在每个访问的端点取允许误差内的随机整数，验证区间长度与碰撞，含负线性项。另取 $m=10^{32},d=8m,S_i=i^2+di+\lfloor\sqrt2 i\rfloor$，所有步长严格递增且在 $(d,2d]$ 内。选长度时使用有理逼近，实际和由整数平方根算出；输出长度及相对最小和的差 `[(7753,1),(7777,1),(7801,1),(7825,0)]`，前三个长度产生相等的真实窗口和。

[已形式化验证] `lean +v4.35.0 experiments/erdos357/CRTWindows.lean` 的 `compatible, commonDivisor, align, interval, compress` 核查差式分解、相容整除、整数化对齐恒等式、起点与误差算术，`seam` 核查 d=116 接缝等式。六条审计仅依赖标准公理子集。尚未形式化实数逼近、广义 CRT 选择和全局渐近估计。
