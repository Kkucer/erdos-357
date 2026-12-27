# 固定左端点，平移两个右端点的平均

## [已有严格数学证明] 任意原秩子集的有界误差二次命中数为 o(n)

固定 B。合法递增列中，任取实系数 a,b,c，$I=\{x:|S_x-ax^2-bx-c|\le B\}$。以下保留初稿，复核版见 [shift_review.md](shift_review.md)，以共同周期投影替代固定矩阵求和。只排除二次逼近模型，不直接解 #357。

反设 $|I|\ge\delta n$。沿 [双端命中](hit_classes.md) 的反例子列，$1/4\le a\le C, b/(2a)=J+\theta_n, |J|\le Cm, \theta_n\to\theta$ 无理。再取子列使每个固定整数步长的双端指示在各固定剩余类的归一化和收敛，J 在各固定模数下最终不变（对角法）。以下所有有限长度、周期、移位均先固定再让 n 趋于无穷。用 $\langle\cdot\rangle$ 表示对 $0\le x<m$ 平均后取此极限；I 在区间外取零，端点 m 的单点差异忽略。周期函数极限就是整周期平均。记 $h(t)=\langle I(x)I(x+t)\rangle$，I 也表示指示函数。

### 1. 选取长度族

令 $L=Q^2$ 沿无理数 $\theta$ 的收敛分母 Q 增长。按长度 $2l$ 分块柯西（秩块长 $2L$ 再分奇偶）得 $\sum_{1\le l\le L}h(2l)\ge c_0L$，$c_0>0$ 仅依赖 $\delta$。删去 $l<c_0L/4$。固定大 G，写 $l=dv$，d 为 l 中所有 $p\le G$ 素因子的全幂乘积，v 与 $W=\prod_{p\le G}p$ 互素。删去 $d>D(G)$，损失至多 $L\sum_{d>D,\ p\mid d\Rightarrow p\le G}1/d<c_0L/4$，由有限欧拉积可取。把 l 区间分成有限个区间 $[sL,s'L)$，$s'/s\le1+\tau,\ \tau<1/(100(C+1))$。每个 d 再按 $\{\theta v\}$ 分 $H_d>16Cd$ 个等宽箱。因此沿子列有固定 d、区间和箱，候选集
$$V=\{v:sL\le dv<s'L,\ (v,W)=1,\ \{\theta v\}\text{ 在指定箱}\}$$
满足 $\sum_{v\in V}h(2dv)\ge\gamma |V|$，可取 $\gamma=c_0/3$，与 G 无关。末区间可含右端点。写 $N=sL/d$，$r=|V|$，$\lambda=\sum_{v\in V}1/v$。等分布给 $r\asymp L,\lambda\asymp1$，此处及以下未注明一致的常数允许依赖固定 G,d、区间和箱。

### 2. 对齐权重与容量上界

固定 $k\ge2$，$j=k-1$。写 $f_v=\lfloor\theta v\rfloor, D_v=dv^2+Jv+f_v$。长度 $2dv$ 的窗口用 $R=vx+D_v$ 编号。模型和为 $4ad(R+\{\theta v\}+(\theta_n-\theta)v)$，故同 R 的双端命中窗口数至多 $K=\lceil4B+2\rceil$（极差小于 $4B+1$，且每个 v 起点唯一）。定义
$$U_v(x)=\lambda^{-j}\sum_{\mathbf u}\prod_{u\in\mathbf u}[vx+D_v\equiv f_u\pmod u],\quad \mu_v=\langle U_v\rangle,$$
和遍历 V 内有序 j 元组，连同 v 两两互素且不同。于是 $\mu_v=\lambda^{-j}\sum_{\mathbf u}1/\prod u\le1$。有
$$r^{-1}\sum_{v\in V}(1-\mu_v)\le {k\choose2}\sum_{p>G}p^{-2}+o(1).\tag{1}$$
确实 v 均匀、伙伴按 $1/(u\lambda)$ 独立抽样；各固定 $p>G$ 的倍数概率均趋于 $1/p$（等分布及分部求和），$p>D'$ 的共因子对由 $O(L^2/D')$ 截尾，再令 $D'\to\infty$。相同长度亦有共素因子。

取包含所有有效 R 的公共整数区间 $[JN-Nm,JN+3Nm]$：由 $|J|\le Cm$、区间比和 n 先趋于无穷可知充分。对每个 R 和每个相容有序 k 元组，轮换第一项，最多 K 项双端命中（无效窗口计零）。按第一项 v 求和，左侧是实际命中加权和；右侧允许全部整数起点，只要 R 在公共区间内。每个 v 的这种起点至多 $4m+O(1)$，周期平均后得
$$\frac1r\sum_{v\in V}\langle I(x)I(x+2dv)U_v(x)\rangle\le4K/k.\tag{2}$$

### 3. 两右端点相差固定距离的两项估计

置 $B_v(y)=U_v(y-2dv)$，故相容条件为
$$v(y+J-dv)+f_v\equiv f_u\pmod u.$$
有 $\sup_{v\in V}\langle B_v^2\rangle=O(1)$：在两伙伴组的公倍数周期上 v 可逆，故直接用 [交叠二阶矩](overlap.md) 的 j 元组估计。长度现介于固定 $cL$ 和 L，非零差仍至多 L，证明只改常数。

**单项。** 对每个固定模数 M，固定伙伴组，条件于 $y\bmod M$ 的均值是原权重乘 $\prod_{u} g_u[\text{对应同余模 }g_u\text{ 成立}]$，$g_u=\gcd(M,u)$（组内互素）。去掉 v 与伙伴的大共因子限制时不能直接声称逐 v 一致。采用下述平均版：
$$\frac1r\sum_{v\in V}\max_{z\bmod M}|\mathbb E(B_v\mid y\equiv z\bmod M)-\mu_v|=o(1).\tag{3}$$
证明时直接对条件均值公式的有限和放松所有互素限制到 A，保留原形式的乘子（不把放松后的表达式解释为条件概率）。乘子至多 $M^j$，按 (1) 的尾估计平均代价 $O_M(1/A)$。剩下的限制只依赖固定剩余类。每个这样的 u 类内，在指定箱中 $f_u\bmod M$ 均匀，由 $\theta u/M$ 等分布，权重 $1/u$ 用分部求和；因此每个乘子均值 1，误差对 v 的有限种余数要求一致。先令 L 再令 A 增长。下文仅用 (3)，不要求逐 v 一致。

**双项。** 固定非零移位 h，$w=v+h\in V$。展开 $B_v(y)B_w(y+2dh)=U_v(x)U_w(x)$，其中 $x=y-2dv$，分两伙伴组之间全互素和有交叉共因子两部分。对任何固定 M 及 $0\le\phi(y\bmod M)\le1$，全互素部分乘 $\phi$ 后取均值至多
$$\langle\phi\,\mathbb E(B_v(y)\mid y\bmod M)\mathbb E(B_w(y+2dh)\mid y\bmod M)\rangle,$$
因全互素时给定剩余类仍条件独立，补回其余乘积非负。由 (3) 且条件均值至多 M，平均上界为 $\langle\phi\rangle\mu_v\mu_w$ 加平均 $o(1)$。

交叉部分直接用 $\phi\le1$。设两组元素 u,z 的公因子 g，则必须有
$$w(f_u-f_v)-v(f_z-f_w)+dhvw\equiv0\pmod g.\tag{4}$$
直接从 $f_u-f_v\equiv v(x+J+dv), f_z-f_w\equiv w(x+J+dw)$ 消元。初稿错用同一右端点，得到负号；实际固定的是左端点，故为正号。对固定 u,z 和 g，$f_w-f_v$ 至多两值，故 (4) 化成两种 $dhv^2+Av-hf_v+B\equiv0\pmod g$。在任意 g 个连续 v 内，同一式的两解相差 $1\le l<g$ 时，差式中 $f_{v+l}-f_v$ 至多两值，给出至多 $2\gcd(2dhl,g)$ 个首解。故解数平方 $\ll g+\sum_{l=1}^{g-1}\gcd(2dhl,g)\ll_{d,h}g\,\mathrm{div}(g)$，其中 div 是约数个数。因 $g\le L$，在所有 v 中占比 $O_{d,h,V}(\sqrt{\mathrm{div}(g)/g})$，这里 V 的依赖仅为固定密度下界。

交叉矩阵 $g_{ab}=\gcd(u_a,z_b)$ 的每行、列内部互素，交概率至多 $\prod g_{ab}/\prod(u_a z_a)$。先截去最大边 $g>D'$：固定矩阵，行列乘积整除相应长度，故加权贡献平均至多 $O(\sqrt{\mathrm{div}(g)/g})/\prod g_{ab}$，用最大边 (4) 对 v 计数。求和尾 $\ll\sum_{g>D'}g^{-5/4}(1+\log g)^{j^2-1}=o(1)$，用了 $\mathrm{div}(g)\le2\sqrt g$。这里允许两组出现相同伙伴，因 h 非零仍有二次项。

剩下固定矩阵，所有非 1 的边均大于 G 且与 W 互素。保留行列乘积整除和 (4)，去掉其余伙伴限制。按归一权重独立取伙伴，整除代价趋于 $1/(\prod g_{ab})^2$；给定整除后，$f_{u_a}$ 在行乘积模下均匀且各行独立，给定所有 $z_b$ 后 (4) 再花 $1/\prod g_{ab}$（若某边与 v 或 w 不互素则原项为零）。乘回交概率增益，令 $D'\to\infty$，交叉部分按 $r^{-1}\sum_{v,w=v+h\in V}$ 的上极限至多
$$E_G=\left(1+\sum_{g>G}g^{-2}\right)^{j^2}-1.\tag{5}$$
此界与 h、箱宽、d 无关；截尾到固定矩阵前必须固定这些参数。
更精确地，记 $r_h=\#\{v:v,v+h\in V\}$，上述交叉贡献以 r 为分母至多 $E_G r_h/r+o(1)$（上极限意义）。因为固定矩阵极限对每个 v 一致，有限和中可保留因子 $r_h/r$；尾项对固定 h 可任意小。

### 4. 截断、固定移位和平均

令 $B'_v=\min(B_v,T)$，$T\ge1$。由二阶矩，$\langle B_v-B'_v\rangle\le C_1/T$，$C_1$ 允许依赖 G,d 等固定参数。记
$$A_v(x)=I(x+2dv)(B'_v(x+2dv)-\mu_v)$$
并在 V 外置零。对每个固定 $h>0$ 有
$$\frac1r\sum_v\langle A_v A_{v+h}\rangle\le (E_G+2C_1/T)r_h/r+o(1)\tag{6}$$
（上极限意义）。确实换元 $y=x+2dv$，双端因子变成与 v 无关的 $I(y)I(y+2dh)$。对任何周期权重，其与此因子的极限平均可用同一固定周期函数 $0\le\phi\le1$ 代替至任意小误差乘权重上界：令 $\phi_M$ 在模 M 各类取该因子极限相对均值，沿阶乘模数细分，平方均值非降且有界，细粗两函数均方差等于平方均值之差。故先选充分大的固定阶乘 M，任意周期再取共同细分，用柯西即可。这里权重绝对值至多 $(T+1)^2$，先固定 T。展开中心化乘积，正的双项放大到未截断，用第 3 节；负的两个单项恢复到未截断至多损失 $2C_1/T$，再用 (3)。常数项抵消，令周期逼近误差趋零，得 (6)。

记包含 V 的整数区间长度为 X，$r/X\to\alpha>0$。对固定整数 H，将 $\sum A_v$ 写成 H 个平移和的平均，用柯西得
$$\left\langle\left(\frac1r\sum A_v\right)^2\right\rangle\le\frac{X+H}{r^2H^2}\left(Hr(T+1)^2+2\sum_{h=1}^{H-1}(H-h)\sum_v\langle A_v A_{v+h}\rangle\right).$$
先令 L 增长，再令 H 增长。这里不能丢掉 (6) 的 $r_h/r$。有
$$\lim_{H\to\infty}\lim_{L\to\infty}\frac{2}{H^2}\sum_{h=1}^{H-1}(H-h)r_h/X=\alpha^2.$$
因为 V 由模 W 条件和一个旋转区间定义，对固定 h，$r_h/X$ 趋于对应两个条件集合平移 h 后的交测度。按 h 在模 W 的类中等分布，圆周区间交长度的平均是箱宽平方，有限群因子平均是允许比例平方；普通平均收敛也给同一三角平均。故左侧均方上极限至多 $E_G+2C_1/T$。

用 $I(x)$ 乘上述平均，柯西后让 T 趋于无穷（原非负权重只会更大），得到 (2) 左侧下极限至少
$$\gamma-\binom k2\sum_{p>G}p^{-2}-\sqrt{E_G}.$$
先取 k 使 $4K/k<\gamma/2$，再取 G 使最后两项之和小于 $\gamma/2$，最后才选 d、区间、箱及子列，矛盾。

**复核边界。** 固定移位与同长度的两种估计不可交换：同长度没有 (4) 中的非零二次项，不同长度则不能直接使用同一 R 的相容对计数。极限顺序为 n、L、H、T；每个固定 h,T 的周期逼近精度在 L 极限后可任意小。本推导未给一般凸列保证正密度二次命中的理由。
