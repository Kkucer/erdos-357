# 从投影容量到步值计数的平方可积转移函数

**自然语言候选。** 接[解析旋转分类](analytic_rotation.md)。在其假设下，几乎每个剩余 t 的 $\rho=|E_t|$ 必属 $\mathbb Z+\alpha\mathbb Z$，$\alpha=F(t)$。更精确地，存在实 $G\in L^2(\mathbb T)$ 使

$$ 1_E(x)-\rho=G(x+\alpha)-G(x)\quad\text{几乎处处}.\tag{D1}$$

这是关于有限区间并 E 的必要条件，不将一般可测转移函数直接当作有界函数。

## 1. 同一长段上有许多近周期

固定几乎处处的 t，$r=\rho/(\alpha-a)\in\mathbb Q\setminus\{0\}$。用 $O_*(1)$ 表示常数可依赖此 t 及 E，下文均如此。记 $P_v$ 为 (A3) 的开集。由 (A4)、素数定理、Markov 及二进尺度 Borel–Cantelli，每个充分大二进 L 上有 $\gg L/\log L$ 个素数 $v\in[L,2L]$ 满足 $v|P_v|\le\log^4 L$（全体平均最终小于 $\log^3 L$）。称它们为好长度。

转角可假设满足 $\|q\alpha\|\gg 1/(q\log^2(2q))$，由可加尾界。于是任何长度 $N\le CL$ 的轨道在 E 及任意单区间内的计数误差 $O_*(\log^3 L)$。确实连分数相邻分母 $q,q'$ 有 $q'/q\ll_*\log^2(2q)$，一段 q 项离均匀格在 $1/q$ 内，误差有界；按不超过剩余长度的最大分母贪心切分，每个分母使用 $O_*(\log^2 L)$ 次，共 $O(\log L)$ 个分母。以下写 $B=\log^3 L$。

取一个相位 Z 使 $[0,CL]$ 所有编码位在 $c/L$ 邻域不变，选 $C>20/\rho$ 后取 c 足够小，删切点邻域即可。记前 $10L$ 个非负占用位置为 $l_i$（从第 0 个起），$d_i=l_i-i/\rho=O_*(B)$。写 $F_k(i)=\sum_{j=0}^{k-1}d_{i+j}$。对任一好长度 v，取 $m_0$ 为 a 分母的倍数且 $m_0/r$ 整。由 (A5) 的同一移根恒等式，$m_0P_v$ 包含以

$$ C_v+\frac{m_0(\alpha-a)}{v}F_v(i)\pmod1,\qquad 0\le i\le5L,$$

为中心、半径 $m_0c/L$ 的开弧，$C_v$ 与 i 无关（$i$ 项系数 $m_0/r$）。相邻实中心步长 $O_*(B/L)$。将各弧扩大 $O_*(B)$ 倍后盖住从最小到最大实中心的整个区间模 1；并长至多原并长的 $O_*(B)$ 倍，可按原并的每个连通分支扩张。原并长至多 $m_0|P_v|$。扩大后仍为 $o(1)$，故实区间不能绕满一圈，得到

$$ \operatorname{osc}_{0\le i\le5L} F_v(i)\ll_* \log^7 L.\tag{D2}$$

## 2. 对任意更短的长度作比较

任取 $1\le k\le L$。对每个 $0\le i\le2L$，每个好 v 都有

$$ F_k(i+v)-F_k(i)=F_v(i+k)-F_v(i)=O_*(\log^7 L).$$

故 $[0,2L]$ 中任意一族 $F_k(i)$ 彼此相隔超过两倍此界，则对应的 $i+v$ 各族不交，都在 $[0,4L]$，这样的 i 至多 $O_*(\log L)$ 个。又 $F_k(i+1)-F_k(i)=O_*(B)$，沿最小至最大值逐级抽取可得

$$ \operatorname{osc}_{0\le i\le 2L} F_k(i)\ll_*\log^8 L.\tag{D3}$$

## 3. 对任意值轴起点取平方平均

写 $f=1_E-\rho$，$T x=x+\alpha$，$D_h=\sum_{i<h}f\circ T^i$，$B_h=\sum_{i<h}(h-i)f\circ T^i$，求和均从 0 开始。取任意大整数 h，取二进 $h^{12}\le L<2h^{12}$，$k=\lfloor h\rho\rfloor$。沿上述同一个 Z，对 $0\le x\le L$ 的整数 x，令 i 为 $l_i\ge x$ 的最小编号。令 $C_x=\sum_{0\le y<x}1_E(T^yZ)=i$。则

$$ B_h(T^x Z)=k(h+x)-\frac{k i+k(k-1)/2}{\rho}-F_k(i)-\frac{\rho h(h+1)}2+O_*(B^2).$$

确实把 $[x,x+h)$ 中的占用位置按 $x+h-l$ 求和，改为前 k 个只增删 $O_*(B)$ 项，且各项模 $O_*(B)$。因此

$$ B_h(T^x Z)=c_h-\frac k\rho D_x(Z)+O_*(\log^8 L),$$

其中 $c_h$ 与 x 无关。**不能**将 $D_x$ 项丢掉。改看 $B_{2h}-2B_h$，用 $k'=\lfloor2h\rho\rfloor$，有 $|k'-2k|\le1$，所以此组合在这条轨道上振幅 $O_*(\log^8 L)$。其均值为零（圆周 Lebesgue 测度）。函数只有 $O_*(h)$ 个切点，模 $O_*(h^2)$。用轨道单区间计数误差界分别比较一次、二次矩，总误差 $O_*(h^5 B/L)=o(1)$。故

$$ \|B_{2h}-2B_h\|_2\ll_*\log^8(2h).\tag{D4}$$

## 4. 提取转移函数

由 (D4)，$B_{2^j}/2^j$ 在 $L^2$ 中为 Cauchy 列，因为 $\sum (j+1)^8/2^j$ 收敛。又

$$ (T-1) B_h=D_h\circ T-h f,$$

这里左侧 T 指预合成。由旋转遍历性 $D_h/h\to0$ 于 $L^2$，故取上述极限的负值得 (D1)。指数化得 $e(G)\circ T=e(-\rho)e(G)$，圆周 Fourier 基给 $\rho\in\mathbb Z+\alpha\mathbb Z$。在 (A1) 上分可数多个固定 r 后，$\alpha=a+b/t$ 连续单调，故几乎处处只能是 $r\in\mathbb Z$ 且 $ra\in\mathbb Z$。若 E 为一个区间，则长度为 $\{r\alpha\}$（$0<\rho<1$），(D1) 可取有限个移位锯齿函数之和；一般有限区间并还需检查端点。

以上未独审或形式化。首缺是如何把一般 E 的平方可积转移进一步约束到可以用[振幅法](sturmian.md)的范围。
