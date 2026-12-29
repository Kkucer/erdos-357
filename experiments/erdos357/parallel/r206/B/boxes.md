# §208 B｜四组不交基下的多行局部测试（独推）

**结论。** 按整数移位理解，给定黑盒足以推出目标，允许各行使用完全相同的变量支撑。核心是先在每块的两个整数坐标上，将**一行**的误差做成一致小的 Fourier 系数，再用四组不交基控制所有行的乘积。证明不用对多份 $\lambda$ 作联合独立假设。下文明确用到 $l_{j,U}\in\mathbb Z$；若题意只要求最终 $k_{j,U}$ 为整数而允许任意实 $l_{j,U}$，见 §6 的边界。

## 1. 记号与结论的量词

记 $e(y)=\exp(2\pi i y)$，$\mathbb T=\mathbb R/\mathbb Z$ 配概率 Haar 测度。沿题给 M 尺度，$X=nQ,\ Q^4=o(n),\ q=\lfloor\beta Q\rfloor$，$\beta>0$ 固定。合法正密度上半段按秩切为不交的完整 q 点前缀块，块数 $N\asymp n/q$。$P_i=P_{i,U}$，$0\le i<q$，$a_U=P_1-P_0$。除题给两个积分黑盒外，所用序列性质只有步长为严格递增的正整数且至多 n、非零有向前缀差唯一。取 $q\to\infty$；若存在有界 q 子列，则 $\lambda(\mathbb T)=o(q)=o(1)$ 使 $Z=o(1)$ 一致，在 $r\mid h$ 上 $I(h)\in\{0,1\}$ 与固定 $0<\rho<1$ 的距离有正下界，违反平方误差假设。

令 $C\in\mathbb Z^{m\times s}$ 固定，有两两不交的列集 $B_1,\ldots,B_4$，每个含 m 列且 $\det C_{B_\nu}\ne0$。对每行 j 有公共整数 $k_j=O(X)$，允许随 n 变；每块有 $|l_{j,U}|\le Kq,\ |t_{j,U}|\le Kq^2$ 的整数移位，K 固定。记

$$H_j=k_j+l_{j,U}a_U+t_{j,U}+\sum_i C_{ji}(P_{x_i}-P_0),\qquad M(h)=\rho 1_{r\mid h}.$$

各 $x_i$ 独立均匀于 $[0,q)\cap\mathbb Z$。$b_U$ 为 $P_i$ 模 r 的任一众数。以下证明

$$\mathbb E_U\left|\mathbb E_x\prod_i w_{i,U}(x_i)\left[\prod_j I(H_j)-\prod_j M\left(k_j+l_{j,U}a_U+t_{j,U}+(b_U-P_0)\sum_i C_{ji}\right)\right]\right|=o(1).\tag{1}$$

可设 $|w_{i,U}|\le1$，固定统一界由缩放处理。估计对每块的权和允许的移位同时一致，甚至可在 $\mathbb E_U$ 内取这些选择的上确界。$k_j$ 的公共性只在 §3 用到。

**众数与好块。** 设各剩余类的相对频率为 $p_{c,U}$。同一块两点剩余类不同给出绝对值至多 $nq$ 的非 r 倍真差；所有块这些有序对给出的差全异。故

$$Nq^2\mathbb E_U(1-\max_c p_{c,U})\le\sum_U q^2(1-\sum_c p_{c,U}^2)=o(X).$$

因 $Nq^2\asymp X$，按 s 个变量取并，(1) 中主项可先用 $\prod_j M(H_j)$，平均代价 $o(1)$。各块增量极差之和至多 n，坏块（极差 $>Dq$）比例 $O(1/D)$。以下先固定 D，只处理好块；写

$$R_i=P_i-P_0-ia_U,\qquad |R_i|\le Dq^2.$$

另有一条独立于好坏的间距：相邻完整块的 $a_U$ 相差至少 q，因为首步的秩相差至少 q 且各步严格递增。

## 2. 两个整数坐标与零附近的切除

写 $H_j=k_j+a_U L_j+T_j$，其中

$$L_j=l_{j,U}+\sum_i C_{ji}x_i,\qquad T_j=t_{j,U}+\sum_i C_{ji}R_{x_i}.$$

好块上 $|L_j|\le Aq, |T_j|\le Aq^2$，取固定 $A>1$ 只依赖 $D,K,C$。固定 $0<\eta<1/4$，取实光滑函数 $0\le\chi,\psi\le1$，支撑于 $[-2A,2A]$，$\psi=1$ 于 $[-A,A]$，$\chi=1$ 于 $2\eta\le|y|\le A$，$\chi=0$ 于 $|y|\le\eta$。记

$$W(l,t)=\chi(l/q)\psi(t/q^2),\quad G_{j,U}^V(l,t)=W(l,t)V(k_j+a_U l+t),\quad V=I,M,I-M.$$

用 $G_{j,U}^V(L_j,T_j)$ 替代 I 和 M 的各行，误差合计 $O_C(\eta+q^{-1})$。确实每行有一个非零整数系数，固定其余变量，能使 $|L_j|<2\eta q$ 的下标至多 $4\eta q+1$ 个。只用并界，任意行间相依均可。需切掉的是**加上块移位之后**的 L。

## 3. 单行误差在整张箱上的 Fourier 上界

用 $\widehat G(\gamma,\theta)=\sum_{l,t\in\mathbb Z}G(l,t)e(-l\gamma-t\theta)$。对固定 D、$\eta$ 和任一行 j，有

$$\mathbb E_U 1_{\rm 好}\,d_{j,U}=o_{D,\eta}(1),\qquad d_{j,U}:=q^{-3}\|\widehat G_{j,U}^{I-M}\|_\infty.\tag{2}$$

**(a) 全局平方误差的搬运。** 写 $E=I-M-Z$。对 $\eta q\le |l|\le2Aq$，固定 h，条件 $|h-k_j-la_U|\le2Aq^2$ 把 $a_U$ 限在长 $4Aq^2/|l|$ 的区间。由 q 间距，块数至多 $1+4Aq/|l|$，每块 t 唯一。合计 l 后每个 h 的重数 $O_{A,\eta}(q)$。所有 h 的模均 $\le C'X$，$C'$ 固定。因此

$$\frac1{Nq^3}\sum_U\sum_{l,t} W(l,t)|E(k_j+a_U l+t)|^2
\ll_{A,\eta}\frac{q}{Nq^3}\sum_{|h|\le C'X}|E(h)|^2=o(1).\tag{3}$$

由 Cauchy，$WE$ 的变换上确界除 $q^3$ 后的块均值为 $o(1)$。小 l 若不切除，上述重数论证可能多付对数且 $l=0$ 另有集中；黑盒没有给对数节省。

**(b) 正测度项的局部质量。** 记题给第四矩上确界为

$$B_U=\sup_{|z_i|\le1}\int\left|q^{-1}\sum_{i<q} z_i e(P_i\alpha)\right|^4d\lambda(\alpha).$$

把 $\lambda$ 经 $\alpha\mapsto(a_U\alpha,\alpha)$ 推到 $\mathbb T^2$ 得 $\mu_U$。在好块上，每个中心 $(g,v)$ 的矩形

$$\|a_U\alpha-g\|\le c_D/q,\qquad \|\alpha-v\|\le c_D/q^2$$

的原像质量至多 $16B_U$。取 $z_i=e(-ig-R_i v)$，去掉公共相位 $e(P_0\alpha)$ 后，每项的相位距整数至多 $(1+D)c_D$，取 $c_D$ 充分小使平均模至少 $1/2$ 即得。故任何边长 $1/q,1/q^2$ 的矩形质量 $\ll_D B_U$，中心可逐块任取。这里只用一次第四矩，未对多个行频率假定独立。

光滑截断的离散 Fourier 核满足

$$q^{-3}|\widehat W(g,v)|\ll_{A,\eta}(1+q\|g\|)^{-2}(1+q^2\|v\|)^{-2},$$

由两轴分别作两次分部求和，结合平凡界即可。于是

$$q^{-3}\left|\sum_{l,t}W(l,t)Z(k_j+a_Ul+t)e(-l\gamma-t\theta)\right|
\le\int q^{-3}|\widehat W(\gamma-g,\theta-v)|\,d\mu_U(g,v)\ll_{D,A,\eta}B_U.$$

末步以 $(\gamma,\theta)$ 为中心按上述两种边长分格，两轴权和均有界。正性用于去掉 $e(k_j\alpha)$ 与核的相位。由 $\mathbb E_U1_{\rm 好}B_U=o_D(1)$ 及 (3) 得 (2)。未要求 $\sup_U B_U=o(1)$。

## 4. 四组基同时控制多行

固定好块。将两个行乘积作望远镜差，每项有一行 $j_*$ 用 $G^{I-M}$，其余各用 $G^I$ 或 $G^M$，简记作 $G_j$。**先做差再估计**使每行原函数模至多 1，故由支撑及 Parseval，

$$\|\widehat G_j\|_2\ll_A q^{3/2},\qquad \|\widehat G_j\|_\infty\ll_A q^3.$$

取 $p=7/4,p'=7/3$。插值给

$$\|\widehat G_j\|_{p'}\ll_A q^{3/p}\begin{cases}d_{j,U}^{1/7},& j=j_*,\\1,&j\ne j_* .\end{cases}\tag{4}$$

这里 $1-2/p'=1/7$，小量用在合并后的 $I-M$ 行；无须分别给 E、Z 作二范数插值。

记 $\omega_j=(\gamma_j,\theta_j)\in\mathbb T^2$，$C_i$ 为第 i 列，$C_i\cdot\omega=\sum_j C_{ji}\omega_j$。下标权产生

$$f_i(g,v)=q^{-1}\sum_{x<q}w_{i,U}(x)e(xg+R_xv).$$

去掉 $e(-P_0v)$ 后等价于题给 F 在 $(v,g-a_Uv)$ 处的值，整数剪切保 Haar 测度。故 $|f_i|\le1$，且 $\int_{\mathbb T^2}|f_i|^7\ll_D q^{-3}$。四组不交基给

$$\begin{aligned}
\int_{(\mathbb T^2)^m}\prod_{i=1}^s|f_i(C_i\cdot\omega)|^p\,d\omega
&\le\prod_{\nu=1}^4\left(\int\prod_{i\in B_\nu}|f_i(C_i\cdot\omega)|^{4p}\,d\omega\right)^{1/4}\\
&=\prod_{\nu=1}^4\left(\prod_{i\in B_\nu}\int_{\mathbb T^2}|f_i|^7\right)^{1/4}\ll_{D,C}q^{-3m}.\tag{5}
\end{aligned}$$

第一步丢弃余列并用 Hölder；第二步每个 $C_{B_\nu}^{\mathsf T}$ 都是有理可逆的整数矩阵，对两个环面坐标分别诱导满射，推送 Haar 为 Haar。不要求行列式为 $\pm1$。变量支撑的交叠在这里已全部计入。

逐行 Fourier 反演后，x 平均因独立均匀分解，所得望远镜项为

$$\int\prod_j\left(\widehat G_j(\omega_j)e(l_{j,U}\gamma_j+t_{j,U}\theta_j)\right)\prod_i f_i(C_i\cdot\omega)\,d\omega.$$

取绝对值，用 $p',p$ 的 Hölder、(4)、(5)，该项至多

$$\left(\prod_j\|\widehat G_j\|_{p'}\right) O_{D,C}(q^{-3m/p})\ll_{D,A,C}d_{j_*,U}^{1/7}.\tag{6}$$

两处 q 的幂恰消。四基容许 $6<4p<8$，从而既能用高矩黑盒，又在 $p'>2$ 处保留正幂小量。

## 5. 合并与边界

对 (6) 求和并用 (2) 及凹性，截断后的好块贡献为 $o_{D,\eta}(1)$。恢复截断、坏块与众数替换，(1) 左边至多

$$O(1/D)+O_C(\eta+q^{-1})+o_{D,\eta}(1)+o(1).$$

先令 n 趋于无穷，再令 $\eta\downarrow0$，最后 $D\to\infty$。这证明了整数移位下的全部结论。证明直接使用给定黑盒，未另用 $Q^4=o(n)$ 的完整强度或 $\lambda(\mathbb T)=o(q)$ 的速度。常数依赖固定矩阵、移位界及 $\beta$；没有关于增长矩阵或增长移位界的一致性。

## 6. 移位整性的精确作用

只需 $k_{j,U}$ 可表示为公共整数中心加**整数**倍 $a_U$ 再加 $O(q^2)$ 的整数。例如公共中心可先取最近整数；固定有界分母的 $l_{j,U}$ 也可按分母和余数分有限类，对每类把固定分数倍 $a_U$ 的取整并入该块中心，余数并入 t。此时 §3(a) 的系数 l 改为整数加固定分数，远离零时同一重数界成立；§3(b) 的中心相位可随块变。

若 $l_{j,U}$ 完全任意实数而仅 $k_{j,U}$ 要求为整数，由 $a_U\asymp n$ 可编码任意 $O(nq)$ 的块中心，§3(a) 的搬运不再有保证。下面给出**仅针对平方误差搬运**的反检，不是合法列或 I 的反例。

固定 A，对任意小 $\epsilon>0$，取 $[-A,A]$ 的有限 $\epsilon$ 网 $v^{(1)},\ldots,v^{(b)}$。令 $v_i$ 在连续 b 段中依次等于这些网点，每段长 J，$2^{-J}\le\epsilon$，末后取零。对 $u\in[0,1]$ 取二进展开 $u=\sum_{i\ge1}d_i2^{-i}$（1 用全 1），令 $f(u)=-\sum_i d_i2^{-i}v_i$。对每个 $|x|\le A$，选与 x 距离至多 $\epsilon$ 的网点，设对应段前有 a 位。则 $ux+f(u)=\sum_i d_i2^{-i}(x-v_i)$ 的前 a 位至多给 $2^a$ 个中心，其后 J 位模贡献至多 $2^{-a}\epsilon$，尾部至多 $2A\cdot2^{-a-J}$。故全体 u 的像可被至多 $2^{bJ}$ 个区间覆盖，总长 $O_A(\epsilon)$，对 x 一致。

取块中心 $K_U$ 为 $nq f(a_U/n)$ 的最近整数，可用 $l_U=K_U/a_U=O(q)$ 表示。对每个整数 $|l|\le Aq$，用 $x=l/q$，则全部 $K_U+la_U+t$、$|t|\le Aq^2$ 的整数并集大小 $O_A(\epsilon nq+2^{bJ}q^2)$。计入 $O_A(q)$ 个 l 后，总大小至多 $O_A(\epsilon nq^2+2^{bJ}q^3)$。为检验仅由尺度和平方误差可得的结论，取 $Q\to\infty$，每次按 $q=\lfloor\beta Q\rfloor$ 选精度 $\epsilon=q^{-2}$，再取 n 充分大使 $2^{bJ}q^3=o(nq)$ 且 $Q^4=o(n)$。于是并集大小 $o(nq)$。取该并集指示作任意误差 E，满足全局 $\sum |E|^2=o(X)$，却在所有这些块箱内恒为 1。故若另要求任意实系数版本，首缺是利用真实 I 的额外性质控制随块任意平移的平方误差；本文不主张该版本。
