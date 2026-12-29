# §208 C｜变窗加强的独立推导

**[独立候选证明]** 保存本稿前未看本批 A、E 稿及共享记录。只以 [r201/diagonal.md](../../r201/diagonal.md) 为上游。以下给出题述全部四个界。主要步骤为：用频率 1 的局部平均检测远处的核尾；由正高部的平滑自相关约束相邻质量；按每格质量选平均长度，最后在所有长窗上沿用同一测度。

## 1. 记号与两个距离估计

沿上游正密度合法上半段，整数 $X=nQ$，$Q\to\infty,q=Q/n\to0$，$d=d_X\le a\le Q^{-1/2}$，$v=V_X(a)\to0$。记
$$D_0=\sqrt v+q,\qquad E=D_0^{1/3},\qquad \delta=v^{4/7}+q.$$
在长 X 圆上用未归一化 dx 和圆距 $|\cdot|_X$，$f(x)=C_X(x/X), A=\{f>a\}, F=f1_A$，$k(x)=L_X(x/X)$。测度 $\mu,\nu$ 均作长圆推前，不改变质量。J 为长 $1/4$ 的半开等分格，中心 $c_J$，仅当 $\mu(J)>10a$ 才保留，$M_J=\nu(J)$。由上游 §§1–2、4：
$$Q^{-1}\ll_\sigma v,\quad \|f-F\|_2^2=v,\quad a\int F+au\ll_\sigma\sqrt v,\quad f+d=k*\mu,\quad |f-k*\nu|\ll a.$$
每个保留格上 $F\gg M_J$，故 $\sum M_J^2\ll1$ 且 $M_J\ll\int_J F$。令 $N_H=\iint K_H((x-y)/X)d\nu(x)d\nu(y)$，$P_H=H\int C_H^2$（此处积分在概率圆上）。

**近距交项。** 对任意固定 $c>0$、$1\le R\le v^{-1/3}$，有
$$\iint_{c\le |x-y|_X\le 20R}d\nu(x)d\nu(y)\ll_{c,\sigma} E.\tag{M1}$$
取 $H=\lfloor X/(C R)\rfloor$，C 为充分大的固定常数（可依赖 c）。由上游 (5) 的解析推导，$K_H\ge K_X$ 逐点。对 $|s|_X\ge c$，$K_X(s/X)\le2/3-\eta_c$ 最终一致成立：有界非零尺度由严格递减的 $g(\pi |s|)$ 极限及 $g(0)=2/3$，大尺度由 $O(|s|_X^{-2})$。$|s|_X\le20R$ 时 $K_H(s/X)\ge2/3-\eta_c/2$，可用 Fourier 级数与 $H|s|_X/X\le20/C$。所以左侧由 $N_H-N_X$ 控制。$N_H\le P_H+2d_Hu$，$N_X\ge P_X-O_\sigma(\sqrt v)$，两真实能量相差 $O(R/Q+q)$，得 $O_\sigma(q+R\sqrt v)\ll E$。

**远距交项。** 任意 $2\le S\le X$，记
$$B(S)=S^{-1}+\sqrt{vS}+vS.$$
则（固定正倍数的环带也可）
$$\iint_{S\le |x-y|_X\le 2S} F(x)F(y)\,dxdy\ll_\sigma B(S).\tag{M2}$$
证明：取非负偶光滑函数 $\psi$ 紧支于 $1/2<|x|<3$，所需环带上至少为 1。周期化 $\psi(\cdot/S)$ 得核 W。将两 F 换 f，误差为 $O(\sqrt{vS}+vS)$，因为 f 的未归一卷积乘子模至多 1，$\|W\|_2\ll\sqrt S,\|W\|_1\ll S$。其余为
$$\frac S X\sum_h I(h)w_X(h)^2\widehat\psi(Sh/X).$$
以常数 $p_n$ 的连续积分代和，用上游 §1 的累计计数在正负半轴分部求和，误差
$$\ll (S/X)\left(n+(X/(Sn))^2\right)=S/Q+q/S.$$
确实换元 $z=Sh/X$ 后对 $(1-|z|/S)_+^2\widehat\psi(z)$ 的导数用带 $1+z^2$ 权的绝对积分即可。连续主项 $p_n\int(1-|z|/S)_+^2\widehat\psi(z)dz=O(1/S)$，因 $\psi(0)=0$。这证明 (M2)。由 $M_J\ll\int_J F$，同界适用于保留格中心的离散质量与 F，或两份格质量、两份 $\nu$，只要环带内径足够大（放宽固定倍数）。特别当 $1\ll R\le v^{-1/3}$ 时，$B(R)\ll1/R$，且
$$\sum_{l\ge0,\ 2^l R\le X} 2^{-2l}B(2^lR)\ll1/R.\tag{M3}$$

## 2. 频率 1 的短平均

取非负实光滑 $\chi$，支于 $[-1,1]$，积分 1，记 $\chi_L(s)=\chi(s/L)/L$。对 $1\le L\le R/100$，定义
$$T_L f(z)=\int\chi_L(x-z)e(-x)f(x)\,dx,$$
其中窗作周期化，$e(-x)$ 在长圆上合法因 X 为整数。对移位核有
$$|T_L k(\cdot-y)(z)|\ll(L+|z-y|_X)^{-2}.\tag{M4}$$
远于 $2L$ 用核尾；更近时用 $\widehat k(h)=w_X(h)/X$（归一系数），$w_X(h)\le |h-X|/X$，故模长至多
$$X^{-2}\sum_{m\in\mathbb Z}|m|\,|\widehat\chi(Lm/X)|\ll L^{-2}.$$
因此舍格测度每格至多 $10a$ 给贡献 $\ll a/L$，常数 d 的贡献至多 $d|\widehat\chi(L)|\ll a/L$。对 $z-c_J\in[R,2R]$，$|y-c_J|_X\le1/5$，有固定 $c_*>0$ 使
$$-\Re(e(c_J)T_L k(\cdot-y)(z))\ge c_*R^{-2},\tag{M5}$$
只要 $L\ge L_0$ 足够大且 R 充分大。确实 $k(x-y)=\sin^2(\pi(x-y))/(X\sin(\pi(x-y)/X))^2$；分子乘 $e(-x)$ 后常频为 $-e(-y)/4$，余频为 $-1,-2$。分母倒数在窗内 $\asymp R^{-2}$、一阶导 $O(R^{-3})$，非零频率分部积分为 $O(R^{-2}/L+R^{-3})$。常频相位余弦至少 $\cos(2\pi/5)>0$。这一步使 $d\asymp a$ 时也能检测小于 a 的尾部。

## 3. 小格平方质量

设 $1\le K\le v^{-2/3}$，取 $R=(K/v)^{1/5}$，故 $R\le v^{-1/3}$、$K\le R^2$。更大的 K 用总平方界。记 $m=M_J$，只计 $0<m\le Ka$。先付以下损失：

* $m\le C_0 a R$ 的格的平方和 $\le C_0 a R u\ll E$，$C_0$ 为后定大常数。
* 若 $\nu\{1/5<|y-c_J|_X\le 10R\}>\epsilon m$，由 (M1) 计费 $O_\epsilon(E)$，因从 J 中任一点到所述测度距离至少 $1/5-1/8$。取 $\epsilon$ 充分小固定。余格的 $[c_J-4R,c_J+4R]$ 重叠有界：中心距在 $[1/2,8R]$ 的两个余格会互相要求对方质量至多本格的 $\epsilon$ 倍，而中心间距至少 $1/4$。

每一余格选 **自己的** 窗长
$$L=L_J=C_1 a R^2/m.$$
先取 $C_1$ 足够大，再取 $C_0\ge100 C_1$，得 $L_0\le L\le R/100$，且舍格、常数项合计至多 $c_*m/(4R^2)$。在 $I_J=c_J+[R,2R]$ 上用 (M5) 积分，中心 $1/5$ 内含整个 J；其外至半径 $R/2$ 的测度由 (M4) 和 $\epsilon m$ 吸收。更远干扰在 I 上取平均，记
$$D_J=R\int_{I_J}\int_{|y-c_J|_X>R/2}(L+|z-y|_X)^{-2}d\nu(y)dz.$$
则
$$\sum_J mD_J\ll (R/L_{\min})B(R)+\sum_{l\ge0}2^{-2l}B(2^lR)\ll K/R^2+1/R.\tag{M6}$$
第一项限至 $4R$，用单核在 z 上积分 $\ll1/L$ 及 $L_{\min}\ge C_1R^2/K$；余项在圆距最大值截断，用 (M3)。因此除去 $D_J$ 大于充分小常数乘 m 的格，损失 $O(K/R^2+1/R)$，其余每格至少 $3R/4$ 长度的 z 有
$$|T_L f(z)|\gg m/R^2.\tag{M7}$$
这里 $D_J$ 为点态干扰的平均乘 $R^2$，故用 Markov 即可。

**遇到高部的平均窗。** 记 $A_L$ 为 A 的 L 邻域。若 $|I_J\cap A_L|\ge R/4$，有局部外扩界（$I'_J=c_J+[R/2,3R]$）
$$R\ll a^{-1}\int_{I'_J}F+L a^{-2}\int_{I'_J\setminus A} f^2.\tag{M8}$$
证明：每个遇 A 的单位格由上游 §2 的局部导数界，从见证点一侧可保留固定长度 $f\ge a/2$，或 $\int|f|>a$。两种均给 $a^{-1}\int F+a^{-2}\int_{A^c} f^2\gg1$（后者用 Cauchy 分开高低部）。这些单位格各扩一格覆盖 1 邻域。其余在 $A^c$ 的长分量中，从邻近端点至多扩 L；每个此类端点向分量内首个单位区间由同一导数界付 $\gg a^2$ 的低部平方，重数至多二。所有用到的区间落在 $I'_J$。证毕。

将 (M8) 乘 $m^2/R$ 再求和，第一项用 $m/a\le K$ 与 (M2)，第二项用 $m^2L/(Ra^2)=C_1(m/a)R\le C_1 K R$ 及有界重叠。故此类代价
$$\ll (K/R)B(R)+KRv\ll K/R^2+vR^3.$$
余下每格至少 $R/2$ 长度的 z 满足 (M7) 且其整个窗落在低部。Jensen、Fubini 给 $m^2/R^3\ll\int_{I'_J\setminus A}f^2$。再用有界重叠，总代价 $O(vR^3)$。因 $1/R\le v^{1/5}\le E$，得
$$\boxed{S(K):=\sum_{0<M_J\le Ka} M_J^2\ll_\sigma E+K/R^2+vR^3=O_\sigma(E+v^{2/5}K^{3/5}).}\tag{M9}$$

## 4. 一次质量与变窗传递

**分块的一次质量。** 取 $T=v^{-1/2}$，长圆均分为长度在 $[T,2T]$ 的块。遇 A 的块数 $\ll_\sigma v/a^2$：全圆版 (M8) 给 $|A_{2T}|\ll a^{-1}\int F+Tv/a^2\ll\sqrt v/a^2$。保留格中心均在 A。取 $R_0=v^{-1/4}$；由 (M2) 从 $R_0$ 到 $4T$ 作二进求和，远对总代价
$$\ll R_0^{-1}+\sqrt{vT}+vT\ll v^{1/4}.\tag{M10}$$
对 $M_J\le Ka$ 的正格按中心分块，求每块质量和的平方再加总。中心距 $<1/2$ 由有界邻格数付 $O(S(K))$；从 $1/2$ 到 $R_0$ 用 (M1)（中心距 $1/2$ 时两格点距至少 $1/4$）；更远用 (M10)。故 Cauchy 给
$$a\sum_{0<M_J\le Ka} M_J\ll_\sigma \sqrt v\,(S(K)+E+v^{1/4})^{1/2}.$$
大格按 $[K,2K], [2K,4K],\ldots$ 的质量比求和，用 (M9) 得
$$a\sum_{M_J>Ka} M_J\ll_\sigma E/K+v^{2/5}K^{-2/5}.\tag{M11}$$
取 $B=\max(E,v^{1/7}),K=\sqrt{B/v}$。则 $v^{2/5}K^{3/5}=v^{1/10}B^{3/10}\le B$，故 $S(K)\ll B$，(M11) 右侧 $\ll B/K=\sqrt{vB}$。由 $E\ll v^{1/6}+q^{1/3}$ 得
$$au\ll_\sigma v^{4/7}+\sqrt v\,q^{1/6}.\tag{M12}$$
这里当 $E>v^{1/7}$ 时不能只取 $K=v^{-3/7}$ 后把 $E/K$ 直接吸收到 $\sqrt{vE}$ 中。

为回代，还须控制 $a\int F$。在 $f>C a$ 上由 $|f-k*\nu|\ll a$ 得 $f\le2k*\nu$，一次积分至多 $2u$。其余 $F_0=F1_{f\le C a}$ 按前述 T 分块，块积分平方和在距离 $\le R_0$ 处至多 $O(R_0 a\int F)=O(v^{1/4})$，远处用 (M10)，故 $a\int F_0\ll v^{5/8}$。综上
$$a\int F+au\ll_\sigma v^{4/7}+\sqrt v\,q^{1/6}\ll\delta,$$
末步可用 Young 不等式 $\sqrt v\,q^{1/6}\ll v^{3/5}+q$。代回上游 §4 之 $P_X-N_X\le v+O(a\int F)$ 及 $d_{\lfloor X/2\rfloor}u\ll au$，同一 $\nu$ 给全部整数 $Y\ge X$ 的
$$Y\int |C_Y-G_Y|^2\ll_\sigma(Y/X)^2\delta.\tag{M13}$$
当 $Y>n^2$ 右端足够大，亦可用 $P_Y\le1,N_Y\le N_X=O(1)$。

## 5. 小高度与反向约束

取 $t\ge0,K=\max(1,t/a)$。按 $M_J\le Ka$ 与否将 $G_Y$ 分为 $G_s,G_b$。对所有 $Y\ge X$，
$$Y\int G_s^2\le X\int G_{s,X}^2\ll S(K),$$
因核逐点递减，X 上按格距的核上界 $O((1+|j-j'|_{4X}^2)^{-1})$ 可和。低部有 $C_Y^2\le |C_Y-G_b|^2+2tG_b$，故 (M9)、(M11)、(M13) 给
$$V_Y(t)\ll_\sigma(Y/X)^2\delta+E+v^{2/5}\max(1,t/a)^{3/5}.\tag{M14}$$
取固定小 $\eta=\eta(\sigma)>0,Y=\lfloor\eta X/\sqrt\delta\rfloor$，则 $Y\ge X$ 最终成立，$Y/n\to\infty,Y/n^2\le\eta\sqrt\delta\to0$。由上游 §3，$V_Y(\sqrt{n/Y})$ 有依赖 $\sigma$ 的统一正下界。先固定 $\eta$ 吸收第一项，再用 $E=o(1)$，得到 $\sqrt{n/Y}/a\gg_\sigma v^{-2/3}$，即
$$\boxed{v^{4/3}\sqrt\delta\gg_\sigma a^2Q.}$$
全程不随 Y 重新选格，不要求 $q\ll\sqrt v$。未作形式化，未运行构建。
