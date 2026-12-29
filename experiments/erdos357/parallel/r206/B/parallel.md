# §208 B｜同向两行的共同命中下界（盲推）

**结论：在交付黑盒下成立。** 固定非零整数 $b,c$ 和 $0<\sigma\le1$。令 U 遍历全部完整 q 点前缀块，$g=x-y+z-w$，四点从同一个 $W\subset U$ 中独立均匀抽取，允许重复。则沿题给 P207 子列，

$$\boxed{\displaystyle
\mathbb E_U\sup_{W\subset U,\ |W|\ge\sigma q}
\left(\rho^2-\mathbb E_{W^4} I(bg)I(cg)\right)_+=o(1).}\tag{1}$$

证明分两步。先在全局用 (207.2) 将乘积减主项变成 Fourier 变换负部一致小的有界表；再从该表截出总质量有界的非负大峰。余表经一次紧支截断即可用新增 P208b 黑盒。大峰部分在**每一个** W 上给非负贡献，故可在块平均内取正部。没有对两行作独立性假设。

## 1. 从全局有界误差表到四端点

用 $e(t)=\exp(2\pi it)$，圆上取概率测度。沿用 $X=nQ,\ q=\lfloor\beta Q\rfloor$。先记录所需接口：若 $f=f_n$ 满足 $\|f\|_\infty=O(1)$、支撑在 $|h|\le C X$，且

$$\sup_{\alpha\in\mathbb T}\left|\widehat f(\alpha)\right|=o(X),\qquad \widehat f(\alpha)=\sum_h f(h)e(-h\alpha),$$

则

$$\mathbb E_U\sup_{|W|\ge\sigma q}\left|\mathbb E_{W^4}f(g)\right|=o(1).\tag{2}$$

这里只用新增 P208b 的 $k=0$ 版本，常数倍先缩放。为明示归一化，在固定 D 的好块上写 $P_i=P_0+a_U i+R_i$，$0\le R_i\le Dq^2$。令 $G_U$ 为 $f(a_U l+t)$ 在 $|l|\le2q, |t|\le2Dq^2$ 截断后的二维 Fourier 变换除以 $q^3$，其上确界为 $\eta_U$。黑盒给 $\mathbb E_U1_{\rm 好}\eta_U=o_D(1)$，Parseval 给 $\|G_U\|_2^2\ll_D q^{-3}$，故 $\|G_U\|_{7/3}\ll_D q^{-9/7}\eta_U^{1/7}$。以

$$F_W(\gamma,\theta)=q^{-1}\sum_{P_i\in W} e(i\gamma+R_i\theta)$$

作反演，四点给 $|F_W|^4$，其 $L^{7/4}$ 范数由加权 D207 七次矩至多 $O_D(q^{-12/7})$，只用了整数剪切。乘反演因子 $q^3$ 及 $(q/|W|)^4$，得好块上界 $O_{D,\sigma}(\eta_U^{1/7})$。平均用凹性，坏块按原式有界性付 $O(1/D)$，先 n 后 D，得 (2)。该接口已经包含秩差零层和 $g=0$。

## 2. 两行合成一张全局表

记 $M(h)=\rho1_{r\mid h}$，$Z(h)=\int e(h\theta)\,d\lambda(\theta)$，$\lambda\ge0$。置

$$A(h)=I(bh)I(ch)-M(bh)M(ch),\qquad |A(h)|\le1.$$

这是实偶表，因为 I 计非零有符号差。对 $d=b,c$，写 $I_d(h)=I(dh), M_d(h)=M(dh), Z_d(h)=Z(dh), T_d=M_d+Z_d$。在每个固定 $|h|\le C X$ 上，(207.2) 及 $h\mapsto dh$ 单射给

$$\|I_d-T_d\|_{\ell^2}=o(\sqrt X),\qquad \|T_d\|_{\ell^2}=O(\sqrt X).$$

这里及下式用区间内未归一化的计数范数。故

$$\begin{aligned}
A_+(h)&=T_b(h)T_c(h)-M_b(h)M_c(h)\\
&=M_b(h)Z_c(h)+Z_b(h)M_c(h)+Z_b(h)Z_c(h),\\
\|A-A_+\|_{\ell^1}
&\le\|I_b-T_b\|_2\|I_c\|_2+\|T_b\|_2\|I_c-T_c\|_2=o(X).\tag{3}
\end{aligned}$$

$M$ 是 $\rho$ 倍 r 次单位根均匀分布的 Fourier 系数，倍频对应圆上乘以 d 的推前，乘积对应正测度卷积。因此 $A_+$ 是正测度的 Fourier 系数，允许 $b,c$ 异号或相等。其测度总量可能增长，不能把 $A-A_+$ 直接当作 (2) 中的有界表。

固定充分大实数 L，取整数 $H=\lceil LX\rceil$，$w_H(h)=(1-|h|/H)_+$，令

$$P(\alpha)=\widehat{w_H A}(\alpha).$$

$P$ 实偶。$\widehat{w_H A_+}$ 是非负 Fejér 核与正测度的卷积；(3) 给

$$P\ge-\delta_n H,\qquad \delta_n=o_L(1),\quad
\int |P|^2\le2H,\qquad \|P'\|_\infty\ll H^2.\tag{4}$$

最后两界只用 $|A|\le1$。本步把乘积中的两份误差都留在全局，未在 W 的四点分布上使用 Cauchy。

## 3. 大峰总质量：一个直接的非负测试

这里给出适用于 (4) 的 [历史 (279)](../../../shift_energy.md#L3295) 型论证。无需假设 A 本身为真差指示或满足尺度单调性。对任意固定 $u>0$，

$$\limsup_n\int_{P>uH}P(\alpha)\,d\alpha\le1.\tag{5}$$

**覆盖。** 可设 $0<u\le1$。由导数界，在每个超阈值点的半径 $c u/H$ 邻域内都有 $P\ge uH/2$，c 为绝对小常数。取极大不交的这类弧，以 (4) 的平方积分知其数 $J\ll u^{-3}$；故超阈值集在中心 $\alpha_1,\ldots,\alpha_J$ 的半径 $2cu/H$ 弧并内。空集直接略过。

**测试。** 固定 $0<\epsilon<1/10$。取

$$S=\{0\le k\le\lfloor\epsilon H\rfloor:\ \|k\alpha_j\|\le\epsilon\ (1\le j\le J)\},\qquad
K(\alpha)=\left||S|^{-1}\sum_{k\in S}e(k\alpha)\right|^2.$$

有 $|S|\gg_{u,\epsilon} H$，对移动中心也一致：把 $k(\alpha_1,\ldots,\alpha_J)$ 按边长至多 $\epsilon$ 的有限等分盒分组，取最多的一盒，将其所有下标减去该盒最小下标。所得互异非负差都在 S。于是

$$K\ge0,\qquad \int K=1/|S|,\qquad \widehat K(h)\ge0,\qquad \sum_h\widehat K(h)=K(0)=1.$$

在上述覆盖弧内 $\|k\alpha\|\le(1+2cu)\epsilon$，故 $K\ge1-O(\epsilon^2)$。由 $|w_H A|\le1$ 得 $\int PK\le1$；由 (4) 的负部界，

$$ (1-O(\epsilon^2))\int_{P>uH}P
\le\int PK+\delta_n H\int K\le1+O_{u,\epsilon}(\delta_n).$$

先令 n 增长，再令 $\epsilon\downarrow0$ 即得 (5)。注意 $|S|$ 的下界常数不需对 u 一致。

**慢降阈值。** 固定 L 后，对 $u=1,1/2,1/3,\ldots$ 依次用 (5)，取 $u_n\downarrow0$ 足够慢，使

$$P_{\rm hi}=P1_{P>u_n H}\ge0,\quad \int P_{\rm hi}\le2,\qquad
\|P-P_{\rm hi}\|_\infty\le H\max(u_n,\delta_n)=o_L(X).\tag{6}$$

最后用了 $H\asymp_L X$。此处只需沿原子列分段选阈值，无须再抽子列。令 $a(h)=\int P_{\rm hi}(\alpha)e(h\alpha)d\alpha$，则 $|a(h)|\le2$，且 a 正定。

## 4. 紧支余表、逐块非负性及主项

大峰截断后 a 未必紧支。再乘一次三角权，置

$$f(h)=w_H(h)\big(w_H(h)A(h)-a(h)\big).$$

这给 $|f|\le3$，支撑 $|h|\le H$，且 $\widehat f=\widehat{w_H}*(P-P_{\rm hi})$。由于 $\widehat{w_H}$ 非负、积分为 1，(6) 给 $\|\widehat f\|_\infty=o_L(X)$。因此 (2) 可用于 f。另一方面，$w_H a$ 为正测度 $d\nu=(\widehat{w_H}*P_{\rm hi})\,d\alpha$ 的 Fourier 系数，对每块每个 W 均有

$$\mathbb E_{W^4} w_H(g)a(g)=\int\left||W|^{-1}\sum_{x\in W}e(x\alpha)\right|^4d\nu(\alpha)\ge0.\tag{7}$$

这是使用四端点同一 W 和交错符号的位置。由 $I_bI_c\ge0$、$0\le w_H^2\le1$，逐 W 得

$$\mathbb E_{W^4}I(bg)I(cg)
\ge\mathbb E_{W^4}w_H(g)^2 M(bg)M(cg)-|\mathbb E_{W^4} f(g)|.\tag{8}$$

所有块上 $|g|\le2nq\le2\beta X$，故 $1-w_H(g)^2\le4\beta/L$。记 $p_U$ 为 U 中前缀模 r 的最大类比例。合法性给同块异类有序对对应互异的非 r 倍真差，且差模至多 $nq$；P207 的非 r 倍真差黑盒和 $N_{\rm blocks}q^2\asymp X$ 给 $\mathbb E_U(1-p_U)=o(1)$。任意允许的 W 中四点未全在此众数类的概率至多 $4(1-p_U)/\sigma$；全在时 $r\mid g$，从而 $M(bg)M(cg)=\rho^2$。综上

$$\sup_{|W|\ge\sigma q}(\rho^2-\mathbb E_{W^4}I(bg)I(cg))_+
\le 4\rho^2\beta/L+4\rho^2(1-p_U)/\sigma+\sup_{|W|\ge\sigma q}|\mathbb E_{W^4} f(g)|.$$

对 U 平均，先在任意固定大 L 下令 n 增长，右侧上极限至多 $4\rho^2\beta/L$，再令 $L\to\infty$，证明 (1)。不同 L 允许使用不同的余表及阈值，未要求 (207.2) 在增长支撑上一致。

**范围。** 这是同向行的下界，未给乘积渐近等式；例如 $b=c$ 时两个指示完全相同。对一般四个不同源权，(7) 的逐块非负性没有保证。证明未读本批新增稿或共享进度，未运行构建。
