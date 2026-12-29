# 同行相邻两窗的平移：消去输入端的离散相位

**候选定理 (W9)。** 从假想稠密合法列截出步在 $[\lambda n,n]$、长 $\asymp n$ 的段，沿子列有归一化前缀 $P_n(i/n)=t_i=S_i/n^2$（线性插值）一致趋于 P。记 $Q_n=P_n^{-1},w_n=Q_n'$，极限 $Q,w$ 同理，$a=1/w$ 取[无共振引理 (W8)](nonresonant_blocks.md)中的代表。选该引理的 E,F。对集合 G 令 $G_i$ 是 $1_G$ 在 $(t_{i-1},t_i]$ 上的平均，$G_n(s)$ 是相应的分段常值函数。除特别说明外 i,j 从 1 开始。令 $h\ge1$ 固定，$e_j=S_{j+h}-S_j$（只取 $j+h\le m$）。对实线以外的前缀域可沿首末斜率延拓，权取零。

设 $0<\theta<\lambda/2$ 固定，$H=\lfloor\theta n\rfloor$。对任意复数列 $|b_j|,|U(x)|,|V(x)|\le1$，x 为整数，**一致**有

$$\begin{aligned}
 &\frac1{Hn^2}\sum_{i,j} E_i F_j b_j\sum_{d=1}^H U(S_j-S_i+d)V(S_{j+h}-S_i+d)\\
 &=\frac1{n^3}\sum_{j,x}F_j b_j E_n(t_j-x/n^2) w_n(t_j-x/n^2) U(x)V(x+e_j)+o(1).\tag{W9}
\end{aligned}$$

特别右侧不含 $\theta$。两侧支持中负 x 或越界 x 的总影响 $o(1)$，因 E,F 分隔。上式只用合法列的严格递增和步值界，窗口单射用于后面的应用。误差可依赖子列、h、$\theta$。以下给出证明细节。

## 1. 非零频率的局部 Fourier 估计

取固定非零整数 k。写 $s_j(y)=t_j-y$，$\phi_j(y)=nQ_n(s_j(y))$，$e(z)=\exp(2\pi iz)$。对 $W_j(y)=F_j b_j E_n(s_j(y))\psi(w_n(s_j(y)))$，$\psi$ 为 $[1,1/\lambda]$ 上固定 Lipschitz 函数，证明

$$ \frac1{n^3}\sum_{j,x} W_j(x/n^2)e(k\phi_j(x/n^2))U(x)V(x+e_j)=o(1).\tag{2} $$

可在固定有界域内求和。把 U,V 延成 $U(\lfloor n^2y\rfloor),V(\lfloor n^2y\rfloor)$，离散平均可换为积分（相位变动 $O_k(1/n)$，每个 j 有 $O(n)$ 个权跳点）。取固定 $0<\eta<1$，用每个 $y_0$ 起长 $\eta/n$ 的滑窗并对起点积分，除以窗长。窗内将 W 和相位冻结于 $y_0$，总误差 $O_k(\eta)+o(1)$：$|\phi'_j|\le n/\lambda$，权至多 $O(n)$ 个有界跳变。为免端点问题可令 U 截断在 $[-2,2]$ 的宏观区间，积分起点在 $[-3,3]$。

对每个固定起点，U 限制在滑窗，V 限制在右扩 $h/n$ 的区间内。由平移算子的 Fourier 乘子界和柯西，冻结后的归一化窗平均模至多

$$ \sqrt{(\eta+h)/\eta}\ \sup_{\xi\in\mathbb T}\left|n^{-1}\sum_j W_j(y_0)e(k\phi_j(y_0)+\xi e_j)\right|. $$

确实对实变量平移 $e_j/n^2$ 的乘子频率可模 1（$e_j$ 整数）；两函数的二范数乘积至多 $\sqrt{\eta(\eta+h)}/n$。只须证明上述上确界的四次方积分为 $o(1)$，先固定 $\eta$ 后令其趋零。

## 2. 乘子四次矩和精确加法关系

括号为次数至多 hn 的三角多项式 T。由 $T^2$ 的 Fourier 系数用柯西及 Parseval，$\|T\|_\infty^4\le (2hn+1)\int|T|^4$。展开后所需上界为常数倍

$$ n^{-3}\sum_{e_{j_1}+e_{j_2}=e_{j_3}+e_{j_4}}\left|\int \prod_{l=1}^4 A_{j_l}(y)\ e\left(k\sum_l\sigma_l\phi_{j_l}(y)\right)\,dy\right|,\tag{3} $$

其中 $\sigma=(1,1,-1,-1)$，$A$ 为去掉 $b_j$ 的权，后两项取共轭。$b_j$ 与 y 无关。$e_j$ 互异，因此给定任意三项至多一解，归一化四元组测度质量有界，任意三个 j 的投影受独立均匀计数支配（分母用 $n^3$）。

记 $D_n(y)=\sum_l\sigma_l w_n(t_{j_l}-y)$。相位导数为 $-knD_n$。取 Lipschitz 截断 $\chi_\epsilon$，在 $[-\epsilon,\epsilon]$ 上等于 1，区间外至 $2\epsilon$ 线性降到零。对 $1-\chi_\epsilon(D_n)$ 部分，先用固定有限区间并近似 E；平均误差至多常数乘对称差测度（对 y 积分，网格平均为 $L^1$ 压缩）。替换后各 E 权总变差一致有界。$w_n$ 单调有界，故 D 和其他权总变差也一致有界。将振幅乘上 $(1-\chi_\epsilon(D_n))/D_n$（零点取零）后总变差仍 $O_{\epsilon,E_{\rm approx},\psi}(1)$。用指数函数的几乎处处导数积分分部，每个四元组贡献 $O(1/(|k|n))$，常数可依赖固定近似及 $\epsilon$。先令 n 趋于无穷再令近似误差趋零。

## 3. 共振部分没有极限质量

四元组的 $(t_{j_l})_{l\le4}$ 经验测度沿任意子列再取弱极限 $\rho$。任意三槽受 $w(t_1)w(t_2)w(t_3)\,dt_1dt_2dt_3$ 支配；这由 §2 及均匀秩的换元得出。并且 $\rho$ 几乎处处

$$ \sum_l\sigma_l a(t_l)=0. $$

确实只要 $t_{j_l}$ 趋于 a 的连续内点，就有 $e_{j_l}/(hn)\to a(t_l)$，由凸插值割线夹逼。端点和单调函数的间断点为零测。类似地 $w_n(s_n)\to w(s)$ 在 $s_n\to s$ 的连续内点成立。

于是 (3) 中带 $\chi_\epsilon$ 的部分由常数乘

$$ \int\!\int \prod_l 1_F(t_l)1_E(t_l-y)\ \chi_\epsilon\Big(\sum_l\sigma_l w(t_l-y)\Big)\,d\rho\,dy $$

控制（取上极限）。对 E,F 先用有限区间并逼近：E 误差同 §2，F 误差用单槽离散重数 $\le n^2$ 及 $n^{-1}\sum_j |F_j-F'_j|\le |F\triangle F'|/\lambda$。固定区间并时边界零测，以上连续点收敛足够。现在令 $\epsilon\downarrow0$。对几乎每个 y，变元 $r_l=a(t_l)$，前三槽受三维体积的常数倍支配，各单槽受相应 t 的推前支配。由 (W8) §3，四项 w 关系不可能再同时成立于正质量集。支配收敛得零。这就证明 (3) 趋零和 (2)。

## 4. 还原平移区间

对 $x=X(i,j)+d$，$1\le d\le H$，有 $t_j-x/n^2=t_i-d/n^2$ 落在第 i 格，且

$$ nQ_n(t_j-x/n^2)=i-d/a_i^{\rm step},\qquad w_n(t_j-x/n^2)=n/a_i^{\rm step} $$

其中 $a_i^{\rm step}=S_i-S_{i-1}$。反之落在此格且 $\{-nQ_n\}\in(0,\theta w_n]$ 恰给这样的 d。固定 j 后每个 i 格内 $\{-nQ_n\}$ 在步长 $1/a_i^{\rm step}$ 的网格上跑一圈。把弧指示平滑至边界宽 $\zeta$，所有边界误差在 $n^{-3}$ 归一化下为 $O_\lambda(\zeta+1/n)$，即使乘 U,V 也如此。平滑后对圆周相位用 Fejér 多项式一致逼近，系数为 w 的 Lipschitz 函数（可用三角形概率核卷积原弧），零频为 $\theta w$。固定精度下非零频率均由 (2) 消失。最后除以 $H/n\to\theta$ 并让精度误差趋零，得 (W9)。

**边界。** 平移参数 $\theta$ 须先固定，(2) 没有关于 k 的足够速率。本式不能直接取 $H=1$，也不意味着左侧可用单一 d 代替。证明未独审或形式化。
