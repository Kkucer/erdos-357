# §208 E｜四组不交基与二组消去的独立证明

仅据本次黑盒题面推导，未看当批其他新稿或共享记录。**结论成立。** 事实上只需指定小 Fourier 函数对应的那一行有二分条件。以下用有限群归一化平均，频率求和用计数测度。无素数分布依赖。

## 1. 无回绕嵌入与可逆性

记 $p(x)=(x,R_x)$，$0\le x<q$，$e(t)=\exp(2\pi i t)$。固定四个互不相交的列指标集 $B_1,\ldots,B_4$，每个 $C_{B_b}$ 是可逆的 $d\times d$ 有理矩阵，且其元素为整数。设小 Fourier 行为 $L_*$，其余行分为 $J_1,J_2$。由有理线性代数，对 $b=1,2$ 存在整数列 $v_b\in\mathbb Z^d$ 使

$$L_jv_b=0\quad(j\in J_b),\qquad c_b=L_*v_b\ne0.$$

若无此列，则 $L_*$ 消去该组的公共零空间，必在该组有理行空间中；取有理解后清分母即得。空组的零空间为全空间，不影响证明。

取固定整数 $M=|c_1c_2\prod_{b=1}^4\det C_{B_b}|\ge1$。令 $N_1,N_2$ 分别为不小于 $Aq,Aq^2$ 且同余于 $1\pmod M$ 的最小正整数，A 是足够大的固定常数。故 $N_1\asymp q,N_2\asymp q^2$，群 $G=\mathbb Z/N_1\times\mathbb Z/N_2$ 满足 $|G|\asymp q^3$。四个 $C_{B_b}^{\mathsf T}$ 在 $\widehat G^d$ 可逆，乘 $c_b$ 在 G 可逆（伴随矩阵及 Bézout）。

把 $f_j$ 按两周期折叠求和得到 $F_j$。若支撑只是长度有界倍的任意平移矩形，先去掉各自矩形以外且不可能取到的整体情形：所有 $L_jCp(x)$ 的两个坐标分别在 $[-A_0 q,A_0 q]$、$[-A_0 q^2,A_0 q^2]$ 内，$A_0$ 只依赖固定数据。若任一支撑矩形与这个范围不交，原平均直接为零。否则各完整矩形均在放大固定倍的原点矩形内。取 A 大到模映射在该总范围内单射。这样 $|F_j|\le1$，所有实取值上 $F_j$ 与原函数相同，且没有硬截小 Fourier 函数。对 $\xi\in\widehat G$ 记字符为 $\chi_\xi$，按 $\widehat F(\xi)=\mathbb E_{g\in G} F(g)\overline{\chi_\xi(g)}$ 归一化，则

$$\|\widehat F_*\|_\infty=o(q^3)/|G|=o(1),\qquad \sum_{\xi}|\widehat F_j(\xi)|^2\le1.\tag{1}$$

这里用到实频率上确界可在离散网格取样。若指定行可随 q 变化，因行数固定，按行分子列或预先把全部所需非零整数乘入 M 即可。

## 2. 从连续七次矩到离散七次矩

对每个 $|z|\le1$ 写 $T(\gamma,\theta)=q^{-1}\sum_x z(x)e(\gamma x+\theta R_x)$。需证

$$\sum_{a<N_1,\ b<N_2}\left|T(a/N_1,b/N_2)\right|^7\ll 1,\tag{2}$$

下标均从零起。七次幂为奇次，不能直接拿网格正交套给 $|T|^7$。令 $\mathcal F_H=H^{-1}|\sum_{r=0}^{H-1}e(rt)|^2$ 为单位积分 Fejér 核，$D_H=2\mathcal F_{2H}-\mathcal F_H$，$U_H=2\mathcal F_{2H}+\mathcal F_H$。$\widehat D_H(l)=1$ 在 $|l|\le H$，$|D_H|\le U_H$，$\int U_H=3$。取 $H_1=q$，$H_2=\lceil(D+1)q^2\rceil$，并令上节 A 足够大以保证 $2H_i\le N_i$。由 $T=T*(D_{H_1}\otimes D_{H_2})$ 和 Hölder，

$$|T|^7\le 9^6 |T|^7*(U_{H_1}\otimes U_{H_2}).$$

对任意实 t，有 $\sum_{a=0}^{N_i-1}U_{H_i}(a/N_i-t)=3N_i$，因次数 $<N_i$，故离散七次和至多 $9^7N_1N_2\iint |T|^7\ll |G|q^{-3}\ll1$。这就得到 (2)，对负频率也成立。常数按黑盒对 $z$ 的一致性取。

## 3. 四组基给出可截断的 Fourier 尾

在 $G^d$ 定义复密度

$$h(y)=|G|^d\mathbb E_x\left[1_{\{Cp(x)=y\}}\prod_{i=1}^s z_i(x_i)\right],$$

此处 $p(x)$ 表示由各 $p(x_i)$ 组成的 s 元组。令 $T_i(\alpha)=\mathbb E_{x_i} z_i(x_i)\overline{\chi_\alpha(p(x_i))}$。独立性给

$$\widehat h(\xi)=\prod_i T_i(C_i^{\mathsf T}\xi),\qquad |T_i|\le1,\qquad \sum_\alpha |T_i(\alpha)|^7\ll1,$$

其中 $C_i$ 是第 i 列。丢掉四组外的因子只放大绝对值。以四次 Hölder 并在每组内作可逆变量代换，

$$\sum_{\xi\in\widehat G^d}|\widehat h(\xi)|^{7/4}
\le\prod_{b=1}^4\left(\sum_{\xi}\prod_{i\in B_b}|T_i(C_i^{\mathsf T}\xi)|^7\right)^{1/4}
=\prod_{b=1}^4\left(\prod_{i\in B_b}\sum_\alpha |T_i(\alpha)|^7\right)^{1/4}\ll1.\tag{3}$$

互不相交在丢掉其余因子时必要；组内可逆性在求和分离时必要。令 $h_{>\tau}$ 保留 $|\widehat h|>\tau$ 的 Fourier 项，$0<\tau\le1$。Parseval 与 (3) 给

$$\|h-h_{>\tau}\|_2\ll\tau^{1/8},\qquad \sum_{|\widehat h|>\tau}|\widehat h|\ll\tau^{-3/4}.\tag{4}$$

由于 $\prod_j F_j(L_jy)$ 有界于 1，第一项对所求平均只付 $O(\tau^{1/8})$。无需 $h$ 非负或一致有界。

## 4. 单字符扭曲和双向平移

对任意 $\xi\in\widehat G^d$ 考察

$$S_\xi=\mathbb E_y\chi_\xi(y)\prod_j F_j(L_j y).$$

独立均匀取 $t,u\in G$，用平移 $y\mapsto y+v_1t+v_2u$，对固定 y 内部平均成为

$$\chi_\xi(y)\mathbb E_{t,u} A_y(t) B_y(u) F_*(L_*y+c_1t+c_2u),$$

其中 $A_y(t)=\chi_\xi(v_1t)\prod_{j\in J_2} F_j(L_j y+(L_jv_1)t)$，$B_y(u)=\chi_\xi(v_2u)\prod_{j\in J_1} F_j(L_j y+(L_jv_2)u)$。两者模均至多 1。即使消去向量彼此相关，外层均匀 y 保证平移恒等式，内层 $t,u$ 仍独立。

实际上有比两次 Cauchy–Schwarz 的 $U^2$ 控制更直接的上界。对 $F_*$ 作 Fourier 展开，内层绝对值至多

$$\|\widehat F_*\|_\infty \sum_{\alpha\in\widehat G}|\widehat A_y(-c_1\alpha)|\,|\widehat B_y(-c_2\alpha)|\le\|\widehat F_*\|_\infty=:\eta,$$

因乘 $c_1,c_2$ 在对偶群上亦可逆，最后用 Cauchy 与 Parseval。于是 $\sup_\xi |S_\xi|\le\eta=o(1)$。这里既无维数因子，也无需同时消去字符频率。

## 5. 合并、阈值和反检

按归一化和无回绕嵌入，原式正是 $\mathbb E_y h(y)\prod_jF_j(L_j y)$。由 (4) 与上节一致界，模至多

$$C(\tau^{1/8}+\eta\tau^{-3/4}).$$

若 $\eta=0$，则 $F_*=0$；否则取 $\tau=\eta^{8/7}$，得 **$O(\eta^{1/7})=o(1)$**，$\eta\le |G|^{-1}\sup_{\gamma,\theta}|\sum f_*(l,t)e(\gamma l+\theta t)|$。常数可依赖固定矩阵、形式、矩形倍数、D 和七次矩界，与 q 及权无关。

反检：模数若与行列式或消去常数有公因子，不能原样使用两处双射；本稿按同余选择直接避开。若只知连续 $L^7$ 而没有频带，离散采样未必有界，本题 $|R_x|\le Dq^2$ 正好保证再生。若七次矩只换成八次矩，四组基只给 $\ell^2$，(4) 的正指数会消失；这只是本证明的边界。仅给单个 f 的小 Fourier 假设已足够，不需要其他 f 的 Fourier 范数。未运行构建，未对照作者稿。
