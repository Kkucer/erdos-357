# 分段二次命中：用素数长度比较不同段的斜率

**自然语言候选证明，已自查。** 固定 $B\ge0$，把合法列的前缀秩切为 $o(n)$ 个连续段。每段自选实数 $b_s,c_s$，所有段共用任意实数 $a=a_n$。则

$$\#\{x: |S_x-a x^2-b_s x-c_s|\le B\}=o(n).\tag{P}$$

旧[移位定理](../shift_review.md)要求 $b_s/(2a)$ 的余数集中。[旧松弛例](../parallel/r206/B/proof.md)说明分段余数可分散。这一命题用于排除正密度仿射表可能诱导的局部二次片；尚不能从远跳推出这样的逼近。

## 1. 对齐与计数目标

若沿子列有 $\delta n$ 个命中，取固定 $D_0>10/\delta$。在每段删去任一侧无距离 $\le D_0$ 的同段命中邻居的命中点，损失 $\le2(n+1)/D_0+2\#\text{段}$（看相邻间隙）。由各段最初首、中、末命中的两条割线斜率差，$1/4\le a\le C_\delta$ 对充分大 n 成立：每段差为 $a(x_{末}-x_{首})+O(B)$，至少为跨度一半，至多为段内步极差，跨度和 $\gg_\delta n$，极差和至多 n。只计有三命中的段。

写 $b_s=2a(J_s+\theta_s)$，$J_s$ 整，$0\le\theta_s<1$。对保留点两侧取旧邻居，割线夹逼得 $|a_x-2a(x+J_s)|\le C_0$，$C_0$ 只依赖 $\delta,B$。任意早段保留点 z 坐标 $z=x+J_s$ 不超过任意晚段保留点 z 坐标加 $4C_0$。每段再去掉最前和最后 $\lceil4C_0+2\rceil$ 个保留点，损失 $o(n)$，余下各段 z 的凸包严格有序不交。在 $[-Cn,Cn]$ 整数区间上以 I 标记这些点，$\sum I\ge\eta n$，按凸包赋斜率 $\theta(z)=\theta_s$，其余取零，延拓为实轴上 $o(n)$ 次跳动的阶梯函数（每个整数值延用至下一个整数）。C 可取大于 1 的固定整数。

用 $\langle\cdot\rangle$ 表示在 $[-Cn,Cn]$ 对整数 z 的均值。取固定大整数 D。对每个素数 v，$\sum_{d=1}^D\langle I(z) I(z+2dv)\rangle\gg_{C,\eta} D$（先固定 v 再令 n 充分大）：对 $\sum_{l=0}^D I(z+2lv)$ 用柯西，去对角后除以 $2(D+1)$。因此无需素数上的递归定理。

令 $V$ 是 $[L,2L]$ 的素数，$r=|V|\asymp L/\log L$（素数定理），$\lambda=\sum_{u\in V}1/u\asymp1/\log L$。先固定所有参数、L，再令 n 趋于无穷，最后令 L 增长。对 $1\le d\le D$ 置

$$f_v(z)=\lfloor v\theta(z)\rfloor,\qquad R_v(z)=vz+dv^2+f_v(z).$$

同段双命中窗口和距 $4adR_v(z)$ 至多 $4aD+2B$。故同一 R 上实际窗口总数至多固定 $K=\lceil8C_\delta D+4B+1\rceil$，因为所有和不同（不同 v 长度不同）。

取固定 $k\ge2,j=k-1$。对 $u\ne v$ 令

$$P_{u,v}(z)=[R_v(z)\equiv f_u(vz/u)\pmod u],\quad U_v=\lambda^{-j}\sum_{\mathbf u}\prod_{u\in\mathbf u} P_{u,v},$$

其中 $\mathbf u$ 是 V 中不同于 v 的两两不同的有序 j 个素数。取 $L$ 固定时，$f_u(vz/u)$ 可换成 $f_u(R_v(z)/u)$，总例外 $o(n)$，因为两自变量差 $O_{L,D}(1)$，各端点附近只有 $O_{L,D}(1)$ 个 z。类似地 $f_v(R_v(z)/v)=f_v(z)$。固定 R 和 v，满足这些替换的 z 唯一。跨段双命中也只有 $o(n)$ 个，权上界只依赖固定参数。

于是同一 R 对所有素数使用**同一组**伙伴条件 $R\equiv f_u(R/u)\pmod u$。对每个无序 k 元组轮换首项，用容量 K；其所有条件在 $|R|\le (2C+1)nL$ 内的解数至多 $(4C+2)nL/\prod u+o(n)$，因为分 $o(n)$ 个常值段后每段用一次 CRT。乘 $j!$，对无序组求和用 $\lambda^k/k!$，得

$$\limsup_n\frac1r\sum_{v\in V}\langle I(z)I(z+2dv) U_v(z)\rangle\le \frac{(4C+2)K}{2C k}.\tag{1}$$

取 k 充分大，只需对每个固定 d 证明左侧平均中 $U_v$ 可换成 1，误差在先 n 后 L 的极限消失。旧有理余数筛法对移动 $f_u(vz/u)$ 不适用。下文只用其阶梯性与同一函数在有理伸缩下的取值。

## 2. 同一素数下的余类不能反复对齐

记 $H=\lfloor L^{1/4}\rfloor$，下式中的 t 为连续空间变量，暂不对整数余类求平均。定义

$$c_{u,v}^{\pm}(t)=v^{-1}\big(f_u(vt/u)-f_v(t)\big)\ \pm dv\pmod u,\qquad u\ne v.$$

负号用于左端 z，正号用于右端 $z+2dv$。移动有限距离时只要冻结所有阶梯函数的值就得到这两个余类。设 $A_u^{\pm}(t)$ 为任意长 H 的指定整数区间 Q 内 $v\in V\setminus\{u\}$ 落入同一余类的最大次数（无 v 取零）。记 $\mathbb E_t$ 为 $[-Cn,Cn]$ 的归一化积分。则一致有

$$\sum_{u\in V}\mathbb E_t A_u^{\pm}(t)\ll L H^{3/4}.\tag{2}$$

证明：先对每个 u 分别换元 $t=uy$，上界统一延到 $|y|\le Cn/L$，雅可比至多 $2L$。固定 y，为每个 u 选使次数最大的整数代表 $c_u$，对应的 v 集记为 $T_u$。把同余除以 u 并放回两项小数部分，得

$$\left\|\theta(vy)-v(c_u+\theta(uy))/u\ \pm d v^2/u\right\|_{\mathbb R/\mathbb Z}\le1/u.$$

若 $|u-u'|> L/H$，交集上的 v 满足 $\|\alpha v^2+\beta v\|\le2/L$，其中 $1/(4LH)\le |\alpha|=d|1/u-1/u'|\le D/L$，而 $\beta$ 任意。取三个交集点 $v_1<v_2<v_3$，两间距 g,h。相邻两差分别乘 h,g 再相减，故 $\alpha gh(g+h)$ 距整数至多 $4(g+h)/L$。其模长至多 $DH^3/L=o(1)$，该整数只能为零。故 $gh\le16H$。取首、中、末点得 $|T_u\cap T_{u'}|\ll\sqrt H$。另有 $O(L^2/H)$ 对近 u，用 H 平凡界。因此

$$\big(\sum_u |T_u|\big)^2\le H\sum_{u,u'}|T_u\cap T_{u'}|\ll L^2 H^{3/2}.$$

积分即得 (2)。没有假设 $\theta$ 连续或服从某个分布。对整个 V 切 Q 求和，记 $A_u^{\pm,*}$ 为全 V 的最大次数，则

$$\sum_u\mathbb E_t A_u^{\pm,*}(t)\ll L^2 H^{-1/4}.$$

另把所有 $0<h<H$ 合计，记 $N_h^{\pm}(t)$ 为 $u,v,v+h\in V$ 且 $u\notin\{v,v+h\}$、$c_{u,v}^{\pm}(t)=c_{u,v+h}^{\pm}(t)$ 的三元组数，则

$$\sum_{h=1}^{H-1}\mathbb E_t N_h^{\pm}\ll L^2 H^{3/4}.\tag{3}$$

确实，给定 v 所在 Q，下一项只能在本段或下一段；按每个 u 先选 v 至多 H 种，再用这两段各自的最大次数。所有估计均包括正负两种号，区间可在端部补齐。

## 3. 先合并 v 再丢去右端点指示

冻结 t，令 Z 在模 $\prod_{u\in V}u$ 下均匀，$\mathbb E_Z$ 表示此均值。各 $Z\bmod u$ 独立。凡只含有限个上述阶梯函数（参数可作固定仿射换元，斜率非零）与整数余类的有界测试，在 $n\to\infty$、L 固定时，实际平均都等于 $\mathbb E_t\mathbb E_Z$ 加 $o(1)$。证明是按所有跳点切段，在每段用整周期计数，余项至多周期乘上界，合计 $o(n)$。固定平移只移动 Z，不改 t，错误仅在跳点或边界附近。这个断言**不含**可能任意稀密的 I。

令 $P_{u,v}^\pm=[Z\equiv c_{u,v}^\pm(t)\pmod u]$，$U_v^\pm$ 定义如 §1，$\mu_v=\mathbb E_Z U_v^\pm=1+O_j(1/(L\lambda))$，与 t 无关：归一化后为按 $1/(u\lambda)$ 抽 j 次互异并避开 v 的概率。记 $B_v=U_v-\mu_v$，$B_v^\pm=U_v^\pm-\mu_v$。以下 $\mathcal L$ 代表至多 $O_{j,D,C}((1+\log L)^{O_j(1)})$ 的因子，每次可变。

固定 t 的任意至多四组原始乘积，若共涉及 s 个不同伙伴素数，期望至多 $L^{-s}$，且只要同一素数要求两个不同余类就为零。对固定相等图样有至多 $(2L)^s$ 种素数赋值，图样数只依赖 j。故 $\mathbb E_Z|B_v^\pm|^2\le\mathcal L$，四组的绝对展开上界同阶。中心化时按以下写法保留每个素数：

$$B_v^\pm=\lambda^{-j}\sum_{\mathbf u}\left(\prod_{u\in\mathbf u} P_{u,v}^\pm-\prod_{u\in\mathbf u}1/u\right).$$

要证 $r^{-1}\sum_v\langle I(z)I(z+2dv) B_v(z)\rangle=o(1)$，其中 $o(1)$ 一律指先取 $\limsup_{n\to\infty}$ 的绝对值再令 L 增长。对左端 I 用柯西，再把 $A_v(z)=I(z+2dv)B_v(z)$ 在 V 外补零，平移 $0,\ldots,H-1$ 后对 v 用柯西。平方至多

$$\frac{3L}{r^2 H}\left[\sum_v\langle A_v^2\rangle+2\sum_{1\le h<H}\left|\sum_{v,v+h\in V}\langle A_v A_{v+h}\rangle\right|\right].\tag{4}$$

对角贡献 $\le\mathcal L/H+o_n(1)$。以下置 $w=v+h$。

**重叠伙伴。** 在 $B_v B_w$ 的两个有序组共用至少一个伙伴素数时，直接以 $I\le1$ 放大各展开项的绝对值，冻结后使用负号。固定一个相等图样，共 s 个素数。若展开中某个重复素数没有在两边都保留指示（至少一方取了均值项），相对 $L^{-s}$ 额外省 $1/L$，全部图样对每个 v,w 合计 $\le\mathcal L/L$。否则指定一条共用边 u，其两余类必须相等。其余赋值至多 $(2L)^{s-1}$ 种，故对 v、h 求和后至多

$$\mathcal L\left(H+L^{-1}\sum_{h<H,\ h>0}\mathbb E_t N_h^-\right)+o_n(1)\le\mathcal L(H+LH^{3/4})+o_n(1).$$

代入 (4) 后为 $o(1)$。尤其此处不能用两组独立来丢掉共有素数。

**互不重叠的伙伴。** 在 $y=z+2dv$ 上，指示变为 $I(y)I(y+2dh)$，不再含 v。先将两个伙伴组不交的中心化乘积对 v 求和，记为 $G_h(y)$，再以柯西丢去该指示。忽略 $o_n(1)$ 边界，所求绝对值至多 $\langle G_h^2\rangle^{1/2}$。平方后冻结 t：第一个组检验 $Z\equiv c^+_{u,v}(t)$，第二组检验 $Z\equiv c^+_{u,w}(t)-2dh$，第二份配对用 $v',w'=v'+h$。四组仍各减自己的乘积均值。

两份配对如无公共素数，条件于 t 的期望为零，因为每份内部两组独立且都居中。其余相等图样只会跨份共享，任何素数出现至多两次。若展开项对某重复素数用了均值，则如上额外省 $1/L$，求和 $\le\mathcal L L$。否则指定一个共用素数 u，它对第一份某个 $v+e$ 与第二份某个 $v'+e'$ 的要求必须相容，$e,e'\in\{0,h\}$。固定 u、v，$v'+e'$ 要命中指定的右端余类（计入 $2de,2de'$ 的差），至多 $A_u^{+,*}(t)$ 次。合计全部 v、$v'$、素数及图样，得一致界

$$\langle G_h^2\rangle\le \mathcal L\left(L+ L^{-1}\cdot 2L\sum_u\mathbb E_t A_u^{+,*}\right)+o_n(1)\le\mathcal L L^2 H^{-1/4}+o_n(1).$$

开平方，合计 h，代入 (4) 得 $\le\mathcal L H^{-1/8}+o_n(1)$，趋零。由 $\mu_v=1+o(1)$ 可替换原权。对 d 求平均，§1 的无权正下界与 (1) 在 k 充分大时矛盾。至此得到 **(P) 的自然语言候选证明**，没有要求不同分段的斜率相关或集中。

**边界。** 依赖相同 a 来令相同 R 的所有窗口共用有界容量。若仅有 $a_s\to a$，即使固定窗口长度，未重设线性项时误差也可乘上 n；可以在短块重设线性项后再用 (P)。任意分散的曲率尚未处理。未得到原题结论。

## 4. 复查

[旧跨段结论](../cross_bands.md)允许任意斜率，但要求段内每点命中；[旧移位定理](../shift_review.md)允许掩码但限制斜率余数。(P) 同时放开这两点。参数的顺序是 $\delta,B$，然后由保留点得 $C,\eta$，再取 $D,K,k$，最后才有 L，所有涉及阶梯边界的误差均先固定 L 令 n 趋于无穷。§2 的正号对应将 $z$ 换成 $z+2dv$；§3 中第二组右端比第一组大 $2dh$，故其测试余类须减 $2dh$。中心化分组在共同的 t 下有效；直接对含任意 I 的测试作周期平均会失效。未使用任何素数对分布定理。

根目录 `python3 -B -W error experiments/erdos357/focus/prime_check.py` 通过：`rotation tests 270270`，`residue signs 3816`，`four-group expansions 882`，`PRIME_CENTRES_OK`。分别检查任意移动标签下的首项轮换、两个符号的分数恒等式、四组展开与整周期直接平均的一致性。有限检查不覆盖渐近证明，尚未独审或形式化。
