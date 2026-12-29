# 稀疏素数扭曲在每一个大 D 上的立方根碰撞

**松弛相位的候选定理。** 用[扭曲模型](twisted_phase.md)的 $\Phi_D$。固定完全加性圆周函数 $\chi$，固定实数 b。设有正整数 M 以及素数集 S，$\sum_{p\in S}1/p<\infty$，使得

$$ \chi(A)=b\log A\pmod1\quad\text{只要 }A\equiv1\pmod M,\ p\nmid A\ (p\in S).\tag{V2}$$

这允许任意有限个素数的赋值扭曲、薄素数集上任意赋值扭曲、再加固定模数的 Dirichlet 特征标相位。固定参数不随 D 变。若 b 非零并存在正有理数 $P/Q$ 及实数 $1<R<e^{1/10}$ 满足

$$ \chi(P)-\chi(Q)+b\log(RQ/P)=0\pmod1,\tag{V3}$$

则对**每个**充分大整数 D，有 $t,u\asymp D^{1/3}$，$t/u\to R$，且

$$ t\|\Phi_D(t,u)\|\to0.\tag{V4}$$

只要 $\chi-b\log$ 的值群无限，必能取到这样的固定 P,Q,R：无限子群稠密，取值在 $-b\log R$ 扫过的任一短开弧即可。这一条件比[扭曲模型 §3](twisted_phase.md)多 (V2)，但无需分离对全部 D 同时成立，任意无穷子列亦排除。

## 1. 带筛选的直线逼近

令 $\lambda=P/(QR)>0$。选两个正整数 $A_0,B_0$，都满足 (V2) 的算术条件，使 $z=B_0-\lambda A_0$ 与 b 同号且非零。可取其中一个为 1，另一个任意大，因为这些整数有正密度，有限 CRT 后删去尾和即可。对每个固定 $\epsilon>0$，每个足够大的实数 H，存在满足同样算术条件的 A,B，使

$$ H<A<(1+\epsilon)H,\qquad |B-\lambda A-z|<\epsilon.\tag{V5}$$

可设 $\epsilon<1/4$。若 $\lambda=c/d$ 为正既约分数，只取 $A=A_0+dM n,B=B_0+cM n$。每个 $p\in S$ 至多禁两个 n 剩余类，且保留 n 为 0 的类，故有限筛密度有一致正下界（对 $p\ge3$ 用 $\prod(1-2/p)>0$，p 为 2 单独计）。对 $p>Y$ 的尾部，只数 $A,B\ll_{\epsilon,\lambda}H$ 中被这些 p 整除的整数，各自至多 $O(H\sum_{p>Y,p\in S}1/p)$，无需逐素数付边界误差。先选 Y，再令 H 增长，得断言。

若 $\lambda$ 无理，有限筛后以 $m=\mathrm{lcm}(M,\prod_{p\in S,p\le Y}p)$ 为周期，分别取所有合格的 A 类、B 类。对每对类，固定 A 类时，$\lambda A+z$ 模 m 均匀，故合格对数为 $2\epsilon^2 H/m^2+o_Y(H)$。合格类占比有固定正下界。因 $\epsilon<1/4$，每 A 至多一个 B，每 B 对应 $O_\lambda(1)$ 个 A。尾部同样可删去，得 (V5)。两支都可由逐级选 $\epsilon\downarrow0$ 得 $A/H\to1$ 且 $B-\lambda A\to z$，对所有充分大 H 选择，无须定量速率。

## 2. 取共同中心

令 $t=2PA,u=2QB$，则奇偶项为整数。由 (V2)、(V3)、(V5)，

$$ \chi(t)-\chi(u)\equiv -b\log\frac{B}{\lambda A}=-\frac{bz}{\lambda A}+o(1/A)\pmod1.$$

令 $K=(P^2-Q^2\lambda^2)/6>0$，$H=(bzD/(\lambda K))^{1/3}$。由 $t,u\asymp D^{1/3}$，修正为

$$ D[g(t/(2D))-g(u/(2D))]=K A^2/D+O(A/D+A^4/D^3).$$

因 $A/H\to1$，两项相消至 $o(1/A)$，得 (V4)。若 $b=0$，直接选两个固定相近且不同的合格整数 A,B（正密度保证），再取偶倍数 $t=2A,u=2B$ 即有 $t\|\Phi_D\|\to0$。

**限制。** 若只有固定有限阶扭曲，(V3) 可能失败，如 $b=1,\chi(n)=\log n$。更重要的是，实际 $\chi_D(n)=D\log n$ 的 b 可以是 D，参数不固定；若仅对固定 n 有子列极限 $\chi_D(n)\to\chi(n)$，不能把 (V2) 用在 $A,B\asymp D^{1/3}$ 上。此结果只在假定松弛模型时给出相位回归，不产生原题的合法反例或一般上界。未独审或形式化。
