# §201 C｜纯指数：筛长到常数乘对数后的回归（独立候选，待复核）

**[受限模型，候选自然语言证明]** 以下沿 [指数短窗](../../../exponential_short.md)、[精确回归](../../../exp_return.md) 的原始尝试：$D$ 为正整数，$m=\lfloor D/10\rfloor,n=12D,F(x)=10D^2(e^{x/D}-1), S_i=\lfloor F(i)+1/2\rfloor,a_i=S_i-S_{i-1}$。这确为严格递增的 $[1,n]$ 整数步，$m\ge n/130$（充分大时），因为 $10D\le F'\le (100/9)D,F''\ge10$，取整改变一阶差至多 1、二阶差至多 2。研究是否能实现**所有**非空窗和互异。未用 (F)。

## 1. 量词和历史差异

令 $X\to\infty$，整数 $L\to\infty$，$L\le 10^{-3}\log X$。取 $\sqrt X\le D\le X$ 满足
$$\|(D-1)\log s\|\le w=1/(100L)\quad (1\le s\le L)\tag{S}$$
的全体整数 $\mathcal D$；可再加 $100L^3\mid D-1$。则对其中**相对比例趋于 1** 的 D，存在正整数 k 使 $t=43k,u=41k$，
$$L<t\le D^{2/3},\quad \|R_D(t,u)\|<1/(25t),\qquad R_D(t,u)=D\log\frac{e^{t/D}-1}{e^{u/D}-1}.$$
特别地有至少 $D/1000$ 对不同的实际等和窗，长度为 t,u，两窗不交。更精确地，对任意固定 $\varepsilon>0$ 可取 $c,C_\varepsilon>0$，限制 $c\sqrt D\le t\le C_\varepsilon\sqrt D$，命中比例下极限仍至少 $1-\varepsilon$。不主张同一固定上界覆盖相对密度 1。

旧 [单侧法 §4–5](../../../exp_avoid.md) 只到 $b\sqrt{\log X}/(\log\log X)^2$，其素数尺度若落在筛内，目标 (R) 本身失效。[§198 C](../../r198/C/report.md) 与 [§199 B](../../r198/B/review.md) 所述逐参数排除需形变，或缺更细的相位误差。本轮在**零形变**下固定筛内一个正号比值，令双曲正弦修正越过多个整数，逐层分别逼近共同倍数。用筛指示函数的有限指数和展开及带线性扭曲的两层差分估计，避免假定筛内独立。长度差 $2k$ 增长，故不落入 [固定差平方根窗](../../../exp_square.md) 的零密度结论。

## 2. 回归层与取整

设 $\alpha=\log(43/41)\in(0,1/20),v=\{D\alpha\}$。由 (S) 有 $|v-\alpha|\le2w$（充分大 L），故 $v$ 为小的固定正数附近。对固定整数 $l\ge1$ 令
$$z_l=\sqrt{D(l-v)/7},\qquad E_l=\{\|z_l\|<1/(4300l)\}.$$
若 $E_l$ 成立，取 $k$ 为 $z_l$ 的最近整数。由 $\log(\sinh y/y)=y^2/6+O(y^4)$，$t=43k,u=41k$ 给
$$R_D(t,u)=\lfloor D\alpha\rfloor+k+l+7(k^2-z_l^2)/D+O_l(D^{-1}).$$
因为 $(43^2-41^2)/24=7$，乘 t 后到该整数的距离至多 $86(l-v)/(4300l)+o_l(1)\le .02+o_l(1)$。故满足 [精确回归充分条件](../../../exp_return.md)；最近整数位移 $j\sim\alpha D$ 大于 t，两个实际窗口不交。以下仅对先固定的有限多个 l 同时作极限。

## 3. 筛指示的精确展开

有限区间 $1\le D\le X$ 上把函数写成 $\sum c_\nu e(\nu D)$，$e(x)=\exp(2\pi i x)$，实频率不限，称 $\sum|c_\nu|$ 为本次展开代价。加、乘代价分别至多相加、相乘。

**单区间。** 对任意实 $\beta$、任意圆弧 I（端点任意开闭），$1_{\{(D-1)\beta\}\in I}$ 代价 $O(\log(2X))$，一致于所有参数。取 $N=\lceil X\rceil$，Dirichlet 给既约 $a/b,1\le b\le N, |\beta-a/b|\le1/(bN)$。用 $a/b$ 替代时，模 b 的连续区间指示经乘 a 置换；离散傅里叶系数模至多 $\min(1,1/(2\min(j,b-j)))$（$j\ne0$），故代价 $O(\log(2b))$。仅距两端点 $\le1/b$ 的 $O(1)$ 个格点可能改值。各自对应一个剩余类，其指示代价 1。在该类内相位从固定格点按 $(D-1)(\beta-a/b)$ 单调走至多一周，真实指示是 $O(1)$ 个普通 D 区间在该类的限制。普通区间用模 $N+1$ 的展开即可，故结论成立。此论证不需对数的无理性度量。

**压缩合数约束。** 令 $y=\lfloor L^{2/3}\rfloor$，$x_s$ 为 $(D-1)\log s$ 的居中代表。先限制所有 $s\le y$ 及素数 $y<p\le L$ 各有 $|x_s|,|x_p|\le w$。分出 $x_1,\dots,x_y$ 的严格大小排列（$D>1$ 时不同，因非零整数次 e 的幂不是有理数）。每个排列只要 $y-1$ 个相邻比较，各为 $\{(D-1)\log(a/b)\}\in(0,1/2)$，因为已有限幅。对每个 $a\le y$ 或素数 $y<a\le L$，只检查 $1\le b\le\min(y,\lfloor L/a\rfloor)$ 中 $x_b$ 最小、最大两处的 $\|(D-1)\log(ab)\|\le w$。由于 $|x_a+x_b|\le2w<1/2$，两端保证全体。每个 $s\le L$ 确可写成这样的 ab：若有素因子 $>y$ 取它为 a；有素因子在 $[L^{1/3},L^{2/3}]$ 时取它；其余 $s>y$ 逐乘素因子直到首次达到 $L^{1/3}$，此时乘积 $<L^{2/3}$ 且余因子 $\le L^{2/3}$。小 s 直接取 $b=1$。

因此筛指示（无需包含 D 的范围，限定 $D>1$ 使用）代价至多
$$y!\,(C\log(2X))^{4y+3\pi(L)}\le X^{.004}.$$
最后用素数定理在 $L=\lfloor .001\log X\rfloor$ 上界全部参数；$\log(y!)=o(\log X)$，主指数至多 $(.003+o(1))\log X$。可选同余代价 1。另一方面 $|\mathcal D|\ge X^{.998}$：把不超过 X 的正整数 i 先限为 $100L^3$ 的倍数，再把 $i\log p\bmod1$（$p\le L$）各分 $\lceil100L\log_2 L\rceil$ 格，最大箱内用其余 i 减最小 i 再加 1 得到各不相同的 D；按素因子重数即有 (S)，总箱数 $\le X^{.001+o(1)}$，删除 $D<\sqrt X$ 足够。此为绝对下界，无需每个二进区间都满足同一下界。

## 4. 两层相位的带扭曲和界

在 $[Y,2Y)$（可任截短）由 Dirichlet 取 $1\le Q\le\lfloor\sqrt Y\rfloor$，$|Q\alpha-P|\le1/\lfloor\sqrt Y\rfloor$，记 $\xi=Q\alpha-P$，$r=Y|\xi|/Q$。对每层 l 要求
$$r\notin[l/4,4l].\tag{A}$$
固定一层或两个不同层，各配非零整数 $h_l$。满足 (A) 时，对任意实频率 $\nu$，有
$$\left|\sum_{D\in[Y,2Y),\ |v-\alpha|\le2w} e\left(\nu D+\sum_l h_l z_l\right)\right|\ll_{l,h}Y^{11/12}.\tag{B}$$
这里 $Y,L$ 充分大，且先固定频率向量 h。此处仅限制 v，尚未乘 (S)。

按剩余类令 $D=D_0+Qj$，$d=D/Y$，$H=\min(Y/Q,1/|\xi|)\gg\sqrt Y$。在每类中 $v=\{D_0\alpha+j\xi\}$，分成 $O(1+Y|\xi|/Q)$ 个连续 j 区间使 $|v-\alpha|\le2w$ 且 v 无绕回。每段长 $O(H)$，总段数 $O(Y/H)$。在各段以 $j/H$ 为自变量，则 $(d,v)$ 沿方向 $(a,b)=(QH/Y,\xi H)$ 匀速移动，$a\ge0,\max(a,|b|)=1$，$|b|/a=r$。

去掉线性扭曲和因子 $\sqrt{Y/7}$，相位为 $\sum h_l f_l$，$f_l=\sqrt{d(l-v)}$。沿上述方向求导，
$$ f_l''=-\frac{(a(l-v)+bd)^2}{4[d(l-v)]^{3/2}},\qquad
\frac{f_l'''}{f_l''}=-\frac32\left(\frac a d-\frac b{l-v}\right).$$
在条件 (A) 的闭包（允许 $a=0$）上，$1\le d\le2,v=\alpha$ 时分子括号不为零：若 $|b|\le al/4$ 则 $|bd|\le al/2<a(l-\alpha)$，若 $|b|\ge4al$ 则反之。对两个不同层，$b\ne0$ 时两导数比不同，故组合的二阶、三阶导不同时为零。$b=0$ 时组合二阶导非零也成立：否则 $h_1\sqrt{l_1-\alpha}+h_2\sqrt{l_2-\alpha}=0$，平方将迫使 $l_1=l_2$ 或 $\alpha$ 有理，而 $\alpha$ 无理（e 超越）。单层只需二阶导。紧致性给两导数绝对值最大者统一正下界，且当 $|v-\alpha|\le2w$、L 充分大时保持。至四阶导数一致有界，按 $j/H$ 分成有界多段，使各段某一个阶数 $s\in\{2,3\}$ 的实际相位对 j 的 s 阶导数绝对值 $\asymp_{l,h}\sqrt Y/H^s$。

二阶导数检验除 H 后为 $O(Y^{1/4}/H+Y^{-1/4})$。三阶情形用 van der Corput 差分，步数 $R=\lfloor HY^{-1/6}\rfloor$；段比 R 短时可直接取平凡界，否则第 $1\le p\le R$ 个步差的二阶导绝对值 $\asymp p\sqrt Y/H^3$（三阶导同号）。故段和除 H 的模平方至多常数乘
$$R^{-1}+\frac1R\sum_{p\le R}\left(\sqrt{p\sqrt Y/H^3}+\sqrt{H/(p\sqrt Y)}\right)\ll Y^{-1/6}.$$
每段至多 $O(HY^{-1/12})$，相加即得 (B)。这一估计不能直接对任意多层的高阶联合频率照用；两层足够。

## 5. 回到筛内并累加各层

令 $\mu_l=2/(4300l)$。给定固定 $\varepsilon>0$，选两个各自有限的正整数区间 $A_1,A_2$，满足 $\min A_2>16\max A_1$，每个区间的 $M_i=\sum_{l\in A_i}\mu_l>1/\varepsilon$；可由调和级数发散做到。把 $[\sqrt X,X]$ 切成二进段，在每段至少一个区间 $A_i$ 的所有层满足 (A)，按此把 D 分两组，再与 $\mathcal D$ 相交得 $\mathcal D_i$（若两者均可，指定第一组）。

对 $A_i$ 的任一单层或不同两层的非零整频率向量，仅保留非零坐标。因 (S) 蕴含 (B) 的 v 限制，可在该限制下代入 §3 的精确筛展开。于是
$$\left|\sum_{D\in\mathcal D_i}e\left(\sum_l h_l z_l\right)\right|\ll_{l,h} X^{.004}\sum_Y Y^{11/12}=o(|\mathcal D|).$$
以总筛数归一化，任取矩形指示都可换成面积乘 $|\mathcal D_i|/|\mathcal D|$ 加 $o(1)$：例如沿任意子列再取两组占比收敛，正占比用 Weyl 判据，零占比直接估计。故对 $Z_i=\sum_{l\in A_i}1_{E_l}$，
$$\sum_{D\in\mathcal D_i}(Z_i-M_i)^2
=|\mathcal D_i|\sum_{l\in A_i}\mu_l(1-\mu_l)+o(|\mathcal D|).$$
除以 $M_i^2$ 再合并，未命中数至多 $\varepsilon|\mathcal D|+o(|\mathcal D|)$。先 X 后 $\varepsilon$；每次固定层集，其 k 满足 §2 的平方根界，最终给 §1。这里没有独立性假设，也不把极大但固定的层数当作随 X 增长的参数。

同理可将 (S) 整体改为更强的 $\|(D-1)\log p\|<1/(100L\log_2 L)$ 对全部素数 $p\le L$，仍可另加同余；筛展开只需 $\pi(L)$ 个因子，最大箱下界照旧。两个相对密度结论分别证明，不能互相直接推出。

## 6. [计算实验支持] 真实窗及剩余缺口

单例 $L=2,D=8000000574468001,l=10,k=106630282,j=381024525905119$，满足 (S) 和同余。虽 L 小，另有 $|v-\alpha|<2w$。$t=4585102126,u=4371841562$，$t|R_D-j|\approx .0170393$；前 256 个 x 有 178 个实际等和，首个为
$$ S_{4585102126}-S_0=S_{381024525905119+4371841562}-S_{381024525905119}=366808301535772138237093456.$$
此例通过在 $D=1+800(10^{13}+m)$ 顺序预筛 $\log 2,\alpha$、枚举 $1\le l\le150$ 找到；下列代码仅复算。Decimal 供相位数值检查；前缀取整和等和用整数 Taylor 上下界（$0\le i/D\le.1$，尾部小于首个遗漏项的两倍），包含实际整数证据。根目录运行：

```sh
python3 -I -B -W error - <<'PY'
from decimal import Decimal as A, getcontext
from math import factorial
getcontext().prec=75
D=8000000574468001; l=10; k=106630282; j=381024525905119
t=43*k; u=41*k; alpha=(A(43)/41).ln(); v=D*alpha%1
assert (D-1)%800==0 and abs((D-1)*A(2).ln()%1-1)<A('.005')
assert abs(v-alpha)<A('.01') and abs((D*(l-v)/7).sqrt()-k)*4300*l<1
r=D*(((A(t)/D).exp()-1)/((A(u)/D).exp()-1)).ln()
assert t*abs(r-j)<A('.04') and t**3<=D**2 and t<j
def S(i):
    assert 0<=i<=D//10
    b=D**25*factorial(25)
    a=sum(i**h*(b//(D**h*factorial(h))) for h in range(1,25))
    def rnd(x): return (10*D**2*x+b//2)//b
    assert rnd(a)==rnd(a+2*i**25)
    return rnd(a)
hits=[(x,S(x+t)-S(x)) for x in range(256) if S(x+t)-S(x)==S(x+j+u)-S(x+j)]
print(t*abs(r-j),len(hits),hits[0])
assert len(hits)==178 and hits[0]==(0,366808301535772138237093456)
PY
```

**首缺。** 相对零密度例外仍可无限；即使 (S) 与同余成立，也未排除专选某个 Dirichlet 回归参数。尤其没有覆盖按最小 q 选择 $D=1+100L^3q$、且只知 $\log D\le(1+o(1))L$ 的范围。固定层二阶矩没有逐 D 下界。下一步可检验随 D 增长的层集能否逐参数命中 $\|\sqrt{D(l-v)/7}\|<1/(4300l)$（先限 $l=o(D^{1/5})$ 使乘 t 的四次余项消失），或证明有参数回避此判据。无原题反例或一般上界；未做 Lean 形式化。
