# §206 C｜纯指数稀疏参数：同时推迟所有固定比值的首次碰撞

**[受限模型，候选自然语言证明，待独立复核]** 本轮只研究 [精确回归](../../../exp_return.md) 的纯指数前缀。和 [§202 C §5](../../r201/C/proof.md#L101) 相比，回避从一个指定比例扩大到同一子列上的**每个固定有理比例**，含全部整数倍、奇偶两类、互为幂的比值；还能使所有可行固定比值的首次实际碰撞集中在同一窄带。不对 D 作密度估计或指数和平均。沿起点 x 的等分布仅用于将指定回归落实成整数等和。未读本批其他组稿件，未运行构建。

## 1. 量词与结论

整数 D，$m=\lfloor D/10\rfloor,n=12D,F(x)=10D^2(e^{x/D}-1),S_i=\lfloor F(i)+1/2\rfloor$。用 $U_t(x)=F(x+t)-F(x),W_t(x)=S_{x+t}-S_x$。$10D\le F'\le(100/9)D,F''\ge10$，故取整后的步在 $[1,n]$ 内严格递增，最终 $m\ge n/130$。记
$$R_D(t,u)=D\log\frac{e^{t/D}-1}{e^{u/D}-1},\qquad \|y\|=\operatorname{dist}(y,\mathbb Z).$$

**命题 C206。** 固定整数 $L\ge 6,A\ge1$、实数 $C\ge1,\varepsilon>0$。有任意大的整数 $D\equiv1\pmod A$，满足旧素数筛 (P)：对每个素数 $s\le L$，$\|(D-1)\log s\|<1/(100L\log_2 L)$，并且同时有：

1. 对每个既约 $1<p/q<5/4,\ p\le L$ 及每个整数 $k\ge1$，若 $t=pk\le C\sqrt D,u=qk$，则
   $$t\|R_D(t,u)\|>1/4.\tag{C1}$$
   因而任意可行起点都无实际碰撞。
2. 对每个既约 $1<p/q<e^{1/10},\ p\le L$，另有整数 $k\ge1,t=pk,u=qk$ 满足
   $$C^2<t^2/D<C^2+55L,\qquad t\|R_D(t,u)\|<\varepsilon.\tag{C2}$$
   取最近整数 $j$，有至少 $c_{p/q}D$ 个起点 x 满足 $W_t(x)=W_u(x+j)$，每对内部不交，$c_{p/q}>0$。不同见证间不要求不交。

例如逐级 $L\to\infty,A=100L^3,C=L^2,\varepsilon=1/L$，选 D 严增。令 $T_{p/q}(D)$ 为该比值所有实际碰撞中最小的长窗长度，若没有则取无穷。**在同一子列上**，对每个固定既约 $1<p/q<e^{1/10}$ 最终有
$$L^2<T_{p/q}(D)/\sqrt D<L^2+28/L.\tag{C3}$$
右边来自 $\sqrt{C^2+55L}-C<55L/(2C)$。任给 $W(D)\to\infty$，还可要求上端 $<W(D)$。固定比值 $>e^{1/10}$ 最终不可能等和，因为最大最小步之比至多 $e^{1/10}+O(1/D)$，等号比值不是有理数。故这包括所有可能的固定比值。此处 L 是阶段参数，**不声称** $L\gg\log D$。若 $t\le C\sqrt D$ 仍有碰撞，其约分后分子必大于 L；没有排除这一族。

## 2. 必要的根式和奇偶层

以下每个阶段固定 $L,A,C,\varepsilon$。对候选既约比 $p/q$ 设
$$h=p-q,\quad \alpha=\log(p/q),\quad v=\{D\alpha\},\quad B=(p^2-q^2)/24,\quad \beta=B/p^2.$$
在 (P) 下按重数拆素因子，$|v-\alpha|<1/(50L)$，因 $\alpha\ge1/p$ 且 $\alpha<\log(5/4)$ 无绕回。故 $.98/p\le v<.23$。长窗若与短窗等和，其起点更早，写短窗起点为 $x+j$。两实和各至少 $10Du$，真实和与实和相差严格小于 1，$U_u(x+j)/U_t(x)=e^{(j-R_D)/D}$，故实际碰撞必有
$$|j-R_D|<1/(5u),\qquad t|j-R_D|<1/4.\tag{C4}$$
该必要条件覆盖重叠窗在内的所有可行移位。对 $k=O_{L,C}(\sqrt D)$，由 $\log(\sinh y/y)=y^2/6+O(y^4)$ 一致有
$$R_D=\lfloor D\alpha\rfloor+v+hk/2+Bk^2/D+O_{L,C}(D^{-1}).\tag{C5}$$
若 (C1) 失败，取最近整数 j，令 $w=j-\lfloor D\alpha\rfloor-hk/2$。h 偶时 $w\in\mathbb Z$；h 奇时 $w\in\tfrac12\mathbb Z$ 且 $2w\equiv k\pmod2$。此时
$$|v+Bk^2/D-w|\le1/(4pk)+O_{L,C}(D^{-1}).$$
$v\ge.98/p$ 排除 $w\le0$，$w\ge1/2,v<.23,p\ge6$ 迫使 $k\gg_{L,C}\sqrt D$，故 $w\le\beta C^2+.23+o(1)$。以下只需收录每个比值的有限个正层
$$w\le\beta C^2+1/3,\qquad w\in\begin{cases}\mathbb Z,&h\text{ 偶},\\ \tfrac12\mathbb Z,&h\text{ 奇}.\end{cases}\tag{C6}$$
对这些层记 $z_{p,q,w}=\sqrt{D(w-v)/B}$。相减平方先得 $k-z=O_{L,C}(1)$，代回得
$$t(R_D-j)=2p(w-v)(k-z)+O_{L,C}(D^{-1/2}).\tag{C7}$$
因此失败会要求 $|k-z|\le 1/(8p(w-v))+o(1)<1/(2q)$。我们将对 (C6) 全部要求 $\|z\|>1/(2q)$，甚至不必利用 k 的奇偶性。

## 3. 幂比值共用根式；设置回避和命中目标

将既约比唯一写作 $(P/Q)^a$，其中 $P>Q$ 互素，素数赋值向量 $b=(\operatorname{ord}_s(P/Q))_{s\le L}$ 的非零分量最大公因数为 1，$a\ge1$。这里 $P/Q<5/4$，所以 $Q\ge5$。令 $v_0=\{D\log(P/Q)\}$。筛下 $v=a v_0$：两者按素数分解取同一组小偏差，乘 a 后对应 p,q 的总偏差仍小于 $1/(50L)$。令 $r=w/a$，则
$$z_{p,q,w}=c_a\sqrt{D(r-v_0)},\qquad c_a=\sqrt{a/B},\quad p=P^a,q=Q^a.\tag{C8}$$
按 $(b,r)$ 分组。同组同一 a 只有一个 w。**不能把同组各相位当成独立坐标。**

对每个需命中的 a，另选一层
$$w=a\left(\left\lfloor(\beta C^2+1/4)/a\right\rfloor+1\right)+\xi,\qquad
\xi=\begin{cases}1,&P-Q\text{ 偶},\\1/2,&P-Q\text{ 奇}.\end{cases}\tag{C9}$$
于是 $3/4<w-\beta C^2\le a+5/4$，且要求 k 为偶数（第一支）或奇数（第二支）即可令 $hk/2+w$ 整数。因 $p-q\ge a$，$\beta\ge a/(24p)$，故
$$C^2<(w-v)/\beta\le C^2+54L.$$
对这个目标层，要求 z 模 2 落在相应奇偶整数的充分小开邻域。选该奇偶整数 k，有 $k-z=O(1)$，故 $t^2/D=(w-v)/\beta+o(1)$。按 (C7) 使 $t|R_D-j|<\min(\varepsilon,1/100)$ 即可，其中 $j=\lfloor D\alpha\rfloor+hk/2+w$。例如要求 $|k-z|<\min(\varepsilon,1/100)/(4pw)$。

**目标组无冲突。** 第一支 $w/a$ 的既约分母为 a；第二支 $2w/a$ 的既约分母为 a。所有幂次的 h 奇偶性相同。因此同一目标组不可能来自两个不同目标，也不可能有更小幂次的允许层。更大幂次 $a'>a$ 有 $\beta_{a'}/a'<\beta_a/a$，因为 $(1-e^{-cx})/x$ 对 $c,x>0$ 严格递减。若同组，则 $w'=a'w/a>\beta_{a'}C^2+3/4$，不在 (C6)。本幂次也不在 (C6)。

**其余组可以同时回避。** 在每个组 g 内，将有限个 $c_a/2$ 的有理线性张成空间取基，再把基向量除以公共分母，得有理线性无关的实数 $d_{g,i}$，使 $c_a/2=\sum_i m_{a,i}d_{g,i}$，$m_{a,i}$ 为整数且该行非零。令
$$Y_{g,i}=d_{g,i}\sqrt{D(r-v_0)}\pmod1.$$
若在此组的坐标环面上取 Haar 测度，$z/2=\sum_i m_{a,i}Y_{g,i}\pmod1$ 均匀，所以 $\|z\|\le1/(2q)$ 的测度为 $1/q$。坏集合并的测度至多 $\sum_{a\ge1}Q^{-a}=1/(Q-1)<1$。因此有非空开集使组内全部回避。目标组只有一个要求，非零整数行到圆周满射，也有非空开集。这里用体积只证明**目标开集非空**，没有给 D 赋概率。余下要在同一 D 上实现这些开集的乘积。

## 4. 无需 D 平均的有限维访问引理

**引理。** 对上面有限组及每组有理线性无关的 $d_{g,i}$，向量 $(Y_{g,i})$ 在满足 (P)、$D\equiv1\pmod A$ 的任意大 D 上访问每个非空开集。证明只用定性稠密、紧致性和一个高阶 Taylor 展开。关键是容许同时逼近素数对数的方向退化，另用起始平移选择一般位置。

**一般位置。** 记 $d=\pi(L),\lambda=(\log s)_{s\le L,\ s\text{ 素}}$。用实向量 $\theta$ 作 $D\lambda$ 模 1 在 $\lambda$ 附近的提升，在足够小的开盒 U 内 (P) 严格成立，$v_0=b\cdot\theta$，全部 $r-b\cdot\theta>0$。选 $\theta_*\in U$，使所有
$$d_{g,i}\sqrt{r-b\cdot\theta_*}\tag{C10}$$
在有理数上线性无关。理由：各组的正仿射式两两不成比例，因 b 是定向本原整数向量。过 U 内一点 $\theta_0$ 选方向 u，使各 $(b\cdot u)/(r-b\cdot\theta_0)$ 互异（只需避开有限个真超平面）。沿直线展开平方根，前 G 项的 Vandermonde 行列式非零，G 为组数。因此各组根式作为函数线性无关。组内基又有理线性无关，任一非零整数关系只在无内点的闭零集成立。用 Baire 避开可数个零集即得。此步不要求不同对数之间有代数独立性。

**长进程及局部取样。** $1,A\log s$ 在有理数上线性无关（整数关系指数化并用 e 超越及素因子唯一分解）。由 Kronecker 稠密性，取 $D_0\equiv1\pmod A$ 正整数使 $D_0\lambda$ 的提升 $\theta_H\to\theta_*$；可令 $D_0=o(H)$，例如每次先选 $D_0$ 再取任意更大的整数 H 使 $H\ge D_0^2$，并令 H 严增到无穷。由同时 Dirichlet 鸽巢取
$$1\le h_H\le H^d,\qquad A h_H\lambda\equiv\zeta_H/H\pmod1,\qquad |\zeta_H|_\infty\le1.$$
抽子列 $\zeta_H\to\zeta$，允许零向量。沿 $D=D_0+A h_H n'$，令 $s=n'/H,\ W_H=\sqrt{A h_H H}$，则 $W_H\to\infty,W_H\le\sqrt A H^{(d+1)/2}$。在充分小的固定 $0<s<s_0$ 上，$\theta_H+s\zeta_H\in U$，向量 Y 等于下式模 1：
$$W_H f_H(s),\quad f_{H,g,i}(s)=d_{g,i}\sqrt{(s+D_0/W_H^2)(r-b\cdot(\theta_H+s\zeta_H))}.$$
在该开区间的每个紧子区间上连同各固定阶导数收敛到
$$f_{g,i}(s)=d_{g,i}\sqrt{s(r-b\cdot(\theta_*+s\zeta))}.$$
任取整数 $J>(d+1)/2$。任何非零整数向量与 f 的内积在 $s\downarrow0$ 时按 (C10) 有非零 $\sqrt s$ 首项，故不可能为次数小于 J 的多项式。由解析性可选同一个 $s_*\in(0,s_0)$ 使 $f^{(J)}(s_*)$ 的分量有理线性无关。再取 $\rho>0$ 使
$$\omega=\rho^J f^{(J)}(s_*)/J!$$
与 1 一起有理线性无关，只需避开可数个值。

令 $n_0=\lfloor Hs_*\rfloor,\ B_H=\lfloor\rho H W_H^{-1/J}\rfloor$。由 J 的严格选择，$B_H\to\infty$。对每个**固定**非负整数 l，取 $n'=n_0+B_H l$。Taylor 展开
$$W_H f_H(n'/H)=\sum_{j=0}^J a_{H,j} l^j+o_l(1),\qquad a_{H,J}\to\omega.$$
余项为 $O_l(W_H(B_H/H)^{J+1})=o_l(1)$。对所有低阶向量系数模 1 同时取收敛子列，得极限多项式 $P(l)$，最高系数为 $\omega$。下面的拓扑事实给某个固定 l 使 $P(l)$ 落入第 3 节的目标开集。沿这条子列最终同一 l 即可，$D\sim s_*W_H^2\to\infty$。这一步不需要对 l 或 D 的和估计。

**所用拓扑事实的证明。** 若 $1,\omega_1,\ldots,\omega_N$ 有理线性无关，则以 $\omega$ 为最高系数的 J 次向量多项式模 1 在非负整数上稠密。用逐阶前向差分、从 $J-1$ 阶至零阶作状态，迭代为环面上的
$$T(x_1,\ldots,x_J)=(x_1+J!\omega,x_2+x_1,\ldots,x_J+x_{J-1}),\qquad x_i\in\mathbb T^N.$$
证明该变换极小。首层由 Kronecker；归纳设前 $J-1$ 层极小。取非空极小紧不变子集 M，其底投影为全底。末坐标平移与 T 交换，所以平移后的 M 若交 M 则等于 M。故每条纤维恰为同一闭子群 K（保持 M 的末坐标平移）的一个陪集。若 K 真，取非零整数向量 h 使字符 $e(h\cdot x_J)$ 在 K 上为 1（闭子群的字符分离，亦可用 K 的 Haar 测度和 Fourier 唯一性）。此字符在每条纤维常值，因紧到 Hausdorff 的满射是商映射，在底上诱导连续函数 g，满足
$$g(T_{\rm base}x)/g(x)=e(h\cdot x_{J-1}).$$
左边对底的最后一个坐标块每条坐标圈的绕数为零，因为底变换将这些圈送到同向平移的圈，右边的绕数向量为 h，矛盾。因此 K 为全环面，M 就是全空间。每条正向轨道的极限集非空紧不变，故正向也稠密。取末坐标即得所需事实。整个证明无 D 平均。

## 5. 实际取整、窗口范围及线性见证

对 (C9) 选出的 k 和整数 j，$j=\alpha D+hk/2+w-v$，$t,u=O_{L,C}(\sqrt D)$，$j/D\to\alpha\in(0,.1)$。故 $j>t$，取 $\gamma=(.1-\alpha)/2>0$，则 $0\le x\le\gamma D$ 的所有整数起点最终满足 $x+t<x+j<x+j+u\le m$。由于 $t|R_D-j|<1/100$，j 确为最近整数。令 $d(x)=U_u(x+j)-U_t(x)$，则
$$|d(x)|=U_t(x)|e^{(j-R_D)/D}-1|<.12,$$
用 $U_t(x)\le(100/9)Dt$。以下核查三个真实端点，避免将第四相位独立化。

固定任意非零整数频率 $(H_0,H_t,H_j)$。$F(x),F(x+t),F(x+j)$ 的组合除常数外为 $10D^2 e^{x/D}Z$，其中 $r_0=p/q$，
$$Z=H_0+H_t e^{pk/D}+r_0H_j e^{(hk/2+w-v)/D}.$$
若常数项非零，$|Z|\asymp1$；否则看 $k/D$ 的系数 $pH_t+r_0H_jh/2$，非零时 $|Z|\asymp D^{-1/2}$。若亦消失，$H_t\ne0,r_0H_j=-2pH_t/h$，用 $w-v=B k^2/D+O(D^{-1/2})$ 得
$$Z=pH_t\left(p/2-h/4-2B/h\right)k^2/D^2+O(D^{-3/2})
=\frac{p(p+q)}6 H_t k^2/D^2+O(D^{-3/2}).$$
故最后情形 $|Z|\asymp D^{-1}$。后两种情形在 x 上用二阶导检验得归一化和 $O(\sqrt{|Z|}+1/(D\sqrt{|Z|}))=o(1)$；第一种先对每个固定正步作差，二阶导量级 $D^{-1}$，再用 van der Corput 差分判据。于是沿这些 D，三个居中余差 $e_i=F(i)-S_i\in[-1/2,1/2)$ 在该起点段联合均匀。

令三个余差 $e_x,e_{x+t},e_{x+j}$ 各自绝对值 $<.1$，则 $|d(x)+e_{x+t}+e_{x+j}-e_x|<.42$。由最近整数定义，第四端恰有 $S_{x+j+u}=S_{x+t}+S_{x+j}-S_x$。上述盒的体积为 $.008$，故可取 $c_{p/q}=.004\gamma$。每阶段只有有限个比值，统一取足够大的 D 即可。此段 x 平均不涉及参数 D 的平均。结合 (C4) 完成 C206。

## 6. 反检、边界和下一步

* **旧障碍。** 对各比例分别应用 §202 只给各自的正比例回避，有限交可能为空；把各比例根式直接宣称联合独立也不可靠，例如 $21/20$ 的 $w=1$ 与 $441/400$ 的 $w=2$ 有同一个 $r=1$。本证改用同组整数行和不同组的一般位置，并用 (C9) 防止指定命中层与回避层冲突。退化逼近方向 $\zeta=0$ 仍由 $\sqrt s$ 首项处理。
* **小规模算术复核。** 下列脚本在根目录用 `python3 -I -B -` 接标准输入；逐级生成幂，比值筛选的浮点对数只用于这项检查，证明不依赖它。$L=1024$ 得 `63793 30355 28 12`，依次为回避比、目标比、目标外的更高幂检查次数、目标中非本原幂次数。未用巨大 D 的浮点取整试验充当存在证明。

```python
from math import gcd,log
from fractions import Fraction as F
L=1024
seen=set(); targets=set(); higher=0; powers=0
for p in range(2,L+1):
    for q in range(4*p//5+1,p):
        if gcd(p,q)>1 or (p,q) in seen: continue
        a=1
        while p**a<=L and 4*p**a<5*q**a:
            P,Q=p**a,q**a; seen.add((P,Q)); beta=F(P**2-Q**2,24*P**2)
            if a*log(p/q)<.1:
                w=a*(int((beta*L**4+F(1,4))/a)+1)+(F(1,2) if (p-q)%2 else 1)
                assert F(3,4)<w-beta*L**4<=a+F(5,4) and (w-beta*L**4)/beta<=54*L
                key=(p,q,w/a); assert key not in targets; targets.add(key)
                for b in range(1,a): assert (2*b*w/a if (p-q)%2 else b*w/a).denominator!=1
                b=a+1
                while p**b<=L and 4*p**b<5*q**b:
                    higher+=1
                    assert F(p**(2*b)-q**(2*b),24*b*p**(2*b))<beta/a
                    b+=1
                powers+=int(a>1)
            a+=1
print(len(seen),len(targets),higher,powers)
```

**首缺。** 这排除了用固定有限个比值、甚至任一给定的固定平方根倍数在这些比值上逐 D 强迫碰撞的策略。构造本身在窄带有实际碰撞，无法作为原题反例。没有得到任一大 D 都必碰撞，也没有排除子列中更早的、约分分子随 D 无界的见证。定性访问引理不给 L 与 D 的有效下界关系，不能据此取 $L=D^\eta$ 或 $L\asymp\log D$。下一步应单独处理约分后分子无界的邻比族，例如 $t=u+1$，此时无 k 倍数自由；先反检在 (P) 下 $L<u\le\sqrt D$ 的相位间隙，不能把本文固定维的一般位置结论直接放大到该族。未作 Lean 形式化。
