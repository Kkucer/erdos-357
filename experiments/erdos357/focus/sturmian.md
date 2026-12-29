# 排除步值极限中正测范围的 Sturmian 编码

**候选定理。** 在[解析旋转分类](analytic_rotation.md)的短窗假设下，不能在正测集 D 上有 $0<\alpha=b/t<1$，$\nu_t$ 为转角 $\alpha$、区间长度 $\alpha$ 的旋转编码（Sturmian 步值集）。此处 $b>0$ 固定；区间起点任意。证明只用该文 (A4)，不依赖 (A1) 的分类或 Ramsey 引理。即使在某个[指数短窗](../exponential_short.md)宏观轮廓中步值集合具有相应的密度，也不意味着它的局部分布是本模型。

## 1. 窗口投影长度等于锯齿和的振幅乘尺度

把区间平移为 $[0,\alpha)$，用 Z 表示相位，$\theta=1/\alpha=t/b$。所占位置依次为 $l_i=\lceil(i-Z)/\alpha\rceil$，$i\in\mathbb Z$。取 $i=0,\ldots,v-1$，位置和 $W=vq+j$，将根移到 q，则目标余数为 j，相位为 $Z+q\alpha$。按 [投影 (A3)](analytic_rotation.md)，$a=0,M=1$，投影包含

$$ Z+\alpha W/v=(v-1)/2+\frac\alpha v\sum_{i=0}^{v-1}\{Z/\alpha-i\theta\}\pmod1.$$

只需避开端点。令 $f_v(x)=\sum_{i=0}^{v-1}(\{x-i\theta\}-1/2)$。其图像斜率 v，仅有向下跳跃；绕圆从接近最低值到接近最高值必连续向上经过中间每个高度，去掉有限切点最多丢有限个高度。因 $\alpha<1$，投影长度至少 $\alpha\operatorname{osc}(f_v)/v$，其中振幅取本性上确界减本性下确界。只用下界。可缩小 D 使 $\alpha$ 有正下界，$D'=D/b$ 有界。由 (A4) 得

$$ \sum_{v\in[L,2L]\cap\mathbb P}\int_{D'}\operatorname{osc}(f_v)\,d\theta\ll L.\tag{W1}$$

## 2. 对任意正测集的平均振幅超过任意常数倍对数

将证明对任何有界可测 $D'$，$|D'|>0$，有

$$ \lim_{v\to\infty}\frac1{\log v}\int_{D'}\operatorname{osc}(f_v)\,d\theta=+\infty.\tag{W2}$$

这里 v 取任意整数。取固定大常数 $K\ge100$，$H>2K$ 先固定后任意增大。对给定 $\theta$ 选全部整数 $1\le q\le\sqrt v$ 满足

$$ (p,q)=1,\qquad 1/(Hq)\le |e_q|=|q\theta-p|\le1/(Kq),\qquad |\sin(\pi v q\theta)|\ge1/2.$$

令 $A_q=1/(q|e_q|)$。若 $q<r$ 都入选，$1\le r|e_q|+q|e_r|$ 给 $r/q\ge(1-1/K)A_q\ge K-1$，且 $|e_r|/|e_q|\le1/(K-1)$。故频率递增和误差递减都按大固定比率分离。

对非零整数 m，几何和给

$$ |\widehat f_v(m)|=\frac{|\sin(\pi v m\theta)|}{2\pi |m|\,|\sin(\pi m\theta)|}.$$

忽略零测的有理 $\theta$。单频 q 的系数模至少 $A_q/(4\pi^2)$。取 Riesz 积 $P(x)=\prod_q(1+\cos(2\pi qx+\phi_q))$，相位使各单频对 $\int f_vP$ 贡献正的系数模。无非平凡的带符号子和为零，故 $P\ge0,\int P=1$。多频项 $m=\sum\pm q$，最小、最大出现的频率记为 $q_i,q_j$，按选中次序编号。则 $|m|\ge q_j/2$，$\|m\theta\|\ge |e_{q_i}|/2$（误差绝对值之和小于 $1/2$）。故系数模至多 $A_{q_i}(q_i/q_j)/\pi$。给定 i,j，所有这类项在积中的权重模之和为 $2^{j-i-1}$：两端各必须取正或负频率，内部可取常数项。累加至多

$$ \frac1{\pi(K-3)}\sum_i A_{q_i}.$$

因此 $\operatorname{osc}(f_v)\ge\int f_v P\gg\sum_q A_q$，常数与 H 无关。这里用 $\int f_v=0$。

## 3. 积分与量词

对每个完整二进段 $Q\le q<2Q\le\sqrt v$，令 $B_Q(\theta)$ 为该段所选 $A_q$ 的和，至多 H，因为最多一个入选。对任意固定有界区间 I，先只计正误差且中心 $p/q$ 在 I 的中间一半内的既约分数。充分大 Q 时这些分数有 $\gg |I|Q^2$ 个，常数绝对：按 q 用 Möbius 反演得 $|I|\varphi(q)/2+O(\tau(q))$，再用 $\sum_{q\le X}\varphi(q)\sim3X^2/\pi^2$ 和 $\sum_{q\le X}\tau(q)\ll X\log X$。不同分数的小区间不重叠。每一个在 I 上贡献至少

$$ \frac1q\int_{1/(Hq)}^{1/(Kq)}[|\sin(\pi v e)|\ge1/2]\frac{de}{q e}\gg \frac{\log(H/K)}{q^2}.$$

确实下限乘 v 至少 $\sqrt v/H$，完整周期上合格比例为 $2/3$，权的相对变化趋零，边界损失 $O(H/\sqrt v)$。因此 $\int_I B_Q\gg |I|\log(H/K)$，固定 H 后对所有充分大 Q 和 $v\ge4Q^2$ 一致。

用有限个不交有界区间的并逼近 $D'$，对称差小于 $c|D'|\log(H/K)/H$，其中 c 是充分小的绝对常数。因 $B_Q\le H$，故 $\int_{D'}B_Q\gg |D'|\log(H/K)$，起始 Q 可依赖 H 和逼近。合计 $\gg\log v$ 段得 (W2)，先令 v 增长，再令 H 任意大。由素数定理，(W2) 与 (W1) 矛盾。

**首缺。** 若编码区间长度不等于转角，多数情况下 $l_i$ 不再是单一取整式；若限制一个短窗中所有步出现相同局部噪声，投影也未必包含整个振幅区间。尚不能从原列推出上述模型。未独审或形式化。
