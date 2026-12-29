# 指数短窗的步值极限：二阶斜移及精确投影

**受限模型，障碍。** 重查[题面](https://www.erdosproblems.com/357)和[讨论](https://www.erdosproblems.com/forum/discuss/357)。考虑[指数短窗构造](../exponential_short.md) $n=12D$，$F(i)=10D^2(e^{i/D}-1)$，$S_i=\lfloor F(i)+1/2\rfloor$，$0\le i\le\lfloor D/10\rfloor$。先允许 D 为任意趋于无穷的正整数。下文给出[宏观步值极限 (Q2)](ramsey_phase.md)的显式表达，解释为何[有限区间旋转的排除](smooth_rotation.md)没有覆盖此族。

## 1. 局部编码

在 $x/n=t$、$10<\kappa=12t<10e^{1/10}$ 处，条件步值过程如下：取 $(\beta,\eta)$ 在二维环面上均匀，令

$$ Q(i)=\eta+\frac\kappa2(i+\beta)^2,\qquad X(l)=1\iff l=\lfloor Q(i+1)\rfloor-\lfloor Q(i)\rfloor\text{ 对某个 }i\in\mathbb Z.\tag{K1}$$

改变 $\beta$ 的整数提升只重编号。域外几乎处处全零。证明：令 $r=D\log(x/(10D))$，$\beta=-r$，$\eta=F(r)-xr+1/2$。对 $|i-r|\le C$，有

$$ F(i)-xi+1/2=\eta+\kappa(i-r)^2/2+O_C(D^{-1}).$$

因为 x 是整数，取整后一步差正是步值减 x。固定观察半径只需固定 C，由实导数单调且二阶导数至少 10 得出。对 x 在任意内部固定比例区间，$(\beta,\eta)$ 模 1 联合等分布：$\eta'=\beta$，$\beta'=-D/x$，$\beta''=D/x^2\asymp 1/D$。非零 $\eta$ 频率用固定步差分后二阶导数检验，只有 $\beta$ 频率时直接二阶导数检验。按宏观区间逼近得联合极限；取整切面零测，Taylor 误差不影响极限。边界两点零测。步值根右移一格对应

$$ T(\beta,\eta)=(\beta-1/\kappa,\eta+\beta-1/(2\kappa)).\tag{K2}$$

这是把 Q 换成 $Q(i)-i$ 后配方所得。保持 Haar 测度。

## 2. 窗口事件投影

对[步值塔](value_spectrum.md)给定余数 $0\le j<v$，连续 v 点的位置和为 $\lfloor Q(i+v)\rfloor-\lfloor Q(i)\rfloor$。实差为 $v\kappa(i+\beta+v/2)$。故给定 $\beta,j$，命中概率（只平均 $\eta$）为

$$ P(H_v\mid\beta,j)=\big(1-v\kappa\|Y_v+v/2\|\big)_+,\qquad Y_v=\beta-j/(v\kappa).\tag{K3}$$

确实候选 i 至多一个，且起点实值的小数部分均匀。$Y_v$ 均匀，在共同 U 下每步减 $1/(v\kappa)$，包括余数回绕时。故该投影均值 $1/(v\kappa)$，二范数平方 $2/(3v\kappa)$。当 $1/\kappa$ 无理时，(K2) 中非零竖直频率的每个 Fourier 基向量在迭代下沿无限正交列移动（水平频率每步加竖直频率），故特征函数只依赖 $\beta$。且 $H_1$ 在竖直方向正交补的余量平方范数恰为 $1/(3\kappa)>0$。因而步值编码本身有非零绝对连续谱成分：每条双向移位链由 Fourier 变换表示为圆周上乘字符，任一向量的谱测度有密度。不能将此过程表示为紧交换群平移的可测因子。

这里的计算也适用于步值因子内部的谱投影。将编码的 $L^2$ 拉回后得到对双向平移封闭的子空间，保持每个频率的谱投影。特别 $H_1$ 在 $\beta$ 一次字符上的系数非零（由 (K3) 积分为 $-\kappa^{-1}(\sin(\pi/\kappa)/(\pi/\kappa))^2$），所以 $\beta$ 可从编码恢复，塔上 $Y_v$ 也是可测的。

## 3. 全部固定长度可以共存

均匀抽共同整数和值 y，各塔的根 $x_v=(y-j_v)/v$，只看 $y/(vD)$ 在上述内部区间的塔。对每个固定有限组，写 $B=-D\log(y/(10D))$，则

$$ -D\log(x_v/(10D))=B+D\log v+j_v D/y+O_v(1/D).$$

给定宏观 $y/D$，极限中 $\kappa_v=y/(vD)$，(K3) 的 $Y_v$ 因而为 $B+\chi(v)$ 模一，其中沿子列取 $D\log v\to\chi(v)$ 模一，B 取相应圆周极限坐标。各塔速度相同。任意两塔同时命中至少要求

$$ \|\chi(v)-\chi(u)+(v-u)/2\|\le 2D/y,$$

右侧记号表示宏观极限。取[指数短窗](../exponential_short.md)的 D 子列，则对全部固定 v 有 $\chi(v)=\log v$ 模一。若 $v>u$ 且两塔有效，$0<\log(v/u)<1/10$，左侧至少 $1/v$，右侧至多 $1/(5v)$。即便不知道两塔的竖直坐标怎样耦合，单看水平支撑就已分离。可数个有限组的判断一致，不能靠增加任意多个**固定**长度消除此例。

**边界。** 此族只保证指定短窗无冲突，长窗仍可能碰撞。若要从这条路线解决原题，需使用长度随 n 增长时的额外限制。上述极限计算为候选，未独审或形式化。
