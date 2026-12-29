# 按小差集大小求和：双向能量的指数改进

**有限候选引理 (W25)。** [W23](energy_triangle.md) 的指数 $1/1000$ 可改成任意固定 $0<\kappa<1/18$。下面给不依赖 W11 的证明。关键在于取出的集合很小时，其差集的上界也随之降低。

## 1. 四步路径提取

在一条有向对角线的一个奇偶组上，设剩余点集的加法能量超过 $M^{3-\kappa}$。令 $L=\log(2M)$。按差的重数二进分层，某层 D 的重数在 $[r,2r)$，边数为 E（两份点集按差属于 D 相连），满足

$$ Er\gg M^{3-\kappa}/L,\qquad |D|\le E/r,\qquad E\gg M^{2-\kappa}/L. $$

两部各补孤点到 $N=2M$ 个，取右侧随机一点的左邻域 U。写 $b_*=E/N$，称原图左侧两点的共同邻居数小于 $T=b_*^2/(1000N)$ 的有序对为坏对。U 中坏对数 Z 满足 $\mathbb EZ\le N^2 T/N=b_*^2/1000$。有 $\mathbb E|U|=b_*$，故可选 $|U|-100 Z/b_*\ge0.9b_*$。于是 $|U|\ge0.9b_*$，$Z\le |U|^2/90$。删去 U 中参与超过 $|U|/4$ 个坏对的第一分量，保留 B，$b=|B|\gg b_*$。

任意 $x,y\in B$ 在 U 中至少有 $|U|/2$ 个 z 使 $(x,z),(z,y)$ 均好（坏关系对称）。故有 $\gg b T^2$ 条从 x 到 y 的四边游走。给定 x，沿途四个有向边差唯一恢复游走，交替和为 $x-y$。每个 B 中差选一对代表，再计 $D^4$，得

$$ D_B:=|B-B|\ll\frac{(E/r)^4}{bT^2}\ll\frac{M^6}{b r^4}\ll M^{4\kappa-2} L^4 b^3.\tag{1} $$

最后一步用 $r\gg M^{3-\kappa}/(EL)$ 和 $E\ll bM$。此处不把 b 换回 M。

每个有向对角线反复提取，直至两个奇偶组的能量均达到所需上界。取出的编号集合大小 $O(M^\kappa L)$，因为每次 $b\gg M^{1-\kappa}/L$。由 $\sum b\ll M$ 及 Hölder，单条有向对角线上

$$ \sum_B D_B^{1/5}\ll M^{(4\kappa-2)/5} L^{4/5}\sum_B b^{3/5}
\ll M^{(1+6\kappa)/5}L^{6/5}.\tag{2} $$

## 2. 三个指定编号的共同截面

固定三条有向对角线 $r,s,s-r$，$r,s,s-r\ne0$，及各自一个取出的编号。沿用 [W23 §2](energy_triangle.md) 的 F 和 X,Y,Z,W，三个差集大小上界依次为 $D_1,D_2,D_3$，对应 $(X,Y),(X,Z),(W,Z)$。令 $f=|F|$。断言

$$ f^5\ll_\lambda M D_1 D_2 D_3.\tag{3} $$

只看 $f\ge100$。在 $F^2$ 中删去那些 $\Delta X$ 能对应超过 $10D_2/f$ 种 $\Delta Z$ 的对。这样的 $\Delta X$ 不足 $f/10$ 种，每种由 X 单射至多 f 对。同样沿 $\Delta Z\mapsto\Delta W$，阈值 $10D_3/f$，再删至多 $f^2/10$ 对。最后删 $|\Delta W|<f/10$，至多 $(f/5+1)f$ 对。剩下 $\gg f^2$ 对。先选 $(\Delta X,\Delta Y)$，再沿两条边选择，得 $(\Delta W,\Delta Y)$ 至多 $100D_1D_2D_3/f^2$ 种。按 [W23 §3](energy_triangle.md) 的倒数差导数下界，每种重数 $O_\lambda(M/f)$，因 $|\Delta W|/M\ge f/(10M)$。相乘给出 (3)。

## 3. 求和与平移指数

按三条对角线中的两个自由位移求和，再分别按三个编号求和。由 (2)–(3)，被取出的传递三角形总数至多

$$ O_\lambda\left(M^{2+1/5+3(1+6\kappa)/5}L^{18/5}\right)=o(M^3) $$

因为 $18\kappa<1$。故 [W23 §2](energy_triangle.md) 的竞赛图计数给正比例两方向都可保留的箱对。没有把三个编号按最坏情形各付一次 $M^\kappa$。

**应用 (W26)。** 在 [W24](two_axis_power.md) 中改用 $M=\lfloor n^{1/(2+\kappa)}\rfloor$。仍有 $M=o(n)$，所有固定秩移动在本箱及邻箱内。按 [W12](power_transfer.md) §§2–3，非零频率的四次迹归一化上界为

$$ O_{\delta,h}\left(|k'|^{-4}\left(M^{-\kappa}+\frac{M^2}{n|k'|}+\frac Mn+\frac{1+|k'|}n\right)\right),\quad 1\le|k'|\le\sqrt n. $$

故平移误差为 $O_{\delta,h,\kappa}((n/H)n^{-\kappa/(8+4\kappa)}\log(2n))$。因此 (W24) 含两轴分离与斜向分离的结论对**任意固定 $0<\xi<1/148$ 及 $n^{1-\xi}\le H\le\lambda n/2$** 成立：取 $\kappa<1/18$ 充分接近上端点。显式可取 $\kappa=1/19$、$\xi=1/160$，平移指数为 $1/156$。端点 $1/148$ 和固定正整数偏差均未得到。未独审或形式化。
