# §203 第一阶段｜仅命题与定义，独立稿先落盘

统一定义依 [长期规则 §3](../../LONG_RUN_GOAL.md#L27)。每位先读分配的命题与必需的历史定义，独立推导写入自己目录的 `review.md` 第一部分；等下一次指令再读被审稿。下列均是候选。

## 主会话（交 D）

采用严格递增合法 $[n/2,n]$ 段，任意正整数 $n=o(X),X=o(n^2)$，$Q=X/n$。$V(a)=X\int_{|C_X|\le a}C_X^2$，$d=(m+1)/X$。

- P201：若 $m\ge\sigma n$、$\sum1/a_i\to p$，且同一子列满足 F，则任意固定 $B,u>0$ 都有 $\liminf[V(u)-V(B/Q)]\ge 2p(1-p\lfloor(\log 2)/p\rfloor)/3$。不假定有理好尺度。可参考历史 §47、49 的定义及混合矩 §1。
- P2/P4：对 $a=a_n\ge d$，$V(a)\to v$，每固定 $K\ge1$ 有 $\limsup V(Ka)\le11K^2 v^{2/5}$。尤其 $V(d)\to0$ 等价于 F。
- P202：$m\ge\sigma n$，任意固定 $A>0$ 有 $\liminf V(A/\sqrt Q)>0$；可用历史 §21 (32)。

## 三流（交 E）

原题全体合法列。三行中第 t 步各读取偏移 $e+j$ 加 $dt$ 处的整数是否为步值，$(d,e,W)=(3,0,9),(4,3,6),(6,7,6)$，$0\le j<W+d$。每行前 W 位为源，后 W 位为目标。每行任意连续 k 个 1（可隔 0）的键为 $(dk,\sum(e+j))$；跨行不得有相同键。新增 d 位中 1 的个数按行取权 4、8、4，总奖励 r。势 P 自零起迭代 $P_{i+1}(s)=\max(0,\max_{s\to s'}(r-51+P_i(s')))$。仅检查无跨行重复键的合法局部状态和转移。候选：30 轮固定、势至多 17；真实连续 6 步不能一直满足 $51+P(s)=r+P(s')$。由此任意 $n\ge1$，$f(n)\le833n/1728+(41/3)\lfloor\sqrt n\rfloor+25$。D201 的较弱版为 13 步、$301/624$ 主项。三梯定义可查询 Sonny B [原文](https://zenodo.org/records/25252985)。先自行设计反检或恢复有限估计，协调后才运行重型构建。

进一步候选：任意 11 个真实连续步的 $\sum(51+P(s)-r-P(s'))\ge2$，可把主项降至 $509/1056$ 而保持余项不变。

余项加强：对于此新主项 $\alpha=509/1056$，尝试推导对所有 $n\ge1$ 成立的 $f(n)\le\alpha n+\sqrt{19n}$。可用 $n\ge3$ 时 $m\le n-1$。独立验边可用主会话提供的未信任势表，文件由下一次指令指定。

## 周期（交 A）

设整数 X、$Q=X/n\to\infty$，实偶 $0\le I(h)\le1$，如题定义 C，$C\ge-d,0\le d\le c_0/Q$。$N\le Q^A, N=o(X)$ 为正整数，A 固定。设 $f:\mathbb Z/N\to[0,1]$ 为有理值偶函数，归一化 Fourier 系数 $\beta_j=N^{-1}\sum_h f(h)e(hj/N)$ 在每个给定加法阶的 j 集合上取至多 K 个不同值。置 $\mathcal E=X^{-1}\sum_{|h|<X}w_X(h)^2|I(h)-f(h\bmod N)|^2$。候选：任意 k 格内 $|C|\le\eta$ 部分的 X 倍平方积分 $\ll_{A,c_0}\eta+kK^2/Q^2+K(1/\log\log Q+\mathcal E+(N/X)^4)$。尤其固定 K 且 $\mathcal E=o(1)$ 时有 M。另请独立检验 M 是否等价于每列 $\eta\to0^+$ 有 $\lim_{L\to\infty}\limsup_n[V(\eta)-V(L/Q)]_+=0$。

## 指数构造（交 B）

取固定整数 $M\ge42,p=M+1,q=M-1,B=M/6,\alpha=\log(p/q),b=(\sqrt p+\sqrt q)^2,a=4/b,\kappa=(1+\log b)/(\log(1/a)-1)$。$X\to\infty,L\to\infty,L\le c\log X$ 整数，$A\ge1$ 整数模数 $\le X^{\tau+o(1)}$，$2c+\tau<3/4-\kappa/(1+\kappa)$。在 $\sqrt X\le D\le X,D\equiv1\bmod A$ 内筛 $\|(D-1)\log s\|\le1/(100L)$ 对所有 $1\le s\le L$ 成立，或另取仅素数且严格小于 $1/(100L\log_2 L)$。$S_i=\lfloor10D^2(e^{i/D}-1)+1/2\rfloor,0\le i\le\lfloor D/10\rfloor$。$z_l=\sqrt{D(l-\{D\alpha\})/B}, k_l$ 最近整数。候选：任意固定有限个不同正整数 l 的 $z_l\bmod1$ 渐近联合均匀，实际长度 $pk_l,qk_l$ 的等和事件联合趋于独立、概率 $1/(5p(l-\alpha))$。筛内相对密度一存在 $L<pk\le\min(D^{2/3},W(D)\sqrt D)$ 的至少 $D/1000$ 对不交等和窗，$W\to\infty$ 任意慢；但对任一固定 C 有相对比例下极限正的参数可回避所有 $k\le C\sqrt D$ 的上述比例等和。

## 端点表（交 C）

沿 §198 B §2、密度 $\delta$，$b=\lfloor\delta n/8\rfloor,I=[b,2b),J=[5b,6b),K=\lfloor b/2\rfloor$，固定大 L。记 $X(i,j)=S_j-S_i$，$P_w(i,j)=(u,v)\in I\times J$ 表 $X(u,v)=X(i,j)+w$，若存在。固定一行 i 及 $0<|w|<K$，两列 $j,j'$ 的输出记 $(u,v),(u',v')$。候选：在所有 i,w 合计下，指定 $j'-j,u'-u,v'-v$ 中任两种有向秩距，至多 $b^2$ 条记录。对任意固定正整数 r,t 可以选 r 行、线性多共同列，共用同一细箱后继误差 $0<|d|<L$ 以及 t 正 t 负可用内切误差 w，满足 §198 B §2 条件。各列内除输入共享端点外各坐标相距 $\gg n$，不同坐标跨列亦然；每行每个可变内切层可同时排除任意预给 $\le\epsilon n$ 个投影距对（小固定 $\epsilon$），故可令三个二坐标投影均仅有 $O(\sqrt n)$ 长的单调子列及线性多次线性幅度跳变。固定 d 层不要求此投影结论。

## 频谱（交 E 的第二任务）

M 原条件，另有 $1\le k=o(Q^2)$ 个标准格的并 U 使 $X\int_{U^c} C_X^2=o(1)$。任给 $g_n\to\infty$，存在 $T_0\le\min(X,g_n n\sqrt k),\ T_0/(n\sqrt k)\to\infty$，及至多 k 个中心 $\gamma_j$、非负权 $A_j$，$T_0\min_{i\ne j}\|\gamma_i-\gamma_j\|\to\infty,\sum A_j^2=\sum_i1/a_i+o(1)$，使 $T_0\le H\le X$ 的所有整数 H 一致有 $H^{-1}\sum_d w_H(d)^2|I(d)-\sum_j A_j e(-d\gamma_j)|^2=o(1)$。重点反检从近似覆盖到统一中心，或指出必须独审的一环。
