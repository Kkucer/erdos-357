# Erdős #357 研究进度

目标见 [GOAL.md](../../GOAL.md)，定义与复现说明见 [研究计划](../../ERDOS357.md)。当前未解决 $f(n)=o(n)$。

## 下一步

研究 [辅助模数置换](colors.md) 对间隙比大于二的推广，先检查仅有 1、3 两类间隙的模板。尝试将模数修正与短窗口和的偏移合并，或在局部平均值跨越二倍的尺度上构造反例。

## 2026-12-28

- [已有严格数学证明] [间隙比二的边界](colors.md)：循环间隙在 $[a,2a]$（固定整数 $a$）时也必删正比例行。[已形式化验证] `Colors.lean` 五个算术引理通过。[计算实验支持] `colors_check.py` 核对 33944 次周期匹配。

- [已有严格数学证明] [固定周期间隙](colors.md)：任意固定正密度下，只需正比例起点附近在固定但充分长的秩范围内满足 $b_{i+P}=b_i+q$，也能强迫正比例删行。

- [已有严格数学证明] [少段模板](colors.md)：任意固定密度 $\eta>0$，连续整数段数至多 $\delta_\eta p$ 时，同号投影线性，$T\ge C_\eta p$、$p$ 充分大时须删 $\gg_\eta T$ 行。不限制 $m,S$，覆盖反对称染色例。

- [已发现反例] [反对称染色](colors.md)：密度趋于一半、$Q=m$ 的同一模板族使任意固定正负余长及固定平移的匹配数均为 $o(p)$。仅靠异号交叠无法突破一半。

- [已发现反例] [双数位块模板](slopes.md) 使所有预定的非零带符号余长投影均为 $o(p)$，密度随上限 $U$ 降至 $1/(128U^2)$，没有否定按密度选 $U$。[已形式化验证] `Slopes.lean` 五个算术引理通过。[计算实验支持] `slopes_check.py` 检验 8177 个模板和 137144 对匹配。

- [已有严格数学证明] [同时互素化与正负余长](slopes.md)：模板密度 $\eta>46/101$，无局部假设，即有线性投影、$\gg_\eta T$ 对行互斥碰撞（$p$ 充分大，$T\ge C_\eta p$）。对互素余长，整行系数同时乘各行列式绝对值之积即可消除所有长度对的公因数。

- [已有严格数学证明] [局部增量可比定理](slopes.md)：正比例起点的所有长秩增量若在 $[At,Bt]$ 且 $B<2A$，则 $T\ge Cp$ 时必须删 $\gg T$ 行，独立保留合法概率至多 $\exp(-cT)$。覆盖密度严格高于一半及任意固定密度下有界偏差模板。

- [已有严格数学证明] [窗口增量筛选](slopes.md)：坏起点至多 $(m-p)/(C-1)$，若 $ue>Cvd$ 则固定进位的好匹配投影单射。[研究路线失败] 仅靠方格标记下界不能强迫大比值。

- [已有严格数学证明] 取不同奇素数余长，层号差 $h$ 为所有余长差平方的公倍数，用 $d=hu/(v-u)+|v-u|^l$ 保证 $dp+u,(d+h)p+v$ 互素，混合窗口也能给出 $\gg_\eta T/\sqrt p$ 对行互斥碰撞。

- [已有严格数学证明] [混合匹配定理](chains.md)：先固定 $p/m\ge\eta$，取 $\eta H_U\ge2$，必有 $1\le u\ne v\le U,1\le h<U$ 产生至少 $m/U^3$ 个两端秩各异的匹配。未推出线性投影。

- [已发现反例] [真实模板的多重平移](chains.md)：对任意固定有限组 $h,a,u$，真实模板可有 $Q=m$、线性多完整秩链，而全部指定相同余长投影均为 $o(p)$。不要求模板满足原题，不是正密度合法反例。
- [已发现反例] 混合余长上限 $U$ 固定时，密度趋于 $1/(32U^2)$ 的模板还使所有指定混合匹配数为 $o(p)$。[已有严格数学证明] 等余长固定参数对应的全行碰撞起始行对也只有 $o(T)$（$T\ge p$）；局部合法性不够。
- [已形式化验证] `lean +v4.35.0 experiments/erdos357/Chains.lean` 六个代数引理仅依赖 `propext, Classical.choice, Quot.sound`。[计算实验支持] `python3 experiments/erdos357/chains_check.py` 复查秩链、完整投影、120000 组混合长度互素性。

## 已有证据（2026-12-27）

- [已有严格数学证明] [非整行窗口](partial_rows.md)：$p/m\ge\eta,T\ge C_\eta p$ 时，不限制 $Q$，初等方法至少须删 $\gg_\eta T/\sqrt p$ 行，调用 Katz–Tao 四投影定理改进至 $\gg_\eta T/p^{3/7}$。固定模板独立保留行的合法概率至多 $\exp(-cT/p^{3/7})$。
- [已形式化验证] `lean +v4.35.0 experiments/erdos357/Projection.lean` 通过三个代数引理，公理均为 `propext, Classical.choice, Quot.sound`。[计算实验支持] `python3 experiments/erdos357/inverse_check.py` 验证 23135 次提升，$q=809$ 的 185 个长度至少有 108 个中段重叠。
- [已发现反例] [反比密度取整](inverse.md) 使同一端点差为素数 $q$ 的中段覆盖重数达 $\gg q$，阻断仅靠几何压低重数的路线。反例未假设合法性。

- [已有严格数学证明] [反比密度取整模型](inverse.md)：$t_i=\lfloor T\exp(i/(\lambda T))\rfloor$，固定 $0<\lambda\le1$，若 $Q^2=o(T),Q=o(p)$ 则最终碰撞。利用不同整行长度的公差在相邻整数之间以不同速度跳动。

- [已有严格数学证明] [随机缺行另一路线](holes.md)：$p/m\ge\eta>0,T/p\to\infty$ 时无须限制 $Q$，固定模板合法概率至多 $\exp(-cT/p)$。[已形式化验证] `lean +v4.35.0 experiments/erdos357/Holes.lean` 验证右移代数和有限等差数列相交，均依赖 `propext, Classical.choice, Quot.sound`。`python3 experiments/erdos357/holes_check.py` 在 11880 例中发现 945 例整行和检查漏掉而右移检出的冲突。

- [已有严格数学证明] [素数步长分散界与随机缺行](holes.md)：$G\asymp\min(p,T)\to\infty$，$Q=o(\sqrt G/\log G)$ 时，独立固定概率保留行的合法概率趋零。确定性版本排除行数偏差一致为 $O(\sqrt G)$ 的稠密集合。

- [已有严格数学证明] [局部周期行号差](holes.md)：令 $Q=m/\gcd(m,S)$，$J$ 为非空行号差在固定滞后 $K$ 的不匹配次数。$Q=o(p)$ 且 $Q(J+1)=o(T)$ 时合法集合行密度趋零。

- [已发现反例] 交替和不规则无相邻行均阻断连续整窗口。[已有严格数学证明] [右移公式](holes.md)无需连续行号；若 $Q\ge N$，单独检查整行和自动通过。

- [已有严格数学证明] [任意位置的完全重复段](rows.md)至多 $12\sqrt n$ 行，常数与行宽、模板无关；若有 $J$ 个非空常值段且 $Jm=o(\sqrt n)$ 则零密度。只限行型数但允许 $m=1$ 与原题等价。后半段版本也与原题等价。
- [已形式化验证] `lean +v4.35.0 experiments/erdos357/Rows.lean` 和 `lean +v4.35.0 experiments/erdos357/Lift.lean`：`prefixBudget`、`rowBudget`、`liftInRows` 均只依赖 `propext, Classical.choice, Quot.sound`。覆盖有限窗口计数和指定行区间的整数提升，未覆盖渐近推论与完整重复段定理。

- [已发现反例] [同余提升](rows.md)在独立平移下失效。`python3 experiments/erdos357/shift_search.py` 给出六行首行内部比较的最小宽度 4（相邻长度）、6（原题）。

- [已有严格数学证明] [行前缀计数](rows.md)：$T$ 个等宽等项数行可任意选取，原题密度 $O(1/\log T)$。也覆盖行型大小可比、或各型前缀分布有下界的情形。

- [已有严格数学证明] [近似周期推论](periodic.md)：即使允许 $o(Tm)$ 次插入删除，只要周期数 $T\to\infty$，原题合法集合密度仍趋零。证明为每个同余冲突生成至少 $T/(2L)$ 个配对，计数被破坏的窗口。

- [已有严格数学证明] [周期证明](periodic.md)：对从 1 开始按宽度 $m$ 完全重复的模型，互素长度给出 $p/m\le 1/(1+\sum_{q\le B+1,\ q\text{ 素}}1/q)$（周期数须满足文中条件）。一般序列只得 $F_1\le35n/48+O(1)$。[计算实验支持] 到 45 有 $F_1=\lceil 2n/3\rceil$。
- [已形式化验证] `lean +v4.35.0 experiments/erdos357/Periodic.lean` 通过；`Periodic357.pairAvoidsResidue` 仅依赖 `propext, Quot.sound`。仅为三周期中单项与相邻对模分离的算术步骤；首周期相邻对和至多 $3m$，三份单项均与之不同。未形式化完整周期定理。

- **Lean 已核验有限构造**：`lean +v4.35.0 experiments/erdos357/Witness.lean` 通过，`Gap12.witness` 只依赖 `propext`。35 项的 630 个非空区间和互异，给出 $f(112)\ge35$，未证明最优性。根目录 `lake build` 只覆盖 #843 工程。
- **受限搜索已复现**：从仓库根目录运行 `python3 experiments/erdos357/search.py 120 | diff -u experiments/erdos357/values.csv -` 无差异。该脚本限制相邻差为 1 或 2，求得 $G(n)\le f(n)$。研究计划中的全子集枚举已复跑，$G(13)=7<f(13)=8$，$f(16)=9<F_2(16)=10$。
- [计算实验支持] `python3 experiments/erdos357/search_general.py 20 | diff -u experiments/erdos357/general.csv -`。四列到 16 与研究计划第 3 节全子集枚举一致，17–20 与旧临时表一致。每次追加只可能有一个新区间参与碰撞（正项后缀严格递增），按和值保留所有旧端点。若追加后即使选取全部剩余整数也不能改善记录则剪枝。CSV 含各列见证。$F_B$ 仅禁止长度相差 1 至 $B$ 的区间和相等，故 $f(n)\le F_B(n)$。
- [待独立复核] 2026-12-27 [原题声明](https://www.erdosproblems.com/forum/thread/357/proof-claims)仅为部分上界；另见 [35/72 上界](https://github.com/grigiq/erdos-357-upper-bound)及 [新下界声明](https://github.com/1337isnot1337/solved-conjectures/pull/3087) $f(n)\gg n^{2/3}$，均不决定密度。

| $n$ | $f(n)$ | $F_4(n)$ | $F_2(n)$ | $F_1(n)$ |
|---:|---:|---:|---:|---:|
| 17 | 9 | 9 | 10 | 12 |
| 18 | 10 | 10 | 10 | 12 |
| 19 | 10 | 10 | 11 | 13 |
| 20 | 10 | 10 | 11 | 14 |

## 未证步骤与已知障碍

去掉 3 的倍数给出 $F_1(n)\ge\lceil2n/3\rceil$，上界待证。即使等号成立，仍需研究随 $B$ 增大能否把允许的密度压到任意小。固定 $B$ 时单个剩余类已有正密度；仅统计长度 1 至 $B+1$ 的和值范围只得 $k\le n+B/2$，没有改进。详见研究计划第 2 节。

后续记录请保留日期、结论状态、证据路径、复现命令和失败原因。详细推导另存文件并在此链接，保持“下一步”简短且最新。
