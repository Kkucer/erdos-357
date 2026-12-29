# #357 并行批次：§198–200（2026-12-28）

## 起点（首次启动，四份原样副本）

`main` HEAD `081bb74`。启动时 `git diff --stat` 仅 `STATUS.md` +461/−1；未跟踪 `.DS_Store, .gitignore, ErdosProblems/, LICENSE, LICENSES/, README.md, erdos-lean-status-2026-12-15.md, experiments/erdos357/{NEXT_GOAL.md,PARALLEL_GOAL.md,ShiftEnergy.lean,shift_energy.md,shift_energy_check.py}, lake-manifest.json, lakefile.toml, lean-toolchain`。无旧批次文件。§197、(276) 在工作区正文 3245–3259 行；最近审计 39。只读核对 HEAD 不足以恢复。下列 `baseline/` 与当时源文件逐字节 SHA-256 相同；此后仅校验，不覆盖。

|文件|字节|SHA-256|
|---|---:|---|
|STATUS.md|113457|`c7b8623f60a938136bad350d32f4f6e7e1101964cbc768faf5a5858268210877`|
|shift_energy.md|569737|`d042be6b70b3dfb63deed894b919e9c8cb84a6856254569c4f69468704e305a8`|
|ShiftEnergy.lean|81807|`cad94b180d5d888826eff098f955072d15230487a8350efc682cd3ac0f3ac71b`|
|shift_energy_check.py|140241|`3f5d08917e85461a4b8a526529df13839697e1d120ef53cbeb4171f425a5ec6d`|

## 调度

五个 general 会话一次并发成功。§198 只读历史、各自独立写 `<字母>/report.md` 和必要验证文件；§199 待全部交稿后复用原会话，各自写 `review.md`。只有主会话整合。恢复时勿重派进行中的工作。

|组|会话 ID|任务|§198|§199|
|---|---|---|---|---|
|A|`ses_d4502f757ffe5XqFz9BV7tDQh6`|Walsh、素数同步与刚性|[初稿](A/report.md) A1、A5 候选|[已审 E、复权移端](A/review.md)|
|B|`ses_d4502f751ffeMLBUjS6l3oUA3c`|两段增长的拼接互斥|[初稿](B/report.md) 两方向切点二择一|[已审 C、修正余项](B/review.md)|
|C|`ses_d4502f750ffeKXysccKHi2g23q`|正密度构造与碰撞|[初稿](C/report.md) 两类形变排除|[已审 B、全尺度反检](C/review.md)|
|D|`ses_d4502f748ffeBQ9HEig9wJwHUr`|原题、文献及独立方法|[初稿](D/report.md) 局部余类预算、二次覆盖|[已独审 (P) 及复权版](D/review.md)|
|E|`ses_d4502f747ffeLEgUilKRaLLHjJ`|(275)–(276) 独审、Lean|[初稿](E/report.md) 无致命异议，阈值补强、四引理|[已审 A1、A5，补筛权证明](E/review.md)|

主会话：逆推分散阈值、排查大斜率、核验兼容性。§200 审计 40 后停止。

§198 主会话[逆推和候选证明](main.md)：两种原分散的阈值不同；用连续细格先证 $r|T|=o(QJ)$，再调制同一 f，候选可排除任意斜率、$r=o(Q)$、乘 r 后误差 $o(1)$ 的正测度刚性。[条件性结论] [待独立复核]。首缺：由同 s 素数关系强迫这种刚性。拟交 D 独立反检。

主会话 `ArcCharge.lean` 有限旋转弧质量界通过，`modulation_check.py` 输出 162/324/486/366，乘子指数 −19/400。A 返回后首缺转为复核 A1；E 已独立指出共同命中无需粗段分散的 J 上限。拟用对数乘子直接排斥 A1，检查能否到 $JQ^2=o(n)$。

主会话已写出 [候选 (P)](main.md)：大峰一次预算、紧支撑对偶、A1 后直接对数平均，拟在多项式 Q、$JQ^2=o(n)$ 下去掉 (F) 得小峰单弧界。交叉轮优先核查这一加强及其依赖。核对 [Lean 题面](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/357.lean)：`StrictMono`、`HasDistinctSums`，空和 0 无害，`parts.i` 为实数 little-o，非弱版。

§198 五份初稿均已收到并核对路径。§199 五个原会话一次并发续派成功。主会话新增 §171 复权直接移端候选，拟在 $Q^2=o(H), H\le n$ 证 (234) 连续列版，不借用 §172 的对角损失估计。有限新增 Fejér 与复权移端测试各 378 组通过；`verify.py --snapshot` 基线四项通过。

主会话 [§199 接口复算](compatibility.md) 对 A1 的方向、MRT 参数、B 的常数、C 的极限、D 的合数证明逐项核对。`python3 -B -W error experiments/erdos357/parallel/r198/verify.py` 已串行试跑：Lean 4.33.0 共 172+1+4 条，Python 历史及主会话、B/C/D 全部退出 0。B 与谱路线直接等同窗长会落在自动成立区，未形成矛盾。

五份交叉稿均已收齐。§200 审计 40 已开始，无在途子任务。主会话复算固定斜率 20000 的漂移宽度 1.42733632；N=100000 时等和 42269137，粗箱内两个内切点误差 (247,−275)、(−239,211)，总差 −28。详见 C/review.md 复现段。

## 最终判定｜§200 审计 40，暂停

[正式正文](../../shift_energy.md#L3261) §198–200，公式 (277)–(280) 与八项审计；[交接](../../STATUS.md)。五份初稿和五份交叉稿均已完成，早期进度中的“候选”“拟审”保留作时间记录，最终状态如下。未启动 §201。

|证据|审计结果与保留条件|
|---|---|
|[E 原审](E/report.md)、[A 复核](A/review.md)|[已有自然语言证明] (275)、(276) 通过；格延拓用 $\delta/4$ 成功阈值。许多小 R 须重选，不能指定某个素数，例外集合可随起点变。|
|[A](A/report.md)、[E 复核](E/review.md)|[已有自然语言证明] (277)。裸同步有松弛反例。小 R、倒数格容量、固定多项式格数均保留。MRT 引理 2.6 的陈述适用；不采用任意大实频率上的点态消去，改用 E §二筛权证明，$W=M_0,A M_0$ 两次常数一致。|
|[主会话](main.md)、[交叉核算](compatibility.md)、[D 审稿](D/review.md)|[已有自然语言证明] (278)、(279)，移端只替换测试的输入，保留真实相位；对偶删峰后不假设快速尾。[条件性结论] (280) 保留 §49、§171，限连续列；复权内外域拆分规避对数损失。[待独立复核] 端点备忘未采用。|
|[B](B/report.md)、[C 反检](C/review.md)|[已有自然语言证明] 两方向切点必要条件；[已发现反例] 指望仅由密度迫使该条件失效的路线被固定斜率 20000 例排除。|
|[C](C/report.md)、[B 复核](B/review.md)|[已有自然语言证明] 两类形变排除。换极限二次系数须另付 $O_H((1+|B_N|)/N)$。[研究路线失败] 拼接迫使的纯指数回归距离较碰撞阈值大 $N^{1/3}$ 倍。|
|[D](D/report.md)、[主会话复算](compatibility.md)|[已有自然语言证明] (D1)–(D4)；二次值集覆盖须另证。[已发现反例] 凸性本身不保证余类偏差发散。外部文献界仅作背景。|

**复现。** 在仓库根目录运行 `python3 -B -W error experiments/erdos357/parallel/r198/verify.py`；只查快照可加 `--snapshot`。脚本逐个运行 `lake env lean <文件>`，比对声明、`#print axioms` 和输出；再串行运行原 `shift_energy_check.py`、[主会话](modulation_check.py)、[B](B/check.py)、[C](C/check.py)、[D](D/check.py) 的有限测试。独立交叉例的额外命令见 [C 审稿](C/review.md) 与 [B 审稿](B/review.md)。[已形式化验证] 新增 [arcCharge](ArcCharge.lean) 和 [numeratorGap、circleGap、badUnion、sparseBlock](E/Audit198E.lean)；未覆盖完整分析链。[计算实验支持] 只核对有限实例。

**最终复跑（更新正文和交接后）。** 四项 SHA-256 及历史正文前缀、旧交接首尾、原 Lean/Python 全文的字节检查均通过；`git diff --check -- experiments/erdos357/STATUS.md` 退出 0。Lean 4.33.0 三个文件分别得到 `theorems / requests / reports = 172/172/172, 1/1/1, 4/4/4`，无警告，公理并集仅 `Classical.choice, Quot.sound, propext`。五个 Python 文件均退出 0：历史 67 行，主会话 Fejér 和移端各 378，B 30 列、1025 近对、3520 次移位，C 25 例，D 343 条合法列、18864 次 D1/D2、160 次二次测试、676 次合数测试。新文件仍未提交，未变更工具链。

**恢复点。** 原题未解。唯一建议：[猜想] 在 (278) 的多项式尺度且 $Q^4=o(n)$，能否把单弧换为任意 $o(Q^2)$ 个标准 $1/X$ 格之并？§200 审计第 8 项说明该目标为何足以排除相应无外段 (F)。即便成功，对角质量到等和窗仍需独立证明。等待用户决定；无待返回会话。
