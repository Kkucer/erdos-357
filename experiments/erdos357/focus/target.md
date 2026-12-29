# Formal Conjectures 目标对照

已核对 [#357](https://www.erdosproblems.com/357)、[讨论](https://www.erdosproblems.com/forum/discuss/357) 和 [正式题面](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/357.lean)（[GitHub blob](https://api.github.com/repos/google-deepmind/formal-conjectures/git/blobs/1932ed3de67877903d64f68c65688b58c60ca05f)，也可用 [jsDelivr](https://cdn.jsdelivr.net/gh/google-deepmind/formal-conjectures@main/FormalConjectures/ErdosProblems/357.lean) 读）。本地 [Target.lean](Target.lean) 逐字使用 `HasDistinctSums` 和 `f` 的定义，目标 `Erdos357.erdos_357.parts.i` 是 `target_iff` 左侧。域为 `Fin k`，值域为整数；`OrdConnected` 允许空集，其和为 0，和非空区间的正和不同。这里不用弱单调变体。

`attained` 证明上确界为可取的最大值（含 $n=0$）。`target_iff` 证明目标等价于：对每个正整数 K，存在 N，使 $n\ge N$ 时任何长度 k 的合法列都满足 $Kk<n$。**右侧仍未证**，这个等价没有预设原题任何一方成立。

根目录 `lake env lean experiments/erdos357/focus/Target.lean` 通过，Lean 4.33.0 (`d8b18978322de05a8f3dba51ef03cf5461676c17`)，mathlib v4.33.0 (`db584cd6d46c92f209a44c0f1c829460d327499d`)。

```text
'Erdos357.attained' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.target_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.liftDistinct' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.family_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.logCount_upper' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.logCount_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.count_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
```

`count_iff` 以同一左侧验证了[计数等价 (U5)](count_legal.md)，`family n` 按步值集合计数。`noiseBound` 将任意非空 `OrdConnected` 有限集的下标像写成闭区间并望远镜求和，空集单独处理；`family_lower` 给 $2^{f(n)}\le A(3n+1)$。反向使用 $A(n)x^{f(n)}\le(1+x)^n$（$0<x\le1$）。这两个等价都没有证明右端，(U7) 未形式化。

## W17 的标签变换

同一环境和命令 `lake env lean experiments/erdos357/focus/Target.lean` 通过。`labelEndpoints` 包含空集。`labelDistinct` 在 `labelSidon` 条件下对全部 `OrdConnected` 集合证明变换后单射；`labelLegal` 同时证明正值、上限 $2Cn$ 及严格递增，条件是各相邻标签差的绝对值小于 $C/2$。`labelAlign` 验证偏差改为 1 的整数恒等式。尚未形式化 [W17](align_layers.md) 的选层、标签存在及密度量词。

```text
'Erdos357.labelEndpoints' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.labelDistinct' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.labelLegal' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.labelAlign' depends on axioms: [propext, Quot.sound]
```

## W18 的弱解码条件

同样运行 `lake env lean experiments/erdos357/focus/Target.lean` 通过。`labelDecode` 只要求两个标签二项和模 C 相同时实际和相等。`decodeLegal` 在此条件和相邻增量界下证明全列合法，`decodeAlign` 允许任意目标整数 t。`labelSidon.decode` 再给 W17 版本。

```text
'Erdos357.decodeDistinct' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.decodeLegal' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.decodeAlign' depends on axioms: [propext, Quot.sound]
'Erdos357.decodeMultiple' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos357.Cube.recover_pair' depends on axioms: [propext, Quot.sound]
'Erdos357.Cube.pack_decode' depends on axioms: [propext, Classical.choice, Quot.sound]
```

`decodeMultiple` 用原 `OrdConnected` 窗口证明 (W19) 的任意倍数回推。`decodeDistinct` 是其 $d=0$ 的应用。

`Cube.recover_pair` 形式化 [W18 §3](align_cube.md) 的三类标签相加时恢复高位和的分类。`Cube.pack_decode` 在逐项 `Valid` 及低位范围条件下推出 `labelDecode`；其中 $P=C/8$、$L=\min E$、$D(E_{pqt})=8d_{pqt}$。本次重跑无警告。构造逐秩标签并查验这些输入条件及方块计数尚未形式化。

对 [W29](signed_cube.md) 已将逐项限制改成 $-A<4s\le A$，允许 s 为负，并保留 W18 的 $s=8H$ 正端点。对二项和取 $A-2\sum s\in[0,2A)$ 后使用 `noCarry`。同一 `lake env lean experiments/erdos357/focus/Target.lean` 重跑通过，无警告，以上 17 项公理输出未变。

## W27 的向量不等式

同一环境 Lean 4.33.0、mathlib v4.33.0，`lake env lean experiments/erdos357/focus/Gram.lean` 通过，未报警告。`select` 给 [W27 §1](gram_triangle.md) 的离散版本；`triangle` 给其 §2 式 (1) 的未归一化形式。`path` 和 `fiber` 验证固定 $\Delta W$ 时三核乘积求和的上界，输入为每个三差组合的重数上界 R 及各核所需的单方向和界。未形式化倒数差重数及平移推论。

```text
'Gram357.expand' depends on axioms: [propext, Classical.choice, Quot.sound]
'Gram357.select' depends on axioms: [propext, Classical.choice, Quot.sound]
'Gram357.dot_three' depends on axioms: [propext, Classical.choice, Quot.sound]
'Gram357.triangle' depends on axioms: [propext, Classical.choice, Quot.sound]
'Gram357.path' depends on axioms: [propext, Classical.choice, Quot.sound]
'Gram357.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## W31 共用偏差表

`lake env lean experiments/erdos357/focus/Target.lean` 和 `lake env lean experiments/erdos357/focus/Gram.lean` 在上述环境均无警告通过。`decodeTable` 验证 [W31](fixed_palette.md) 必要性中的共用表：对每个固定目标整数 t，存在 `color : ℕ → Fin C` 及 `D : Fin C → Fin C → ℤ`，对所有满足对齐等式的输入、输出端点和原始偏差 d，同时有 `D (color i) (color j) = d`。不需输入连续或输出分离。偏差大小的界与充分性概率论证尚未形式化。新增输出：

```text
'Erdos357.decodeTable' depends on axioms: [propext, Classical.choice, Quot.sound]
```
