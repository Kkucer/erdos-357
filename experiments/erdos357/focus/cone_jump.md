# 同一输出小格的方向分离：排除全部次幂增长跳距

**自然语言候选定理。** 沿[固定差](counts.md)定义，固定 $\delta>0$ 和正整数 h，$0<|d|<b$ 任取。对 $K\to\infty$，$K\le P=n^{o(1)}$，满足 $K\le |p|\le P$ 的首记录总计 $o(n^2)$。这里 $p=u'-u,q=v'-v$。证明用严格单调性替代[条件熵递推](entropy_contraction.md)中的多次条带编码，只需一次方向分离。它仍然用[二维选层](plane_entropy.md) §§2–4 和[三角形论证](triangle_jump.md)。

## 1. 先定输入列 j 的线性部分符号

反设标记 $\gg n^2$。按[预筛](entropy_contraction.md) §1，在每个二进 W 输出格和有向距 $D=(p,q)$ 内得到一个固定仿射平面，$W\asymp n^{1/12}$。去掉小组后每组至少 $W^2/P^4$ 个不同输出，且仍余正比例。记 $r=q/p$，平面上

$$ \Delta j=B\Delta u+C'\Delta v,\qquad Bp+C'q=h,\qquad |q a_v-p a_u-h a_j|\ll P^2.\tag{1}$$

所有根都满足[好点](patches.md)的全半径极差条件：在同一槽内两个好根的步值差绝对值介于秩距和秩距乘固定常数之间，且符号与秩差相同。

在每组内取相同 u 而 v 相距 $\gg W/P^4$ 的两个点（先按 u 鸽巢）。(1) 给 $h\Delta a_j=q\Delta a_v+O(P^2)$，主项远大于误差，故 $C'$ 与 q 同号，$|C'|\asymp|q|$；同理 $B$ 与 p 反号，$|B|\asymp |p|$。特别 $C'/p\asymp1$。以下对任两点（第二点减第一点）有

$$ r\Delta a_v-\Delta a_u=(h/p)\Delta a_j+O(P^2),\qquad \Delta j/p=(C'/p)(\Delta v-r\Delta u)+(h/p^2)\Delta u.\tag{2}$$

## 2. 同时出现两个方向时，禁止一个位移区间

在每个 W 格内切为边长 $s=W/Q$ 的小格，$Q=2^{\lceil 30\log_2 P\rceil}$。固定两标签 $D_1,D_2$，$r_2>r_1$，$\Delta=r_2-r_1$，且

$$ \Delta\ge C_0\,(1/p_1^2+1/p_2^2),\tag{3}$$

其中 $C_0$ 是足够大的固定常数。若两个小格都同时含这两标签，令 $X,Y$ 为格中心的输出坐标差，交换次序使 $X\ge0$。下列情况不可能：

$$ X\ge C_3 s/\Delta,\qquad |Y-(r_1+r_2)X/2|\le \Delta X/8.\tag{4}$$

确实，分别对两个标签选起终格的真实见证，$\Delta u=X+O(s)$，$\Delta v=Y+O(s)$。第一标签有 $\Delta v-r_1\Delta u\ge\Delta X/4$，第二标签有 $\Delta v-r_2\Delta u\le-\Delta X/4$。由 (2) 第二式，第一标签 $\Delta j/p_1\gg\Delta X$，第二标签 $\Delta j/p_2\le-c\Delta X$，这里用 (3) 吸收 $h/p_2^2$。故由严格递增和 (2) 第一式，第一标签 $r_1\Delta a_v-\Delta a_u>0$，第二标签 $r_2\Delta a_v-\Delta a_u<0$，且两边的绝对值 $\gg\Delta X$，因为 $P^2=o(s)$。两次的 $\Delta a_u,\Delta a_v$ 各仅差 $O(s)$，选大固定 $C_3$，把第二次换为第一次的值仍为负。但第一次 $\Delta a_v>0$，与 $r_2>r_1$ 矛盾。两标签的 p 可异号。

令 $r_*=(r_1+r_2)/2$。按格中心 $v-r_*u$ 切 s 宽带，带数 $O(Q)$。在每带中，所有同时含两标签的小格中心 u 的跨度 $O(s/\Delta)$，否则违反 (4)。每个 u 格列在带内只有常数个格，故每标签对仅 $O(Q/\Delta)=O(QP^2)$ 个共用格。合计 $O(P^4)$ 个标签对，删去全部这样的格，按输出单射损失至多

$$ O((n/W)^2 QP^6 s^2)=O(n^2P^6/Q)=o(n^2).$$

在任一余格，所有 r 两两相差 $O(p_1^{-2}+p_2^{-2})$。同时由 (1) 有 $|r-a_u/a_v|\asymp1/|p|$，这里可以共用格内一对固定好根，因 $s/n=o(1/P)$。比较最小与最大 $|p|$ 得二者可比（最小值趋于无穷）。由分数间距可知**每个余格的 $(r,\lfloor\log_2|p|\rfloor)$ 只有常数种**。此处无需选取共同高度 R。

## 3. 一次删除后的网格熵

记 g 为二跳距最大公因数，m 为 $B,C'$ 的最小公分母。由 $g\mid mh$ 和[格点面积界](line_entropy.md) §5，每个 s 格内给定 D 的容量 $O(s^2/m+s)$。固定 r 和跳距带时，g 在 $[G,2G]$ 内，D 由 g 和正负号确定。故删除 $m>C_4 g$ 的标签每格损失 $O(s^2/C_4+P s)$，$C_4$ 取大固定常数仍保留正比例。

现在从 s 尺度开始，随机均匀抽一条剩余记录，样本数 N，令 $B_M$ 是其输出的全域二进 M 格编号。使用

$$ U_M=H(D,B_M)+2\log_2 M-\log_2 N-\mathbb E\log_2 g.$$

由每格标签数界及 $H(D\mid r,\lfloor\log_2|p|\rfloor)\le\mathbb E\log_2 g+O(1)$ 有 $U_s\le O(1)$。每个 $n^{1/50}\le M\le s$ 上，按格点容量 $N_{D,B_M}\ll M^2/g$，故 $U_M=\mathbb E\log_2(M^2/(g N_{D,B_M}))\ge-O(1)$。父子两尺度之差正是给定 D 和父格的条件熵缺陷。故 $[n^{1/50},n^{1/25}]$ 内所有层总缺陷 $O(1)$，其中能取 $\gg\log n/\log P\to\infty$ 个不交的长 $\lceil500\log_2 P\rceil$ 层段，某个总缺陷 $o(1)$。

按[二维选层 §§2–4](plane_entropy.md) 得 (E1)–(E3)。由[三角形论证 §1](triangle_jump.md) 选共同二进带。对 $g<|p|^{9/20}$ 的部分用该文 §§2–3；对余下部分用[大公因数 §2](large_gcd.md)，令 $Y_x=1/\sqrt{k_x}$，如[条件熵递推 §3](entropy_contraction.md) 末尾。两种情况都排除正比例，矛盾。

## 4. 量词

对固定 $\eta>0$，有某个 $c=c(\delta,h,\eta)>0$，及固定 $K_0,N_0$，使 $n\ge N_0$ 时 $K_0\le|p|\le n^c$ 的首记录数 $<\eta n^2$。否则依次取 $c=1/l, K_0=l$ 和严格递增 n，违反上文。若另采用[固定距候选](boxes.md)，同样对 $|p|\le n^c$ 成立（分别分配 $\eta/2$）。因而在[固定差下界](counts.md)的反例子列上，某对固定 $d,h$ 有至少 $\gamma n^2/2$ 个首记录满足 $|p|>n^c$。这仍是**下界**，未控制任意给定幂次及线性远跳，也未推出 (A)。上述推导未独审或完整形式化。

## 5. 有限环节 Lean 复核

根目录 `lake env lean --version` 为 Lean 4.33.0，arm64-apple-darwin24.6.0，commit `d8b18978322de05a8f3dba51ef03cf5461676c17`；项目 mathlib v4.33.0。`lake env lean experiments/erdos357/focus/Jump.lean` 通过，输出：

```text
'Jump357.cone' depends on axioms: [propext, Classical.choice, Quot.sound]
'Jump357.polarize' depends on axioms: [propext, Classical.choice, Quot.sound]
'Jump357.jumpRemoval' depends on axioms: [propext, Classical.choice, Quot.sound]
```

[代码](Jump.lean)依次验证 §2 末端的两对增量符号冲突、[二次型极化](plane_entropy.md) 的精确恒等式、[三角形计数](triangle_jump.md) 中从每边标签数界和每标签根数界到移除下界的有限推论（覆盖条件明确要求所有混合三角形）。未形式化预筛、网格熵、曲率逼近、标签高度估计或 `Erdos357.erdos_357.parts.i`。
