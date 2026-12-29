# 用共同单位向量控制三条有向边

**有限候选引理 (W27)。** [W23](energy_triangle.md) 的双向能量上界可改为

$$ E_r\ll_{\lambda,\rho} M^{8/3}\log^{1/3}(2M). $$

复核 [W25](weighted_triangle.md)：四步游走可由首点及四差唯一恢复，$T^2\asymp E^4/M^6$ 抵消分子中的 $E^4$；三截面中删掉的两类多值首坐标各不足 $f/10$，余对的倒数差重数界为 $O_\lambda(M/f)$。未发现该页计数错误。以下证明跳过四步游走和小差集提取。

## 1. 一条对角线上的一个向量

仍按有符号位移和首秩奇偶分类。固定一组，记它的点集为 $P\subset\mathbb Z^2$，两坐标各自单射，$|P|\le M+1=:N$。记 $r_P(d)=\#\{(p,q)\in P^2:p-q=d\}$，定义

$$ v_p=N^{-1/2}1_{p+P},\qquad \langle v_p,v_q\rangle=K_P(p-q),\qquad K_P=r_P/N. $$

对每个固定第一坐标，$K_P$ 沿第二坐标的和至多 1；交换坐标也成立，因为固定一个坐标差和首点即确定另一点。核非负。设 $0<t<1$。在所有 $0\le z_p\le1$ 上最小化

$$ \tfrac12\left\|\sum z_p v_p\right\|^2 -Nt^2\sum z_p. $$

紧性给最小点，记 $V=\sum z_p v_p$。沿单个坐标向下或向上微扰分别给

$$ z_p>0\Rightarrow\langle v_p,V\rangle\le Nt^2,\qquad z_p<1\Rightarrow\langle v_p,V\rangle\ge Nt^2. $$

第一式乘 $z_p$ 后求和得 $\|V\|\le Nt$。只保留 $z_p=1$ 的点，记为 Q。由非负性及 $r_Q\le r_P$，

$$ E(Q)\le \sum_{p,q\in Q} r_P(p-q)\le N\|V\|^2\le N^3t^2. $$

对所有删点，**同一**向量 $w=V/(Nt)$ 范数至多 1，且 $\langle v_p,w\rangle\ge t$。不需 $V$ 非零或最小点唯一。

**离散版本。** [Gram.lean](Gram.lean) 的 `select` 在所有 $Q\subset P$ 上最小化 $\|\sum_{p\in Q} v_p\|^2-(2b+1)|Q|$。与空集比较得 $\|V\|^2\le (2b+1)N$，对任一删点比较添入前后的值给 $\langle v_p,V\rangle\ge b$。取 $b=Nt^2\ge1$，能量上界至多多乘 3，归一化后投影下界改为 $t/\sqrt3$，指数不变。`expand`、`dot_three`、`triangle` 给出下文 (1) 使用的向量求和式，允许证书向量不归一化。详见 [Lean 记录](target.md)。

## 2. 传递三角形的张量积

固定 $j-i=r,l-i=s$ 和 i 的奇偶，要求 $r,s,s-r\ne0$，于是三条有向边所在组都固定。F 为三边 $i\to j,i\to l,j\to l$ 全被删的 i，$f=|F|$。用 [W23](energy_triangle.md) 的 $X=A_i,Y=B_j,Z=B_l,W=A_j$，三点为 $p_1=(X,Y),p_2=(X,Z),p_3=(W,Z)$。将 $\sum_{i\in F}v_{p_1}\otimes v_{p_2}\otimes v_{p_3}$ 与三组 w 的张量积作内积，再用柯西，得

$$ f^2t^6\le \sum_{i,i'\in F} K_1(\Delta X,\Delta Y)K_2(\Delta X,\Delta Z)K_3(\Delta W,\Delta Z).\tag{1} $$

固定 $\Delta W=d,\Delta Y=e$，其重数 $\ll_\lambda N/(1+|d|)$。零差时直接用 W 单射；非零时按 [W23 §3](energy_triangle.md)，$u=|d|/M$，倒数差导数模 $\gg u$，自变量范围长 $O_\lambda(1/|d|)$。这也适用于 $|d|=1$。

故固定 d，在 (1) 右边每个四差组合的重数都不超过上述上界。放宽其余三差到所有整数，按 $\Delta Y,\Delta X,\Delta Z$ 的次序求和，依次用三个核的单坐标和界，乘积的和至多 1。最后对 $|d|\le M$ 求和，得

$$ f^2t^6\ll_\lambda N\log(2N).\tag{2} $$

取 $t=C_{\lambda,\rho}(\log(2N)/N)^{1/6}$，常数充分大且 N 足够大。共有 $O(N^2)$ 组位移和奇偶，故被删的传递三角形至多 $O_\lambda(C_{\lambda,\rho}^{-3} N^3)$，取常数使其小于 $|T|^3/20$。由 [W23 §2](energy_triangle.md) 的竞赛图计数，至少 $|T|^2/100$ 个无序对两向均保留。按该文去掉近对、限制两个区间、合并奇偶，得到目标上界。两坐标允许固定有界误差时用二项和重数与平移的柯西界。

## 3. 应用到原列 (W28)

在 [W24](two_axis_power.md) 取 $M=\lfloor n^{3/7}\log^{1/7}(2n)\rfloor$。在 [W12 §§2–3](power_transfer.md) 的归一化四次迹中，去掉频率因子 $|k'|^{-4}$ 后，上界是

$$ O_{\delta,h}\left((\log(2M)/M)^{1/3}+M^2/(n|k'|)+M/n+(1+|k'|)/n\right)\ll_{\delta,h} n^{-1/7}\log^{2/7}(2n) $$

对 $1\le |k'|\le\sqrt n$ 成立。开四次根、求和并恢复偏差，平移误差为 $O_{\delta,h}((n/H)n^{-1/28}\log^{15/14}(2n))$。故 W24 的整层分离对任意固定 $0<\xi<1/28$、$n^{1-\xi}\le H\le\lambda n/2$ 成立。该页证明为候选，尚未独审或形式化；偏差有界的情形仍无此推论。
