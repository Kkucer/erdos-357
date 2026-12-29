# 单区间及端点可配对的旋转编码排除

**受限模型候选。** 在[解析转角分类](analytic_rotation.md)中，若在正测集上 $E_t$ 的左端点能与右端点配对，且每对之差是对应转角的整数倍模 1，则矛盾。特别由[平方可积转移 (D1)](rotation_deviation.md)，**单个区间全部排除**，无需预设长度等于转角。以下从 (A1)、(A4) 出发。

## 1. 转移与窗口投影

令 $\alpha=a+b/t$，$\rho=|E_t|=r(\alpha-a)$。可限至正测子集上 r 固定、$0<\delta\le\rho\le1-\delta$，区间数及配对所用整数均有固定上界。若 $\rho=1$ 在正测集上成立，已违反 (A1)。换变量 $t\to\alpha$ 得有界正测集 D，雅可比有固定正上下界。取 $T x=x+\alpha$，$f=1_E-\rho$。配对给出

$$ f=G\circ T-G,\qquad G(x)=-r x+c+\text{整数值阶梯函数}\quad(0\le x<1),\tag{B1}$$

其中 $r\ne0$ 是整数，$ra$ 也是整数。确实对左端点 L、右端点 $R=L+h\alpha$，对应有向圆弧指示减均值为 $\{x-R\}-\{x-L\}$，按 h 正负望远镜求和即可。重配后两指示和的所有跳跃相同，减均值后相等。G 可取均值零，斜率是 $-\sum h$；$\rho\equiv\sum h\alpha\pmod1$ 与 (A1) 在正测集上比较、按整数数据分组即得。G 有一致有界的变差、范数、跳点数及整数跳高，跳高之和为 r（含 0 处）。

取大素数 v，$N=\lfloor v/\rho\rfloor$，$S_N(x)=\sum_{i=1}^N G(T^i x)$。令 W 为编码相位 x 下最先 v 个非负占用位置之和。由 (B1)，前 N 位占用数与 v 相差 $O(1)$，各空隙有界，故

$$ W=Nv-\sum_{l=0}^{N-1}(N-l)1_E(T^l x)+O(1)=c_v+NG(x)-S_N(x)+O(1).$$

取 $m_0$ 为 a 的分母及 $|r|$ 的公倍数，$W=vq+j$。把根移到 q，用 [投影 (A3)](analytic_rotation.md)，可见 $m_0 P_v$ 包含如下相位（避开切点）：

$$ m_0 x+m_0(\alpha-a)W/v=c'_v-\frac{m_0(\alpha-a)}v S_N(x)+O(1/v)\pmod1.\tag{B2}$$

因为 $m_0(\alpha-a)N/v=m_0/r+O(1/v)$，(B1) 中的整数阶梯项消去。常数 $c_v,c'_v$ 可依赖 $\alpha$，不依赖 x。

## 2. 振幅怎样给出实际弧长

固定足够大的 C，使 §1 用到的占用位置及 $S_N$ 的移动都在 $[0,Cv]$ 内。对小固定 $\xi>0$，只去掉

$$ \mathcal B_v=\{\alpha:\exists 1\le j\le Cv,\ \|j\alpha\|<\xi/v\}.$$

在所用有界区间内其测度 $O_C(\xi)$。对其余 $\alpha$，任意长度 $1/v$ 的 x 区间只遇 $O_{C,\xi}(1)$ 个切点（E 或 G 每个端点的前 Cv 次逆移至少间隔 $\xi/v$）。故每个 x 附近距离 $1/v$ 内都有长 $\gg_\xi1/v$ 的子弧，W 不变，且 $S_N$ 较原值只差 $O_\xi(1)$，后者由跳数和斜率得出。用 (B2) 左侧的**精确**线性相位，此弧在 $m_0P_v$ 中提供长 $\gg_\xi1/v$ 的开弧。

另一方面 $S_N$ 的每个跳跃有界（每个 G 跳点至多贡献一次），故其取值在最小到最大之间是 $O(1)$ 网；不需要单向跳跃。将 $m_0P_v$ 的上述弧扩大固定倍数便盖住 (B2) 右侧去掉误差、$S_N$ 遍历整个振幅区间时的像。即便绕圈，$\operatorname{osc} S_N\ll v$，故该像长 $\gg \operatorname{osc} S_N/v$。逐连通分支扩大，得到

$$ \operatorname{osc} S_N\ll_\xi 1+v|P_v|\qquad(\alpha\in D\setminus\mathcal B_v).\tag{B3}$$

## 3. 有限个跳点的 Riesz 积

沿用[锯齿振幅证明 §§2–3](sturmian.md)。令 J 为 G 的跳点数上界，$b_i,\Delta_i$ 为跳点及跳高。对每个正整数 q，有

$$ \max_{1\le l\le J}\left|\sum_i\Delta_i e(-lq b_i)\right|\ge c_*>0.$$

否则取紧极限，固定有限种跳高数据之一，将重合的圆周点合并。前 J 个矩全零，由非零节点的 Vandermonde 行列式，合并后权全零，与总跳高 r 非零矛盾。由分部积分有 $2\pi i m\widehat G(m)=\sum_i\Delta_i e(-mb_i)$，$m\ne0$。

取常数 K 足够大，再取固定 $H>2K$。在 $1\le q\le\sqrt v$ 中选既约 $p/q$，$e_q=q\alpha-p$，

$$ 1/(Hq)\le |e_q|\le1/(Kq),\qquad \min_{1\le l\le J}|\sin(\pi l N e_q)|\ge c_1,$$

其中 $c_1$ 足够小，只依赖 J。置 $A_q=1/(q|e_q|)$。对每个 q 选达到上述矩下界的 $l_q$，则 $|\widehat S_N(l_q q)|\gg A_q$。在 Riesz 积中改用频率 $l_q q$。对多频项最小及最大所选下标 i,j，仍有 $|m|\ge q_j/2,\ \|m\alpha\|\ge|e_{q_i}|/2$，因 K 可远大于 J。故系数模 $\ll A_{q_i}q_i/q_j$，隐常数仅依赖 G 的统一变差界。求和仍是 $O(1/K)\sum A_q$，取 K 足够大得

$$ \operatorname{osc} S_N\gg\sum A_q=:Y_v.$$

只取完整二进段。为估计 $Y_v$，可把正弦条件中 N 先换成 $v/\rho$ 并将门槛加倍，这给下界，因为 $J|e_q|\le J/K$。在每个分数的小区间中，变量 $e=e_q$，$ve/\rho=v e/(r(p/q+e/q-a))$ 导数模 $\asymp v$，且 $\rho$ 有正上下界（先在 D 所在的一个稍大固定区间上工作）。模一每周期使所有正弦过关的比例有固定正下界，故[锯齿证明 §3](sturmian.md)的每分数下界 $\gg\log(H/K)/q^2$ 不变。可见

$$ \int_D Y_v\gg |D|\log(H/K)\log v.$$

## 4. 一致扣掉坏角

给出二阶矩以便 $\xi$ 在 H 之前选定。令 $Z_Q$ 是 $Q\le q<2Q$ 中不加正弦条件的权和，$\le H$。对任意子区间 I，既约中心间距 $\ge 1/(4Q^2)$ 且每个中心的总积分 $\ll\log(H/K)/Q^2$，故

$$ \int_I Z_Q\ll (|I|+Q^{-2})\log(H/K).$$

若 $R>Q$ 是另一二进尺度，将 $Z_Q$ 按高度分层，每个水平集为 $O(Q^2)$ 个区间的并（在有界角区间内）。逐层应用上界，得

$$ \int Z_Q Z_R\ll \log^2(H/K)+ H(Q/R)^2\log(H/K).$$

对角用 $Z_Q^2\le H Z_Q$，故 $\int Y_v^2\ll (\log v)^2\log^2(H/K)+O_H(\log v)$。由柯西，先定足够小的 $\xi$，所有固定 H 在充分大 v 时仍有 $\int_{D\setminus\mathcal B_v}Y_v\gg |D|\log(H/K)\log v$。用 (B3) 后令 H 任意大，得 $\int_D v |P_v|/\log v\to\infty$，对素数求和违反 (A4)。证毕。

**边界。** 有限区间并的 (D1) 未必自动给出端点配对，本文不假定这种逆命题。未排除一般可测编码，或一般平稳步值过程。未独审或形式化。
