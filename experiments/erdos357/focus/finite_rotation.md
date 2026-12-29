# 排除全部有限区间并的一维解析步值旋转

**受限模型候选定理。** 在[步值谱](value_spectrum.md)的短窗假设下，取[宏观条件极限 (Q2)](ramsey_phase.md)。不存在正测集使其上几乎处处的 $\nu_t$ 为一个圆周无理旋转的正密度有限区间并编码，转角来自同一个开区间上的实解析函数。端点可测地随 t 任意变。下文不假设端点精确配对。

由[解析分类 (A1)、(A4)](analytic_rotation.md)及[近似配对](near_pair.md)，只需考虑 $\alpha=a+b/t$，$a\in\mathbb Q$，$b\ne0$，$\rho=|E|=r(\alpha-a)$，r 为非零有理数。由[转移函数 (D1)](rotation_deviation.md)有 $r,ra\in\mathbb Z$。也可直接由 (N1) 得到：相加得 $\|\rho-j\alpha\|\ll n^{-5}$，$|j|\ll\log^{10}n$，清分母后用 $\|l\alpha\|\gg1/(|l|\log^2(2|l|))$ 迫使 $j=r$，进而 $ra$ 整。缩至正测集上 r 固定，$0<\delta\le\rho\le1-\delta$，端点数 $J$ 固定，(N1)–(N3)、计数与转角估计的常数和起始阈值统一。上述选择可测：有限配对逐一检查，半开区间计数的上确界只需有理起点。将 t 换为 $\alpha$，得有界正测集 D，雅可比有正上下界。仍写 $P_v$ 为 (A3) 的开集。将证明对全部充分大素数 v 有

$$ \int_D v|P_v|\,d\alpha\gg (\log v)(\log\log v)^{3/4}.\tag{F1}$$

这与 (A4) 对 $[L,2L]$ 的素数求和矛盾。以下隐常数可依赖上述统一参数。

## 1. 短轨道上的二次差分

写 $Tz=z+\alpha$，$f=1_E-\rho$，$D_x=\sum_{i=0}^{x-1} f\circ T^i$，$B_N=\sum_{i=1}^N D_i$，$N=\lfloor v/\rho\rfloor$。取固定 $C>10/\delta$，由[近似配对 §1](near_pair.md)，长度 $\le Cv$ 的计数误差不超过 $U=C_1(\log\log v)^{1/4}$。取 Z 使 $[0,Cv]$ 的全部位在 $c/v$ 邻域不变，删去切点邻域即可。对 $0\le x\le v+2$，定义

$$ R_x=B_N(T^xZ)+N D_x(Z),\quad R_{x+1}-R_x=D_N(T^{x+1}Z),\quad \Delta^2R_x=f(T^{x+N+1}Z)-f(T^{x+1}Z).\tag{F2}$$

差分在下标存在时取。$W_x$ 表示从 x 起最先 v 个占用位置的**绝对**位置之和。把 $[x,x+N)$ 中的所有占用位置按 $x+N-l$ 加权，改为最先 v 个只增删 $O(U)$ 个权 $O(U)$ 的项（由任意起点的计数误差）。故

$$ W_x=v(x+N)-\rho N(N+1)/2-B_N(T^x Z)+O(U^2).$$

记 $i_x=\rho x+D_x(Z)$ 为 x 之前的非负占用数，$F_x=W_x-vi_x/\rho$。于是 $F_x=c_v-R_x+O(U^2)$，因 $|N-v/\rho|\le1$。取 $m_0$ 为 a 分母和 $|r|$ 的公倍数。按 (A3) 移根，$m_0P_v$ 包含以 $m_0 Z+m_0(\alpha-a)F_x/v$ 为中心、半径 $m_0 c/v$ 的开弧，因移除的项 $m_0 i_x/r$ 为整数。$i_{x+1}-i_x$ 为 0 或 1；窗口移动时，进入与离开两位置之差为 $v/\rho+O(U)$，故 $|F_{x+1}-F_x|\ll U$。

若 $v|P_v|<v^{1/2}$，将各弧扩大 $O(U)$ 倍即覆盖从最小到最大实中心的区间模 1，扩张并长 $\ll U |P_v|=o(1)$，如[原轨道估计 §1](rotation_deviation.md)。不可能绕满一圈，故

$$ \operatorname{osc} R\ll U v|P_v|+U^2\le v^{3/5}.\tag{F3}$$

## 2. 轨道 Fourier 系数的计算

以 $e(x)=\exp(2\pi i x)$ 记字符，$\bar R=v^{-1}\sum_{x=0}^{v-1}R_x$。对 $1\le|m|\le v^{1/12}$，在 (F3) 分支上有

$$ C_m=\frac1v\sum_{x=0}^{v-1}(R_x-\bar R)e(-mT^x Z)=\frac{e(m\alpha)(e(mN\alpha)-1)}{(e(m\alpha)-1)^2}\widehat f(m)+O(v^{-1/5}).\tag{F4}$$

确实对 (F2) 二次差分作同样平均，左侧为 $(e(m\alpha)-1)^2 C_m+O(v^{-2/5})$，仅首尾至多四项。右侧用单区间计数误差和分部积分换成圆周积分，因被积函数变差 $O(1+|m|)$，误差 $O((1+|m|)\log^3 v/v)$。再用转角下界除掉平方因子，误差 $O(v^{-2/5+1/6}\log^4 v)=O(v^{-1/5})$。由 (N3) 还得

$$ |C_m|\ll \frac{\log^{10}v}{|m|\,\|m\alpha\|}+O(v^{-1/5}).\tag{F5}$$

## 3. 单频下界不依赖配对位移

置 $K=(\log v)^{1/3}$，$H=(\log v)^{1/2}$，$W=(\log v)^{20}$。在完整二进段 $[Q,2Q)\subset[v^{1/30},v^{1/15}]$ 中选既约 $p/q$，令 $e_q=q\alpha-p$，要求

$$ \frac1{Hq}\le |e_q|\le\frac1{Kq},\qquad \min_{1\le l\le J}|\sin(\pi l N e_q)|\ge c_0.$$

其中 $c_0>0$ 充分小，只依赖 J。权为 $A_q=1/(q|e_q|)$。若还有被选 r' 满足 $q<r'\le Wq$，删去 q（用原始集合判断）。剩余权和记 Y。对每个保留的 q，有某 $1\le l\le J$ 满足

$$ |\widehat f(lq)|\gg |e_q|/q.$$

证明：令左右端点各自的 $e(-qA_i)$、$e(-qB_i)$ 分别组成两组单位复数。两组乘积之差模为 $|1-e(q\rho)|\gg |e_q|$，因 $r,ra$ 整且 r 非零。由 Newton 恒等式，乘积为前 $J/2$ 个幂和的固定多项式，在有界盒上 Lipschitz，故某个幂和之差至少为常数倍 $|e_q|$。分部积分即得。用 (F4) 得 $|C_{lq}|\gg A_q$。

对每个保留 q 取这样的 $l_q$，用 [Riesz 积](sturmian.md) $P(z)=\prod_q (1+\cos(2\pi l_q q z+\phi_q))$，相位使 $R_x-\bar R$ 与 P 在该轨道上相乘平均时各单频贡献 $|C_{l_q q}|$。若保留数为 d，$2^d=v^{o(1)}$ 由比率 W 得。所有非空带符号频率和 m 非零，$|m|\le v^{1/12}$，故 P 的轨道平均为 $1+o(1)$（几何和及转角下界，系数绝对和 $2^d$）。多频项首末下标为 $i<j$ 时，$|m|\ge q_j/2$ 且 $\|m\alpha\|\ge|e_{q_i}|/2$，后者因其余误差和至多 $J(H/K)|e_{q_i}|/(W-1)$。由 (F5) 及同端下标的系数绝对和 $2^{j-i-1}$，总损失

$$ \ll \frac{\log^{10} v}{W-2}Y+2^d v^{-1/5}=o(1)Y+o(1).$$

由 $P\ge0$，(F3) 给 $Y\ll 1+U v|P_v|+U^2$。此式在另一分支 $v|P_v|\ge v^{1/2}$ 亦成立，因 $Y\ll H\log v$。

## 4. 在任意正测角集上保留足够的权

先不删 q，记权和为 $Y_0$。在包含 D 的固定有界区间内工作，令线性函数 $\rho=r(\alpha-a)$ 在该区间有固定正上下界。对任意固定子区间 I，每个完整二进段的权在 I 上积分 $\gg |I|\log(H/K)$，常数一致，起始 v 可依赖 I。证明同[配对证明 §3](paired_rotation.md)：I 中间一半有 $\gg |I| Q^2$ 个既约中心，正误差部分在每中心贡献 $\gg q^{-2}\log(H/K)$。用 $v/\rho$ 代替 N 并加倍正弦门槛，误差 $\le\pi J/K=o(1)$；变量 $ve_q/\rho$ 对 $e_q$ 的导数 $\asymp v$，最小 $v|e_q|\ge v^{14/15}/H\to\infty$，故每一完整周期有固定正比例过关，首尾损失可忽略。

该下界能从有限区间并转至 D。具体地，按[配对证明 §4](paired_rotation.md)的分层上界，去正弦门槛后单段权 $Z_Q\le H$（两个既约中心的行列式给分母比 $\ge K-1$），$\int Z_Q\ll\log(H/K)$，且对二进 $R>Q$ 有

$$ \int Z_Q Z_R\ll\log^2(H/K)+ H(Q/R)^2\log(H/K).$$

常数与 K,H 无关：单个中心积分 $\le 2\log(H/K)/q^2$，单段中心间距 $\ge1/(4Q^2)$，每层只有 $O(Q^2)$ 个区间。故 $\int Y_0^2\ll (\log v)^2\log^2(H/K)+H\log v\log(H/K)$。以固定精度的有限区间并逼近 D，柯西控制对称差，得 $\int_D Y_0\gg_D \log v\log(H/K)$。

最后估计删除损失。固定 $p/q$，若较大的分母 $s\in[R,2R)$，$R=2^j q$，$j\ge0$，对应中心 $p'/s$ 的容许区间与前者相交，则

$$ 1\le |ps-p'q|\le 3R/(Kq).$$

每个非零行列式给 s 一个模 q 剩余类，每个 s 唯一确定 $p'$，故至多 $O((R/q)^2/K)$ 个这样的分数。交集长度至多 $2/(KR^2)$，被删权至多 H。对 $O(\log W)$ 个 R、每个 q 的 $O(q)$ 个 p 及所有 q 求和，得

$$ \int_D(Y_0-Y)\ll (\log v)(\log W) H/K^2=o(\log v).$$

所以 $\int_D Y\gg_D \log v\log\log v$，代入 §3 末的不等式得 (F1)。证毕。

**范围。** 此论证仍要求宏观条件分布有解析的一维转角和有限区间并编码；没有从合法列推出这些假设。未经独立审阅或完整 Lean 验证。
