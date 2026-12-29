# A 第二次盲推｜凸图矩的去损失、跨块重数与二元组权

**候选证明，待交叉复核。** 未读当批主稿、他组稿和共享记录。以下证明 D207 的 $t>6$ 版（引用 §25 的外部三重能量定理），另给不使用该定理的 $t>10$ 版。应用于上次 [independent.md](independent.md) 的同一子列，得任意固定非零整数系数、$s\ge4$ 的众数修正版。二分 $2+2$ 用单变量 Gram 矩阵的有界核部分截秩，不要求系数为单位。跨块重数界在所有满足极差条件的块上合计；最终有界关联式再去掉该条件。

## 1. D207 的两个局部估计

设 $P_0,\ldots,P_{q-1}$ 为整数，增量严格递增，极差至多 $Dq$，$q\ge2$。减去 $P_0+i(P_1-P_0)$ 只作整系数剪切和常相位，以下已减去，$0\le a_i=P_{i+1}-P_i\le Dq$，$a_{i+1}-a_i\ge1$。记 $e(x)=\exp(2\pi i x)$，

$$F_z(\theta,\gamma)=q^{-1}\sum_{i=0}^{q-1} z_i e(P_i\theta+i\gamma),\quad |z_i|\le1.$$

均用概率环面。要证对所有实 $t>6$，$\iint|F_z|^t\ll_{D,t}q^{-3}$，权也允许任意。频率点列 $\xi_j=(\theta_j,\gamma_j)$ 称分离，若不同点之间 $\max(q^2\|\Delta\theta\|,q\|\Delta\gamma\|)\ge1$。记 $v_j(i)=e(P_i\theta_j+i\gamma_j)$，秩 i 用概率范数。

**局部对偶界。** 若一簇分离点的 $\theta$ 落在长 $1/q$ 的单弧内，$|b_j|\le1$，簇大小 m，则

$$\left\|\sum_j b_j v_j\right\|_{L_i^2}\ll_D m^{5/6}.\tag{1}$$

给出初等的连续化细节。以节点 $x_i=i/q$、$f(x_i)=P_i/q^2$，将 $f(x_i)-x_i^2/4$ 作分段线性插值，端部按末斜率延至 1，再加回 $x^2/4$。所得 f 一致 Lipschitz，$f-x^2/4$ 凸。曲线 $V(x)=(f(x),x)$ 上推前 $dx$ 得 $\mu$。有 $\|\mu^{*3}\|_\infty\ll1$：在立方体 $[0,1]^3$ 内固定 $\sum x_i=3u$，平面上以 $(u,u,u)$ 为心用半径 R 和方向参数。沿每条射线，$\sum f(x_i)-R^2/4$ 为凸且从最小点出发（Jensen），故 $\sum f$ 相对 $R^2$ 的增量比至少 $1/4$。面积元 $R\,dR\,d\omega$ 推前有界，再对 u 积分，线性换元只有绝对常数。此证不需 f 有连续二阶导数。

由卷积 Cauchy 和 Plancherel，$\|\widehat{h\mu}\|_{L^6(\mathbb R^2)}\ll\|h\|_{L^2(\mu)}$：三重卷积平方积分至多 $\|\mu^{*3}\|_\infty\|h\|_2^6$。对任意单位分离的实频率列亦有相同 $\ell^6$ 采样界，因取固定光滑紧支函数在曲线所在有界盒上为 1，其 Fourier 变换再生 $\widehat{h\mu}$，用 Hölder 和平移 Schwartz 核的有界重叠即可。对偶得单位分离实频率 $\omega_j$ 的指数和 $V_*(y)=\sum b_j e(\omega_j\cdot y)$ 在曲线上的 $L^2$ 范数 $\ll_D \|b\|_{6/5}$，任意平移曲线同样成立。

减去公共频率后，取 $\theta$ 短弧、$\gamma$ 一周期的代表，$\omega_j=(q^2\Delta\theta_j,q\Delta\gamma_j)$ 单位分离且模 $O(q)$。频带 $O(q)$ 的再生核给

$$|V_*(V(x_i))|^2\ll\int q^2(1+q|y|)^{-5}|V_*(V(x_i)+y)|^2dy.$$

对 $x\in[x_i,x_i+1/q]$，将右边 $V(x_i)$ 换为 $V(x)$ 只损常数（平移核中心），按 x 积分再合并，用上述平移曲线界即得 (1)。

**离散振荡。** $0<|d|\le1/2$，相位 $dP_i+bi$ 的步差 $d a_i+b$ 单调且相邻相隔至少 $|d|$。在步差的一段单位周期内，距整数 $\le\sqrt{|d|}$ 的项数 $O(|d|^{-1/2})$，其余由单调一阶差分求和界也是 $O(|d|^{-1/2})$。后者可将相邻指数作差，乘 $1/(e(d a_i+b)-1)$ 分部求和，此因子在远离整数的区间总变差 $O(|d|^{-1/2})$。共 $O_D(1+q|d|)$ 个周期。所以任意连续秩区间，若另乘在每个步差周期内上确界及总变差均 $O(1)$ 的系数，则

$$q^{-1}\left|\sum_i b_i e(dP_i+bi)\right|\ll_D \sqrt{|d|}+1/(q\sqrt{|d|}).\tag{2}$$

步差跳过整数或末点没有后继时，分段端点每段至多另付常数。此处无需上界控制每次二阶差分。

## 2. 初等大值数：$t>10$

取 $0<\tau\le1$，任意分离的 $|F_z|\ge\tau$ 点列，长度 N。以下常数可依赖 D。若 $q\le C_D\tau^{-4}$，则 $N\ll q\tau^{-4}$：$\int |F_z|^4\le2/q^2$，因为固定秩和时严格凸性使两点和至多有两种有序表示。频带 $O_D(q^2)\times O(q)$ 再生核给 $\sum_j |F_z(\xi_j)|^4\ll_D q^3\int |F_z|^4$，同上使用分离性。否则将 $\theta$ 分成长至多 $c_D\tau^4$ 的 $O_D(\tau^{-4})$ 个区间。每段内再分长 $1/q$ 的小格。对段中 M 个点，选 $|b_j|=1$ 使 $\tau M\le\|\sum b_j v_j\|_2$。同格与相邻格的内积总贡献由 (1) 和 Cauchy 至多 $C_D\sum m_i^{5/3}\le C_D M^{5/3}$，$m_i$ 是格内点数。非相邻格由 (2) 每对至多 $\tau^2/2$，先取 $c_D$ 小、$C_D$ 大。故 $M\ll_D\tau^{-6}$，

$$N\ll_D\tau^{-10}.\tag{3}$$

取极大分离集后每点覆盖面积 $O(q^{-3})$，层饼积分得到 $t>10$。这一段也给后文所需的多项式点数上界。

## 3. 短块与局部秩相位的连续分组：$t>6$

外部输入仅为 [§25 引用的 Cushman–Demeter–Wu 三重能量定理](../../../shift_energy.md#L384)：任意 H 个严格凸图像上的点，三重和能量 $\ll_\epsilon H^{3+\epsilon}$。严格凸插值如 §1。故任意模至多 1 的权，归一化指数和的六次矩 $\ll_\epsilon H^{-3+\epsilon}$，由展开后取绝对值得到。未另审外部论文。

仍取上述 N 个大值点，$H=\lceil C_D\tau^{-12}\rceil$，常数足够大使 $H\ge N+10$，$H\ge 10/\tau$。若 $q<H^4$，直接在 q 点用外部界及分离采样得 $N\ll_{D,\epsilon}\tau^{-6}q^\epsilon\ll_{D,\epsilon}\tau^{-6-48\epsilon}$。下设 $q\ge H^4$。

取 $b_j$ 模 1 对齐大值，记 $V_i=\sum_j b_j v_j(i)$，则 $\tau N\le |q^{-1}\sum z_i V_i|$。将此平均换为 $q^{-1}\sum_{u=0}^{q-H} H^{-1}\sum_{l=0}^{H-1} z_{u+l} V_{u+l}$，两端代价 $\le2HN/q\le\tau N/2$。按二进 $L\ge1$ 分起点 u，令 L 是满足 $a_{u+H-2}-a_u\le LH$ 的最小二进数。此类起点比例 $p_L\ll_D 1/L$，因全体极差之和至多 $DqH$。记

$$R_{u,l}=P_{u+l}-P_u-la_u,\qquad 0\le R_{u,l}\le LH^2.$$

固定 L，等分 $\theta$ 为 $LH^2$ 个区间 I，中心 $\alpha_I$；$j\in I$ 指 $\theta_j\in I$，$d_j=\theta_j-\alpha_I$。在每个 I 内按 $d_j$ 以宽 $1/(qH)$、$\gamma_j$ 以宽 $1/H$ 分成小矩形（最后一格可短）。按小矩形占用数 $[m,2m)$ 分层，m 二进，**每层同时使用全部 I**。记该层总点数 $N_m$，非空小矩形数 $K_m\le N_m/m$。下面固定一层，所有求和限于该层。

取非负光滑 $\chi$ 支于 $(-1/10,1/10)$、积分 1，故 $|\widehat\chi(x)|\gg1$ 对 $|x|\le1$。令 $\chi_H(t)=\sum_{j\in\mathbb Z}\chi(H(t+j))$。连续变量 $\eta\in\mathbb T$ 用测度 $H d\eta$。对 $h\ge0$ 令

$$B_{I,u,h}(\eta)=\sum_{j\in I} b_j v_j(u)(LH^2d_j)^h\chi_H(\gamma_j+d_j a_u-\eta),$$
$$A_{I,u,h}(\eta)=H^{-1}\sum_{l<H}\frac{z_{u+l}}{\widehat\chi(l/H)}\left(\frac{R_{u,l}}{LH^2}\right)^h e(\alpha_I R_{u,l}+l\eta).$$

取 $0^0=1$。展开 $e(d_j R_{u,l})$，并用 $\int \chi_H(t-\eta)e(l\eta)H d\eta=e(lt)\widehat\chi(l/H)$，该层局部平均**恰为**

$$\sum_{h\ge0}\frac{(2\pi i)^h}{h!}\sum_I\int A_{I,u,h} B_{I,u,h}\,H d\eta.\tag{4}$$

对属于 L 的 u，$R_{u,l}$ 为严格凸整数列，系数有绝对上界，$A^3$ 在第一频率的次数至多 $3LH^2$。等距采样每个频类至多四项，故由外部界

$$\sum_I\int |A_{I,u,h}|^6 H d\eta\ll_\epsilon L H^\epsilon.\tag{5}$$

注意只有 A 需要限于该起点类；估计 B 的二次矩时将 u 补全为所有起点，以保留相位消去。

### 3.1 B 的平方和

下证一致于 h，

$$q^{-1}\sum_{u=0}^{q-H}\sum_I\int |B_{I,u,h}|^2 H d\eta\ll_D K_m m^{5/3}.\tag{6}$$

先看单个小矩形 J 的和 $B_J$。在 $\eta$ 上 Parseval 得

$$\int|B_J|^2H d\eta=H^{-1}\sum_{k\in\mathbb Z}|\widehat\chi(k/H)|^2\left|\sum_{j\in J} b'_j v_j(u)e(k(\gamma_j+d_j a_u))\right|^2,$$

其中 $|b'_j|\le1$，Fourier 符号可由 $k\mapsto-k$ 统一。取 J 内公共 $d_0$，去掉公共相位 $e(kd_0a_u)$。剩余各系数随 u 的逐步变化模至多 $2\pi|k|(a_{u+1}-a_u)/(qH)$。从初值加各步变化乘秩尾指示，用 (1) 及二范数三角不等式，内和的 u 概率二范数至多 $C_D m^{5/6}(1+|k|/H)$。故单矩形的平均平方积分为 $O_D(m^{5/3})$。

同 I 中 $d$ 格号相差至多 1 的两小矩形，若 $\eta$ 支撑有交，$\gamma$ 格循环距离至多 $O_D(1)$，因为 $a_u\le Dq$。这部分每格只有有界个邻居，用单矩形界及 Cauchy 即可。其余同 I 点对，$1/(qH)\le |d|=|d_j-d_{j'}|\le1/(LH^2)$。积分 $\eta$ 后，除常系数外为

$$e(dP_u+bu)\,\Phi_H(b+d a_u),\qquad b=\gamma_j-\gamma_{j'},\quad \Phi_H(x)=H\int\chi_H(x-y)\overline{\chi_H(-y)}dy.$$

$\Phi_H$ 每周期上确界和总变差均 $O(1)$（固定光滑自相关缩放后周期化）。因 $a_u$ 单调，(2) 给每对平均 $O_D(H^{-1}+\sqrt{H/q})=O_D(H^{-1})$。故总计 $O_D(N_m^2/H)\ll_D N_m\ll K_m m^{5/3}$。这证明 (6)。若先把 u 限于任意稀疏起点类再逐对取和，(2) 不再适用；这里用的是非负的完整平方积分。

### 3.2 合并

每个 u、每个小矩形在 $\gamma_j+d_j a_u$ 上所占弧长 $O_D(1/H)$，故 B 的支撑在 $\sum_I H d\eta$ 下至多 $C_D K_m$。在 L 类起点上，对 (4) 在联合测度 $q^{-1}\sum_u\sum_I H d\eta$ 用指数 $6,2,3$ 的 Hölder，第三因子取支撑指示。由 (5)、(6) 每个 h 的代价至多

$$C_{D,\epsilon}(p_L L H^\epsilon)^{1/6}(K_m m^{5/3})^{1/2}(p_L K_m)^{1/3}\ll_{D,\epsilon} L^{-1/3}H^{\epsilon/6}N_m^{5/6}.$$

对 h 用阶乘求和，L 二进可和，占用层 m 至多 $O(\log(2N))$ 层。于是

$$\tau N\ll_{D,\epsilon}H^{\epsilon/6}(\log(2N))^{1/6}N^{5/6}.$$

结合 (3) 及小 q 情形，对每个 $\delta>0$ 有 $N\ll_{D,\delta}\tau^{-6-\delta}$。极大分离覆盖后取 $0<\delta<t-6$ 层饼积分，得到

$$\boxed{\iint|F_z|^t\ll_{D,t}q^{-3}\quad(t>6).}\tag{D207}$$

代价中的 $H^\epsilon$ 只依赖阈值，不是原长度 $q^\epsilon$。未主张 $t=6$。初等 (3) 亦已足够给任意固定阈值的有界弧数，故上次第一黑盒不再需要：给 $q^{-1}\sum z_i e(P_i\theta)$ 的大值点配上剪切后的 $\gamma$，$\theta$ 彼此距至少 $q^{-2}$ 就有上述分离。

## 4. 跨块重数：只删精确的零秩

回到 [上稿 §1](independent.md#L5) 的 M 二进尺度、正密度合法上半段、(F)、P203 子列，$q=\lfloor\beta Q\rfloor$、$B\asymp n/q$ 个不交秩块，$Bq^2\asymp X$。本节合计全部步极差 $\le Dq$ 的块 U。$P_i$ 为块内真实前缀，$a_U=P_1-P_0\in[n/2,n]$，相邻块首步至少相差 q。固定任意非零整数 $c_1,\ldots,c_s$，$s\ge4$。记

$$h=k+j_Ua_U+t_U+\sum_j c_j(P_{i_j}-P_0),\quad \ell=\sum_j c_j i_j,\quad L=\ell+j_U.$$

$k=O(X)$ 全局共用，$j_U=O(q),t_U=O(q^2)$ 逐块任选，均为整数。$m_{U,\ell}(h)$ 为有序元组重数。二维 Parseval、Hölder 和每个 $c_j$ 的整倍映射保持 Haar 测度，给

$$\sum_{\ell,h} m_{U,\ell}(h)^2=q^{2s}\iint\prod_j |F_1(c_j\theta,c_j\gamma)|^2\le q^{2s}\iint |F_1|^{2s}\ll_{D,s}q^{2s-3}.\tag{7}$$

无需单个秩和的逐项界。对固定 h 只计 $L\ne0$，有 $h-k=L a_U+O_{D,c}(q^2)$。因 $q^2=o(n)$，所有可行 $|L|\asymp |h-k|/n$，同号，落在固定倍区间 $[T,CT]$，$1\le T\ll q$（无项时不计）。给定 L 时可行首步范围长 $O(q^2/T)$，故至多 $O(1+q/T)$ 个块，每块唯一 $\ell$。重叠数总计 $O(T+q)=O(q)$，没有对全体 $1\le|L|\ll q$ 直接求调和和。以 $m(h)$ 计所有这些块中 $L\ne0$ 的总重数，Cauchy 给

$$\boxed{\sum_h m(h)^2\ll q B q^{2s-3}\ll n q^{2s-3}.}\tag{8}$$

等价地 $\sum_h(m(h)/(Bq^s))^2\ll X^{-1}$。若要求包括极差无统一界的块也享有 (8)，此证明只给固定 D 版本；下文不将坏块比例小当作其重数平方和小。

## 5. 轻峰与两变量分组

沿 [上稿 (2)–(7)](independent.md#L11)，$\lambda$ 为删去 r 重峰后的非负测度，$u=\lambda(\mathbb T)=o(q)$，$\rho=rp$。对每个固定 $M$ 有

$$\sum_{|h|\le MX}|R(h)|^2=o_M(X),\qquad R(h)=I(h)-\rho1_{r\mid h}-\widehat\lambda(h).\tag{9}$$

上稿降尺用 (278) 得任意长 $O(q^{-2})$ 弧的轻权平方和一致消失。上稿 (4) 的弧投影在任意固定非零整数 b 下照用：对弧 J 中的频率取 $b(\gamma_j-\alpha_J)$，分离保持、导数常数可依赖 b，块间有序差乘 b 后仍单射。大值集由 (3) 的投影弧覆盖取 b 倍映射原像，弧数只增加固定因子。因此对 $S_{b,z}=q^{-1}\sum_{x\in U} z(x)e(bx\theta)$，有

$$\mathbb E_U1_{\rm good}\sup_{|z|\le1}\int |S_{b,z}|^t d\lambda=o(1)\quad(t>2),\qquad \mathbb E_U\sup_{|z|\le1}\int |S_{b,z}|^2 d\lambda=O_b(1).\tag{10}$$

此处 b 必须非零，且不随 n 增长。上稿 (4) 取最大弧在块平均之内，不能以逐弧的小量代替。下面解决上稿 Schur 只到三变量的限制。

### 5.1 单变量算子截秩

令 $T_b:L^2(U,\text{概率})\to L^2(\lambda)$，$T_bz=S_{b,z}$。其 Gram 矩阵 $T_b^*T_b$ 在概率核规范下为

$$K_U(x,y)=\widehat\lambda(b(x-y)).$$

对角是 $(u/q)\operatorname{Id}$ 的算子。非对角由 (9) 分成实对称核 $K^0_U=I(b(x-y))-\rho1_{r\mid b(x-y)}$（对角另置零，$|K^0_U|\le1$）及误差。记后者的概率 Hilbert–Schmidt 范数为 $e_U$。由有序差唯一性，$\mathbb E_U e_U^2=o(1)$。给 $0<\varepsilon<1$，令 $\Pi_U$ 为 $K_U^0$ 在绝对特征值大于 $\varepsilon$ 上的投影。秩至多 $\varepsilon^{-2}$，其归一特征函数 $f_j$ 满足 $\|f_j\|_\infty\le1/\varepsilon$，由有界核的特征方程即得。

任意两非零整数 b,c，任意模至多 1 的二元权 $z(x,y)$。对每个 y 按 x 投影，写 $z=\sum_j f_j(x)h_j(y)+z_\perp$，$|h_j|\le1$。对每个 y，$\|T_b z_\perp(\cdot,y)\|_2^2\le\varepsilon+u/q+e_U$，因为余项概率范数至多 1。乘 $e(cy\theta)$ 再平均 y，Jensen 给相同界。投影部分的每项为 $S_{b,f_j} S_{c,h_j}$，平方积分由 Cauchy 及 (10) 的四次矩在好块上平均为 $o_\varepsilon(1)$，一致于全部权（先将 $f_j$ 乘 $\varepsilon$，有限项直接求和）。故先 n 后 $\varepsilon\downarrow0$ 得

$$\boxed{\mathbb E_U1_{\rm good}\sup_{|z|\le1}\int\left|\mathbb E_{x,y\in U}z(x,y)e((bx+cy)\theta)\right|^2d\lambda=o(1).}\tag{11}$$

特别未把 $u/q$ 误估为对角的 Hilbert–Schmidt 范数。任意含至少两个变量的组，固定其余变量后 Jensen 得同一结论。单变量组用 (10) 的二次界。任意非空二分 $P,N$ 至少一组有两项，故两组任意组内权的相位平均之积对 $\lambda$ 的绝对积分，在好块上平均为 $o(1)$，允许任意块移位相位。符号、去首点常数均可吸收。

## 6. 换入真实差指示与众数主项

删去 $L=0$ 时在原有界表达式中付 $O(1/q)$（固定其余秩，任一非零系数解至多一项）。由 (8)、(9) 和 Cauchy，$L\ne0$ 部分在好块平均中换入 $\rho1_{r\mid h}+\widehat\lambda(h)$ 的绝对误差 $o(1)$，一致于所给移位。把轻峰项补回 $L=0$ 至多付 $u/q=o(1)$，故无需平滑删秩。由 (11) 及组间 Cauchy，全部轻峰贡献消失。重峰项补回也只付 $O(1/q)$。

取 $b_U$ 为块内真实前缀模 r 的任一众数，$C_*=\sum c_j$，$k_U=k+j_Ua_U+t_U$。由 [上稿 §5](independent.md#L97) 的块内异类对估计，$\mathbb E_U\mathbb P_{x\in U}(x\not\equiv b_U\bmod r)=o(1)$，所以重峰项可以换为 $\rho1_{r\mid k_U+C_*(b_U-P_0)}$。坏块比例 $O_\sigma(1/D)$，仅在有界原式及众数式去掉好块限制；先 n 后 D。最终

$$\boxed{\mathbb E_U\sup_{|z_P|,|z_N|\le1}\left|\mathbb E_{i_1,\ldots,i_s}\left(I(h)-\rho1_{r\mid k_U+C_*(b_U-P_0)}\right)z_P z_N\right|=o(1).}\tag{12}$$

上式对所有固定 $s\ge4$、任意固定非零整数系数、任意非空二分、一个全局共用 $k=O(X)$ 和逐块 $j_U=O(q),t_U=O(q^2)$ 一致（各界常数固定）。$P_0$ 仍是实际首点，不预设其属于众数类。若只用初等矩界，此证明经 (7) 给 $s\ge6$；$s=4,5$ 使用 §25 外部输入。全程只作盲推，未运行构建。
