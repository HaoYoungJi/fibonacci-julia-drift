# 32 阶 Fibonacci 的实轴与复平面对照

本次计算固定 $\ell=32$，层号增加表示进入更深的临界邻域。**同一套返回规则给出相反的样本平均位移。** 两组初值分别按实轴长度和复平面面积抽取。实轴的 wild attractor 讨论其 basin 的一维测度。整条实轴的二维测度为零，所以该 basin 在实轴上即使有全长，也不能据此推出 Julia 集有正面积。

## 1　数值上，差别在哪里

先看 [dimensions.cpp](dimensions.cpp) 的重整模型。两组各 500 条轨道，每条先走 300 步，再记录 5,000 步，均用 [principal.hpp](principal.hpp) 的同一个函数 jump。每步最多退一层。下表的频率按预热后全部 250 万步统计。

| 初值分布 | 退一层 | 原层 | 升层 | 升层时平均升几层 | 每步净位移 |
|---|---:|---:|---:|---:|---:|
| [实轴长度](real.log) | 14.42% | 25.00% | 60.58% | 7.76 | +4.5568652 |
| [平面面积](plane.log) | 70.15% | 27.37% | 2.47% | 4.33 | −0.5945592 |

正向贡献等于升层频率乘以升层时的平均幅度。实轴上总共升了 11,752,579 层，退了 360,416 层。平面上总共升了 267,444 层，退了 1,753,842 层。**平面样本中升层很少发生**，直接解释了样本平均值为何为负。各轨道均值估计的标准误分别为 0.00507 和 0.00074，仅描述抽样波动。

将逆函数拟合次数从 64 改为 48，调整吸引域的数值阈值，各取 250 条轨道、预热 300 步、记录 2,000 步，得到 [实轴 +4.57748](real48.log) 和 [平面 −0.593456](plane48.log)。初值分布也要与沿轨道的经验分布分开。各取 10 万个未经预热的起点，只算第一步，均值分别为 [实轴 +4.95285](start_real.log) 和 [平面 −0.26055](start_plane.log)。

**几何上可以确定的区别。** 对实对称的单叶 inverse branch $h$，在它映实轴到实轴的区间上，长度按 $|h'|$ 变换。平面面积按 $|h'|^2$ 变换。缩放 $\alpha^k$ 使长度乘 $\alpha^k$，面积乘 $\alpha^{2k}$。例如 $\alpha\simeq0.89418$ 时，缩小十层的两个因子约为 0.327 和 0.107。复平面的角度、可取的逆支以及各自的 invariant density 都会影响最终概率。单独比较这两个因子无法判定 drift 的符号。

## 2　原多项式的独立对照

令 $P_c(z)=z^{32}+c$，候选参数 $c\simeq-1.02258527473511049627$。在 $w=z/c$ 中，$H(w)=P_c(cw)/c=1-tw^{32}$，其中 $t=|c|^{31}$。此计算不读取重整模型的拟合系数。[param.py](param.py) 以 450 位二进制定点运算寻找匹配前 1,346,269 个符号的候选参数。[orbit.py](orbit.py) 用 88 位十进制精度生成临界轨道，核对到 $S_{24}=121393$ 的 closest returns。参数只经过有限组合验证。

[compare.cpp](compare.cpp) 与 [compare_real.cpp](compare_real.cpp) 共用代码，只切换实轴或平面的初值。取 $S_0=1,S_1=2,S_{n+2}=S_{n+1}+S_n$，$d_i=H^i(0)$。初始圆盘 $W_1$ 的半径取正不动点 $R\simeq0.9082174303$。用以下递归条件构造有限层的 central pullbacks，作为 principal nest 的数值近似。

$$
w\in W_n \quad\Longleftrightarrow\quad
|w|<R,\quad H^{S_n}(w)\in W_{n-1},\quad
|\arg(H^i(w)/d_i)|<\pi/32\quad(1\le i<S_n).
$$

从 $W_9\setminus W_{10}$ 开始，每次在当前第 $n$ 层执行 $H^{S_n}$，再测定像的层号。到第 1 层或达到第 24 层即停止，超过第 24 层的落点也记为 24。最多作 32 次返回，每组保留所有起点。

| 起点 | 先到第 1 层 | 先到第 24 层或更深 | 32 步内两端均未到 | 总位移 / 总返回数 |
|---|---:|---:|---:|---:|
| [实轴 16,000 个](real_finite.log) | 3 | 15,997 | 0 | 239,931 / 79,877 ≈ +3.004 |
| [平面 16,000 个](trace9.log) | 15,112 | 368 | 520 | −116,895 / 218,156 ≈ −0.536 |

这里的截断和停止影响数值大小。尤其是实轴上很多向内的长跳被截短。表中比值只用于有限时间对照。它不等于无边界模型的平稳 drift。第 24 层的到达率也不能当成吸引概率或 Julia 集的面积。

- [逐条复算](verify_dimensions.py) 检查了[实轴](real_traces9.txt)和[平面](traces9.txt)共 32,000 条轨道的层号、两端计数及逐步直方图，见[结果](dimensions.log)。
- [快速计算](compare.cpp) 使用 $b_i=H^i(w)/d_i-1$，$b_1=-tw^{32}$，$b_{i+1}=(d_{i+1}-1)((1+b_i)^{32}-1)/d_{i+1}$。其中幂差用五次 $b\mapsto b(b+2)$ 计算。[直接计算](highcheck.py) 用 90 位十进制精度迭代 $H$，在同一分支条件下核对了[平面 42 条轨道的 588 个层号](highcheck.log)及[实轴 12 条的 84 个层号](checkreal.log)，含起始层，均相符。
- [首次返回抽查](first.log) 在 2,500 个平面起点、19,366 段返回中检查了 1,438,777 个中间时刻，未发现提前进入目标层。抽查不能证明所有复分支的定义域均正确。
- [截断对照](verify.log) 在同一批平面起点上只观察 16 次返回，最高层分别设为 16、20、24，总位移除以总返回数分别为 −0.554、−0.540、−0.533。改从第 12 层开始，[8,000 个平面起点](full12.log)得到 −0.552。
- 作为选择偏差的对照，32 步平面样本的每条轨道平均总位移为 −7.306。若只剔除到第 1 层者，剩余 888 条的平均总位移变为 +4.506。若两端都剔除，剩余 520 条为 −2.921。三者的分母均为轨道数。这项人为对照与历史实验如何处理轨道无关。

## 3　为什么把一次退两层拆开不会改变方向

以下比较两个无限延伸的几何模型，忽略命中零点及需要另行指定边界归属的轨道。用 [Buff 的 Lemmas 8–10 和 Theorem D](https://www.math.univ-toulouse.fr/~buff/Preprints/Fibonacci/Fibonacci.pdf) 的归一化及[稿 A](../../complex_excursions.tex)的域记号。取 $f(0)=1$，$q(z)=f(\alpha z)$，$G(z)=f(\alpha^2z)$，$0<\alpha<1$。设 $B$ 是 $G$ 的 immediate attracting basin，$V=\alpha B$，$Z=\alpha^2B$，$K=K(q:V\to B)$。有

$$
q(Z)=U_1\subset V\setminus Z,\quad q(U_1)=Z,\quad
Z\subset K\subset V,\quad \alpha K\subset Z,\quad q(K)=K .
$$

这里 $K$ 用于给层编号。$K$ 含开集 $Z$，切勿把它的面积和 canonical map $D$ 的 $K(D)$ 或原多项式的 Julia 集面积混为一谈。

Buff 的中心 puzzle pieces $C_{S_{n+1}-3}$ 除以 $\alpha^n$ 后趋于 $K$，相邻两层的中心返回在相应定义域上为 $D^{S_n}(\alpha^{n+1}x)=\pm\alpha^n q(x)$。另一列 $C_{S_k-2}$ 除以 $\alpha^{k+1}$ 后趋于 $\overline B$。据此定义两个自相似模型。集合收敛本身不提供平稳分布的收敛。

对 $L=B,K$ 令 $H_L(z)=\max\{i\in\mathbb Z:z\in\alpha^iL\}$。记 $z=\alpha^n x$，$x\in K\setminus\alpha K$。由 $\alpha^3B\subset\alpha K$ 得

$$
e(z)=H_B(z)-H_K(z)=
\begin{cases}1,&x\notin Z,\\2,&x\in Z.\end{cases}
$$

在 $K$ 模型中，一步到 $\alpha^{n-1}q(x)$，净位移为 $j-1$，其中 $j=H_K(q(x))\ge0$。在 $B$ 模型中，令 $i=n+e(z)$，$y=x/\alpha^{e(z)}$，一段到 $\alpha^{i-2}G(y)$，净位移为 $r-2$，其中 $r=H_B(G(y))$。所有等式都允许相差整体符号，因为 $f$ 为偶函数且两种层均关于零对称。

1. 若 $e=1$，则 $G(x/\alpha)=q(x)$ 且 $i-2=n-1$。两者一步后到达同一点。
2. 若 $e=2$，则 $q(x)\in U_1\cap K\subset K\setminus\alpha K$。第一步必退一层。第二步后的位置为 $\alpha^{n-2}q^2(x)=-\alpha^n f(x)$，由重整方程 $q^2(x)=-\alpha^2f(x)$ 得到。这正好是 $B$ 模型的终点 $\alpha^nG(x/\alpha^2)$ 的相反数。

因此，对应轨道上 $N$ 段的共同端点记为 $z_0,\ldots,z_N$，令 $M_N=\sum_{i=0}^{N-1}e(z_i)$。净位移逐段相加得到

$$
\sum_{j=0}^{M_N-1}\Delta_{K,j}
=\sum_{i=0}^{N-1}\Delta_{B,i}+e(z_0)-e(z_N),
\qquad N\le M_N\le 2N .
$$

**整条轨道在对应端点上的累计位移最多相差一层。** 若某一模型的每步平均位移有非零极限，另一个模型在对应端点的平均值最终同号且离零有正距离。漏掉的中间时刻只多走了一次 $-1$。这不要求两种模型每步平均值相等，也不自动给出两个任意选定的不变测度之间的关系。

[group.cpp](group.cpp) 对 200 条轨道逐段核对等式。[100 万段](group.log)中有 848,262 段拆成两步，共 1,848,262 步。两种平均值为 −1.096812 和 −0.593467。每段的层差等式均成立，幂坐标终点之差超过 $10^{-5}$ 的次数为零。另见[原来的 4,000 万段与 Perron–Frobenius 计算](../README.md)。

以上恒等式只用于两个无限模型。在有限层把 $B$ 模型的一段写成实际 $D^{S_{i-2}}$ 时，仍须检查定义域。按稿 A，对奇数 $i\ge3$ 允许 $y\in B$，对 $i=2k\ge2$ 要求 $y\in G_B^{-k}(V)$。

## 4　符号与复核范围

| 记号 | 首次定义 | 定义域和用途 | 与其他记号的区别 |
|---|---|---|---|
| $P_c,H,d_i,W_n$ | §2 | 原多项式、归一化多项式、临界轨道、有限层近似 | $H$ 与稿 C 的幂函数记号无关 |
| $D,f,q,G$ | §3 | $D$ 为 canonical map，$f$ 为中心分支及其延拓，$q$ 作用在 $V$，$G$ 作用在 $B$ | $q$ 是 $K$ 模型中更新坐标所用的映射 |
| $K,B,H_K,H_B$ | §3 | 两个几何模型的基准集合和整数层号 | $K=K(q)$，$B$ 也区别于负 excursion 的概率 $B_N$ |
| $j,r,e$ | §3 | 缩放次数与层号之差 | 净位移分别为 $j-1$、$r-2$ |
| $v,a,x_0$ | 本节 | $f(z)=E(z^{32})$，$x_0=E^{-1}(0)$，$a=\alpha^{32}$，$v=(\alpha^2x)^{32}/x_0$ | 在幂坐标中 $x/\alpha$ 对应 $v/a$ |

初值在幂坐标中取 $|v|=C U^{32/d}$，$U$ 在 $(0,1)$ 均匀，$C$ 为程序采用的外半径。实轴取 $d=1$，偶次幂把正负两半轴合并。平面取 $d=2$ 且辐角均匀。两组都拒绝落在数值判定的 $K\setminus\alpha K$ 以外的点。$K$ 的判定在离开 $V$ 时返回假，进入 $Z$ 时返回真，超过迭代上限仍不能判断则报错。底层 $B$ 的判定及反解阈值见[原说明](../README.md)。

| 结论 | 假设 | 依赖 | 需核对的步骤 | 覆盖 | 风险 | 处理 |
|---|---|---|---|---|---|---|
| 两种计层不会使长期方向反转 | 对应的模型轨道，避开例外点 | Buff 域关系及重整方程 | 两类端点和望远镜求和 | covered | 低 | §3 逐段证明 |
| 两组样本均值异号 | 给定程序、参数和种子 | 数值域、截断规则 | 重算计数与累计位移 | covered | 低 | 见 dimensions.log |
| 这些样本反映精确模型的 drift | 精确模型存在合适的平稳统计 | 分支、密度、尾部和误差界 | 控制系统误差并严格判号 | partial | 高 | 只有两次拟合与抽查 |
| 有限层与真正的 principal nest 一致 | 种子域及所有拉回均合法 | critical itinerary、首次返回 | 每一复分支和所有深度 | partial | 高 | 保留为有限实验 |
| 与 Lyubich–Sutherland 逐项相同 | 初值、转移、停止和统计量均一致 | 原始实验记录 | 核对算法细节 | unclear | 高 | 不归因于对方程序 |
| 32 阶多项式 Julia 集零面积 | 需满足严格的面积判据和模型转移条件 | 固定阶严格估计、实际动力系统 | 由有限计算推出无限时间结论 | missing | 高 | 不作定理陈述 |

## 5　文献能支持什么

- Bruin、Keller、Nowicki、van Strien，[Wild Cantor attractors exist](https://www.mat.univie.ac.at/~bruin/papers/bkns.pdf#page=27)，1996，Theorems 5.1–5.2。涵盖充分大临界阶的实 Fibonacci 情形，这里不从定理中的“充分大”认定 32 已达到门槛。
- Lyubich，[Renormalization Ideas in Conformal Dynamics](https://www.math.stonybrook.edu/~mlyubich/Archive/Selected/Cambridge.pdf#page=28)，1995，§7.3。与 Sutherland 的实验讨论 32 阶复平面上的正面积预期。文中描述以 principal nest 的环域为状态，未给出逐项复现初值、转移、停止与统计的全部细节。实轴与平面有别，仍无法解释两个复实验的差异。
- van Strien、Nowicki，[1994 年预印本](https://arxiv.org/pdf/math/9402215)，首页编者按、图 1、图 13 与参考文献 [LST]。原有证明存在缺口。图 13 针对 16 阶。图 1 的 16 阶参数与 [parameter.log](parameter.log) 数字相符。
- Buff，[Fibonacci fixed point of renormalization](https://www.math.univ-toulouse.fr/~buff/Preprints/Fibonacci/Fibonacci.pdf)，2000，Lemmas 2、8–10 和 Theorem D。提供 §3 所用的几何及返回公式。未据此推断经验分布收敛。
- Dudko、Sutherland，[On the Lebesgue measure of the Feigenbaum Julia set](https://arxiv.org/pdf/1712.08638)，2020，Main Theorem。研究二次 period doubling。Zhang，[Zero area of quartic Fibonacci Julia sets](https://arxiv.org/pdf/2611.18993)，2026，Theorem 1.1。计算验证针对四次。这两项均无法判定 32 阶 Fibonacci 的面积。

## 6　复算

在本目录运行。仅核对已存记录只需 Python 3 标准库，参数和高精度核对另需 mpmath。C++ 重算使用 C++17。同一随机种子在不同浮点环境下可能产生不同轨道。输出文件另存以保留原始记录。

~~~sh
python3 verify.py
python3 verify_dimensions.py
python3 param.py
python3 orbit.py
python3 checks.py
python3 highcheck.py
python3 -c "from highcheck import verify; verify('real_traces9.txt',12)"
clang++ -O3 -std=c++17 dimensions.cpp -o dimensions
./dimensions 500 300 5000 1
./dimensions 500 300 5000 2
./dimensions 250 300 2000 1 48
./dimensions 250 300 2000 2 48
./dimensions 100000 0 1 1
./dimensions 100000 0 1 2
clang++ -O3 -std=c++17 group.cpp -o group
./group 200 5000 0
clang++ -O3 -std=c++17 compare.cpp -o compare
clang++ -O3 -std=c++17 compare_real.cpp -o compare_real
./compare 9 2 24 16000 32 .9082174303010669 0 repeat.txt
./compare_real 9 2 24 16000 32 .9082174303010669 0 repeat_real.txt
./compare 12 2 24 8000 16 .9082174303010669 0
./compare 9 2 17 2500 8 .9082174303010669 0 first_repeat.txt 1
~~~
