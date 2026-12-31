# 32 阶复 Fibonacci 重整模型的 drift

[证明稿](drift32.pdf) · [TeX](drift32.tex) · [96 bit 记录](replay.log) · [160 bit 记录](replay160.log)

在 Buff 的正侧分支相位，用每个完整返回段的层数变化 $r-2$ 计量，层号增加表示靠近临界点。草稿得到 $d_{32}\le 10\log(0.98)<-0.202$，$A_N=O(e^{-N/10})$，$\inf_N B_N>0$。结论限于重整模型。本文没有用传统的正面积数值预期或早期实验均值作为输入。尚待第三方复核。

## 完整复算

在解压后的目录中运行以下命令。首行安装到当前 Python 环境，也可在独立虚拟环境内执行。

```sh
python3 -m pip install python-flint==0.6.0
python3 replay.py 4
DRIFT32_BITS=160 python3 replay.py 4
```

最后一行用更高精度重跑整格验证和弧段估计。解析中心和 Taylor 矩阵始终采用 384 bit，格子验证默认采用 96 bit。4 是进程数。请保留 Python 断言。复算不需要联网查询论文、编译搜索程序或读取以前保存的成功记录。默认运行只读输入。核对最后两行出现 `FULL PASS 9826 10060608` 与 `Both proof stages passed.`。显示的最大比值是便于阅读的浮点输出，程序通过与否由每一行的 Arb 区间严格比较决定。

- `center140.txt` 和 `candidate24.txt` 是证书的两份数值输入。前者按顺序给出 $\rho,s,c_1,\ldots,c_{140}$。后者每行为四个格子编号和一个正整数权重。两者均由验证程序重新检验。
- `map32.py` 提供系数和导数的运算。`checkmap.py` 计算无穷维误差、扇形和实直径上的界。`verifycells.py` 独立读取解析中心，用实际参数的区间重新估计每一格，另以几何级数处理 $j\ge32$。若需查看部分行，可运行 `python3 verifycells.py 4 64`，这不会给出完整验证。
- 搜索程序 `cells.cpp` 和拟合入口不属于证明。可在目录副本中用 `DRIFT32_SEARCH=1 python3 checkmap.py` 输出近似多项式，再以 `clang++ -std=c++17 -O3 -ffp-contract=off cells.cpp -o cells` 和 `./cells 24` 重新搜索候选权重。此操作会覆盖副本的候选文件。默认验证从不调用上述程序。若需要重新拟合中心，原工作区另有上级目录的 p64.txt 供拟合初始化，复算现有证书完全不依赖这个文件。

## 证明审计

| result | assumptions | dependencies | obligation | coverage | risk | action |
|---|---|---|---|---|---|---|
| 真实的解析解 | 32 阶，实对称，固定圆盘坐标 | 第 5–6 页，checkmap | 有限逆、无穷多列、非线性导数、真实零点 | covered | 低残差可能伴随较大尾项 | Cauchy 估计加收缩映射 |
| canonical identification | 逆函数 anti-Herglotz，临界极大值归一化 | 第 6 页，Buff §3.3、§4.4 | 主根扇形不变，延拓合法，解在唯一性定理所属类内 | covered | 仅由局部数值根不能得到全局相位 | 先延拓，再用 Buff 的唯一性推论 |
| 带权算子上界 | 对数坐标、两种状态、每格内部 | 第 2、7 页，verifycells | 正确删支，覆盖整格，统一控制任意大跳 | covered | 遗漏逆像或对数割线 | 逐行核对全部相交格子，计算无限尾项 |
| 全部终点和 drift | 固定阶，按 $r$ 记有限历史 | 第 3–4 页 | 小终点区域的质量正下界与历史长度无关 | covered | 多次使用 distortion 可使常数指数增长 | 对全部复合在共同延拓域用一次 Koebe |
| excursions 与实际零面积 | $D$ 为 Buff canonical map | 第 4、8 页，Buff Lemma 9 | 穿越、偶数层的定义域、实际位置的符号 | covered | 越过起始层或误把解析延拓当成迭代 | 给出负向最后最大值论证和偶数层归纳 |
| 具体多项式与其他阶 | 本次仅处理 32 阶 canonical 模型 | 另需转移证明或逐阶新证书 | 结论能否转移 | missing | 重整收敛无法直接给出面积 | 不作该断言 |
| 独立复核 | 两次精度，同一份验证程序 | replay.log，replay160.log | 外部研究者独立审阅或另一套实现 | missing | 共同的逻辑或实现错误 | 保留计算机辅助证明草稿的标记 |

[Buff 的论文](https://www.math.univ-toulouse.fr/~buff/Preprints/Fibonacci/Fibonacci.pdf) 给出规范化与唯一性。出版版本为 ETDS 20 (2000)。[Zhang 的四阶预印本](https://arxiv.org/pdf/2611.18993v1) 采用解析验证与整格估计，版本为 2026-11-13 的 v1。本文的 32 阶带权条件和证书是另外构造的。解析部分和文献依赖需要读者对照证明稿复核，不由程序的返回值决定。
