# 本轮有限复现记录

本轮新添的有限检查与命令：

* 同一 `python3 -B -W error experiments/erdos357/focus/cube_check.py` 复现原 `CUBE_OK` 后，新增 `SIGNED_CUBE_OK 271 8637877 5169164`。检查 [W29](signed_cube.md) 的有符号偏差、双向过渡及以最近倍数恢复高位。包括 $H=k=2$ 时全部 256 张符号表、五个 k 上边界常值和随机混合。输出为表数、标签对总数、重用余数的对数。

* `python3 -B -W error experiments/erdos357/focus/cube_check.py`：`CUBE_OK 271 6818545 4929793`。检查 [W18](align_cube.md) 的逐位解码和增量、对齐等式。含 $k=H=2$ 全部 256 种偏差表，以及 $k=2,3,4,8,12$ 的常值和随机偏差表。共 6818545 个无序标签对，4929793 个二项和余数在同表先前出现过，实际和均正确恢复。首版脚本的 `zip(strict=True)` 不兼容本机 Python，已改为显式长度检查。
* `python3 -B -W error experiments/erdos357/focus/align_check.py`：
  `ALIGN_OK [226, 258, 307, 366] [1023, 1028, 1034, 1041] 165 13695 1280800`。构造长 1600 的稀疏合法列，把一个连续 $2\times2$ 方块四格的偏差 $1,2,3,4$ 变为 $1,1,1,1$。原列和新列分别逐一查验 1280800 个正差；165 个标签的 13695 个模二项和全异。另有 `PALETTE_OK` 对 $k=2,3,4,8,16$ 的核心标签分别核对 91、325、861、10585、148785 个二项和。该例只反检 [W17](align_layers.md) 的有限构造，未达到固定正密度。
* `python3 -B -W error experiments/erdos357/focus/power_check.py`：
  `POWER_OK {'arcs': 372060, 'strict': 393, 'products': 169424, 'mixed': 13000, 'cases': 660}`。在 $[4,14]$ 中所有八项严格递增列上用两个方向和 $h=1,2$。逐项核对 (W12) 的有理相位、非零起点的弧、全矩阵与分块矩阵两种四次迹，用高斯整数作复权。393 组去掉同块限制使迹严格增加。未检验振荡衰减率。
* `python3 -B -W error experiments/erdos357/focus/double_check.py`：
  `DOUBLE_LAYER_OK {'legal': 1171, 'records': 53788, 'nonzero': 6948, 'bounds': 77286}`。逐条核对 (W7) 两种表示及四格上界。
* `python3 -B -W error experiments/erdos357/focus/lift_check.py`：
  `SPLICE_OK 512 1020416`，`RESIDUE_OK 4 1 ...`，`RESIDUE_OK 3 2 ...`，`STAIRCASE_OK 2880 108000`。前者检查局部数据拼接；后者检查阶梯差集 (U16) 的 2880 组参数、108000 个增量窗口。
* `python3 -B -W error experiments/erdos357/focus/layer_check.py`：
  `LAYER_OK {'legal': 267, 'cases': 6408, 'unequal': 2892, 'special': 16618, 'pairs': 63800}`。这是 (W4) 的不等大小分划、共享输出端和有洞偏差的有限核对。
* `python3 -B -W error experiments/erdos357/focus/price_check.py`：
  `PRICE_OK 1841217 / 10000000 max_price 1797 / 10000`。这是 (U7) 数值积分上界的整数 Taylor 核对。
* `python3 -B -W error experiments/erdos357/focus/check.py`：`FOCUS_B_OK`。这是此前固定差双向计数的复现。

这些检查均为有限代数或有限整数枚举，没有验证自然语言候选定理的渐近量词；`focus/` 内 Lean 文件没有 `sorry`、`admit` 或自设 `axiom`。
