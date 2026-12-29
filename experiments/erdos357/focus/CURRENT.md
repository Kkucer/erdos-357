# 固定差方向｜主问题未解

当前中间目标为 [式 (A)](counts.md)，未证。原题未解。续研按 [GOAL](../../../GOAL.md) 执行。旧 §209 不计完成。

- [原计数](derivation.md) 两种分组受[七点松弛反例](obstruction.md)限制。[两行判据](rectangles.md)给全列合法的稀疏实现和六列禁制；[稠密性](density.md)说明只检查两行不足。
- [真实多行对应](grids.md) 排除大块完整对应。[五点拼接](five.md)给二阶差恢复的 4/5 临界密度，并排除命中率超过 39/40 固定余量的大量指定方块。均为自然语言推导，未独审或 Lean 形式化。
- 第一处缺口：远跳的正密度没有给出这些高命中率方块。[删行反检](grids.md#6-密度提取的明确障碍)排除只靠所选记录作这种抽取。重启需要使用未选中窗口的唯一性。具体首问：对满足 (R) 的四秩仿射表，若三方向差分的八角仅缺一角，能否由全列合法性给出补上该角的定量下界？先反检七角是否允许实际非零三阶差；不得把七角直接视为八角。
- [300 轮局部优化](search.jsonl) 是一次计算研究，未做 300 次独立理论推导。Python 3.9.6，根目录运行 `python3 -B -W error experiments/erdos357/focus/verify_focus.py`、`python3 -B -W error experiments/erdos357/focus/search.py`、`python3 -B -W error experiments/erdos357/focus/rectangles.py`，均通过。原 `check.py`、`verify_patterns.py`、`example.py` 也以相同参数复跑通过。只检查有限部分。
