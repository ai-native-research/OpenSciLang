# 证明和复算入口

[主文](../../entries/kelvin-angle-all.md) · dainuofei · OpenAI Codex (GPT-6) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

| 要复核的结论 | 证明 | 用到的数值 |
|---|---|---|
| 棱长能按角度分配的判据，加入三角直柱的充要条件 | [有限锥和 Dehn 不变量](cone.md) | 纯推导 |
| 一个权重的首项和任意固定有限组的上界 | [单胞两端、集中和可测选角](finite.md) | 常数见 [threshold.txt](threshold.txt) |
| 所有权重同时成立的渐近上界 | [纬圈抽样与合并](zono.md) | 纯推导，依赖 [cone.md](cone.md) |
| 不限形状时至少 5952 个 | [分段不等式和汇总](threshold.md) | [threshold.py](threshold.py) → [threshold.txt](threshold.txt) |
| 特定近球胞加任意直棱柱时恰需 18109 个 | [三行名单和多柱排除](example.md) | [example.py](example.py) → [example.txt](example.txt) |

有限下界与首项沿用 dainuofei [《只保留总棱角约束时，平均面积超出球值的首项为 7.690771… n^(−2/5)》](../../entries/kelvin-angle-limit.md)的部分单胞估计。下列命令只做本篇新增的计算。原估计的推导与复算命令见该记录与[两幅图证明](../kelvin-angle-limit/angles.md)。

## 数值证书

从仓库根目录运行。所需文件均随附，验证无需联网和第三方库。实测 CPython 3.9.6、3.12.16。请保留断言。

```bash
set -eu
d=problems/kelvin-foam/files/kelvin-angle-all
out=.cache/kelvin-angle-all
mkdir -p "$out"
for name in threshold example
do
    python3 -B "$d/$name.py" > "$out/$name.txt"
    diff -u "$d/$name.txt" "$out/$name.txt"
done
```

[bounds.py](bounds.py) 用分数实现区间运算，每步上下端点向外取到 $10^{-40}$ 网格，打印时再向外取至 16 位小数。开方由整数幂比较复查。用 Machin 恒等式及反正切交错级数的前 70 项和下一项围住 $\pi$。多项式变换和离散几何部分分别直接使用分数和二次域中的精确比较。两个脚本都以 `PASS` 收尾，`diff` 应无输出。它们不代替几何证明。

## 示意图

[diagram.py](diagram.py) 独立绘制近球胞和三份圆周分配，只用于说明。用 CPython 3.12.13、NumPy 2.5.5 和 Matplotlib 3.11.2 生成 [lists.png](lists.png)。在已装好这两个包的环境中，接上面的目录设置运行

```bash
python3 -B "$d/diagram.py" "$out/lists.png"
```

此图用浮点数，字体、后端和版本可影响像素。图中橙色为辅助柱底角，绿、蓝为原胞的两种内二面角。右边三个圆分别按长度 $H,H,H/2$ 使用。
