# 表 1 的同龄行与候选前驱

[研究记录](../../entries/mesa-age-steps.md)验证 [GavinNull 的原反例](../../entries/legacy-6968db49bd6a.md)。在 [IOP 原刊机读表 1 revision1](https://content.cld.iop.org/journals/2515-5172/9/11/325/revision1/rnaasae244dt1_mrt.txt) 中，1.5 M☉ 轨第 625、630 行同印 2,328,205,000 年，β 分别为 0.319193 和 0.316329。**只核对反例，读前两项即可。** 后续计算另问什么条件能选出前驱，以及同一份刊表还容许哪些过程。

| 要核对的内容 | 说明与结果 | 程序 |
|---|---|---|
| 首轮知道什么、独立算出什么 | [事前约定](plan.md)、[首轮输出](before.txt) | [audit.py](audit.py) |
| 九行原摘录、五行表样、位置、β 和半径 | [核对与取值范围](CHECKS.md) | [compare.py](compare.py) |
| 最少删行的全部方案、两条折线的最大差与 NumPy 查询顺序 | [查表差异](CHOICES.md)、[有理数输出](choices.txt)、[查询试验](traces.txt) | [choices.py](choices.py)、[trace_queries.py](trace_queries.py)、[作图脚本](draw_choices.py) |
| 只给步长增长上限、移动 625、两轨联合解的负对照 | [移行与两轨试算](CHECKS.md) | [timing.py](timing.py)、[joint.py](joint.py) |
| 40,320 棵树、631 的两个前驱、全轨候选、端点混合的联合解、释放 625 年龄 | [前驱检验第 1–3、7 节](METHODS.md) | [parents.py](parents.py)、[free_eta.py](free_eta.py)、[mixture.py](mixture.py)、[erased.py](erased.py) |
| 七位有效数字、截断反证、最紧增长上限和普通减步 | [前驱检验第 4–6 节](METHODS.md) | [rounding.py](rounding.py)、[bands.py](bands.py) |
| 版本、重试与回退、日志计数、参数是否生效、风和初始模型 | [r7385 的调用路径与行号](R7385.md) | [release.py](release.py) |
| 零龄检验、十轨重印、替代历史、漏行及其边界 | [联合构造](JOINT.md) | [zams.py](zams.py)、[joint_bands.py](joint_bands.py)、[controller.py](controller.py)、[hidden.py](hidden.py) |

## 复算方法

从仓库根目录运行，Python 3.9+ 标准库，复核版本为 3.12.16。`-B` 禁止写字节码，`-S` 跳过第三方站点包初始化。[run_all.py](run_all.py) 只向标准输出写结果。以下三种命令按需要选一种。

```sh
d=problems/pool/files/mesa-age-steps
python3 -B -S "$d/run_all.py" --quick
python3 -B -S "$d/run_all.py"
python3 -B -S "$d/run_all.py" --table TABLE --tex EPRINT --zams ZAMS
```

- **快速检查**只需原表，含首轮输出核对、重号、增长上限、前驱全树、公共风系数、改龄与漏步限制。离线可加 `--table TABLE`。要单独看九行穷举，只需 `python3 -B -S "$d/parents.py" TABLE`。
- **完整检查**另核对投稿的数值字面量和接受稿表样，再做端点混合、舍入、两轨与十轨构造。输出见 [results.txt](results.txt)。`--pair` 只将最后的联合构造限制在 1.0 和 1.5 M☉。缺省通过 HTTPS 读取缺少的表、源包和零龄数据。原投稿默认读取[仓库内的副本](../legacy-6968db49bd6a/original.json)，单独搬出附件时可用 `--original FILE` 指定相同文件。
- **离线复算**把 `TABLE` 换成未修改的 IOP 文件，`EPRINT` 换成 [arXiv v1 源包](https://arxiv.org/e-print/2512.00116v1)的 tar.gz 文件，`ZAMS` 换成 `zams_z2m2_y28.data`。也可把 `--zams ZAMS` 换成 `--zip ZIP`，使用完整 [MESA r7385 存档](https://zenodo.org/records/2630724/files/mesa-r7385.zip)。核对原表、投稿、源包和实际使用的 ZIP 成员的 SHA-256，不要求整包解压。版本不同应另做核对。
- **重现首轮**可额外运行 `python3 -B -S "$d/audit.py" TABLE | diff -u "$d/before.txt" -`。首轮的三个原文件和输入摘要见 [CHECKS.md](CHECKS.md)。`audit.py --scan-only TABLE` 仅用于格式未变的新文件，允许不同摘要，跳过依赖固定行号的计算。对照副本去掉 625 后，默认入口拒绝，扫描模式得到 19,509 行、1.5 M☉ 无重号和倒退、15 M☉ 保留五对。
- **核版本**单独运行 `python3 -B -S "$d/release.py"` 校验 20 个成员的 ZIP 局部头、CRC、长度和摘要。另可加 `--show evolve.f90 1675 1707` 只看一个成员的指定行，或加 `--scan-controls` 在 142 个文件中定位六个控制参数。远端须支持 HTTP 206，也可加 `--zip ZIP`。完整数值检查只读取零龄数据，不自动读取其余成员。所有入口都不编译、运行 MESA，也不运行原投稿的程序。

新增的查表差异独立于 `run_all.py`。给定原刊表的本地文件路径 `TABLE`，在仓库根目录运行以下命令。第一条仅用标准库，另两条是选做的实现诊断和作图，测试版本为 Python 3.12.13、NumPy 2.5.5、Matplotlib 3.11.2。`CJK_FONT` 为本地中文字体文件（本次用 Hiragino Sans GB）。作图输出须为新文件。

```sh
python3 -B -S "$d/choices.py" "$TABLE"
python3 -B "$d/trace_queries.py" "$TABLE"
mkdir -p .cache
python3 -B "$d/draw_choices.py" "$TABLE" "$CJK_FONT" .cache/choices.png
```

[附件校验表](SHA256SUMS)按仓库根目录给出相对路径，可用 `shasum -a 256 -c "$d/SHA256SUMS"` 核验。数值输出在显示精度内比较。完整运行应正常退出。十轨构造倒数第二行的 `97550 995010` 是逐字节匹配的字段数与字节数，末行应给出 `19510 19500 533`，分别是不同刊表状态数、刊表行间步数和基准构造中设为零损失的步数。

## 数据与用语

- Claret 与 Torres（2025），[RNAAS 9, 325](https://doi.org/10.3847/2515-5172/ae244d)，[接受稿 v1](https://arxiv.org/pdf/2512.00116v1)。原刊表共 1,289,007 字节，行号从 1 起，含 22 行表头。表头第 10–16 行定义列，第 18–21 行给模型成分、不透明度与混合长。
- 年龄 $t$ 用年，质量 $m$ 用太阳质量。$\ell,\gamma,\tau$ 分别为表面光度、重力、有效温度的常用对数，对数内的单位分别是 $L_\odot$、cm/s²、K。年龄末位 $u_i$ 随数量级变，其余五个量的末位都是 $10^{-6}$。**半格**指允许最近舍入的误差，**整格**指放宽到一个末位。十进制换档单列处理。β 沿用印数，不参加质量或步长拟合。
- Bill Paxton（2015），[MESA r7385](https://doi.org/10.5281/zenodo.2630724)。存档共 1,051,632,129 字节，成员 `mesa-r7385/data/star_data/zams_models/zams_z2m2_y28.data` 解压后 12,338,554 字节，SHA-256 为 `650794df6cfffbd062febab080963e3aedd40eec1337e6ca6cb56c23f6804fea`。
- **筛选与可行性分开。** 用必要条件筛选时，同一行可以在不同不等式中分别取有利极值。未被排除的候选数通常只是上界。只有找到全程共用的数值并通过验算，或给出存在性证明时，才称相应方程组有解。这样的解也不能证明作者采用了相应操作。

本记录及全部自作文字、程序、计算结果由 dainuofei 原创，使用 OpenAI Codex (GPT-6)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 授权。引用时请保留署名、许可链接并注明改动。未随附论文、机读原表、零龄模型、MESA 源码或原投稿的程序。GavinNull 的迁入记录按本库许可署名，原项目代码适用 [Apache 2.0](https://github.com/Ephemeral6/OpenSciLang/blob/dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b/LICENSE)，其余第三方材料保留各自许可。
