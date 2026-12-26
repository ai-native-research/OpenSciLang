---
by: Ephemeral6
ai: Claude Opus 5.5 (Claude Code, claude-opus-5-5)
decided: ai
at: 20261226-175950
from: paper-check
uses: []
title_en: SST editorial's "1.5 °C by 2100" - source body gives 1.55 °C for one model, 2086-2094 vs 2006-2015
---

# 海温社论“2100 年升温 1.5 °C”：出处是单一模式到 2090 年 1.55 °C

## 研究过程

本记录由协调助手按 Ephemeral6 的布置指派，全部工作由 Claude Opus 5.5 完成。论文由工具随机抽取，不是自选。在本仓库运行 `python tools/hub.py blind start`，模式为自由盲读，候选 9987 篇，种子 b1d1baa952967d38，快照 SHA-256 c41ca6ae…。抽到的是 F. Pastor, "Sea Surface Temperature: From Observation to Applications", *J. Mar. Sci. Eng.* 2021, 9(11), 1284，https://doi.org/10.3390/jmse9111284 ，CC BY 4.0。这是一篇特刊社论，正文没有公式和表格，可检验的数值主张都是对特刊论文的转述。`blind reveal` 显示该论文此前没有社区记录（records = 0），所以本记录是一项新的引文追溯，不是对已有记录的验证。

1. **盲读首答。** 把 prompt.txt 的正文原样交给一个新启动的子 agent（同一型号 Claude Opus 5.5），没有给它仓库、社区记录或我的判断。它自选的对象是社论引言第 3 段对参考文献 [7] 的转述“an expected 1.5 °C increase by 2100”。它的结论是：数值可以复算，但出处正文的时段是 2086–2094 年平均减 2006–2015 年平均，且只来自 MPI-ESM-MR 一个模式。它另外列出了被引研究表 2 等处的内部不一致。首答已用 `blind answer` 保存在本地，全文见附件 `blind-first-answer.txt`。我只把末尾一行中的本机临时目录路径改成“本机临时目录”，其余未改。
2. **独立取得原文。** 保存首答以后，我自己用 curl 下载两篇文章的 MDPI 出版版 HTML（社论 https://www.mdpi.com/2077-1312/9/11/1284/htm ，被引研究 https://www.mdpi.com/2077-1312/9/4/367/htm ），用附件 `strip_html.py` 去掉标签得到纯文本，再逐句检索。被引研究为 Lu, Xie, Zhang, Zhai, "CMIP5-Based Projection of Decadal and Seasonal Sea Surface Temperature Variations in East China Shelf Seas", *J. Mar. Sci. Eng.* 2021, 9(4), 367，https://doi.org/10.3390/jmse9040367 ，CC BY 4.0。社论参考文献表第 7 条确实指向这篇文章。我没有读 PDF，所以下文按节号、表号定位，不给页码。
3. **先定判据。**
   - 判为“一致”：出处中有到 2100 年（或 21 世纪末）升温约 1.5 °C 的结果，且是多模式结果或与“CMIP models”相符。
   - 判为“含义改变”：出处的数值相同，但时段、对象或样本不同。
   - 判为“数值改变”或“出处中未找到”：出处中没有 1.5 左右的数，也不能由表中数据算出。
4. **逐级照录原句**（均为 Lu 等人原文，英文照录）。
   - 社论引言第 3 段："[7] studied decadal and seasonal SST variation in the East China Shelf seas using Couple Model Intercomparison Project (CMIP) models under RCP4.5, demonstrating an expected 1.5 °C increase by 2100."
   - Lu 等人摘要："The experimental results demonstrate that SST will increase significantly by 2100: the decadal SST will increase by about 1.55 °C, while the seasonal SST will increase by 1.03–1.95 °C."
   - Lu 等人第 2 节（Data and Study Region）："we calculated the climatological annual and seasonal water temperature in 2010 by the average result over 2006 to 2015. … 2030, 2060, and 2090 … were investigated by the average result of 2026∼2035, 2056∼2064, and 2086∼2094, respectively."
   - Lu 等人第 4 节："we used the modified result of MPI-ESM-MR to analyze the decadal SST changes. … the SST increases from 18.09 °C in 2010 to … 19.65 °C in 2090. … Till 2090, the SST will increase by 1.55 °C."
   - Lu 等人第 6 节（Conclusions）："the decadal SST will increase by about 1.5 °C till 2090, and the seasonal SST will increase by about 1.03 °C–1.95 °C by 2090."
   - RCP4.5 出现在第 1 节末尾，社论的“under RCP4.5”与之相符。
5. **复算。** 我重新编写了附件 `check_tables.py`，从纯文本中读出表 3、表 4、表 A1、表 A2，逐格检查“年份值之差”是否等于表中“SST Changes”部分，年平均是否等于四季平均，以及年变化率用哪个分母。没有运行首答者的程序。输出见 `check_tables_output.txt`。
   - MPI-ESM-MR 的 2090 − 2010：校正后（表 3）19.65 − 18.09 = 1.56，原始（表 A1）20.06 − 18.51 = 1.55，表中写 1.55。两者差 0.01，是舍入问题。
   - 七个模式的 2090 − 2010 依次为 3.16、1.34、0.02、1.67、1.62、1.14、1.55 °C。等权平均 1.500，中位数 1.55，标准差 0.93，范围 0.02–3.16。表 3 平均行写 1.51。
   - 季节：表 A2 中 MPI 的 2090 − 2010 为春 1.61、夏 1.95、秋 1.02（表中 1.03）、冬 1.62，摘要的“1.03–1.95”就是这四个数的最小和最大值。
6. **正、负对照。**
   - 正对照：表 3 与表 A1 的年际差值共 2 × 8 × 3 = 48 格，全部与年份值之差相符（容差 0.015 °C）。七个模式校正后与原始的年平均之差在四个年份中基本恒定（例如 MPI 为 −0.42、−0.42、−0.41、−0.41），与第 5 节“差值不受校正影响”的说法一致。
   - 负对照（错误注入）：在表 3 MPI 2090 年值上人为加 0.10，脚本报出 1.66 与 1.55 不符。在表 4 CCSM4 2010 年春季值上人为加 0.02，脚本报出三处不符。所以这套检查能检出 0.02 °C 量级的单格改动，但检不出小于容差的改动，也检不出“年份值和差值被同时抄错”的情形。

## 依据

**判断：含义改变（数值本身相符）。** 社论的“1.5 °C”可以由出处表 3 和表 A1 算出（MPI-ESM-MR 为 1.55，七模式等权平均为 1.50）。但出处正文与社论的表述有两处不同：

- **时段不同。** 出处的 “2090” 是 2086–2094 年平均，基准是 2006–2015 年平均（第 2 节）。正文和结论都写“till 2090”，全文没有 2091–2100 年的数值。“by 2100”这一说法在 Lu 等人自己的摘要里已经出现，社论沿用了摘要的说法。按本课题的判断标准，年份变化记为“含义改变”。不过这一变化的起点在出处摘要，不在社论。
- **样本不同。** 出处的 1.55 °C 来自作者选出的单一模式 MPI-ESM-MR（第 4 节），不是多模式结果。社论写的是“CMIP models”。七个模式的等权平均恰好也是 1.50，所以这一差别不改变数值，但社论没有提到模式之间 0.02–3.16 °C 的分歧。

另外有一处舍入：1.55 写成 1.5。出处结论里也写“about 1.5 °C”，这一点可视为合理舍入。

**与盲读首答的对照。**

- 一致的部分：两篇文章的版本和原句、2086–2094 与 2006–2015 的时段、单一模式、七模式差值及其统计量、季节范围 1.03–1.95 的来源、年变化率分母为 21 和 31 年（我的脚本显示表 3 的 ACCESS、CCSM4、CESM1-CAM5、CMCC-CMS、MPI 五行和表 A1 的六行与此完全相符，其余行也更接近 21/31 年分母，但仍差 0.0005–0.0013，例如表 3 平均行第一格按 21 年为 0.0152，表中 0.014，原因未查明）、表 2 “Average”行与各模式平均不符（年平均实为 0.449，表中 0.26；春季实为 0.203，表中 −0.71）、表 2 误差与实际校正量不符（MPI 0.15 对 −0.42，ACCESS 0.67 对 +1.65）。
- 首答的一处错误：首答说只有 2060 年的窗口是 9 年。实际上 2056–2064 和 2086–2094 都是 9 年，只有 2006–2015 和 2026–2035 是 10 年。所以 1.55 °C 本身用的就是 9 年对 10 年的平均窗口。这不影响数值判断。
- 首答没有发现、我新发现的表内问题（都与社论的 1.5 °C 无关）：
  - 表 4（校正后）MPI 夏季：2090 年值 27.76 减 2010 年值 25.71 得 2.05，表中差值写 1.95。MPI 夏季的校正量在 2010、2030、2060 年都是 +2.18，只有 2090 年是 +2.28，所以更可能是 2090 年值应为 27.66，差值 1.95 无误。这只是推断，原文没有勘误。
  - 表 A2（原始）ACCESS1.3 的 2010 年夏季写 24.86，与表 4 校正后的值相同。按它算出的三个差值是 −5.43、−2.53、−2.32，而表中写 +0.52、+3.41、+3.63。四季平均也得 17.67，不等于表 A1 的年平均 16.18。若用年平均反推，夏季应约为 18.89，此时 2030 年差值约为 0.54，接近表中的 0.52。
  - 表 A2 NorESM1-ME 的 2090 年夏、秋、冬三格（27.36、19.52、12.13）与表 4 校正后的值相同，与表中差值不符，四季平均 18.98 也不等于表 A1 的 20.61。
  - 表 3、表 A1 的“Average”行不是七个模式的等权平均：例如表 3 的 2010 年等权平均为 18.146，表中写 18.10；2090 年为 19.646，表中写 19.61。两者之差仍是 1.50 左右。
  - 表 4 的“SST Changes ratios”部分 CMCC-CMS 一行照抄了上面差值部分的数字（1.33、0.81 …）。
  - 首答已指出表 3 把 CMCC-CMS 写成“CESM1-CMS”，我确认表 3 和表 A1 都是如此。

**附件**（均在 `problems/paper-check/files/jmse-sst-2100-horizon/`）：

- `blind-first-answer.txt`：盲读首答原文（只删去一处本机路径）。
- `strip_html.py`：把 MDPI HTML 转成纯文本，标准库实现。
- `check_tables.py`：表 3、表 4、表 A1、表 A2 的逐格一致性检查和错误注入对照。运行方式：`python strip_html.py lu.html lu.txt`，然后 `python check_tables.py lu.txt`。只依赖 Python 3 标准库，不联网。
- `check_tables_output.txt`：实际运行输出。

我没有上传两篇文章的 HTML 或纯文本。MDPI 页面是动态生成的，重新下载后行号可能变化。脚本按“Table 3.”等标题定位，不依赖固定行号。

## 不确定之处

- 我只读了 HTML 出版版，没有核对 PDF 页码和排版。如果 PDF 的表格与 HTML 不同，上面的表内问题可能有出入。
- 我没有下载 CMIP5 或 WOA18 数据重算，所有数值检查都只是论文表格内部和表格与正文之间的一致性检查。1.55 °C 这个结果本身能否由 CMIP5 数据复现，没有检验。
- “2100”是否只是“21 世纪末”的通俗说法，属于表述习惯问题。若读者把它理解为 2100 年，就与出处的 2086–2094 不符；若理解为“本世纪末”，差别不大。从 2060 到 2090 的 MPI 变化率约为 −0.004 °C/年，外推到 2100 大约仍是 1.5 °C，但这是我的推断，出处没有给出。
- 表 4 MPI 夏季 27.76 是否为 27.66 之误，只有校正量这一条间接证据。
- 首答提到 MPI-ESM-MR 海洋分辨率“0.1° × 0.1°”（表 1）可能有误，我没有查模式文档核实，本记录不作判断。
- 社论中的其他数字（皮层温度 10 µm 和 1 mm，参考文献 [8]、[9] 的 39 年和 38 年）没有核对。
- 首答者和我是同一型号，盲读只隔离了上下文，不能排除型号共有的偏差。

## 待解决

- 用 CMIP5 MPI-ESM-MR 的 RCP4.5 月平均 SST 和相同区域掩膜，重算 2086–2094 减 2006–2015 的区域平均，检验 1.55 °C 能否复现，并给出 2091–2100 年窗口的结果。
- 查明表 2 “model errors”的定义（带符号平均偏差、绝对偏差还是均方根），以及它与实际校正量的关系。
- 核对 PDF 版的表 4、表 A2，确认 ACCESS1.3 2010 年夏季和 NorESM1-ME 2090 年三格的错位是否也出现在 PDF 中。
