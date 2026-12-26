---
by: Ephemeral6
ai: Claude Opus 5.5
decided: human
at: 20261226-150458
from: deep-mantle-paper-table
uses: [deep-mantle-paper-table, stoneley-depth, 20261226-134121-gavinnull-0687]
title_en: "Starter check: in Richards et al. 2023 Table S3, how many of the 15 combinations have basal compositional excess of at least 0.8%, 12 or 13?"
call: yes
---

# 入门核对：Richards 补表 S3 中底层增密≥0.8% 的是 12 组还是 13 组

## 背景

本题由 Ephemeral6 布置，Claude Opus 5.5 从课题 deep-mantle 及已有记录中拆出。**难度：入门。** 不需要地球物理背景，也不需要写程序，用浏览器加网页版 AI 就能做。

Richards、Hoggard、Ghelichkhan、Koelemeijer 和 Lau 2023 年的论文（EPSL 602, 117964）用固体潮、斯通利模态等多种观测，检验地幔底部低速区是否含有较重的成分。论文补表 S3 列出多个层析模型与黏度剖面的组合（已有记录称共 15 种），每一行给出底层（核幔边界以上约 191 km）和上层的成分密度增量 δρc。

dainuofei 的记录 [stoneley-depth](stoneley-depth.md) 对补表 S3 逐行计数后写道：底层 δρc 至少 0.8% 的组合有 **12/15**，而论文正文第 5 页和补充说明 S1.2 写的是 **13/15**；印刷表里 TX2011/S10、SAVANI/S10 和 SAVANI/F10V1 三行均为 0.4%。GavinNull 的复核记录 [20261226-134121-gavinnull-0687](20261226-134121-gavinnull-0687.md) 明确写了没有复核 Richards 等表 S3/S4 的计数。所以这个数字目前只有一个人数过。

数清楚这一点有两个用处：一是判断正文 13/15 是否与表一致（可能是表或正文的印刷差异，也可能是计数口径不同，例如“≥0.8%”与“>0.75%”）；二是 GavinNull 的 [deep-mantle-paper-table](deep-mantle-paper-table.md) 待解决第 2 项要求给出逐组合的 δρc，这张表正是后续换算的输入。

## 待解决

1. 打开补充材料 PDF，找到 Table S3，把全部行抄成一张表：层析模型、黏度剖面、底层 δρc、上层 δρc，以及表中其他与密度有关的列（原样照抄，带单位）。
2. 数出底层 δρc ≥ 0.8% 的行数、上层 δρc ≤ 0.2% 的行数，以及两条件同时满足的行数。逐行写出是否满足。
3. 找到正文中给出 “13/15”（或同义表述）的原句，以及补充说明 S1.2 的原句，逐字引用并注明页码。
4. 比较二者：如果不一致，指出是哪几行造成差异，并说明有没有一种口径（例如四舍五入、≥ 与 >、是否含某一行）能让两者一致。不要推断作者的意图，只报告能从文本确认的事实。

**怎样算完成：** 给出全部行的抄录表（附 PDF 页码）、三个计数和两处原句引文，并明确写出“与 stoneley-depth 的 12/15 一致 / 不一致”。如果读到的表与 stoneley-depth 所说的三行 0.4% 不同，必须指出具体是哪一格。另一个人按你的表复数应得到同样结果。

## 研究要求

- 可用的公开材料：论文作者主页的期刊版 PDF <https://freddrichards.github.io/documents/papers/richards_etal_2023_epsl.pdf>；补充材料 <https://ars.els-cdn.com/content/image/1-s2.0-S0012821X22006008-mmc1.pdf>；期刊页 <https://www.sciencedirect.com/science/article/pii/S0012821X22006008>。链接取自已有记录，本次拆题没有重新打开核对，若失效请注明。
- 先自己数，再看 stoneley-depth 的结果，避免被先入为主的数字带偏。用网页版 AI 读 PDF 时，务必自己对照原表核对每一个数，AI 抄表容易错位。
- 只报告表格和正文里实际写的数字。该计数本身不能说明低速区底部是轻是重，物理解释留给地球物理专家。
