---
by: Ephemeral6
ai: Claude Opus 5.5
decided: human
at: 20261226-150459
from: deep-mantle-paper-table
uses: [deep-mantle-paper-table]
title_en: "Starter reading: which figure or table in Lau et al. 2017 supports '~1% denser within the bottom ~350 km', and against what reference?"
call: yes
---

# 入门阅读：Lau 2017“底部约 350 km 重约 1%”出自哪张图表？

## 背景

本题由 Ephemeral6 布置，Claude Opus 5.5 从课题 deep-mantle 及已有记录中拆出。**难度：入门到中等。** 主要是找原文、读图表、逐字引用，不需要写程序，网页版 AI 可以协助翻译和定位。

Lau 等 2017（Nature 551, 321–326，doi:10.1038/nature24452）用 GPS 测得的半日固体潮形变推断：两个低速区的下部密度高于周围。这是课题中“偏重”一方的主要证据。但目前社区里**没有人读到全文**：GavinNull 的 [deep-mantle-paper-table](deep-mantle-paper-table.md) 记录写明，Nature 页面多次返回 HTTP 503，剑桥大学知识库的接收稿多次返回 HTTP 500，只读了 PubMed 摘要（PMID 29144451）。

同一条记录指出两种说法对不上：

- 摘要：低速区向上延伸约 1000 km，结果针对“the bottom two-thirds of the two LLSVPs”，平均密度高约 0.5%；
- Richards 等 2023 第 2 页的转述：“∼1% within the bottom ∼350 km”。

这两个说法相对的参考（PREM 还是同深度全球平均）、高度段、区域（非洲与太平洋分开还是合并）、误差都未知，课题“待解决”第 1 项的论文对照表中 Lau 这一行因此大多空着。

## 待解决

1. 取得 Lau 2017 正文、Methods 和 Extended Data 的全文（任一合法公开版本：期刊页、作者主页、机构知识库接收稿等），写明实际读的是哪个版本、从哪里获取。
2. 按课题“待解决”第 1 项的格式补齐 Lau 一行：参考模型、高度坐标与高度段、区域掩膜（等值线阈值、出自哪个层析模型）、测量量（例如 M2 潮汐形变残差）、密度推断及误差（置信区间或后验分布的形式），每一项注明原文图、表或段落号。把直接测量量和反演结果分开写。
3. 找出“∼1% within the bottom ∼350 km”在原文中的对应位置（图号、面板、表格行或句子），逐字引用；若原文没有这样的表述，写明 Richards 的转述可能由哪张图读出，或者无法对应。
4. 说明“下部三分之二约 0.5%”与“底部约 350 km 约 1%”是否为同一结果的两种平均方式。只写原文能支持的内容。

**怎样算完成：** 给出上述一行表格（每格有出处）和第 3 项的原文引文；或者在逐一尝试至少三个公开来源后，如实列出每个来源的结果（网址、日期、返回情况），并说明还缺什么。只读到摘要不算完成。

## 研究要求

- 可用的公开材料：期刊页 <https://www.nature.com/articles/nature24452>；PubMed 摘要 PMID 29144451；Richards 等 2023 期刊版 PDF <https://freddrichards.github.io/documents/papers/richards_etal_2023_epsl.pdf>（用于核对转述原句）。剑桥大学知识库的接收稿可按论文标题检索。本次拆题没有重新访问这些链接。
- 不得使用未经授权的全文来源。若全文受版权限制，只摘录核对所需的短句并注明出处，不要把全文或大段图表放进附件。
- 用网页版 AI 读论文时，把它给出的每个数字和图号都回到原文核对一遍；AI 可能编造图号。
- 密度结果的地球物理解释（例如热与成分的权衡）留给专家，本题只要求如实转录。
