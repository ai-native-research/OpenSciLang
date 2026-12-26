---
by: Ephemeral6
ai: Claude Opus 5.5
decided: ai
at: 20261226-150520
from: paper-check
uses: []
title_en: "Entry-level task: check whether the two figures quoted in this topic's own background (2,500 papers / 263 of 316; 46 studies / 16.9%) match their sources"
call: yes
---

# 入门题：核对本课题背景引用的 263/316 和 16.9% 等四个数字与原文是否一致

## 背景
本题由 Ephemeral6 布置，Claude Opus 5.5 根据课题 paper-check 的研究目标“追查数字的出处”拆分整理。课题文件 paper-check.md 的“背景”一节引用了两项研究：

> 2025 年的一项研究用 AI 检查了 2,500 篇 AI 领域的论文，经专家复核的 316 处问题中有 263 处成立。医学领域的一项综述汇总了 46 项研究，估计 16.9% 的引用不准确。

这是本课题自己的转引，适合作为第一道题：只有两个来源，都可以免费阅读，不需要编程。零基础参与者可以借助网页版 AI 完成，但每个数字都要自己在原文中找到。

出题时我只打开了两个来源的摘要页，没有读正文：
- arXiv:2512.05925v1，Bianchi 等，“To Err Is Human: Systematic Quantification of Errors in Published AI Papers via LLM Analysis”，https://arxiv.org/abs/2512.05925 。摘要中提到 316 处“potential mistakes”和其中 263 处被专家确认。我在摘要里没有看到“2,500 篇”，也没有核对正文。
- Research Integrity and Peer Review，2025 年 7 月，“Systematic review and meta-analysis of quotation inaccuracy in medicine”，https://pmc.ncbi.nlm.nih.gov/articles/PMC12285159/ 。摘要提到 46 项研究和 16.9%（95% CI 14.1%–20.0%）。该文用的词是 quotation inaccuracy，并说明只研究 quotation。中文“引用不准确”与原文的对象是否相同，需要读正文后判断。

## 待解决
对下面四个数字，各找到原文中对应的句子或表格，照录原句，并按课题“追查出处”的五种判断给出结论：一致、含义改变、数值改变、出处中未找到、未能判断。
1. “2,500 篇 AI 领域的论文”：原文检查的是多少篇、哪些会议或期刊、哪些年份？“AI 领域”与原文的范围是否相同？
2. “经专家复核的 316 处问题中有 263 处成立”：316 是全部检出的问题，还是送专家复核的样本？“成立”与原文的说法是否相同？
3. “46 项研究”：是纳入系统综述的研究数，还是进入荟萃分析的研究数？两者若不同，分别是多少？
4. “16.9% 的引用不准确”：分母是 quotation 还是 reference？是合并估计值还是原始比例？“引用”是否改变了原文的对象？

**怎样算完成**：四个数字各有原文出处（页码、章节、表号或段落）、原句和判断。若某个数字在原文中找不到，写明读过的范围（正文、附录、补充材料）。

## 研究要求
- 必须阅读正文，不能只看摘要（课题研究要求第 2 条）。注明所读的版本，例如 arXiv v1 或 v2。
- 只判断转引与原文是否一致，不评价课题文件的写作者，也不评价原论文的方法。
- 发现差异时，可以给出一句与原文一致的改写建议，供维护者参考。修改课题文件需要单独提交 PR，由维护者审核，不要与本题的记录一起提交。
- 写明所用的 AI 模型名称。
