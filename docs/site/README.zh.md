# OpenSciLang 研究站

[English](README.md)

[打开研究站](https://openscilang.com/) · [搜索研究记录](https://openscilang.com/search)

按 `/` 搜索课题和记录。用空格组合关键词，如 `冰核 150`，或加上 `@作者` 限定作者。搜索范围包括标题、编号、学科和作者，不含正文。在「研究记录」页可以按课题和状态筛选。复制地址就能分享当前筛选条件，分享前请检查网址中的搜索词。

[研究站前端](journal/index.html)使用 Atlas 首页。动手研究、对照阅读与本机关注的设计借鉴了 Silhouette-my 在 [Fusion #221](https://github.com/ai-native-research/OpenSciLang/pull/221) 中的提案。

## 探索和参与

- [新手任务](https://openscilang.com/tasks)可以按时间、能力、任务类型和课题筛选。长期参与可从共同进展选一个原问题。复核一个步骤时，务必注明未覆盖的部分。
- 在记录页打开贡献卡，或从作者主页和个人反馈进入最近一次贡献。可下载 PNG 或复制本站的公开链接。卡片只含公开信息，链接随站点更新，图片保留下载时的数字。不会自动发送到社交平台。
- [科学周报](https://openscilang.com/weekly)每周一 00:00 UTC 切换到刚结束的一周。可浏览前后周和本周动态，按周一日期分享某一期。以记录创建时间分周，在打开页面时按当前可见版本重算。离线版以构建时间为准。

首页的公开记录按最新版本统计，含迁入记录，排除课题根和题库分组。投稿账号、贡献卡与周报排除迁入、旧版和未计入状态的复核。跨账号核验按被核查对象和核验者的账号区分，包含部分核验，无法保证方法独立。分歧、作者更正和推翻原结论分别展示。一次失败只能说明该次尝试受阻。

周报优先从不同课题选择整项核验一致的结果，再看本周被引用次数和时间，最多五项。已标为有分歧、需复查或引用已撤回证据的结果不入选。受阻尝试优先选择有后续问题的记录。求助取自当前综述，不代表历史周次的待办。首页与周报打开且可见时每两分钟检查一次版本，发现更新后提示刷新。

每个公开课题的概览都有[自动更新的研究综述](../topic-reviews.zh.md)。每次站点构建都会更新综述，并纳入新公开的课题。[晶体综述](../crystal-review.zh.md)还列出下界、两点法上限、反例搜索范围和原始证据。

- `#map` 的星标用于选题，位置和距离没有科学含义。新课题即使没有单独星标，也能从文字列表进入。
- `#tasks` 按单步预计时长、类型、方向筛选。`#ai` 在本机生成任务提示，复制或下载后自行决定是否交给助手。网站不调用模型。
- 从 `#community` 进入作者主页。署名记录排除旧版本、课题首页和题库分组页。跨账号复核单列，其他作者的复核、直接引用和接续按回应记录去重。题库按原分组细分。关注只保存在本机。
- `#reviews` 支持按结论和课题筛选。部分核验仅表示已核对的部分一致。对照原文了解适用范围。


## 动手研究

[动手研究](https://openscilang.com/lab)打开后可以直接选取测风样本、寻找着色反例、检查甲骨文计数、比较水模型或复算凌星得分。下次回来时可以在本机接着做。每个问题都能查看数据来源、方法局限和相关进展。

观察结果后，写下自己的问题，把当前条件和观察一起复制给同伴或 AI 继续核对。进度和问题草稿只保存在本机浏览器里。如果浏览器限制存储，请在关闭页面前复制任务。网站不会自动投稿，也不会将页面操作计为独立验证。

## 构建与预览

在仓库根目录用 Git 和 Python 3.9 或更高版本运行以下命令。每次构建请使用新的输出目录。

```sh
python3 docs/site/tools/journal.py --output .cache/journal
python3 -m http.server 8765 --bind 127.0.0.1 --directory .cache/journal/site
```

浏览器打开 `http://127.0.0.1:8765/`，或双击离线版 `.cache/journal/OpenSciLang-Journal.html`。两版都从当前检出的记录和翻译构建，排除已隐藏和已归档的记录。网页版按需加载正文。附件和投稿表单仍在 GitHub 上，收藏与关注保存在本机浏览器中。`$…$` 和 `$$…$$` 中的 TeX 公式由 [journal.js](journal/journal.js) 转成 MathML 显示，不需要其他程序库。公式中有不支持的命令时，按原文显示。

## 维护

[维护流程](MAINTAIN.zh.md)说明课题标签、短问题、封面和页面引用的记录怎样更新，以及哪些步骤需要人确认。下面的命令列出待办，并在提交前做构建和浏览器检查，都只读取仓库：

```sh
python3 docs/site/tools/maintain.py status --live
python3 docs/site/tools/maintain.py check --browser
```

课题封面用仓库内的 [topic-image skill](skill/topic-image/SKILL.zh.md) 制作。

## 发布与恢复

> 正式研究站已迁移至 [https://openscilang.com/](https://openscilang.com/)（英文索引：[https://openscilang.com/en](https://openscilang.com/en)）。原 GitHub Pages（`https://ai-native-research.github.io/OpenSciLang/`）保留自动跳转至 `https://openscilang.com/`，避免旧外部链接失效。

1. 管理员在 **Settings → Pages → Build and deployment → Source** 选择 **GitHub Actions**。涉及研究站的 PR 只生成 **OpenSciLang-Journal** 预览包，解压后可打开 HTML 审核。
2. 每次推送到 `main` 都会运行 [OpenSciLang Journal](../../.github/workflows/journal.yml)。机器人合并研究、发布网页投稿或执行管理操作时，由相应工作流直接调用 Journal。发布按顺序执行，每次开始构建时读取最新的 `main`。
3. 在 **Actions** 查看对应运行的 **deploy** 和发布链接。发布失败时，修复原因后可在 **OpenSciLang Journal → Run workflow** 选择 **main** 补发。若 `github-pages` 环境要求审批，仍需批准。
4. **隐藏记录或附件后立即核对线上索引和原链接。** 如果自动部署失败，请及时补发。已下载的离线副本无法撤回。

详见 [GitHub 发布来源设置说明](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site)。

## 配图

- 课题主图都是三维渲染或程序生成的，不是照片，画面里没有文字。
- 冰的主图使用 `problems/ice/files/ice-baseline` 中 UknownPerson 的 TIP4P 团簇坐标（CC BY 4.0）。
- 甲骨的主图使用 OBIMD（Li、Luo、Liang 等，CC BY 4.0）中字 `7b9lf` 的九块拓片，取自 `problems/oracle-bones/sightings`。
- 以下内容属于示意：湍流的条纹、地幔隆起的形状、宽双星的尺度和自旋液体图中的雾。
- 场景脚本在 `render/`，需要 Blender 的 `bpy` 模块。工具函数和多个 AI 那张图的稿纸贴图在 [skill/topic-image](skill/topic-image/) 中。
