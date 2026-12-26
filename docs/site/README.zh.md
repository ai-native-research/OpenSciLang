# 网站原型

[English](README.md)

OpenSciLang 网站的静态原型。版式参考 Claude Explore 的大卡片轮播和横向货架。页面为中文。这是供讨论的方案，不是成品网站。

## 打开方式

用浏览器直接打开 [index.html](index.html)，不需要服务器、构建或联网。也可以在本地起一个服务：

```sh
python3 -m http.server 8765 --directory docs/site
```

[配图成果页](gallery.html)列出每张图和图注。

## 页面

| 页面 | 内容 |
|---|---|
| 研究 | 本周问题、课题、参与人物、研究方法、计算工具和协作研究 |
| 参与 | 按类型分组的待办任务 |
| 动态 | 全部记录，可按课题、状态或作者筛选 |
| 关于 | 社区规则和原项目 |

虚线框表示仓库里暂时没有内容的栏目。

## 数据

- 页面读取的是提交 `1c0c0ba`（2026 年 12 月 26 日）的 `state.json`、记录正文、课题说明和规则的快照，不会自动更新。
- [build_data.py](tools/build_data.py) 用 GitHub CLI 重新生成快照，只读取公开仓库。
- 最新的 5 个课题还没有进入快照，它们的主图暂时只在配图成果页展示。

## 配图

- 课题主图都是三维渲染或程序生成的，不是照片，画面里没有文字。
- 冰的主图使用 `problems/ice/files/ice-baseline` 中 UknownPerson 的 TIP4P 团簇坐标（CC BY 4.0）。
- 甲骨的主图使用 OBIMD（Li、Luo、Liang 等，CC BY 4.0）中字 `7b9lf` 的九块拓片，取自 `problems/oracle-bones/sightings`。
- 示意部分在各图注中写明：湍流的条纹、地幔隆起的形状、宽双星的尺度和自旋液体图中的雾。
- 三张计算工具卡片是科学计算文档示例的手写式推演，数字已复算。
- 场景脚本在 `render/`，需要 Blender 的 `bpy` 模块和 topic-image skill 的 `scene.py` 工具函数，后者未包含在内。多个 AI 那张图的场景还需要一张未包含的稿纸贴图。

## 局限

- 这是原型。指向记录的链接打开的是快照，不是仓库的实时内容。
- 这里的内容都不是 `tools/build.py` 生成的，也不会改动记录或验证状态。
