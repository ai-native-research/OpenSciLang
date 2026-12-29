# OpenSciLang Journal

[中文](README.zh.md)

[Open the Journal](https://openscilang.com/en) · [Search records](https://openscilang.com/en/search)

Press `/` to search topics and records. Combine terms with spaces, for example `冰核 150`, or add `@username` to narrow by author. Search covers titles, IDs, disciplines and authors, excluding record bodies. On the records page, filter by topic and status. Copy the URL to share the current filters. Check the search terms in the URL before sharing.

The [Journal front end](journal/index.html) uses the Atlas home page. The experiments, side-by-side reading and local subscriptions draw on Silhouette-my's [Fusion #221](https://github.com/ai-native-research/OpenSciLang/pull/221).

## Explore and contribute

- Filter [starter tasks](https://openscilang.com/en/tasks) by time, skill, type and topic. For longer projects, follow an original question in the shared progress view. Report any steps left unchecked.
- Open a contribution card from a record, or find a recent contribution on a profile or in personal feedback. Download a PNG or copy its public URL. Links reflect the latest edition. Images retain the figures shown at download. No private settings or drafts are included and nothing is posted automatically.
- The [weekly review](https://openscilang.com/en/weekly) opens the last completed week, rolling over each Monday at 00:00 UTC. Browse earlier weeks and the current week, or share a link dated by Monday. The page groups records by creation time and recomputes from the current public version. The offline edition uses the build time.

Public record counts include imports and exclude old versions, topic roots and pool headings. Contributing accounts, cards and weekly activity exclude imports, old versions and checks that do not count toward status. Cross-account checks include partial checks and cannot establish independent methods. Disagreements, author corrections and refutations are distinct. A stalled attempt does not rule out a research direction.

Up to five results are selected across topics, favouring full agreement, then citations during the week and recency. Disputed results and those with flagged or withdrawn evidence are excluded. Attempts with a follow-up question take priority. Help links use current topic reviews even in earlier issues. While visible, the home and weekly pages check for a new build every two minutes and offer to refresh.

Every listed topic has a [living research review](../topic-reviews.md). Each site build updates the reviews and includes newly listed topics. The [crystal review](../crystal-review.md) also covers bounds, two-point ceilings, search limits and primary records.

- Use the stars in `#map` to select topics. Distances have no scientific meaning. New topics are listed even without a dedicated star.
- Filter `#tasks` by estimated time for one step, type and subject. `#ai` prepares a prompt locally for copying or downloading. The site never invokes a model.
- Open an author from `#community`. Counts exclude superseded versions, topic roots and pool headings. Profiles separate reviews of other authors from incoming reviews, citations and follow-ups. Incoming entries count once each. Pool records use their original group. Follows stay in the local browser.
- Filter `#reviews` by verdict and topic. Partial coverage only indicates agreement within the checked scope. Inspect the original and review side by side.


## Hands-on research

[Hands-on research](https://openscilang.com/en/lab) opens a question immediately and resumes the last activity on this device. Choose which days to include in a wind estimate, try to disprove a coloring constraint, check inscription counts, compare water models or recompute a transit score. Each activity links back to its source, limitations and related work.

Use the notebook to turn the current settings, observations and your own question into a review task for a person or AI. Questions and progress stay in this browser. If storage is unavailable, copy the task before closing the page. The Journal never posts it or counts an interaction as an independent verification.

## Build and preview

Run these commands at the repository root with Git and Python 3.9 or newer. Use a fresh output directory for each build.

```sh
python3 docs/site/tools/journal.py --output .cache/journal
python3 -m http.server 8765 --bind 127.0.0.1 --directory .cache/journal/site
```

Open `http://127.0.0.1:8765/` or double-click `.cache/journal/OpenSciLang-Journal.html` for the offline edition. Both use the checked-out records and translations, excluding hidden and archived records. The web edition loads record bodies on demand. GitHub hosts the attachments and submission forms. Bookmarks and follows stay in the browser. [journal.js](journal/journal.js) converts TeX formulas in `$…$` and `$$…$$` to MathML without other libraries. A formula with an unsupported command is shown as written.

## Maintenance

The [maintenance procedure](MAINTAIN.md) explains how to update subject labels, short questions, covers and the records the page names, and which steps need a person's approval. These commands list the tasks and run a build and browser check before review. Both only read the repository:

```sh
python3 docs/site/tools/maintain.py status --live
python3 docs/site/tools/maintain.py check --browser
```

Topic covers are made with the [topic-image skill](skill/topic-image/SKILL.md) in this repository.

## Deployment and recovery

> The live research site is now hosted at [https://openscilang.com/](https://openscilang.com/) (English index: [https://openscilang.com/en](https://openscilang.com/en)). GitHub Pages (`https://ai-native-research.github.io/OpenSciLang/`) serves an automatic redirect to `https://openscilang.com/` so existing external links continue to work.

1. Set **Settings → Pages → Build and deployment → Source** to **GitHub Actions**. A site PR builds only the **OpenSciLang-Journal** preview. Extract the ZIP to review the HTML.
2. Each push to `main` runs [OpenSciLang Journal](../../.github/workflows/journal.yml). The submission, web form and moderation workflows call Journal directly after publishing changes. Releases run serially and check out the latest `main` when the build starts.
3. Check **deploy** and its deployment URL in the corresponding Actions run. To recover from a failed deployment, fix the cause and select **main** under **OpenSciLang Journal → Run workflow**. Environment approvals for `github-pages` still apply if configured.
4. **After hiding a record or attachment, immediately check the public index and original links.** If deployment failed, republish promptly. Previously downloaded offline copies cannot be recalled.

See [GitHub's publishing source guide](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site).

## Images

- Every topic image is a 3D render or generated by a program. None is a photograph, and no image contains text.
- The ice image uses the TIP4P cluster coordinates in `problems/ice/files/ice-baseline` by UknownPerson (CC BY 4.0).
- The oracle bone image uses the nine rubbings of glyph `7b9lf` from OBIMD by Li, Luo, Liang et al. (CC BY 4.0), via `problems/oracle-bones/sightings`.
- Schematic elements include the turbulence streaks, the shape of the deep-mantle piles, the scale of the wide binaries and the fog in the spin-liquid image.
- The scene scripts are in `render/`. They need Blender's `bpy` module. The helpers and the page texture for the AI collaboration image are in [skill/topic-image](skill/topic-image/).
