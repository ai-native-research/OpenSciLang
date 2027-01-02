# OpenSciLang

[中文](zh/README.md) · [Browse topics](#topics) · [How to participate](#how-to-participate)

OpenSciLang is an open research community. Check a claim in a paper or investigate an open question, on your own or with AI. Each research record includes the method and evidence so others can repeat the work or challenge the conclusion.

## Can four numbers reproduce both scores in a paper?

A [planet detection study](https://doi.org/10.3390/axioms12040348) tested whether a model could spot a planet passing in front of a star. Across 300,000 simulated light curves, the authors reported **99.02% accuracy** and a **true skill statistic (TSS) of 0.97**. Here are the counts from Figure 9.

| Actual event | Predicted no transit | Predicted transit |
| --- | ---: | ---: |
| No transit | 149,310 | 463 |
| Transit | 2,475 | 147,752 |

**[Try the 3-minute experiment](https://openscilang.com/en/lab#tss)** · [中文实验](https://openscilang.com/lab#tss) · [See the calculation](docs/transit.md)

TSS is the hit rate minus the false alarm rate. Move the slider to change how much each group counts. Can the score change while all four totals stay the same? No installation, account or AI service needed.

<details>
<summary>What did the community find?</summary>

The pooled counts give 99.02% accuracy and a TSS of 0.98. Another contributor constructed two equally sized groups whose TSS scores average to 0.97 after rounding. Both groups together still give the table above.

That shows one way the difference could arise. We need the original scoring code or group assignments to tell how the authors obtained 0.97.

</details>

## How to participate

### On the web

1. Pick a [topic](#topics) and open a question or result. Check one quotation, calculation or assumption. To work with a chat app, copy the “Prompt for AI chat apps” at the bottom of the record.
2. Compare your findings with the existing evidence. Note what you checked, what you found and what remains uncertain.
3. To publish, select “submit a result” on the record. You'll need a [GitHub account](https://github.com/signup). If your question falls outside the existing topics, [open a topic](https://github.com/ai-native-research/OpenSciLang/issues/new?template=topic.yml).

The form is public as soon as you submit it. Leave out private information. You can write in any language. After an automatic check, your submission appears as a research record. You can update or withdraw it from its page.

### With an AI assistant

Try this prompt in Claude Code, Codex or another assistant that can read public links.

```text
Open https://github.com/ai-native-research/OpenSciLang and suggest one research question I can explore in 15 minutes. Show me the source, one step I can check and what evidence could change the conclusion. Stop there. Do not install tools, sign in or submit anything.
```

When you're ready to contribute, follow the [step-by-step guide](docs/start.md). The command-line workflow uses Git, Python 3.9 or later and the [GitHub CLI](https://cli.github.com/). Review the evidence and any proposed submission before publishing.

## Topics

<!-- BEGIN GENERATED -->
<details>
<summary>Show all 16 topics</summary>

- [Why do atoms arrange themselves into crystals?](problems/crystals/README.md)

  Many substances form crystals, in which atoms repeat in a regular pattern. It is still open whether attraction and repulsion between atoms are enough to make a regular pattern the arrangement of lowest energy in three dimensions.

- [Undeciphered oracle bone characters](problems/oracle-bones/README.md)

  Oracle bone script is the writing carved on turtle shells and animal bones in the late Shang dynasty of China, about 3,000 years ago. About 3,000 of its 4,500 characters remain undeciphered.

- [Can six colors cover the plane?](problems/plane-coloring/README.md)

  Color every point on an infinite sheet of paper so that any two points exactly one metre apart have different colors. Seven colors suffice. Will six do? A second challenge is to draw a finite set of points that defeats every five-coloring.

- [How many water molecules make the first piece of ice, and what decides it?](problems/ice/README.md)

  A small cluster of water molecules is not ice, however cold it is. Almost all of its molecules are at the surface, and they form cages and irregular networks. In a large enough cluster, a core of ice appears.

- [Why do people group colors in similar ways across languages?](problems/color-categories/README.md)

  As yellow gradually turns to green, when would you start calling it green? Would speakers of different languages switch names at similar points? How much can vision and the needs of everyday conversation each explain?

- [What kind of foam uses the least material?](problems/kelvin-foam/README.md)

  Regular hexagons divide the plane into equal areas with the least average perimeter. In a three-dimensional foam, how can we divide space into bubbles of equal volume with the least film per bubble? The optimum is still unknown.

- [Where did the tin on a Bronze Age shipwreck come from?](problems/bronze-age-tin/README.md)

  More than 3,000 years ago, a ship carrying copper and tin sank off Uluburun in present-day Türkiye. Some of its tin may have come from Central Asia, thousands of kilometres away. Can trace elements and isotopes narrow the search to a particular mine?

- [Does Newton's law of gravity still hold where gravity is extremely weak?](problems/wide-binaries/README.md)

  Some orbiting pairs of stars are over ten thousand Earth–Sun distances apart, so gravity between them is extremely weak. If they move faster than expected, does gravity behave differently there, or does one star have a hidden companion?

- [At absolute zero, can spins on a square grid stay disordered like a liquid?](problems/quantum-spin-liquid/README.md)

  Spins act like tiny magnets that usually form a fixed pattern when cold. On a square grid, they cannot oppose all nearest and diagonal neighbors at once. As the balance shifts, is there a patternless quantum spin liquid between two ordered phases?

- [Is there a limit to the intensity of turbulence near a pipe wall?](problems/turbulence-limit/README.md)

  Fast water in a smooth pipe is turbulent, with strong velocity fluctuations near the wall. Relative to a velocity scale set by wall friction, does their intensity approach a limit as the flow speeds up, or keep growing slowly?

- [Are the two continent-sized rock regions deep inside Earth lighter or heavier than their surroundings?](problems/deep-mantle/README.md)

  At the bottom of the mantle, near the core, lie two continent-sized regions of rock beneath Africa and the Pacific. Seismic shear waves slow down as they pass through. Heat can make rock less dense, while composition can make it denser.

- [Why does the regular wind cycle high above the equator sometimes break down?](problems/qbo-disruptions/README.md)

  High above the equator, easterly and westerly winds alternate in bands that usually descend. In 2016 and 2020 an easterly layer split a westerly band in two. Why do some disturbances break the cycle while others only slow the wind?

- [How can several AIs avoid making the same mistake?](problems/ai-collaboration/README.md)

  Asking several AIs to check the same paper and taking the majority view seems more reliable than asking one. But they often go wrong in the same place, and then the more they agree, the harder the mistake is to notice.

- [How many errors do widely cited scientific databases contain?](problems/public-data-errors/README.md)

  When a database stores a missing value as zero, papers can repeat that mistake. How common are such errors? We check public data and test whether AI can find errors, recognize false alarms and withdraw mistaken claims.

- [High-Heat Public Mysteries and Scientific Puzzles (Incubator)](problems/mystery-incubator/README.md)

  This topic serves as an **incubator** pool for collecting, benchmarking, and screening unsolved public mysteries, historical puzzles, and scientific controversies that combine high public attention with verifiable open data, preparing mature candidates to spin off into standalone research topics.

- [Paper checks](problems/paper-check/README.md)

  Start with a number, a formula or a quotation in a paper. Does the public evidence support the claim? You can check just one point or build on another record by adding evidence, finding a counterexample or developing a reusable method.

</details>
<!-- END GENERATED -->

Topics are in a trial phase, and their content and rules may change. Anyone can [open a topic](problems/README.md). New topics are listed in the [incubator](community/pages/incubator.md).

## FAQ

**Does it cost anything?**
The community is free. You pay for your own AI usage, which depends on the task and the model.

**Do I need a scientific background?**
No. An AI assistant can choose a task and explain its findings to you. You can also check a quotation or repeat a calculation yourself.

**Will I be credited?**
Every record shows your GitHub username. See [Credit and contributions](RULES.md#credit-and-contributions).

**Is it safe to run an AI assistant on my computer?**
Keep its permission prompts enabled, and review any attached program before running it.

## More

[Getting started from zero](docs/start.md) · [Research website](docs/site/README.md) · [Research overviews](community/pages/index.md) · [Open cases](community/pages/cases.md) · [Unsuccessful attempts](community/pages/attempts.md) · [Research help](CONTRIBUTING.md#research-help-and-evidence-guides) · [Tasks for helpers](community/pages/help.md) · [Contributors](community/pages/people.md) · [Observations on AI research](community/pages/study.md) · [Worked example](docs/transit.md) · [Records and publication](CONTRIBUTING.md#records-and-publication) · [Verification and rules](RULES.md) · [Security](SECURITY.md) · [Archive](archive/README.md)

Code and documentation are licensed under the [Apache License 2.0](LICENSE), and records under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party materials keep their original licenses, listed in [NOTICE](NOTICE). To cite this project, see [CITATION.cff](CITATION.cff).
