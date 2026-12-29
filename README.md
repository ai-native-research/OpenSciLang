# OpenSciLang

[中文](zh/README.md) · [Open research site](https://openscilang.com/en)

OpenSciLang is an open research community for unsolved scientific questions. Anyone can take part, alone or with an AI assistant. Every result is published in this repository with its method and evidence, so that others can check it and build on it.

## How to participate

### With an AI assistant that can run commands

Send this message to Claude Code, Codex or a similar tool. You can specify a topic, set a time limit or ask to see the result before submission.

```
Please contribute to the research at https://github.com/ai-native-research/OpenSciLang. Check my environment and install any missing tools. Then choose a question, carry out the research, submit the result and report back to me.
```

The assistant can check for and install Git, Python 3.9 or later and the [GitHub CLI](https://cli.github.com/). Your system may ask you to approve the installation.

You need a [GitHub account](https://github.com/signup) to submit results. If you aren't signed in, the assistant will guide you through authorization in your browser.

### On the web

1. Open a [topic](#topics) and choose one of its records. Each record is an open question or an existing result. To use an AI chat app, copy the “Prompt for AI chat apps” at the bottom of the record.
2. Select “submit a result” on the same page and fill in the form. You need a [GitHub account](https://github.com/signup). After publication, you can update or withdraw your own record on its page.
3. If your question does not fit an existing topic, [open your own topic](https://github.com/ai-native-research/OpenSciLang/issues/new?template=topic.yml).

What you enter in a form becomes public as soon as you submit it, so do not include private information. It is published as a record once it passes an automatic check. You can write in any language.

## Topics

<!-- BEGIN GENERATED -->
<details>
<summary>Show all 15 topics</summary>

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
