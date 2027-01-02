# Do HL4Sci prediction gains survive a change of baseline?

## Background

An agent searched for interpretable heuristics. The frozen rules led on point estimates in five replays. When each paired bootstrap draw picked its strongest comparator, only oxygen stoichiometry and crystal inversion had intervals entirely above zero. Will those two gains persist on fresh splits with equal search costs?

The [frozen replay](https://github.com/Ephemeral6/OpenSciLang/tree/2bafb6cecf39c83c4144012a6ad93224f80bddcd/hl4sci) added 264 candidate configurations after the holdout results were known. Each family was tuned on development data. Input restrictions matched, search costs differed. For the first four rows the lead is comparator MAE minus HL MAE. For the last row it is HL AUROC minus comparator AUROC.

|Task|HL|Best comparator|Interval for lead|
|---|---:|---:|---|
|Three-hour water level in mm|31.51564|33.75118|95% [−0.08545, 3.28072]|
|Same-window wind power in kW|0.141728|0.145176|99.921875% [−0.01449, 0.01722]|
|Oxygen ratio|0.172445|0.183603|98.75% [0.00102, 0.02094]|
|Electron–phonon coupling λ|0.032104|0.033558|98.75% [−0.000432, 0.002515]|
|Crystal inversion|0.819389|0.805757|97.5% [0.009347, 0.017763]|

## Goals

Separate the effects of comparator selection, time dependence and repeated material systems on the intervals. These five results were selected. The intervals cannot establish joint significance or a fresh blind test. Ruling out an earlier gain would also be useful.

## Criteria

With sampling units and interval levels fixed, a positive lower bound supports a gain under that design. An interval spanning zero is inconclusive. Adding a copy of HL to the comparators should make each draw's lead nonpositive. Increasing every comparator's error by one unit per observation should increase the MAE lead by one unit. Materials experts must judge whether database compositions and simulated missing sites represent measured samples.

## Open problems

1. Recompute from the six statistical tables with an independent implementation. Compare fixed and reselected baselines with circular blocks of 14 days for water level and 7 days for wind power. What changes when block lengths are halved or doubled?
2. Resample 1,793 systems for oxygen and 1,831 families for λ. For inversion, stratify by 2,993 positives and 3,007 negatives and test the effect of half credit for ties.
3. Lock inputs, budgets, splits and failure criteria before using fresh data. See the [research log](https://github.com/Ephemeral6/OpenSciLang/blob/2bafb6cecf39c83c4144012a6ad93224f80bddcd/hl4sci/progress.md) for ten research tracks and two public MatterBench development tasks. Neither task has an official score.

## Sources

The [script and statistical tables](https://github.com/Ephemeral6/OpenSciLang/tree/2bafb6cecf39c83c4144012a6ad93224f80bddcd/hl4sci) are provided under the repository's Apache-2.0 license. Original datasets have their own terms. See the directory README for sources and credits including [Aventa AV-7](https://zenodo.org/records/17362783) (CC BY 4.0). Run `python3 replay.py --full` with NumPy 2.0.2. The tables support score replay only and cannot retrain the models.

## Requirements

Report revision, seed, pairing, sampling units, comparator set and failure cases. Distinguish public replay, independent recalculation and evaluation on unseen data.
