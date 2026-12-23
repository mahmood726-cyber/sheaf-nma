# False alarms in 345 published network meta-analyses

23 December 2026. Drafted and run by Claude (Anthropic); not independently reviewed.

**Data:** workbooks shared by Shi et al. (arXiv:2612.12982, https://github.com/Xinrui-Shi/NMA-network-structure-analysis):
303 networks from 2000-2019 and 300 from 2023. They are not copied here because that repository states no licence.
The older collection's own README warns that its validity is not guaranteed.

**Usable:** 352 networks with outcome data, 345 analysed, 254 with closed loops. Most 2023 workbooks give structure only
(55 usable), so those are not a random sample of 2023 NMAs. Reasons are in `results/extraction_log.csv`.

| | Flagged | Expected by chance |
|---|---|---|
| v0.2 residual rule, 254 networks with loops | 126 (49.6%) | 118.0 (46.4%) |
| v0.2 residual rule, 91 networks without loops | 25 (27.5%) | 23.6 (26.0%) |
| Corrected local test, 254 with loops | 17 (6.7%) | 5.8 (2.3%) |
| Corrected global test, 253 with loops | 17 (6.7%) | 7.3 (2.9%) |

"Expected by chance" uses consistent data simulated on each network's own design with its estimated tau.
Inconsistency cannot occur, or be tested, in a network without loops, so all 25 v0.2 flags there are false alarms.

**Choices:** log odds ratios (0.5 added to every arm of a study with a zero or full cell; studies with no events, or all
events, dropped), mean differences, or reported contrasts. Seven files held ratios and were converted to logs, with
standard errors from the confidence intervals. Disconnected networks: largest component. One duplicate removed.
The tests, primary set and comparison were fixed before the results were seen. Two changes followed:
- A bug in choosing which multi-arm contrasts to test was fixed. No flag changed.
- Networks with a multi-arm trial whose effects do not add up are now rejected. This removed four networks
  (before: v0.2 rule 128/258, corrected local 18/258, corrected global 18/257).

**Check:** Q, its degrees of freedom and within-design tau matched `netmeta` 3.7-0 on all 195 networks compared
(smallest first; the larger ones were too slow to finish).

**Limits:** flagged networks were not checked against the original papers, so some may be data errors.
False-alarm rates are above 7% in 2% (local) and 7% (global) of networks, highest 13%.

```sh
git clone https://github.com/Xinrui-Shi/NMA-network-structure-analysis
python extract.py && python run.py && python summarise.py     # needs openpyxl, pandas, scipy
```
