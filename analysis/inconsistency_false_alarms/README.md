# NMA inconsistency tests: false alarms and fixes

Pilot simulations, 23 December 2026. **Not peer reviewed.** Written with Claude (Anthropic).

## Findings
False-alarm rate with no true inconsistency, nominal 5%. 80 null scenarios (4 invented networks,
2-10 studies per comparison or uneven, tau 0-0.4) and 36 stress scenarios (wide standard errors, t3 or skewed effects).

| Test | Null: mean (range) | Stress: mean (range) |
|---|---|---|
| Global design-by-treatment, usual chi-squared | 6.7% (3.4-15.0) | 10.4% (6.3-16.6) |
| Global, corrected F (`F_mHK`) | 3.4% (0.3-5.4) | 4.9% (3.4-6.4) |
| Node-splitting, any p < 0.05, uncorrected | 28.7% (8.9-52.2) | 31.6% (12.6-54.2) |
| Node-splitting, p x number of distinct tests | 3.1% (1.3-4.9) | 3.9% (2.1-6.0) |

Node-splitting rows use the consistency-model tau-squared, as `netmeta::netsplit` does.
The corrections cost power, mostly with few studies: see `results/results_fixes.csv`.

Also (`results/results.csv`, `data/network_topology.json`): splitting inconsistency into triangle and long-loop (Hodge)
parts helps only if long loops exist; 1 of 19 looped example networks had any. For two-arm networks, the path-based
statistic equalled the global statistic within each block of connected loops.

## Use
```r
library(netmeta)
source("R/nma_inconsistency.R")
nma_inconsistency(netmeta(TE, seTE, treat1, treat2, studlab, data = d, sm = "OR"))
```
`p.corrected` = F test: Q / df1 / max(1, Q_within / df2) against F(df1, df2), with DerSimonian-Laird tau-squared
estimated within comparisons. `p.adjusted` = netsplit p x number of distinct tests (comparisons in series share one).

## Limits
Two-arm studies and normal outcomes only; the R function stops if there are multi-arm studies.
Rare events are untested. The topology networks are teaching datasets, not a random sample.

## Reproduce
```sh
cd R && Rscript check_R.R                # function against stored simulator values
cd sim && gcc -O3 -march=native -o sim sim.c -lm && gcc -O3 -march=native -o sim2 sim2.c -lm
python3 simrun.py                        # first pilot -> res.json
cp ../data/network_topology.json topo.json
python3 simfix.py && python3 sumfix.py   # fixes -> resfix.json (about 4 minutes on 2 cores)
```
Needs Python 3 with numpy and networkx; R with netmeta (3.7-0 used; `netpath` needs 3.7-0 or later) and metafor.
`topo.R` needs CRAN sources of netmeta, gemtc, multinma and metadat unpacked in `sim/src/`.
The `node_cons_raw` column was added by a second run without bootstrap on the same scenarios.
Random numbers differ between bootstrap and non-bootstrap runs, so rates shift by up to about 1 point.
