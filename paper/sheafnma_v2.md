# Residual-based inconsistency flags in network meta-analysis mostly reflect heterogeneity: re-analysis of 345 published networks

**Author:** Mahmood Ahmad
**Target journal:** Research Synthesis Methods
**Status:** DRAFT, 23 December 2026. Replaces the v0.2 draft "Cellular-sheaf inconsistency localization in network meta-analysis: validation on 13 published NMAs", whose main claim is withdrawn.
**AI disclosure:** This draft, the corrected code and the analyses in it were produced by Claude (Anthropic) at the author's request. The author has not yet verified them, and must do so before submission.

## Abstract

**Background.** Residuals from a consistency model are sometimes used to locate inconsistency in network meta-analysis (NMA). Our earlier draft used such a rule and reported hidden inconsistency in 5 of 13 published networks. The rule ignored between-study heterogeneity and multiple testing.

**Methods.** We applied that rule, and tests that allow for heterogeneity, multi-arm trials and multiple testing, to publicly shared data from published NMAs. We compared the number of networks flagged with the number expected by chance, found by simulating consistent data on each network's own design with its estimated heterogeneity.

**Results.** Of 603 networks, 345 could be analysed and 254 had closed loops. The residual rule flagged 126 of the 254 (49.6%); 118.0 (46.4%) were expected by chance. It also flagged 25 of 91 networks (27.5%) that had no loops, where inconsistency cannot be assessed. The corrected local test flagged 17 of 254 (6.7%, 95% CI 3.9 to 10.5%) against 5.8 (2.3%) expected, and the corrected global test 17 of 253 (6.7%) against 7.3 (2.9%). In the original corpus, which held 12 distinct networks and not 13, the rule flagged 5 with 4.9 expected, and the corrected tests flagged none.

**Conclusions.** Residual flags that ignore heterogeneity say little about inconsistency. After correction, more networks were flagged than chance predicts, so some inconsistency is probably real, but it is far less common than the residual rule suggests. Our earlier claim is withdrawn.

**Keywords:** network meta-analysis, inconsistency, heterogeneity, multiple testing, false positives, node-splitting

## 1. Background

NMA combines direct and indirect evidence, which is valid only if the two agree. Agreement is usually checked globally, with the design-by-treatment interaction model [1], or locally, with node-splitting [2], loop comparisons [3] or the net heat plot [4].

A cellular sheaf [5] on the treatment network gives a compact way to write the same problem. With one-dimensional data on each node and edge, least squares on the precision-weighted coboundary gives the usual common-effect consistency estimates, and the Global Inconsistency Index is the residual sum of squares. In this form the method is a common-effect NMA in different notation.

Our v0.2 draft flagged a study contrast when its residual exceeded 2.6912, a cut-off chosen in simulations without heterogeneity. This paper asks what that rule detects in published networks, and what remains once heterogeneity and multiple testing are allowed for.

## 2. What was wrong with the earlier analysis

1. **Heterogeneity was ignored.** Residuals used only each study's own standard error. A study that differs from others of the same comparison gets a large residual, although this says nothing about direct versus indirect evidence.
2. **Multiplicity was ignored.** Networks had up to 124 study contrasts, each compared with the same cut-off.
3. **Multi-arm trials were treated as independent contrasts.**
4. **The global comparator was not the design-by-treatment test.** It added squared z-values over loops that share edges. The result also changed with the arbitrary choice of loops, so it could differ between runs. For Baker2009 one run gave 4.26 on 9 df; `netmeta` gives 17.66 on 12 df. The common-effect test rejects consistency in Senn2013 (p = 0.002) and smokingcessation (p = 0.033); with random effects it rejects in none of the corpus.
5. **One network was counted twice.** `parkinson` and `Franchini2012` are the same data under different labels.

Earlier drafts also read the eigenvalues of the sheaf Laplacian as counting independent sources of inconsistency. The Laplacian depends only on the network and the standard errors, so its eigenvalues are the same whether or not the evidence agrees.

## 3. Methods

### 3.1 Data

**Published networks.** Shi et al. [7] share workbooks for 300 NMAs published in 2023 and 303 from an older database covering 2000 to 2019 (repository commit 900bbd0). We used every workbook with trial outcomes. Binary outcomes were analysed as log odds ratios, adding 0.5 to every arm of a study with a zero or full cell and dropping studies with no events or all events. Continuous outcomes were analysed as mean differences, and reported contrasts were used as given. Seven workbooks held ratios with confidence intervals symmetric only on the log scale; these were converted to logs, with standard errors from the intervals. For disconnected networks we used the largest component.

**Original corpus.** The 12 distinct networks of the v0.2 draft come from the R package `netmeta` [6]. They are teaching examples and may overlap with the older database.

### 3.2 Tests

*Residual rule (v0.2).* A network is flagged if any study contrast has an absolute standardized residual above 2.6912 under a common-effect consistency model.

*Corrected tests.* Studies are grouped by design, the set of treatments compared, using the full covariance of each multi-arm trial. Between-study variance τ² is estimated within designs by the DerSimonian-Laird method, so conflict between designs does not inflate it.

- *Global:* the design-by-treatment statistic Q_inc is divided by its degrees of freedom and by max(1, Q_het/df_het), then compared with F(df_inc, df_het).
- *Local:* each design contrast is compared with the consistency model. Its residual, standardized with the same scale factor, is compared with a t distribution on df_het degrees of freedom. The p-value is multiplied by the number of distinct tests; contrasts with perfectly correlated residuals count once.

A network is flagged by a corrected test if p < 0.05. Contrasts that lie on no loop are not tested.

### 3.3 Flags expected by chance

For each network we kept the studies, arms and standard errors and simulated consistent data with normal errors and the network's estimated within-design τ: 4000 datasets for the residual rule and 500 for the corrected tests (4000 for both in the original corpus). The proportion flagged is that network's false-alarm rate. Summing the rates gives the number of flags expected if every network were consistent, and the Poisson-binomial distribution gives its 95% range. Networks with no degrees of freedom for inconsistency were analysed separately with the residual rule.

### 3.4 Power and wider simulation

In the original corpus we shifted one two-arm design at a time by an amount that would give 80% power if τ were known. We also tested the F test, and Bonferroni correction of node-splitting, on four invented two-arm networks with 2 to 10 studies per comparison or uneven numbers, and τ from 0 to 0.4 (80 scenarios).

### 3.5 Checks and changes made after seeing results

None of this was registered. The original-corpus analysis was post hoc. Its local test first used the consistency-model τ²; we changed to within-design τ² because simulations showed that a real conflict inflates the former and hides itself. Neither version flags any network in that corpus.

For the published networks, the tests, the primary set (networks with loops) and the comparison with chance were fixed before the results were seen. Two changes followed. First, an error in choosing which multi-arm contrasts to test was corrected; no flag changed. Second, four networks were excluded because a multi-arm trial's reported effects did not add up. Before that exclusion the residual rule flagged 128 of 258, the corrected local test 18 of 258 and the corrected global test 18 of 257.

Q_inc, its degrees of freedom and within-design τ matched `netmeta` 3.7-0 in all 195 published networks compared. Larger networks were not compared because `netmeta` was too slow.

## 4. Results

### 4.1 Published networks

Of 603 networks, 352 had usable outcomes: 297 of the 303 older networks and 55 of the 300 from 2023, for most of which only the structure is shared. Seven could not be analysed, leaving 345 networks and 9141 studies. Of these, 254 had closed loops, with a median of 7 treatments and 21 studies; 196 included a multi-arm trial.

**Table 1. Networks flagged, and flags expected if every network were consistent.**

| Test | Networks | Flagged | Expected by chance (95% range) | P (at least this many) |
|---|---|---|---|---|
| Residual rule, no loops | 91 | 25 (27.5%) | 23.6 (18 to 29) | 0.37 |
| Residual rule, loops | 254 | 126 (49.6%) | 118.0 (108 to 128) | 0.075 |
| Usual global chi-squared, loops | 253 | 40 (15.8%) | 25.4 (17 to 35) | 0.002 |
| Corrected global, loops | 253 | 17 (6.7%) | 7.3 (3 to 13) | 0.001 |
| Corrected local, loops | 254 | 17 (6.7%) | 5.8 (2 to 11) | <0.001 |

The global tests omit one network with no replicated design.

![Figure 1](figures/fig_large_corpus.png)

**Figure 1.** Networks flagged by each rule, against the range expected if every network were consistent.

**Residual rule.** The number flagged was within the range expected by chance. Flags followed heterogeneity: among networks with loops, the rule flagged 65% of the 180 with τ above zero (61% expected) and 12% of the 74 with τ of zero (10% expected). It flagged a quarter of the networks in which inconsistency could not be assessed at all. Without heterogeneity in the simulations only 30.4 flags would have been expected, which is why the rule looked specific in the v0.2 simulations. For continuous outcomes it flagged more than expected (52 of 62, against 45.1).

**Corrected tests.** Each flagged about two to three times as many networks as chance predicts. Thirteen networks were flagged by both and 21 by at least one. The excess was similar in the older networks (local test 13 of 212, 4.7 expected) and those from 2023 (4 of 42, 1.1 expected), though the second group is small. Of the 126 networks flagged by the residual rule, 15 were flagged by the corrected local test.

**False alarms of the corrected tests.** The simulated rate exceeded 7% in 2% of networks for the local test and 7% for the global test; the highest was 13% for each.

### 4.2 Original corpus

**Table 2. Re-analysis and false alarms in the 12 original networks.**

| Network | Studies | τ | Flagged by v0.2 | v0.2 false alarms (%) | Corrected local false alarms (%) | Corrected global false alarms (%) | Smallest adjusted local p | Global p |
|---|---|---|---|---|---|---|---|---|
| Baker2009 | 38 | 0.10 | No | 54.4 | 4.1 | 3.6 | 1.00 | 0.35 |
| Dogliotti2014 | 19 | 0.16 | No | 19.3 | 2.8 | 3.8 | 1.00 | 0.69 |
| Dong2013 | 36 | 0.00 | No | 29.2 | 1.6 | 1.2 | 1.00 | 0.60 |
| Franchini2012 | 7 | 0.00 | No | 0.3 | 0.0 | 0.0 | 1.00 | 0.75 |
| Gurusamy2011 | 11 | 0.00 | No | 2.3 | 0.0 | 0.1 | 1.00 | 0.62 |
| Linde2015 | 59 | 0.16 | Yes | 56.9 | 2.9 | 2.9 | 0.21 | 0.29 |
| Linde2016 | 93 | 0.08 | Yes | 45.6 | 2.4 | 1.6 | 0.13 | 0.22 |
| Senn2013 | 26 | 0.38 | Yes | 99.2 | 2.9 | 4.1 | 1.00 | 0.93 |
| Stowe2010 | 29 | 0.45 | Yes | 78.4 | 5.3 | 7.8 | 1.00 | 0.80 |
| Woods2010 | 3 | 0.00 | No | 1.4 | 0.0 | 0.0 | 0.96 | 0.96 |
| dietaryfat | 10 | 0.00 | No | 4.6 | 2.1 | 2.1 | 0.16 | 0.16 |
| smokingcessation | 24 | 0.81 | Yes | 100.0 | 2.2 | 2.8 | 1.00 | 0.70 |

False alarms are from simulated consistent data with the τ shown; Monte Carlo error is at most 0.8 percentage points. Two trials in Dong2013 (33 and 41) lacked some pairwise contrasts and were excluded from the corrected analysis.

The residual rule flagged 5 networks, with 4.9 expected by chance (Figure 2). The corrected local test flagged none, with 0.3 expected. Power for the planted conflict was 53 to 71% in nine networks, 29% in Gurusamy2011, and zero in Franchini2012 and Woods2010, which have two and one degrees of freedom for heterogeneity.

![Figure 2](figures/fig_false_alarms.png)

**Figure 2.** Chance of flagging a consistent network in the original corpus. An asterisk marks networks the residual rule flagged in the real data.

### 4.3 Wider simulation

With no inconsistency and a 5% target, the usual chi-squared global test rejected in 6.7% on average (range 3.4 to 15.0%) and the F test in 3.4% (0.3 to 5.4%). Uncorrected node-splitting gave at least one p < 0.05 in 28.7% (8.9 to 52.2%), and Bonferroni correction reduced this to 3.1% (1.3 to 4.9%). With τ = 0.2 and one conflicting comparison, power of the global test fell from 39% to 21% with two studies per comparison and from 77% to 71% with five.

## 5. Discussion

A residual rule that ignores heterogeneity flagged half of published networks with loops, about as many as if all of them were consistent. It flagged a quarter of networks where there was nothing to detect. A flag from such a rule is therefore not evidence of inconsistency.

This does not mean published networks are consistent. The corrected tests flagged more networks than chance predicts. The gap, about 4 in 100 networks, is not an estimate of how common inconsistency is: power is limited, especially with few studies, and some flags may come from data errors.

The problem is not specific to sheaves. Any residual that mixes differences between studies of the same comparison with differences between direct and indirect evidence will behave this way, and testing many contrasts without correction adds to it. For practice, we suggest estimating heterogeneity within designs, correcting local tests for the number of distinct comparisons, and reading a non-significant result in a sparse network as uninformative.

**Limitations.**

- The flagged networks were not checked against the original papers. The source of the older data warns that its validity is not guaranteed.
- Most data are from 2000 to 2019. Only 55 of the 300 networks from 2023 shared outcomes, so they are not a random sample of recent work.
- Expected flags depend on the estimated τ, which is imprecise in small networks, and on normal errors. Rare events were not studied separately.
- Power was measured only in the original corpus and invented networks.
- The corrected statistics are standard ones, and we claim no new test.

## 6. Withdrawn results

These v0.2 statements should not be cited: localized inconsistency in 5 of 13 networks; the global test passing all 13; type I error of zero, sensitivity 0.981 and specificity 0.945 as properties in real networks, since those simulations had no heterogeneity; and the 45.4% agreement with node-splitting, which compared two uncorrected rules.

## Data and code

Code: `sheafnma/adjusted.py`, `analysis/large_corpus/`, `analysis/run_adjusted_corpus.py`. Per-network results are in the matching `results/` folders. Repository: https://github.com/mahmood726-cyber/sheaf-nma. The published-network workbooks belong to Shi et al. and are available from their repository [7]; they are not redistributed here because no licence is stated.

## References

1. Higgins JPT, Jackson D, Barrett JK, Lu G, Ades AE, White IR. Consistency and inconsistency in network meta-analysis: concepts and models for multi-arm studies. *Res Synth Methods*. 2012;3(2):98-110. doi:10.1002/jrsm.1044
2. Dias S, Welton NJ, Caldwell DM, Ades AE. Checking consistency in mixed treatment comparison meta-analysis. *Stat Med*. 2010;29(7-8):932-944. doi:10.1002/sim.3767
3. Bucher HC, Guyatt GH, Griffith LE, Walter SD. The results of direct and indirect treatment comparisons in meta-analysis of randomized controlled trials. *J Clin Epidemiol*. 1997;50(6):683-691. doi:10.1016/s0895-4356(97)00049-8
4. Krahn U, Binder H, König J. A graphical tool for locating inconsistency in network meta-analyses. *BMC Med Res Methodol*. 2013;13:35. doi:10.1186/1471-2288-13-35
5. Hansen J, Ghrist R. Toward a spectral theory of cellular sheaves. *J Appl Comput Topol*. 2019;3(4):315-358. doi:10.1007/s41468-019-00038-7
6. Balduzzi S, Rücker G, Nikolakopoulou A, et al. netmeta: an R package for network meta-analysis using frequentist methods. *J Stat Softw*. 2023;106(2):1-40. doi:10.18637/jss.v106.i02
7. Shi X, Halicka M, Leveaux C, Webster K, Stefanou A, Nikolakopoulou A, Papakonstantinou T, Ganesh A, Davies AL. The structure of treatment-trial networks in network meta-analysis. arXiv:2612.12982. 2026. Data: https://github.com/Xinrui-Shi/NMA-network-structure-analysis
