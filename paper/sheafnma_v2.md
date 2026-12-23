# Heterogeneity can mimic localized inconsistency in network meta-analysis: correction and re-analysis of 12 published networks

**Author:** Mahmood Ahmad
**Target journal:** Research Synthesis Methods
**Status:** DRAFT, 23 December 2026. Replaces the v0.2 draft "Cellular-sheaf inconsistency localization in network meta-analysis: validation on 13 published NMAs", whose main claim is withdrawn.
**AI disclosure:** This draft, the corrected code and the analyses in it were produced by Claude (Anthropic) at the author's request. The author has not yet verified them, and must do so before submission.

## Abstract

**Background.** Sheaf-based residuals have been proposed as a way to locate inconsistency in network meta-analysis (NMA). Our earlier draft reported that they flagged localized inconsistency in 5 of 13 published networks that a global test had passed. The residuals took no account of between-study heterogeneity or multiple testing.

**Methods.** We re-analysed the same corpus with tests that pool studies within designs, estimate between-study variance within designs, use multi-arm covariances and correct for the number of distinct tests. We then simulated consistent data on each network's own design and counted false alarms.

**Results.** The corpus holds 12 distinct networks; one dataset had been counted twice. The original threshold flagged 5 of 12. In simulated consistent networks with each network's estimated heterogeneity it flagged 4.9 of 12 on average. The corrected local test flagged 0 of 12 (95% CI 0 to 26.5%), with 0.3 of 12 expected by chance. Power to detect a planted conflict was 53 to 71% in nine networks, 29% in one and zero in two.

**Conclusions.** Ordinary heterogeneity is enough to explain the earlier findings, which are withdrawn. Residual-based flags should not be read as inconsistency unless heterogeneity and multiplicity are accounted for.

**Keywords:** network meta-analysis, inconsistency, heterogeneity, multiple testing, false positives, node-splitting

## 1. Background

NMA combines direct and indirect evidence, which is valid only if the two agree. Agreement is usually checked globally, with the design-by-treatment interaction model [1], or locally, with node-splitting [2], loop comparisons [3] or the net heat plot [4].

A cellular sheaf [5] on the treatment network gives a compact way to write the same problem. With one-dimensional data on each node and edge, the precision-weighted coboundary F has two non-zero entries per contrast, and least squares gives the usual consistency estimates. The Global Inconsistency Index (GII) is the residual sum of squares. In this form the method is a common-effect NMA in different notation.

Our v0.2 draft flagged a contrast when its residual exceeded 2.6912, a cut-off chosen in simulations without heterogeneity. This paper asks what that rule detects in real networks.

## 2. What was wrong

1. **Heterogeneity was ignored.** Residuals were calculated for each study using its within-study standard error only. A study that differs from others of the same comparison gets a large residual, although this says nothing about direct versus indirect evidence.
2. **Multiplicity was ignored.** Networks had up to 124 study contrasts, each compared with the same cut-off.
3. **Multi-arm trials were treated as independent contrasts.**
4. **The global comparator was not the design-by-treatment test.** It added squared z-values over loops that share edges. For Baker2009 it gave 4.26 on 9 df; `netmeta` gives 17.66 on 12 df. The common-effect test rejects consistency in Senn2013 (p = 0.002) and smokingcessation (p = 0.033), so the statement that the global test passed every network was also incorrect for that model. With random effects it rejects in none.
5. **One network was counted twice.** `parkinson` and `Franchini2012` are the same data under different labels.

Earlier drafts also read the eigenvalues of the sheaf Laplacian L = FᵀF as counting independent sources of inconsistency. L depends only on the network and the standard errors, so its eigenvalues are the same whether or not the evidence agrees.

## 3. Methods

### 3.1 Corrected tests

Studies are grouped by design, the set of treatments compared. Arm variances are recovered from the pairwise standard errors, giving the full covariance of each multi-arm trial. Between-study variance τ² is estimated within designs by the DerSimonian-Laird method, so conflict between designs does not inflate it.

*Global test.* The design-by-treatment statistic Q_inc, with df_inc degrees of freedom, is divided by df_inc and by max(1, Q_het/df_het), then compared with F(df_inc, df_het).

*Local test.* Each design contrast is compared with the consistency model. Its residual is standardized by its own standard error and the same scale factor, and compared with a t distribution on df_het degrees of freedom. The p-value is multiplied by the number of distinct tests: contrasts whose residuals are perfectly correlated count once. Contrasts on no closed loop are not tested.

τ², Q_inc and the uncorrected p-value agreed with `netmeta` 3.7-0 [6].

The local test first used the consistency-model τ². Simulations then showed that a real conflict inflates that τ² and hides itself; in Stowe2010 power was 23%, against 70% with the within-design estimate. We changed the default for this reason. Neither version flags any network. None of the corrected analysis was pre-specified.

### 3.2 Corpus

The networks are those supplied with the R package `netmeta`: teaching examples, not a random sample. Two trials in Dong2013 (33 and 41) lacked some pairwise contrasts and were excluded from the corrected analysis.

### 3.3 Simulations on the real designs

For each network we kept the studies, arms and standard errors and generated 4000 consistent datasets with normal errors, once with τ = 0 and once with the network's within-design τ. We recorded whether each rule flagged anything. For power, we shifted one two-arm design at a time by an amount that would give 80% power if τ were known.

### 3.4 Wider simulation of the same corrections

The global F test, and Bonferroni correction of node-splitting, were also tested on four invented two-arm networks with 2 to 10 studies per comparison or uneven numbers, and τ from 0 to 0.4 (80 scenarios).

## 4. Results

### 4.1 Re-analysis

**Table 1. Re-analysis and false alarms in 12 networks.**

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

False alarms are from simulated consistent data with the τ shown. Monte Carlo error is at most 0.8 percentage points.

The v0.2 rule flagged 5 networks. Summed over networks, it is expected to flag 4.9 consistent networks with these τ values, and 1.7 with no heterogeneity. In Senn2013 and smokingcessation it flagged at least 99% of consistent datasets (Figure 1).

The corrected local test flagged none, with 0.3 expected by chance. Its highest false-alarm rate was 5.3% and that of the global test 7.8%, both in Stowe2010.

![Figure 1](figures/fig_false_alarms.png)

**Figure 1.** Chance of flagging a consistent network, by rule. An asterisk marks networks the v0.2 rule flagged in the real data.

### 4.2 Power

Power for the planted conflict was 53 to 71% in nine networks, 29% in Gurusamy2011, and zero in Franchini2012 and Woods2010, which have two and one degrees of freedom for heterogeneity.

### 4.3 Wider simulation

With no inconsistency and a 5% target, the usual chi-squared global test rejected in 6.7% on average (range 3.4 to 15.0%) and the F test in 3.4% (0.3 to 5.4%). Uncorrected node-splitting gave at least one p < 0.05 in 28.7% (8.9 to 52.2%), and Bonferroni correction reduced this to 3.1% (1.3 to 4.9%). With τ = 0.2 and one conflicting comparison, power of the global test fell from 39% to 21% with two studies per comparison and from 77% to 71% with five.

## 5. Discussion

The v0.2 residual rule flagged about as many networks as it would if every network were consistent. The earlier claim that apparently consistent networks hide localized inconsistency is therefore unsupported.

This does not show that the 12 networks are consistent. Power was moderate at best and absent in the smallest networks.

The problem is not specific to sheaves. Any residual that mixes differences between studies of the same comparison with differences between direct and indirect evidence will behave this way, and testing many contrasts without correction adds to it.

**Limitations.** Outcomes were simulated as normal; rare events were not studied. The τ values used to simulate data are estimates. The corpus is small and not representative. Corrections are conservative when there is little heterogeneity. The corrected statistics are standard ones, and we claim no new test.

## 6. Withdrawn results

These v0.2 statements should not be cited: localized inconsistency in 5 of 13 networks; the global test passing all 13; type I error of zero, sensitivity 0.981 and specificity 0.945 as properties in real networks, since those simulations had no heterogeneity; and the 45.4% agreement with node-splitting, which compared two uncorrected rules.

## Data and code

Code: `sheafnma/adjusted.py`, `analysis/run_adjusted_corpus.py`. Results: `analysis/inconsistency_false_alarms/results/`. Repository: https://github.com/mahmood726-cyber/sheaf-nma

## References

1. Higgins JPT, Jackson D, Barrett JK, Lu G, Ades AE, White IR. Consistency and inconsistency in network meta-analysis: concepts and models for multi-arm studies. *Res Synth Methods*. 2012;3(2):98-110. doi:10.1002/jrsm.1044
2. Dias S, Welton NJ, Caldwell DM, Ades AE. Checking consistency in mixed treatment comparison meta-analysis. *Stat Med*. 2010;29(7-8):932-944. doi:10.1002/sim.3767
3. Bucher HC, Guyatt GH, Griffith LE, Walter SD. The results of direct and indirect treatment comparisons in meta-analysis of randomized controlled trials. *J Clin Epidemiol*. 1997;50(6):683-691. doi:10.1016/s0895-4356(97)00049-8
4. Krahn U, Binder H, König J. A graphical tool for locating inconsistency in network meta-analyses. *BMC Med Res Methodol*. 2013;13:35. doi:10.1186/1471-2288-13-35
5. Hansen J, Ghrist R. Toward a spectral theory of cellular sheaves. *J Appl Comput Topol*. 2019;3(4):315-358. doi:10.1007/s41468-019-00038-7
6. Balduzzi S, Rücker G, Nikolakopoulou A, et al. netmeta: an R package for network meta-analysis using frequentist methods. *J Stat Softw*. 2023;106(2):1-40. doi:10.18637/jss.v106.i02
