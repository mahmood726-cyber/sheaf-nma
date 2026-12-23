Mahmood Ahmad
Tahir Heart Institute
mahmood.ahmad2@nhs.net

Sheaf-Theoretic Consistency Analysis for Network Meta-Analysis

Do cellular-sheaf residuals localize genuine inconsistency in network meta-analysis, or mainly reflect ordinary heterogeneity between studies comparing the same treatments? We re-analysed twelve distinct published networks from the R netmeta package, correcting our earlier count of thirteen, which included one dataset twice. The corrected method pools studies within designs, estimates between-study variance, models multi-arm covariance, and adjusts for multiplicity; we also simulated consistent data on each design. The original Global Inconsistency Index residual threshold flagged five networks, whereas the corrected method flagged zero of twelve (95% CI 0 to 26.5 percent). In simulated consistent networks with estimated heterogeneity, the original threshold flagged 4.9 of twelve by chance, compared with 0.3 after correction. Heterogeneity alone can explain the original flags, so our earlier claim of hidden localized inconsistency in these networks is therefore withdrawn. Absence of flags does not establish consistency, because power was low in small networks, two incomplete trials were excluded, and normality was assumed.

Outside Notes

Type: methods
Primary estimand: Global Inconsistency Index (GII)
App: SheafNMA v1.0
Data: Contrast-level NMA data with treatment labels and standard errors
Code: https://github.com/mahmood726-cyber/sheaf-nma
Version: 1.1 (corrected 2026-12-23; replaces the text of 2026-03-26)
Validation: DRAFT

References

1. Salanti G. Indirect and mixed-treatment comparison, network, or multiple-treatments meta-analysis. Res Synth Methods. 2012;3(2):80-97.
2. Rucker G, Schwarzer G. Ranking treatments in frequentist network meta-analysis. BMC Med Res Methodol. 2015;15:58.
3. Dias S, Welton NJ, Caldwell DM, Ades AE. Checking consistency in mixed treatment comparison meta-analysis. Stat Med. 2010;29(7-8):932-944.
