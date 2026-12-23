# E156 Methods Note — SheafNMA (corrected)

**E156 Entry:** #153 (correction — supersedes v0.1 and v0.2 text)
**Type:** methods
**Primary Estimand:** Global Inconsistency Index (GII)

## 156-word body

Do cellular-sheaf residuals localize genuine inconsistency in network meta-analysis, or mainly reflect ordinary heterogeneity between studies comparing the same treatments? We re-analysed twelve distinct published networks from the R netmeta package, correcting our earlier count of thirteen, which included one dataset twice. The corrected method pools studies within designs, estimates between-study variance, models multi-arm covariance, and adjusts for multiplicity; we also simulated consistent data on each design. The original Global Inconsistency Index residual threshold flagged five networks, whereas the corrected method flagged zero of twelve (95% CI 0 to 26.5 percent). In simulated consistent networks with estimated heterogeneity, the original threshold flagged 4.9 of twelve by chance, compared with 0.3 after correction. Heterogeneity alone can explain the original flags, so our earlier claim of hidden localized inconsistency in these networks is therefore withdrawn. Absence of flags does not establish consistency, because power was low in small networks, two incomplete trials were excluded, and normality was assumed.

*Correction, 23 December 2026: replaces the v0.2 text, whose five-of-thirteen claim is withdrawn. The corrected text of 23 December 2026 was drafted by Claude (Anthropic) from analyses Claude ran, at the author's request. It awaits the author's own verification, and must be verified before submission.*
