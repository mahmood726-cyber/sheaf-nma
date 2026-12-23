# E156 Protocol — `sheaf-nma`

This repository is the source code and dashboard backing an E156 micro-paper on the [E156 Student Board](https://mahmood726-cyber.github.io/e156/students.html).

---

## `[153]` Sheaf-Theoretic Consistency Analysis for Network Meta-Analysis

**Type:** methods  |  ESTIMAND: Global Inconsistency Index (GII)  
**Data:** Contrast-level NMA data with treatment labels and standard errors

### 156-word body

Do cellular-sheaf residuals localize genuine inconsistency in network meta-analysis, or mainly reflect ordinary heterogeneity between studies comparing the same treatments? We re-analysed twelve distinct published networks from the R netmeta package, correcting our earlier count of thirteen, which included one dataset twice. The corrected method pools studies within designs, estimates between-study variance, models multi-arm covariance, and adjusts for multiplicity; we also simulated consistent data on each design. The original Global Inconsistency Index residual threshold flagged five networks, whereas the corrected method flagged zero of twelve (95% CI 0 to 26.5 percent). In simulated consistent networks with estimated heterogeneity, the original threshold flagged 4.9 of twelve by chance, compared with 0.3 after correction. Heterogeneity alone can explain the original flags, so our earlier claim of hidden localized inconsistency in these networks is therefore withdrawn. Absence of flags does not establish consistency, because power was low in small networks, two incomplete trials were excluded, and normality was assumed.

*Corrected 23 December 2026. The earlier five-of-thirteen claim is withdrawn.*

### Submission metadata

```
Corresponding author: Mahmood Ahmad <mahmood.ahmad2@nhs.net>
ORCID: 0000-0001-9107-3704
Affiliation: Tahir Heart Institute, Rabwah, Pakistan

Links:
  Code:      https://github.com/mahmood726-cyber/sheaf-nma
  Protocol:  https://github.com/mahmood726-cyber/sheaf-nma/blob/main/E156-PROTOCOL.md
  Dashboard: https://mahmood726-cyber.github.io/sheaf-nma/

References (topic pack: network meta-analysis):
  1. Rücker G. 2012. Network meta-analysis, electrical networks and graph theory. Res Synth Methods. 3(4):312-324. doi:10.1002/jrsm.1058
  2. Lu G, Ades AE. 2006. Assessing evidence inconsistency in mixed treatment comparisons. J Am Stat Assoc. 101(474):447-459. doi:10.1198/016214505000001302

Data availability: No patient-level data used. Analysis derived exclusively
  from publicly available aggregate records. All source identifiers are in
  the protocol document linked above.

Ethics: Not required. Study uses only publicly available aggregate data; no
  human participants; no patient-identifiable information; no individual-
  participant data. No institutional review board approval sought or required
  under standard research-ethics guidelines for secondary methodological
  research on published literature.

Funding: None.

Competing interests: MA serves on the editorial board of Synthēsis (the
  target journal); MA had no role in editorial decisions on this
  manuscript, which was handled by an independent editor of the journal.

Author contributions (CRediT):
  [STUDENT REWRITER, first author] — Writing – original draft, Writing –
    review & editing, Validation.
  [SUPERVISING FACULTY, last/senior author] — Supervision, Validation,
    Writing – review & editing.
  Mahmood Ahmad (middle author, NOT first or last) — Conceptualization,
    Methodology, Software, Data curation, Formal analysis, Resources.

AI disclosure: Computational tooling (including AI-assisted coding via
  Claude Code [Anthropic]) was used to develop analysis scripts and assist
  with data extraction. The corrected text of 23 December 2026 was drafted by Claude (Anthropic) from analyses Claude ran, at the author's request. It awaits the author's own verification, and must be verified before submission.

Preprint: Not preprinted.

Reporting checklist: PRISMA 2020 (methods-paper variant — reports on review corpus).

Target journal: ◆ Synthēsis (https://www.synthesis-medicine.org/index.php/journal)
  Section: Methods Note — submit the 156-word E156 body verbatim as the main text.
  The journal caps main text at ≤400 words; E156's 156-word, 7-sentence
  contract sits well inside that ceiling. Do NOT pad to 400 — the
  micro-paper length is the point of the format.

Manuscript license: CC-BY-4.0.
Code license: MIT.

SUBMITTED: [ ]
```


---

_Auto-generated from the workbook by `C:/E156/scripts/create_missing_protocols.py`. If something is wrong, edit `rewrite-workbook.txt` and re-run the script — it will overwrite this file via the GitHub API._
