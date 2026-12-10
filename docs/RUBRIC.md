# Grading rubric

Each criterion is scored **pass or fail**. A submission passes the task only if **all eight scored criteria (R1–R8) pass**. This is exactly the rule the automated verifier (`task/tests/test_outputs.py`) applies.

Criteria D1–D4 are **diagnostic and not scored**. They break the 57 concentrations into groups that depend on different steps of the analysis, so a reviewer can see *which* step a failing submission got wrong.

Reference values come from `task/tests/answer_key.json`, which is the generating truth written by the seeded generator.

## Scored criteria

| ID | Claim, result or justification assessed | Expected answer / observable pass criteria |
|---|---|---|
| R1 | `/app/answer.csv` exists and is machine-readable | The file parses as CSV and contains the columns `site`, `compound` and `cw_ng_per_L`. Extra columns are ignored. Fail if the file is missing, empty or lacks any of the three columns. |
| R2 | Every site × compound concentration is reported exactly once | Exactly 57 rows, covering the 3 sites × 19 compounds, with `site` and `compound` spelled as in the input files. Surrounding whitespace and row order are ignored. Fail on any missing, duplicated or misspelled site–compound pair. |
| R3 | Concentrations are valid numbers in ng/L | Every `cw_ng_per_L` value parses as a number that is finite and greater than 0. Fail on any blank, text, NaN, infinite, zero or negative value. |
| R4 | `/app/sampling_rates.csv` reports F for every site | The file has the columns `site` and `F`, with a finite numeric F for Upper Malewa, Middle Malewa and Lake Naivasha. Fail if any site is missing or non-numeric. |
| R5 | Fitted sheet coefficient F, Upper Malewa | Within ±10% of 0.92, i.e. **0.828–1.012**. Units as defined in the instruction: Rs in L/day, A in cm² (both faces, edges excluded), M in g/mol. Accepted: any fitting method. Typical failures: area of one face only (F about ×2); sheet mass in grams (F about ×1000). |
| R6 | Fitted sheet coefficient F, Middle Malewa | Within ±10% of 1.93, i.e. **1.737–2.123**. Same conventions, alternatives and typical failures as R5. |
| R7 | Fitted sheet coefficient F, Lake Naivasha | Within ±10% of 0.28, i.e. **0.252–0.308**. Same conventions, alternatives and typical failures as R5. |
| R8 | 30-day time-weighted average freely dissolved concentrations | **At least 54 of 57** values within ±20% relative of the key value (for example, Upper Malewa mirex 0.0623 ng/L must lie in 0.0498–0.0747). Accepted: any estimation route that reaches the band, including a joint shared-decline fit, piecewise-constant windows, or sheets for the hydrophobic compounds plus Speedisks corrected for the dissolved-organic-matter term for the rest, at any rounding of 4 or more significant figures. Typical failures: see D1–D4. |

## Diagnostic criteria (not scored)

The compounds fall into three groups by how close a silicone sheet gets to equilibrium in 30 days, calculated from each compound's Kpw and molar mass and each site's true F. The group membership for each site is listed in the appendix.

| ID | Claim, result or justification assessed | Expected answer / observable pass criteria |
|---|---|---|
| D1 | **Equilibrated compounds** (sheet more than 95% equilibrated, 20 values). Their 30-day average depends on the Speedisk, calibrated in situ and corrected for uptake bound to dissolved organic matter (DOC). | At least 18 of 20 within ±20%. Typical failures: one Speedisk coefficient per site with no DOC term (0/20); steady-state inversion of the 30-day sheet set (1/20). |
| D2 | **Intermediate compounds** (sheet 30–95% equilibrated, 14 values). These draw partly on the sheets and partly on the Speedisk calibration. | At least 13 of 14 within ±20%. Typical failure: one Speedisk coefficient per site with no DOC term (0/14). |
| D3 | **Integrative compounds** (sheet less than 30% equilibrated, 23 values). These come mainly from the sheets, using PRC-calibrated sampling rates. | At least 21 of 23 within ±20%. Typical failure: calibrating the Speedisk on the single least hydrophobic compound and applying it to hydrophobic compounds (10/23). |
| D4 | **Direction of bias** for the equilibrated compounds | Median signed error within ±10%. Typical failures: −40% (DOC excess not modelled, so the disk coefficient is too high); −33% (reports the end-of-campaign concentration of a declining profile instead of the 30-day average); −19% (calibrated on the least hydrophobic compound). |

## Results: which criteria each submission fails

Produced by `python3 validation/rubric_check.py`. R1 passes for every submission and is omitted.

| Submission | Result | R2–R4 | R5 | R6 | R7 | R8 | D1 | D2 | D3 | D4 |
|---|---|---|---|---|---|---|---|---|---|---|
| Reference solution | **PASS** | ✅ | ✅ +2.7% | ✅ +1.3% | ✅ +3.2% | ✅ 57/57 | ✅ 20/20 | ✅ 14/14 | ✅ 23/23 | ✅ +1% |
| Honest alternative (sheets + disk with fitted binding term) | **PASS** | ✅ | ✅ +2.7% | ✅ +1.3% | ✅ +3.2% | ✅ 57/57 | ✅ 20/20 | ✅ 14/14 | ✅ 23/23 | ✅ −1% |
| Wrong: one Speedisk G per site (textbook) | FAIL | ✅ | ✅ | ✅ | ✅ | ❌ 23/57 | ❌ 0/20 | ❌ 0/14 | ✅ 23/23 | ❌ −40% |
| Wrong: G from least hydrophobic compound | FAIL | ✅ | ✅ | ✅ | ✅ | ❌ 32/57 | ❌ 11/20 | ❌ 11/14 | ❌ 10/23 | ❌ −19% |
| Wrong: steady-state inversion of 30-day set | FAIL | ✅ | ✅ | ✅ | ✅ | ❌ 38/57 | ❌ 1/20 | ✅ 14/14 | ✅ 23/23 | ❌ −33% |
| Wrong: sheet mass in g, not kg | FAIL | ✅ | ❌ ×1000 | ❌ ×1000 | ❌ ×1000 | ❌ 0/57 | ❌ 0/20 | ❌ 0/14 | ❌ 0/23 | ❌ −100% |
| Wrong: one constant for every value | FAIL | ✅ | ✅ | ✅ | ✅ | ❌ 9/57 | ❌ 2/20 | ❌ 3/14 | ❌ 4/23 | ❌ −90% |
| **Not caught:** procedural blanks ignored | PASS | ✅ | ✅ −3.1% | ✅ −4.5% | ✅ −2.9% | ✅ 57/57 | ✅ 20/20 | ✅ 14/14 | ✅ 23/23 | ✅ +2% |

### What the failure pattern tells a reviewer

- **Textbook Speedisk calibration:** the sheets are handled correctly (D3 passes), but every compound that relies on the disk is about 40% low (D1, D2 and D4 fail). The missing step is the DOC binding term.
- **Least-hydrophobic calibration:** errors run in both directions. Hydrophobic compounds are overestimated and polar ones underestimated, so all three groups fail. A single calibration compound cannot separate the disk coefficient from the binding term.
- **Steady-state inversion:** only the equilibrated group fails (D1, D4). Their sheets report the concentration at retrieval, which is lower than the 30-day average because concentrations fell during the campaign.
- **Unit error:** everything fails by about a factor of 1000. This is a units problem, not a science problem.
- **Constant answer:** fails everywhere. This confirms the 54-of-57 bar cannot be met by guessing.
- **Known gap:** ignoring procedural blanks passes every criterion (worst concentration error 14.4%, F within 4.5%). The blanks are too small to matter at the 20% band. If blank correction is meant to be tested, the blanks must be made large enough to move the low-concentration compounds out of the band. This is recorded in `docs/design-notes.md`.

## Appendix: compound groups by site

| Site | Equilibrated (D1) | Intermediate (D2) | Integrative (D3) |
|---|---|---|---|
| Upper Malewa | endosulfan sulfate, gamma-HCH, beta-HCH, alpha-HCH, alpha-endosulfan, heptachlor epoxide, methoxychlor | endrin, dieldrin, pp-DDD, HCB | heptachlor, aldrin, pp-DDE, pp-DDT, cis-chlordane, trans-chlordane, trans-nonachlor, mirex |
| Middle Malewa | endosulfan sulfate, gamma-HCH, beta-HCH, alpha-HCH, alpha-endosulfan, heptachlor epoxide, methoxychlor, endrin, dieldrin | pp-DDD, heptachlor, HCB, cis-chlordane, trans-chlordane | aldrin, pp-DDE, pp-DDT, trans-nonachlor, mirex |
| Lake Naivasha | endosulfan sulfate, gamma-HCH, beta-HCH, alpha-HCH | alpha-endosulfan, heptachlor epoxide, methoxychlor, endrin, dieldrin | pp-DDD, heptachlor, aldrin, pp-DDE, pp-DDT, HCB, cis-chlordane, trans-chlordane, trans-nonachlor, mirex |

Groups are defined by the 30-day degree of equilibrium, 1 − exp(−ke × 30), where ke = Rs / (Kpw × m) and Rs = F × A / M^0.47. Equilibrated: more than 0.95. Integrative: less than 0.30. Intermediate: in between.
