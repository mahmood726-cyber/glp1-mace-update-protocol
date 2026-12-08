# GLP-1 receptor agonists and cardiovascular outcomes in type 2 diabetes: an updated systematic review and meta-analysis

**Protocol, version 1.3, 8 December 2026.**

Authors: Mahmood Ahmad (Royal Free Hospital, London, United Kingdom; ORCID 0000-0001-9107-3704), reviewer 1; Henrietta Oluchukwu Nwosu (clinician), reviewer 2.
Second screener and data checker from Amendment 3: Ahmed Mansour.
Guarantor: Mahmood Ahmad. Funding: none. Competing interests: both reviewers declare none.

## 1. What was already known when this was written
This protocol was written **after** the results were known. The authors had already extracted data from, pooled and judged the
ten trials below in an unpublished project (main hazard ratio about 0.86). It is not a prospective registration, and the review
is not eligible for PROSPERO. A public GitHub release dates the plan for the update; it does not make it prospective.

## 2. Question and eligibility
- Population: adults with type 2 diabetes and established cardiovascular disease or high cardiovascular risk, including chronic kidney disease.
- Intervention: a GLP-1 receptor agonist acting on that receptor alone. Comparator: placebo.
- Design: randomised, at least 1,000 participants, median follow-up at least 12 months.
- Primary outcome: time to first major adverse cardiovascular event (MACE), as the trial defined it (ELIXA's four-point outcome accepted and flagged).
- Secondary outcomes: cardiovascular death, myocardial infarction, stroke, death from any cause. Non-fatal infarction and stroke are used where reported, otherwise fatal or non-fatal.
- A kidney-outcome trial reporting MACE is eligible (FLOW). Device-delivered exenatide (FREEDOM-CVO) is a sensitivity analysis only.

## 3. Update design
The starting set is the ten trials in Hasebe 2025 (PMID 40926380; PubMed and Embase to 22 August 2025): ELIXA, LEADER, SUSTAIN-6,
EXSCEL, HARMONY, REWIND, PIONEER-6, AMPLITUDE-O, SOUL, FLOW. Both reviewers appraise that review with AMSTAR 2; if its search or
selection is rated seriously flawed, the search below is run without a date limit instead.

## 4. Searches
| Source | Dates | Strategy |
|---|---|---|
| PubMed | records added from 1 August 2025 (Entrez date) | `search_pubmed.txt`, exactly as written |
| ClinicalTrials.gov (API v2 or an AACT snapshot; which, and its date, are recorded) | all dates, enrolment at least 1,000 | each agent named in the first group of `search_pubmed.txt` as intervention; status completed, active not recruiting, terminated or unknown |

Embase, CENTRAL and WHO ICTRP are **not** searched in the update. This is a limitation: a report indexed only in Embase would be
missed. Eligible trials must have at least 1,000 participants, and the registry search is intended to find such trials whether or
not a report is indexed; it cannot find trials registered only elsewhere.

The PubMed query is a translation, made with Synthesis Search, of an Ovid MEDLINE strategy. Before this protocol it retrieved 10
of 10 known trial reports (990 records, of which 287 had been added from 1 August 2025). Those reports guided its development, so
this is not an independent test of sensitivity. The strategy has not been peer reviewed (PRESS).

## 5. Selection
*Replaced by Amendment 1 (section 11).*

Two reviewers screen every record independently, by title and abstract, without any AI suggestion on screen. Disagreements and
"unsure" records go to full text and are settled together. Duplicates are removed inside the checking page.

**AI in selection:** after both reviewers have saved their decisions, Synthesis Screener (Claude, two frozen prompts,
`llm_screen_prompt.md` and `llm_screen_prompt_v3.md`) scores every PubMed record. A record either prompt scores 25 or more that
both reviewers excluded is shown to them again. AI never excludes a record.

## 6. Data
Trial results were first extracted by AI-written scripts and AI reading in the earlier project. For this review **two reviewers
independently verify every value** (51: five outcomes in ten trials, plus FREEDOM-CVO MACE) against a picture of its source with
the numbers circled. About one value in eight is deliberately altered for each reviewer; detection is reported. This is
verification, **not independent duplicate extraction**.

## 7. Risk of bias
*Who assesses is changed by Amendment 2 (section 11).*

RoB 2, effect of assignment, for the primary outcome in the ten trials, judged by two reviewers independently with a written
reason for each domain. Reviewers see quotations located by AI, never the AI's judgement, and can open the full paper. Overall
judgement follows the RoB 2 rule (high if any domain is high; some concerns if any domain has some concerns).

## 8. Synthesis
Log hazard ratios; random effects with REML; Hartung-Knapp confidence interval, variance factor not below 1; 95% prediction
interval on k-1 degrees of freedom. Sensitivity analyses of MACE: without ELIXA; without FLOW; adding FREEDOM-CVO. No other
analyses are planned; any added later is labelled post hoc. Certainty of evidence by GRADE, agreed by both reviewers.
Small-study effects: funnel plot for MACE only if there are at least ten trials, interpreted cautiously. Code: `analyse.py`.

## 9. Evaluation of AI assistance (reported descriptively)
Records AI would have sent back and how many changed decision; agreement between reviewers (percentage and Cohen's kappa);
detection of altered values. **Limitation:** both reviewers worked on the earlier project: both signed off its values before this protocol, reviewer 1
judged its risk of bias with AI suggestions on screen, and reviewer 2 answered its network risk-of-bias questions. Neither
reviewer is naive to the data. Their agreement and error detection must not be read as those of independent, unexposed
reviewers, and no claim about AI accuracy is made from them.

## 10. AI use and responsibility
Claude (Anthropic; model Claude Sonnet 5.5, dates recorded) drafted this protocol, wrote the code, runs the searches, located source
passages, scores records as in section 5, and will draft manuscript text. It is not an author. The authors check and
take responsibility for all content. Reporting follows PRISMA 2020, PRISMA-S for the searches, and the PRISMA-trAIce proposal for
AI use. The target journal's AI policy is checked before submission.

## 11. Amendments
Changes after release are listed here with date and reason.

### Amendment 1, 8 December 2026 (replaces the selection method in section 5)

**Made before** any AI scoring of the search results and before any human screening decision. Made **after** the searches
(287 PubMed and 187 ClinicalTrials.gov records) and after reviewer 2 had completed data verification.
**Reason:** to reduce screening workload.

1. Synthesis Screener scores all 474 records twice, in separate runs, with the two released frozen prompts
   (`llm_screen_prompt.md`, `llm_screen_prompt_v3.md`) and the eligibility criteria of section 2.
2. A record is excluded by AI **only if both scores are below 25**.
3. Both reviewers independently screen, without seeing scores, every other record plus a random sample of 50 AI-excluded
   records (all of them if fewer than 50), mixed in and not marked.
4. If either reviewer includes any sampled record, and it is confirmed eligible at full text, both reviewers screen every
   AI-excluded record.
5. The ten starting trials' own reports and registry records that appear in the search are checked against the scores and the
   result is reported; if AI would have excluded any of them, both reviewers screen all 474 records.

**Limitations.** Most AI-excluded records are not seen by a person. In earlier tests Synthesis Screener did not demonstrate 99%
recall (pooled recall about 98% for a single prompt), and it has not been validated on registry records. A sample of 50 cannot
rule out a small number of missed records. The PRISMA flow diagram reports AI and human exclusions separately.

### Amendment 2, 8 December 2026 (changes who assesses risk of bias, section 7)

**Made after** reviewer 2 had completed the data verification and all 50 risk-of-bias judgements and had begun screening, and
before those judgements were compared with the AI's. No saved answers from reviewer 1 existed. **Reason:** to reduce reviewer
workload.

1. Reviewer 2 is the only human who assesses risk of bias independently. Reviewer 1 does not.
2. The second assessment is AI (Claude Sonnet 5.5). Its 50 judgements were made and stored on 28 November 2026, in the earlier
   project, and are not changed. SHA-256 of the stored file:
   `16d5bc87ad661fcca7a471af9272ac1c407c8e089d269023dab0be00b6e74275`.
3. Where reviewer 2 and the AI differ, both reviewers discuss the item and decide, with a written reason. Where they agree,
   that judgement stands. Every final judgement is accepted by a person.
4. Screening and data verification are unchanged: both reviewers do them independently.
5. Agreement between reviewer 2 and the AI (percentage and Cohen's kappa) is reported descriptively.

**Limitations.** This is one human assessor and one AI, **not two independent human assessors**. The two are not fully
independent: the quotations reviewer 2 read were located by the same AI. Reviewer 1, who helps settle differences, had seen AI
suggestions in the earlier project (section 9). No claim about AI accuracy is made from the agreement.

**Correction to section 9.** Its first item (records AI would have sent back) belonged to the selection method that Amendment 1
replaced, and is not reported.

### Amendment 3, 8 December 2026 (changes who screens and verifies data)

**Made after** Ahmed Mansour had saved decisions on 92 of the 93 records, and before those decisions were compared with anyone
else's. At that time no data verification by Ahmed Mansour and no saved answers from reviewer 1 (Mahmood Ahmad) existed.
**Reason:** reviewer workload.

1. Ahmed Mansour takes Mahmood Ahmad's place in screening (section 5 and Amendment 1) and data verification (section 6).
   Ahmed Mansour and Henrietta Nwosu do both independently. Neither assesses the other's answers before saving their own.
2. They settle their differences together; Mahmood Ahmad may help decide. Rule 4 of Amendment 1 applies to the two of them.
3. Unchanged: risk of bias follows Amendment 2 (Henrietta Nwosu and AI, differences decided by Henrietta Nwosu and Mahmood
   Ahmad); the AMSTAR 2 appraisal and GRADE ratings stay with Mahmood Ahmad and Henrietta Nwosu.
4. Ahmed Mansour declared, in the checking page, not having seen the earlier values or AI judgements. The statement in
   section 9 that neither reviewer is naive to the data therefore applies to Mahmood Ahmad and Henrietta Nwosu, not to Ahmed
   Mansour. Ahmed Mansour verifies values that AI had already extracted, so this is still verification, not extraction.
5. Ahmed Mansour's affiliation, competing interests and authorship are not yet settled. Authorship will follow the ICMJE
   criteria and be stated in the paper.
