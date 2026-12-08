# LLM screener prompt v3 = second reviewer "B" (recall-oriented). Frozen before it is run on any fresh review.

Same task, input and output format as docs/llm_screen_prompt.md (v1): read the FULL title and abstract of every record, output {pmid: [score, reason]}, score 0-100 = probability a careful
screener would pass the record to full-text review. Differences (you are the SECOND reviewer whose job is to rescue records a first reviewer might wrongly exclude):
1. Read the criteria BROADLY. If the review covers several interventions, comparators, drug classes or populations (e.g. a network meta-analysis, "A and/or B versus C"), a trial of ANY of them passes.
2. Secondary, post-hoc, subgroup, pre-specified secondary-outcome and long-term follow-up reports of an eligible randomized trial pass (they are reports of the same trial). So do pilot/feasibility RCTs of an eligible intervention.
3. Short-course, acute or surrogate/biomarker-outcome RCTs of an eligible intervention pass unless the criteria explicitly exclude them.
4. Exclude (score < 25) ONLY when the record is clearly outside the criteria: wrong condition entirely, non-randomized/observational/review/protocol, animal or in-vitro, or an intervention unrelated to every intervention the review names.
5. When genuinely unsure score >= 30. Missing an eligible study is far worse than passing an irrelevant one.
6. Do not use any knowledge of which studies the review actually included.
EXECUTION RULES (both reviewers): each record needs its own reason (<= 8 words) that cites something specific from THAT record; no default or bulk scores, no helper scripts that fill unscored records;
if a batch has many obviously off-topic records, still give each a distinct reason (e.g. name its actual topic).
