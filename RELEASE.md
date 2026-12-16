# Data and code release, 16 December 2026

Accompanies the update review whose protocol is in this repository.

* `data/trial_values.csv`: the hazard ratios and 95% intervals that were pooled.
* `data/screening.csv`: every search record with both AI scores and the human decisions.
* `data/risk_of_bias.csv`: the human, AI and final judgement for each domain.
* `data/km_curves.csv`: curve points traced from the published figures (exploratory analyses).
* `data/posthoc/`: stored outputs of the exploratory analyses.
* `code/reproduce.py`: recomputes the pooled results from `trial_values.csv` and fails if they differ.
  Run `python code/reproduce.py` (needs scipy).
* `code/posthoc/`: the scripts behind the exploratory analyses, as a record. Several need inputs from an
  earlier project that are not released, so they do not all run from this folder.

Not released: images of journal pages (copyright), abstracts, reviewers' free-text notes.
Most AI-excluded records were not seen by a person. Values were verified by two people, not extracted independently.
