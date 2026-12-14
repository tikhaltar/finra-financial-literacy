# Financial Literacy Mandates and Financial Well-Being

An ECON 620 research project at the University of San Francisco by Golzar Rassouli and Tuvshin-Od Khaltar.

## Research question

Does exposure to a state financial literacy education requirement during high school affect emergency savings or financial satisfaction in young adulthood?

## Data and approach

The analysis uses the 2009, 2012, 2015, 2018, and 2021 waves of the FINRA Foundation's National Financial Capability Study. The five-state analytical sample includes Utah, Arizona, Colorado, Idaho, and Nevada. The analysis uses R and a difference-in-differences framework to compare outcomes for the 18–24 age cohort in Utah with outcomes for comparison groups. The two outcomes are whether respondents report savings covering at least three months of expenses and their self-reported financial satisfaction on a 1–10 scale.

The paper reports positive estimates for both outcomes in its main specification. The emergency-savings estimate is imprecise, and the five-state comparison and sensitivity to survey weighting limit causal interpretation.

## Analysis files

The R script uses `tidyverse`, `survey`, `lmtest`, and `sandwich`. It expects three prepared inputs in the working directory: `nfcs_utah_full_panel.csv`, `nfcs_young_cohort.csv`, and `nfcs_post_mandate.csv`. The original survey files and codebooks are available from the [FINRA Foundation](https://www.finrafoundation.org/nfcs-data-and-downloads). Running the analysis requires the prepared inputs or a script that recreates them from the original survey files.
