# Propensity Score Full Matching Finds Lower BMI Among Recreationally Active Adults

![The matched BMI gap stayed negative after filling in missing income-to-poverty ratios and matching again.](figures/nhanes-overview.svg){fig-alt="After full matching, BMI was 1.23 kg/m² lower among recreationally active adults in complete cases and 0.95 kg/m² lower on average after imputing missing income-to-poverty ratios and rematching." width="100%"}

## Abstract

We examined recreational physical activity, body mass index (BMI), and
systolic blood pressure (SBP) among 5,319 adults in the 2011–2012
National Health and Nutrition Examination Survey (NHANES). Before
imputation, adults reporting recreational activity had a mean BMI 1.23
kg/m² lower than their matched inactive comparison group. We imputed the
family income-to-poverty ratio (PIR), defined as family income divided
by the applicable federal poverty guideline. After re-matching, active
adults still had lower mean BMI in all 12 completed datasets, with
differences of −1.07 to −0.73 kg/m² (mean −0.95). After adjustment for
measured characteristics, active adults had a mean SBP 0.18 mm Hg lower
than inactive adults (95% confidence interval for active minus inactive,
−1.04 to +0.68 mm Hg). Exploratory spline models suggested that the
BMI–SBP relationship varied by activity group.

![Hypothesized relationships for the activity–BMI comparison. Matching uses six measured covariates. Missing PIR is handled in a separate impute-and-rematch analysis.](figures/nhanes-matching-dag.svg){#fig-matching-dag fig-alt="Six covariates each point to recreational activity and BMI. PIR is highlighted because it is missing for 451 of 5,319 adults, and eligible missing values are imputed before rematching." width="100%"}

![Example matched sets, not observed participants. Each set contains both groups, but the ratio of active to inactive adults can vary by set.](figures/nhanes-matching-schematic.svg){fig-alt="Full matching illustrates one active and three inactive adults in one matched set, and two active and one inactive adult in another. Then compare BMI using the matched weights." width="100%"}

## Research question, data, and study population

We ask whether adults who report recreational physical activity have a
lower BMI than adults with similar demographic and socioeconomic
characteristics who report neither moderate nor vigorous recreational
activity. The motivating causal question is how BMI would differ for the
same adults under alternative activity histories. We use matching to
bring the comparison closer to that question. We then examine whether
the BMI gap persists after filling in missing income information and
whether BMI helps account for differences in measured blood pressure.

We link the original public Centers for Disease Control and Prevention
(CDC)
[demographics](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/DEMO_G.htm),
[body
measures](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/BMX_G.htm),
and [physical
activity](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/PAQ_G.htm)
files by participant ID. The analysis includes adults aged 20 or older
with positive examination weights. BMI is measured at the examination
and expressed in kg/m². We refer to participants reporting moderate or
vigorous recreational activity as active and those reporting neither as
inactive.

Family resources enter the comparison through PIR (CDC variable
`INDFMPIR`):

PIR = family income applicable federal poverty guideline

A value of 1 means that family income was at the guideline, and a value
of 2 means that it was twice the guideline. NHANES records values of 5
or higher as 5.

| Variable | Missing | Percent |
|:---------|--------:|--------:|
| active   |       0 |   0.000 |
| bmi      |      82 |   1.542 |
| pir      |     451 |   8.479 |
| age      |       0 |   0.000 |
| sex      |       0 |   0.000 |
| race     |       0 |   0.000 |
| edu      |       4 |   0.075 |
| born     |       5 |   0.094 |

Of the 5,319 eligible adults, 451 (8.48%) were missing PIR, 82 (1.54%)
were missing BMI, five were missing birthplace, and four were missing
education. PIR had the most missing values and was the only variable
missing for more than 5% of participants.

## 1. Full matching before imputation

### Methods

We begin with the 4,798 adults with complete data on the outcome and
matching variables (2,417 active and 2,381 inactive). In this sample,
active adults were younger and had higher incomes relative to the
poverty guideline. Matching lets us compare adults with similar measured
backgrounds before extending the analysis to adults with missing PIR.

Let $`A_i=1`$ denote reported recreational activity and let $`L_i`$
contain age, sex, race/ethnicity, education, birthplace, and PIR. The
propensity score is $`e(L_i)=\Pr(A_i=1\mid L_i)`$. We estimate it by
examination-weighted logistic regression:

``` math

\widehat{\eta}_i = \operatorname{logit}\{\widehat e(L_i)\}
= \widehat{\beta}_0 + \widehat f_1(\mathrm{age}_i)
+ \widehat f_2(\mathrm{PIR}_i) + Z_i^\mathsf{T}\widehat{\gamma},
```

where the $`f`$ terms are natural splines and $`Z_i`$ encodes sex,
race/ethnicity, education, and birthplace. We only match adults of the
same sex and race/ethnicity whose estimated logit scores differ by at
most 0.2 examination-weighted standard deviations.

Full matching forms sets with one active adult and one or more inactive
adults, or the reverse. For an eligible active–inactive pair $`(i,j)`$,
we compare the propensity-score distance and the distance with a PIR
term:

``` math

d_{\mathrm{PS}}(i,j) = |\widehat{\eta}_i-\widehat{\eta}_j|,
\qquad
d_{\mathrm{PS+PIR}}(i,j) = d_{\mathrm{PS}}(i,j)
    + 0.05|\mathrm{PIR}_i-\mathrm{PIR}_j|.
```

The second distance favors adults with similar family resources even
when their propensity scores are already close. We keep the examination
weights for active adults and rescale the inactive weights within each
matched set to the same total. The main outcome is the weighted mean BMI
in active adults minus the weighted mean BMI in their matched inactive
comparison group. We assess balance using standardized mean differences
(SMDs), which express group differences relative to pre-match
variability. We report the effective sample size (ESS) to show how
concentrated the weights are.

### Results

| Distance | Eligible | Active retained | Inactive retained | Active weight retained (%) | Inactive ESS | Largest \|SMD\| before | Largest \|SMD\| after | PIR SMD after | BMI difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PS only | 4798 | 2393 | 2381 | 99.071 | 333.776 | 0.556 | 0.106 | 0.106 | -1.589 |
| PS plus PIR distance | 4798 | 2393 | 2381 | 99.071 | 345.102 | 0.556 | 0.067 | -0.020 | -1.228 |

![](nhanes_files/figure-html/fig-matching-1.png)

Figure 1: Absolute standardized mean differences before and after
matching.

The largest absolute SMD fell from 0.556 before matching to 0.106 with
the propensity-score distance alone and to 0.067 when the distance also
included PIR ([Figure 1](#fig-matching)). Adding PIR reduced its
absolute SMD from 0.106 to 0.020 without changing which adults were
retained. The matched BMI difference was −1.59 kg/m² with the
propensity-score distance alone and −1.23 kg/m² with the added PIR
distance.

We carry forward the second specification because it improved balance
without reducing retention. The 2,381 matched inactive adults had a
weight-based ESS of about 345, reflecting concentration of the
comparison weights.

## 2A. Predicting missing PIR

Because PIR was missing for 8.48% of eligible adults, we compared
regression and machine-learning models for predicting it. The goal was
to recover a covariate needed for matching. We used adults with known
PIR to compare predictions against recorded values, then used the
selected models to fill in missing PIR before re-matching.

| PIR      |    N | Mean age | Mean BMI | Active (%) | Broad income bracket known (%) |
|:---------|-----:|---------:|---------:|-----------:|-------------------------------:|
| Observed | 4868 |   47.142 |   28.742 |     55.850 |                        100.000 |
| Missing  |  451 |   50.531 |   28.488 |     39.138 |                         52.524 |

In the examination-weighted summaries, adults with missing PIR were
older (50.5 versus 47.1 years) and less often reported recreational
activity (39% versus 56%). About 53% still had a broad annual
family-income bracket, giving us partial income information for many
adults whose PIR was missing.

### Model selection and prediction accuracy

We compare linear regression, natural-spline regression, a generalized
additive model (GAM), and random forest (RF). The spline regression
allows nonlinear associations for age and BMI, the GAM estimates the
amount of smoothing, and the RF can capture interactions. Within each
income setting, all four models use the same predictors and data splits.
The income settings are no bracket used, a reported bracket below
\$20,000, and a reported bracket of \$20,000 or more. The first setting
pools eligible participants regardless of bracket.

We reserve about 20% of the observed PIR values for testing. On the
remaining data we select the model with the lowest examination-weighted
mean absolute error (MAE) in five-fold cross-validation, which predicts
each fold from models fitted on the other four. Ten-fold
cross-validation provides a sensitivity check. We use the independent
test set to report MAE in PIR units, root mean squared error (RMSE),
which emphasizes larger errors, and mean signed error (predicted minus
observed).

| Income information | Method | CV MAE (5-fold) | CV MAE (10-fold) | Test N | Test MAE | Test RMSE | Test bias | Selected |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| No bracket used | linear | 1.158 | 1.158 | 961 | 1.205 | 1.410 | 0.097 | FALSE |
| No bracket used | spline | 1.131 | 1.129 | 961 | 1.169 | 1.390 | 0.084 | TRUE |
| No bracket used | GAM | 1.132 | 1.128 | 961 | 1.170 | 1.392 | 0.084 | FALSE |
| No bracket used | RF | 1.132 | 1.129 | 961 | 1.123 | 1.365 | 0.021 | FALSE |
| Below \$20,000 | linear | 0.288 | 0.291 | 275 | 0.295 | 0.377 | -0.012 | FALSE |
| Below \$20,000 | spline | 0.283 | 0.286 | 275 | 0.294 | 0.380 | -0.012 | FALSE |
| Below \$20,000 | GAM | 0.285 | 0.286 | 275 | 0.294 | 0.378 | -0.014 | FALSE |
| Below \$20,000 | RF | 0.279 | 0.288 | 275 | 0.291 | 0.388 | 0.006 | TRUE |
| \$20,000 or more | linear | 1.013 | 1.012 | 687 | 1.043 | 1.212 | -0.001 | FALSE |
| \$20,000 or more | spline | 0.997 | 0.996 | 687 | 1.019 | 1.190 | 0.001 | TRUE |
| \$20,000 or more | GAM | 0.998 | 0.997 | 687 | 1.020 | 1.191 | 0.004 | FALSE |
| \$20,000 or more | RF | 0.999 | 1.006 | 687 | 1.005 | 1.188 | -0.065 | FALSE |

The selected models were spline without a bracket, RF below \$20,000,
and spline at \$20,000 or more.

## 2B. Full matching after PIR imputation

We generated 12 datasets with PIR imputed. For each adult with missing
PIR, we drew a recorded PIR from one of the ten adults with the closest
predicted values, restricting the donors to the same income bracket when
one was available. In each dataset we re-estimated propensity scores and
repeated the primary full-matching procedure from Part 1. We also
checked whether the result changed when filling missing PIR with a
single prediction from each candidate model.

| Distance | Eligible | Active retained | Inactive retained | Active weight retained (%) | Inactive ESS | Largest \|SMD\| before | Largest \|SMD\| after | PIR SMD after | BMI difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PS plus PIR distance | 4798 | 2393 | 2381 | 99.071 | 345.102 | 0.556 | 0.067 | -0.020 | -1.228 |
| linear point fill | 5229 | 2566 | 2637 | 99.129 | 405.381 | 0.545 | 0.072 | -0.017 | -0.944 |
| spline point fill | 5229 | 2566 | 2637 | 99.129 | 406.109 | 0.545 | 0.071 | -0.020 | -0.758 |
| GAM point fill | 5229 | 2566 | 2637 | 99.129 | 405.084 | 0.545 | 0.067 | -0.016 | -0.808 |
| RF point fill | 5229 | 2567 | 2637 | 99.167 | 400.973 | 0.545 | 0.070 | -0.019 | -0.794 |

| Metric                  |     Mean |  Minimum |  Maximum |
|:------------------------|---------:|---------:|---------:|
| complete_n              | 5229.000 | 5229.000 | 5229.000 |
| active_retained_mec_pct |   99.124 |   99.048 |   99.169 |
| inactive_ess            |  409.179 |  394.683 |  419.400 |
| max_abs_smd_after       |    0.078 |    0.067 |    0.093 |
| pir_smd_after           |   -0.023 |   -0.031 |   -0.016 |
| bmi_matched             |   -0.947 |   -1.068 |   -0.728 |

Imputing PIR increased the number of adults eligible for matching from
4,798 to 5,229. Active adults still had lower mean BMI in all 12
donor-filled datasets. The active-minus-inactive difference averaged
-0.95 kg/m² (range across fills, -1.07 to -0.73), compared with -1.23
kg/m² before imputation. The gap therefore narrowed by 0.28 kg/m² on
average. The comparison changed in magnitude because the analysis now
included more adults and could form different matched sets.
Single-prediction fills also yielded negative differences, ranging from
-0.94 to -0.76 kg/m².

## 3. Extending the analysis to systolic blood pressure

The lower matched BMI among active adults raised a question: does BMI
help account for the activity–SBP difference? We first compare the
activity groups before and after including BMI in the SBP model. We then
check whether the two groups have a similar BMI–SBP relationship, as the
first analysis assumes.

### Blood pressure and analysis sample

We link the CDC [blood pressure
examination](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/BPX_G.htm)
and [blood pressure
questionnaire](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/BPQ_G.htm)
by participant ID. Following the [NHANES examination
manual](https://wwwn.cdc.gov/nchs/data/nhanes/public/2009/manuals/physician.pdf#page=77),
we average the readings after the first available measurement, or use
the single measurement if only one is available. SBP is measured in mm
Hg. The SBP regressions use the same set of adults with complete
covariates, activity, BMI, and SBP.

The primary analysis uses measured SBP under participants’ observed
medication use. We repeat the comparison among adults classified as not
currently taking prescription medication for high blood pressure, based
on their responses or the questionnaire’s documented skip rules.

| Group | Eligible | Recorded SBP | Analysis sample | Medication reported | Medication status unknown |
|:---|---:|---:|---:|---:|---:|
| Inactive | 2699 | 2568 | 2289 | 763 | 6 |
| Active | 2620 | 2505 | 2323 | 472 | 5 |

### How much does the activity–SBP difference change after including BMI?

We fit three survey-weighted regressions, adjusting for age, sex,
race/ethnicity, education, birthplace, and PIR. Let $`a`$ be the
adjusted activity–BMI difference, and let $`b`$ be the adjusted SBP
difference per BMI unit in the model that also includes activity. The
linear models describe the activity–SBP difference without BMI ($`c`$)
as the sum of the difference with BMI ($`c'`$) and the BMI-related
component ($`ab`$): $`c=c'+ab`$. All three regressions use the same
adults and covariates. We use a stratified jackknife that refits all
three models after dropping one primary sampling unit at a time to
obtain confidence intervals.

| Sample | N | Contrast | Estimate | 95% CI lower | 95% CI upper |
|:---|---:|:---|---:|---:|---:|
| Primary | 4612 | Activity without BMI | -0.18 | -1.04 | 0.68 |
| Primary | 4612 | Activity with BMI | 0.15 | -0.70 | 1.00 |
| Primary | 4612 | BMI component | -0.33 | -0.55 | -0.11 |
| No medication reported | 3366 | Activity without BMI | -0.63 | -1.58 | 0.31 |
| No medication reported | 3366 | Activity with BMI | -0.32 | -1.30 | 0.66 |
| No medication reported | 3366 | BMI component | -0.31 | -0.55 | -0.08 |

Among 4,612 adults, the adjusted active-minus-inactive mean SBP
difference was -0.18 mm Hg (95% CI -1.04 to +0.68). After including BMI
it was +0.15 mm Hg, giving a BMI-related component of -0.33 mm Hg. The
interval for the overall difference includes both lower and higher mean
SBP in active adults. The overall difference was also uncertain in the
sample classified as not taking blood pressure medication.

### Does the BMI–SBP relationship differ by activity status?

The preceding calculation uses the same change in SBP per BMI unit for
both groups and across the BMI range. We check this by fitting natural
splines within the shared BMI range, defined by the intersection of each
group’s central 95% of observed BMI values. For each BMI value, we
average the predictions for both activity groups over the same
examination-weighted distribution of covariates.

We compare three models: a shared curve, a shared shape with different
levels, and separate shapes using activity-by-spline interactions. A
joint Wald test evaluates whether the gap between groups varies with
BMI. We also test for curvature under the common-shape model. The tests
and pointwise confidence intervals use survey design degrees of freedom
(the number of primary sampling units minus the number of strata).

| Comparison                        | P value |
|:----------------------------------|--------:|
| Constant activity-group shift     |   0.884 |
| Different curve shapes            |   0.032 |
| Curvature assuming a common shape |   0.920 |

![](nhanes_files/figure-html/fig-sbp-activity-1.png)

Figure 2: Adjusted mean systolic blood pressure across the shared BMI
range. Ribbons are pointwise 95% confidence intervals conditional on the
standardization sample.

Among 4,316 adults in the shared BMI range (19.0–43.4 kg/m²), the group
difference varied with BMI in the fitted curves
([Figure 2](#fig-sbp-activity); joint interaction P = 0.032). In
contrast, there was little evidence of curvature under the common-shape
model (P = 0.92). This exploratory comparison suggests that one common
SBP difference per BMI unit may miss variation between the activity
groups.

## Discussion

Active adults had lower mean BMI than matched inactive adults before and
after PIR imputation. Including adults with missing PIR narrowed the gap
while preserving its direction across all 12 fills. For SBP, the overall
adjusted activity-group difference was uncertain, and the curve analysis
suggested that the association with BMI may differ by activity group.
These results show where the activity–BMI finding carries over and where
a single summary is less informative. NHANES measured activity, BMI, and
SBP within the same survey cycle, so the blood pressure analysis
describes associations consistent with several possible pathways rather
than establishing causal mediation.

## Appendix: Direct matching sensitivity

As a sensitivity check, we matched complete cases directly on age, PIR,
education, and birthplace, with exact agreement on sex and
race/ethnicity. We measured age and PIR differences in weighted standard
deviation units and added one for each mismatch in education or
birthplace. We also tested pairwise limits of half a standard deviation
for age and PIR.

| Distance | Active retained | Inactive retained | Inactive ESS | Largest \|SMD\| after | PIR SMD after | BMI difference |
|:---|---:|---:|---:|---:|---:|---:|
| PS plus PIR distance | 2393 | 2381 | 345.102 | 0.067 | -0.020 | -1.228 |
| Direct matching | 2417 | 2381 | 349.782 | 0.049 | 0.008 | -1.361 |
| Direct matching with calipers | 2413 | 2377 | 357.741 | 0.097 | 0.010 | -1.307 |

Direct matching without the additional pairwise limits retained all
2,417 active adults and yielded a BMI contrast of −1.36 kg/m², compared
with −1.23 kg/m² for the main propensity-score specification. Maximum
absolute SMD was 0.049, compared with 0.067 in the main analysis.
Restricting pairwise differences in age and PIR improved age balance but
worsened education balance, increasing the maximum absolute SMD to
0.097. The contrast remained negative under each design.

## References and reproducibility

The code downloads the five public CDC files and reruns the analysis.
The SBP analyses also require the R package `survey`. If the files are
already downloaded, optionally set `NHANES_XPT_DIR` to their directory.

- Lake, E. (2026). *Missing Data: Mechanisms and Methods*. BST220 Topic
  13, Harvard T.H. Chan School of Public Health. Annotated course slides
  supplied for this project.
- Pedersen, A. B., et al. (2017). [Missing data and multiple imputation
  in clinical epidemiological
  research](https://doi.org/10.2147/CLEP.S129785). *Clinical
  Epidemiology*, 9, 157–166. See Table 2 for the comparison of
  approaches.
- DuGoff, E. H., Schuler, M., & Stuart, E. A. (2014). [Generalizing
  observational study results: applying propensity score methods to
  complex surveys](https://doi.org/10.1111/1475-6773.12090). *Health
  Services Research*, 49(1), 284–303.
- Granger, E., Sergeant, J. C., & Lunt, M. (2019). [Avoiding pitfalls
  when combining multiple imputation and propensity
  scores](https://doi.org/10.1002/sim.8355). *Statistics in Medicine*,
  38, 5120–5132.

OpenAI ChatGPT was used to help revise this vignette, write and run
analysis code, and check the reported results.

    R version 4.5.2 (2025-10-31)
    Platform: aarch64-apple-darwin20
    Running under: macOS Tahoe 26.6.2

    Matrix products: default
    BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib
    LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

    locale:
    [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

    time zone: America/New_York
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base

    other attached packages:
    [1] ggplot2_4.0.4

    loaded via a namespace (and not attached):
     [1] Matrix_1.7-4       gtable_0.3.6       jsonlite_2.0.0     rlemon_0.2.1
     [5] dplyr_1.1.4        compiler_4.5.2     ranger_0.18.0      tidyselect_1.2.1
     [9] Rcpp_1.1.2         survey_4.5         splines_4.5.2      scales_1.4.0
    [13] yaml_2.3.11        fastmap_1.2.0      lattice_0.22-7     readr_2.1.6
    [17] R6_2.6.1           labeling_0.4.3     generics_0.1.4     knitr_1.50
    [21] forcats_1.0.1      optmatch_0.10.8    tibble_3.3.0       DBI_1.2.3
    [25] tzdb_0.5.0         RColorBrewer_1.1-3 pillar_1.11.1      rlang_1.3.0
    [29] xfun_0.62          S7_0.2.1           cli_3.6.6          withr_3.0.2
    [33] magrittr_2.0.4     mgcv_1.9-3         digest_0.6.39      grid_4.5.2
    [37] haven_2.5.5        hms_1.1.4          lifecycle_1.0.5    nlme_3.1-172
    [41] vctrs_0.6.5        evaluate_1.0.5     glue_1.8.0         farver_2.1.2
    [45] mitools_2.7        survival_3.8-3     rmarkdown_2.30     tools_4.5.2
    [49] pkgconfig_2.0.3    htmltools_0.5.9
