# Matching States on Historical Trends to Predict Homicide Mortality

## Abstract

To predict a state's homicide mortality, we matched it to states with similar historical trends and used their observed rates in the target year. For California's withheld 2019–2020 outcomes, the most historically similar quarter of comparison states had a median mean absolute error of 0.60 deaths per 100,000, compared with 2.12 in the least similar quarter. As an illustration, borrowing New York's rates reduced California's error from 0.78 to 0.29 compared with extrapolating California's trend alone. We then used the method to estimate a 2022 benchmark for Ohio under its prior legal regime: 8.61 deaths per 100,000 versus 8.50 observed. The difference was small relative to the prediction errors seen in comparison states.

![The target state’s predicted rate equals the comparison state’s observed rate in the prediction year plus the average target-minus-comparison gap from the training years.](figures/gunleg-method-schematic.svg){fig-alt="Illustration with hypothetical data. The comparison and target states move together during training. In the prediction year, shifting the comparison state’s observed rate by the historical gap gives the target state’s predicted rate." width="100%"}

## Motivation: Why borrow another state's trajectory?

If Ohio had kept its prior law, what homicide mortality rate would we have expected in 2022? We observe only Ohio's actual rate, so we need a prediction to use as a benchmark. Extending Ohio's own past trend is one option, but it cannot account for a change shared by many states, such as the rise in homicide mortality in 2020. A state that previously moved in step with Ohio can supply information about what was happening in the target year. The two states do not need to have the same mortality rate; what matters is whether the gap between them tends to stay stable.

We first test this idea where we can check the answer: we hide California's 2019 and 2020 outcomes, predict them using the other states' observed rates, and see whether better historical matches give smaller errors. We then use the same procedure to build a benchmark for Ohio after its 2021 policy change.

## Data and study design

We extended the state trajectories explored in Problem Set 3 using the [CDC homicide mortality data](https://github.com/Leo-Zihan-Z/finalproject/blob/main/data/cdcmurd.rda) and [RAND state firearm law records](https://github.com/Leo-Zihan-Z/finalproject/blob/main/data/gunleg.rda) distributed with the package. The unit of analysis was the state-year. The outcome was the reported homicide mortality rate, in deaths per 100,000 residents. The RAND records supplied the policy class, direction, and dates.

We used 2014–2018 to select comparison states and estimate historical gaps, and reserved 2019–2020 to evaluate predictions. For the policy application, we treated 2021 as a transition year and compared predictions with observed rates in 2022. Arkansas, North Dakota, and Ohio had recorded 2021 changes in the RAND castle-doctrine policy class. North Dakota had only two observed rates during 2014–2018 in the package data, so we did not use it in the primary prediction analysis.

## Prediction methods

We compared two approaches. The first extrapolated a linear trend fitted to the target state's own 2014–2018 rates. The second used a comparison state's rate in the prediction year and added the average historical gap between the two states. We ranked eligible comparison states by the sample standard deviation of this gap in 2014–2018. Two states could therefore have different mortality rates and still rank highly if the difference between them was stable. When using three comparison states, we averaged their three gap-adjusted predictions with equal weights.

We evaluated mean absolute error (MAE), the average absolute difference between the predicted and observed rates, in 2019 and 2020. Because the comparison approach uses other states' observed rates in those years, it can reflect a shared change that a forecast based only on a state's own past cannot see. This distinction is especially relevant to 2020.

## Results

### 1. Do similar historical trends improve prediction?

New York ranked ninth among 41 eligible comparison states for California. Its use reduced California's held-out MAE from 0.78 to 0.29. Most of the improvement came in 2020: the state-only model predicted 5.16 against an observed rate of 6.10, while the New York comparison predicted 6.34. Across all 41 candidates, the quarter with the most similar historical trends had a median MAE of 0.60, compared with 2.12 in the least similar quarter. This broader comparison helps distinguish the prediction pattern from one favorable example.

![California observed and predicted rates in the held-out years. The right panel shows held-out prediction error across the 41 candidate comparison states, grouped by historical trend similarity.](gunleg_files/figure-html/california-validation.png){#fig-california}

### 2. How did Ohio diverge from Colorado and Virginia?

Ohio moved in a more permissive direction in the castle-doctrine policy class in 2021, while Colorado and Virginia each recorded more restrictive changes in other firearm policy classes. Their historical mortality trends make them informative comparison states, although the laws they changed were not the same. Using the average of the two gap-adjusted predictions, Ohio's predicted 2022 rate was 9.38 and its observed rate was 8.50, a difference of −0.88 deaths per 100,000. Starting the training window in 2016 left held-out MAE at 0.60 to two decimals and changed the 2022 prediction to 9.50.

![The solid lines show observed rates. The purple diamond is Ohio’s 2022 benchmark: the mean of the Colorado and Virginia rates after adjusting each to Ohio’s mortality level using the average 2014–2018 gap.](gunleg_files/figure-html/ohio-comparisons.png){#fig-ohio}

### 3. What would we predict for Ohio if its law had stayed the same?

For this separate analysis, we selected from 42 states with complete 2014–2020 rates and no recorded effective-date or supersession change in the castle-doctrine class during 2019–2022. We excluded the three 2021 change states and the District of Columbia. Extending the exclusion window to 2014–2022 left 39 states. The single highest-ranked donor was Kansas; the three highest-ranked donors were Kansas, Arizona, and Pennsylvania.

| Prediction for Ohio | 2019–2020 MAE | Predicted 2022 rate | Observed minus predicted |
|:---|---:|---:|---:|
| Ohio-only linear trend | 1.02 | 9.22 | −0.72 |
| Kansas | 0.70 | 7.00 | +1.50 |
| Kansas, Arizona, and Pennsylvania | 0.49 | 8.61 | −0.11 |

![Ohio’s observed 2022 rate (navy) and its predictions using three comparison states (purple) or Kansas alone (amber). The purple bar represents the prediction errors observed across comparison states, translated to the Ohio scale.](gunleg_files/figure-html/ohio-prediction-error.png){#fig-ohio-error}

To see how large the errors can be, we took each of the 42 eligible comparison states in turn and predicted its 2022 rate from its own three best matches among the other 41 states. We selected matches and estimated the historical gaps using 2014–2018, just as we did for Ohio. The middle 90% of the observed-minus-predicted errors ran from −2.03 to +1.73 deaths per 100,000. Adding those limits to Ohio's prediction of 8.61 gives a **reference range of 6.59–10.34**. This summarizes how far the method missed in other states in 2022. It is not a confidence interval or a prediction interval with guaranteed 90% coverage for Ohio.

The three-state model gave the smallest held-out error among these models and predicted a 2022 rate close to Ohio's observed 8.50. Kansas alone put the observed rate above the prediction rather than below it. For Arkansas, the state-only trend had lower held-out error than either donor model (1.54 versus 1.91 for Kansas and 1.70 for three donors).

### 4. Does a longer state history improve AR(1) prediction? {#ar1-baseline}

As a check on the state-only baseline, we used CDC WONDER age-adjusted homicide mortality rates to fit a separate AR(1) model for California, Ohio, and Arkansas. Each model uses the preceding year’s rate to predict the next year. We compared training from 1994 or 2014 through 2018 and predicted 2019–2020 recursively, without using the observed 2019 rate to predict 2020.

![The forecast starts from the last observed rate. For the second step, the model uses its own 2019 prediction rather than the observed 2019 rate.](figures/gunleg-ar-schematic.svg){fig-alt="Use the observed 2018 rate to forecast 2019. Use the predicted 2019 rate to forecast 2020. Compare to the actual rates only at evaluation." width="100%"}

| State | MAE, 2014–2018 training | MAE, 1994–2018 training |
|:---|---:|---:|
| California | 0.77 | 0.73 |
| Ohio | 1.25 | 1.29 |
| Arkansas | 2.07 | 2.68 |

MAE is measured in deaths per 100,000 people. Adding 20 years slightly lowered the error in California but raised it in Ohio and Arkansas. A longer record did not consistently improve this baseline, so we kept the matched-state approach for the Ohio no-change prediction. The longer window spans the 1999 change from ICD-9 to ICD-10, and both models were evaluated on only two years.

## Discussion

Similar past trends gave us a useful way to choose comparison states without looking at 2022. The California comparison illustrates why: New York's trajectory captured much of the increase in 2020 that California's earlier trend did not anticipate. This approach improved prediction for Ohio in the held-out years but did not improve it for Arkansas. With only two held-out years, one of them 2020, there is limited evidence about how well the comparisons would work under other conditions.

For Ohio, the difference between its observed rate and a predicted rate under its prior legal regime depended on the comparison states. The comparison with Colorado and Virginia answers a different question: how Ohio diverged from two states with similar histories and different policy changes. Neither comparison isolates the effect of Ohio's law.
