# A Snapshot of Statistical Approaches to Comparison and Prediction in Public Health

- [Vignette 1: Propensity Score Full Matching Finds Lower BMI Among Recreationally Active Adults](https://leo-zihan-z.github.io/finalproject/articles/nhanes.html)

  ![Full matching groups similar active and inactive adults before comparing BMI.](docs/articles/figures/nhanes-matching-schematic.svg)

- [Vignette 2: Matching States on Historical Trends to Predict Homicide Mortality](https://leo-zihan-z.github.io/finalproject/articles/gunleg.html)

  ![Historical trends identify a comparison state whose observed rate helps predict the target state’s rate.](docs/articles/figures/gunleg-method-schematic.svg)


For my BST260 project, I used the original CDC NHANES 2011–2012 files to ask how BMI differs between adults who report moderate or vigorous recreational activity and similar adults who report neither. I used full matching to make the groups more comparable, then checked whether the result changed when I used direct matching or filled in missing values for the family income-to-poverty ratio (PIR). PIR measures family income relative to the federal poverty guideline and serves as an indicator of socioeconomic status (SES).

In the main complete-case analysis, the largest absolute standardized difference in the measured background variables fell from 0.556 before matching to 0.067 after matching. After matching, adults who reported recreational activity had a BMI that was 1.23 kg/m² lower on average. The difference stayed negative with direct matching and across the PIR fills, though its size varied. Since NHANES measured activity and BMI in the same survey cycle, this comparison cannot establish which came first.

- [BST260 Final Project Proposal](https://leo-zihan-z.github.io/finalproject/articles/proposal.html)
