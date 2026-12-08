# Recreational physical activity and BMI

## Question and data

Among adults aged 20 and older in NHANES 2011–2012, how does BMI differ
between people who report moderate or vigorous recreational activity and
people with similar backgrounds who report neither? I want to get as
close as these data allow to a causal comparison: how would BMI differ
for the same adults if they engaged in recreational physical activity
versus if they did not? I use full matching to make the groups more
comparable. I also use this comparison to explore a feature of NHANES
itself: whether missing information on family resources changes who I
can compare and how large a BMI difference I estimate.

I join three public CDC files by respondent ID. I count a yes to either
recreational activity question as active and require a no to both to
count someone as inactive. BMI is measured at the exam. The source files
cover
[demographics](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/DEMO_G.htm),
[body
measures](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/BMX_G.htm),
and [physical
activity](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/PAQ_G.htm).

``` r
pkgs <- c("haven", "optmatch", "mgcv", "ranger", "knitr", "ggplot2")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install the missing packages: ", paste(missing_pkgs, collapse = ", "))
}
library(ggplot2)
table_out <- function(x, digits = 3) knitr::kable(x, digits = digits, row.names = FALSE)

read_cdc <- function(stem) {
  folder <- Sys.getenv("NHANES_XPT_DIR", unset = tempdir())
  path <- file.path(folder, paste0(stem, ".xpt"))
  if (!file.exists(path) && file.exists(sub("xpt$", "XPT", path))) {
    path <- sub("xpt$", "XPT", path)
  }
  if (!file.exists(path)) {
    if (nzchar(Sys.getenv("NHANES_XPT_DIR"))) stop("File not found: ", path)
    url <- paste0("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/",
                  stem, ".xpt")
    download.file(url, path, mode = "wb", quiet = TRUE)
  }
  x <- as.data.frame(haven::read_xpt(path))
  stopifnot(!anyNA(x$SEQN), !anyDuplicated(x$SEQN))
  x
}

d <- read_cdc("DEMO_G")
b <- read_cdc("BMX_G")
p <- read_cdc("PAQ_G")
i <- match(d$SEQN, p$SEQN)
a <- p$PAQ650[i]
v <- p$PAQ665[i]
active <- rep(NA_integer_, nrow(d))
active[which(a == 1 | v == 1)] <- 1L
active[which(a == 2 & v == 2)] <- 0L
adult <- data.frame(id = d$SEQN, age = d$RIDAGEYR,
  sex = factor(d$RIAGENDR, 1:2), race = factor(d$RIDRETH1, 1:5),
  edu = factor(d$DMDEDUC2, 1:5), born = factor(d$DMDBORN4, 1:2),
  pir = d$INDFMPIR, bmi = b$BMXBMI[match(d$SEQN, b$SEQN)],
  active = active, w = d$WTMEC2YR, family = d$DMDFMSIZ,
  household = d$DMDHHSIZ, income = d$INDFMIN2)
adult <- subset(adult, age >= 20 & w > 0)
adult$bracket <- ifelse(adult$income %in% c(1:4, 13), "below20k",
  ifelse(adult$income %in% c(5:10, 12, 14, 15), "atleast20k", NA_character_))
match_cols <- c("id", "age", "sex", "race", "edu", "born", "pir", "bmi", "active", "w")
vars <- c("active", "bmi", "pir", "age", "sex", "race", "edu", "born")
table_out(data.frame(Variable = vars, Missing = colSums(is.na(adult[vars])),
  Percent = 100 * colMeans(is.na(adult[vars]))))
```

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

I start with 5,319 adults with positive examination weights. PIR has the
most missing values, with 451 adults (8.5%), followed by BMI with 82.
Education and birthplace have four and five missing values,
respectively. Some adults are missing more than one field. I begin with
the 4,798 complete cases so I can see how much matching improves
comparability before I deal with missing PIR.

## 1. Full matching

A direct BMI comparison would mix differences in activity with
differences in who reports being active. In these data, adults who
reported recreational activity were younger and had higher income
relative to the poverty line. Family resources may affect both access to
recreational activity and other factors related to BMI. That is why I
pay particular attention to PIR when I assess whether the groups are
comparable.

I estimate the probability that someone reports activity given their
age, sex, race/ethnicity, education, birthplace, and PIR. I fit this
propensity score with logistic regression using the two-year examination
weights. Natural splines let the relationships with age and PIR bend. I
allow a match only within the same sex and race/ethnicity and only if
the logit scores are within 0.2 weighted standard deviations of each
other.

Full matching can pair one active adult with several inactive adults, or
the reverse. This lets me keep adults who have a suitable match even
where one group has fewer people than the other. Both versions use the
same propensity score. In the second version, I add 0.05 times the
absolute PIR difference to the absolute logit-score difference. Two
people with similar scores can still have very different PIR, so this
extra term gives the algorithm a reason to choose people with similar
PIR.

I keep the original exam weights for the active adults. Within each
matched set, I adjust the inactive adults’ weights so that both groups
have the same total weight. Then I compare the two weighted mean BMIs.
The weights change, not anyone’s BMI.

``` r
run_match <- function(adult, lambdas = c(0, .05), direct = FALSE) {
  adult <- adult[match_cols]
  z <- droplevels(adult[complete.cases(adult), ])
  rownames(z) <- as.character(z$id)
  if (direct) {
    weighted_sd <- function(x) sqrt(weighted.mean((x - weighted.mean(x, z$w))^2, z$w))
    age_sd <- weighted_sd(z$age)
    pir_sd <- weighted_sd(z$pir)
    cal <- NA_real_
  } else {
    ps <- glm(active ~ splines::ns(age, knots = c(38, 58), Boundary.knots = c(20, 80)) +
              splines::ns(pir, knots = c(1.21, 3.22), Boundary.knots = c(0, 5)) +
              sex + race + edu + born, data = z, family = quasibinomial(),
              weights = w / mean(w))
    stopifnot(ps$converged, length(ps$linear.predictors) == nrow(z))
    eta <- unname(ps$linear.predictors)
    cal <- .2 * sqrt(weighted.mean((eta - weighted.mean(eta, z$w))^2, z$w))
  }
  tr <- z$active == 1
  design <- model.matrix(~ 0 + age + pir, z)
  for (nm in c("sex", "race", "edu", "born")) {
    indicators <- outer(as.character(z[[nm]]), levels(z[[nm]]), "==") + 0
    colnames(indicators) <- paste0(nm, levels(z[[nm]]))
    design <- cbind(design, indicators)
  }
  mean_cols <- function(sel, w, m = design) {
    w <- w[sel]
    drop(crossprod(w / sum(w), m[sel, , drop = FALSE]))
  }
  smd_numerator <- function(w) mean_cols(tr, w) - mean_cols(!tr, w)
  V <- function(sel) pmax(0, mean_cols(sel, z$w, design^2) - mean_cols(sel, z$w)^2)
  denom <- sqrt((V(tr) + V(!tr)) / 2)
  denom[denom < 1e-9] <- NA_real_
  smd_before <- smd_numerator(z$w) / denom
  wmean <- function(x, w) sum(x*w)/sum(w)
  ess <- function(w) sum(w)^2/sum(w^2)
  split_idx <- split(seq_len(nrow(z)), interaction(z$sex, z$race, drop = TRUE))
  summary <- list()
  retained <- list()
  recorded_smd <- list()
  recorded_strata <- list()
  for (lam in lambdas) {
    label <- if (direct) {
      if (lam == 0) "Direct matching" else "Direct matching with calipers"
    } else if (lam == 0) "PS only" else "PS plus PIR distance"
    set <- rep(NA_character_, nrow(z))
    eligible <- rep(FALSE, nrow(z))
    for (g in names(split_idx)) {
      u <- split_idx[[g]]
      i <- u[tr[u]]
      j <- u[!tr[u]]
      if (!length(i) || !length(j)) next
      if (direct) {
        age_gap <- abs(outer(z$age[i], z$age[j], "-")) / age_sd
        pir_gap <- abs(outer(z$pir[i], z$pir[j], "-")) / pir_sd
        edu_gap <- outer(as.character(z$edu[i]), as.character(z$edu[j]), "!=")
        born_gap <- outer(as.character(z$born[i]), as.character(z$born[j]), "!=")
        dist <- age_gap + pir_gap + edu_gap + born_gap
        admissible <- if (lam == 0) matrix(TRUE, length(i), length(j)) else {
          age_gap <= lam & pir_gap <= lam
        }
      } else {
        logit_dist <- abs(outer(eta[i], eta[j], "-"))
        admissible <- logit_dist <= cal
        dist <- logit_dist + lam * abs(outer(z$pir[i], z$pir[j], "-"))
      }
      eligible[c(i[rowSums(admissible) > 0], j[colSums(admissible) > 0])] <- TRUE
      dist[!admissible] <- Inf
      dimnames(dist) <- list(rownames(z)[i], rownames(z)[j])
      keepi <- rowSums(admissible) > 0
      keepj <- colSums(admissible) > 0
      if (!any(keepi) || !any(keepj)) next
      ij <- c(i[keepi], j[keepj])
      m <- optmatch::fullmatch(dist[keepi, keepj, drop = FALSE],
                               min.controls = 0, max.controls = Inf, tol = 1e-5,
                               data = z[ij, , drop = FALSE], solver = "LEMON")
      mr <- unname(as.character(m[match(rownames(z)[ij], names(m))]))
      set[ij[!is.na(mr)]] <- paste(g, mr[!is.na(mr)], sep = ":")
    }
    keep <- !is.na(set)
    stopifnot(identical(keep, eligible))
    retained[[label]] <- z$id[keep & tr]
    sets <- split(which(keep), set[keep])
    pw <- rep(0, nrow(z))
    sizes <- lapply(sets, function(ind) {
      t <- ind[tr[ind]]
      c <- ind[!tr[ind]]
      stopifnot(length(t) > 0, length(c) > 0,
                min(length(t), length(c)) == 1,
                length(unique(z$sex[ind])) == 1, length(unique(z$race[ind])) == 1)
      if (!direct) {
        stopifnot(max(abs(outer(eta[t], eta[c], "-"))) <= cal + 1e-12)
      } else if (lam > 0) {
        stopifnot(max(abs(outer(z$age[t], z$age[c], "-"))) <= lam * age_sd + 1e-12,
                  max(abs(outer(z$pir[t], z$pir[c], "-"))) <= lam * pir_sd + 1e-12)
      }
      pw[t] <<- z$w[t]
      pw[c] <<- z$w[c] * sum(z$w[t]) / sum(z$w[c])
      stopifnot(abs(sum(pw[t]) - sum(pw[c])) < 1e-6)
      c(length(t), length(c))
    })
    sizes <- do.call(rbind, sizes)
    smd_after <- smd_numerator(pw) / denom
    summary[[label]] <- data.frame(method = label, adult_mec = nrow(adult), complete_n = nrow(z),
      caliper_logit = cal, n_sets = nrow(sizes), max_active_per_set = max(sizes[, 1]), max_inactive_per_set = max(sizes[, 2]),
      active_n_before = sum(tr), inactive_n_before = sum(!tr),
      active_retained_n = sum(keep & tr), inactive_retained_n = sum(keep & !tr),
      active_retained_mec_pct = 100 * sum(z$w[keep & tr]) / sum(z$w[tr]),
      inactive_retained_mec_pct = 100 * sum(z$w[keep & !tr]) / sum(z$w[!tr]),
      active_ess_before = ess(z$w[tr]), inactive_ess_before = ess(z$w[!tr]),
      active_ess = ess(pw[tr]), inactive_ess = ess(pw[!tr]),
      max_abs_smd_before = max(abs(smd_before), na.rm = TRUE),
      max_abs_smd_after = max(abs(smd_after), na.rm = TRUE),
      pir_smd_before = smd_before[["pir"]], pir_smd_after = smd_after[["pir"]],
      bmi_unadjusted = wmean(z$bmi[tr], z$w[tr]) - wmean(z$bmi[!tr], z$w[!tr]),
      bmi_matched = wmean(z$bmi[tr], pw[tr]) - wmean(z$bmi[!tr], pw[!tr]))
    recorded_smd[[label]] <- data.frame(method = label, covariate = colnames(design),
                                        before = unname(smd_before), after = unname(smd_after))
    recorded_strata[[label]] <- do.call(rbind, lapply(names(split_idx), function(g) {
      u <- split_idx[[g]]
      data.frame(method = label, sex_race = g, active_n = sum(tr[u]), inactive_n = sum(!tr[u]),
                 active_lost = sum(tr[u] & !keep[u]), inactive_lost = sum(!tr[u] & !keep[u]))
    }))
  }
  
  list(summary = do.call(rbind, summary), balance = do.call(rbind, recorded_smd),
       support = do.call(rbind, recorded_strata), retained = retained)
}

m <- run_match(adult)
show_match <- function(x) {
  data.frame(Distance = x$method, Eligible = x$complete_n,
    "Active retained" = x$active_retained_n, "Inactive retained" = x$inactive_retained_n,
    "Active weight retained (%)" = x$active_retained_mec_pct,
    "Inactive ESS" = x$inactive_ess, "Largest |SMD| before" = x$max_abs_smd_before,
    "Largest |SMD| after" = x$max_abs_smd_after,
    "PIR SMD after" = x$pir_smd_after, "BMI difference" = x$bmi_matched,
    check.names = FALSE)
}
table_out(show_match(m$summary))
```

| Distance | Eligible | Active retained | Inactive retained | Active weight retained (%) | Inactive ESS | Largest \|SMD\| before | Largest \|SMD\| after | PIR SMD after | BMI difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PS only | 4798 | 2393 | 2381 | 99.071 | 333.776 | 0.556 | 0.106 | 0.106 | -1.589 |
| PS plus PIR distance | 4798 | 2393 | 2381 | 99.071 | 345.102 | 0.556 | 0.067 | -0.020 | -1.228 |

``` r
pb <- m$balance[m$balance$method == "PS only", c("covariate", "before")]
pb$method <- "Before matching"
names(pb)[2] <- "value"
pa <- m$balance[c("covariate", "after", "method")]
names(pa)[2] <- "value"
ggplot(rbind(pb, pa), aes(abs(value), reorder(covariate, abs(value), function(z) max(z, na.rm = TRUE)), color = method)) +
  geom_vline(xintercept = .1, linetype = 3) + geom_point() +
  labs(x = "Absolute standardized mean difference", y = NULL, color = NULL) +
  theme_minimal()
```

![](nhanes_files/figure-html/fig-matching-1.png)

Figure 1: Absolute standardized mean differences before and after
matching.

The absolute SMDs in [Figure 1](#fig-matching) show how much of each
difference remains on the same scale before and after matching. I use
the same pre-match standard deviation both times. The 0.1 line is a
rough guide. With the logit score alone, the absolute SMD for PIR was
still 0.106. Adding the PIR distance brought it to 0.020 and lowered the
largest absolute SMD from 0.106 to 0.067. Both versions kept the same
people. The matched BMI difference went from −1.59 to −1.23 kg/m².

I carry the second version forward because it improved PIR balance and
lowered the largest difference. The 2,381 retained inactive adults had a
weight-based effective sample size (ESS) of about 345. Some controls
therefore contribute much more to the comparison than others, even
though the groups are more similar on the measured variables. I look at
balance and weight concentration together.

Matching brings the comparison closer to the causal question by giving
the retained active adults a comparison group with similar measured
characteristics. It cannot do what a randomized study would. Activity
and BMI were recorded in the same NHANES cycle, so I cannot tell which
came first or rule out unmeasured confounding. I report a point estimate
for the active adults retained after matching. A confidence interval
that accounts for the survey design would require a separate analysis.

### Sensitivity to matching without propensity scores

Does the BMI comparison depend on using a propensity score? I kept the
same complete cases and required exact agreement on sex and
race/ethnicity as before. Instead of using a propensity score, I matched
directly on age, PIR, education, and birthplace. I measured age and PIR
differences in weighted standard deviation units and added one for each
mismatch in education or birthplace. I also tried ruling out pairs more
than half a standard deviation apart on either age or PIR.

``` r
direct <- run_match(adult, lambdas = c(0, .5), direct = TRUE)
compare <- rbind(m$summary[2, ], direct$summary)
table_out(show_match(compare)[, c("Distance", "Active retained", "Inactive retained",
  "Inactive ESS", "Largest |SMD| after", "PIR SMD after", "BMI difference")])
```

| Distance | Active retained | Inactive retained | Inactive ESS | Largest \|SMD\| after | PIR SMD after | BMI difference |
|:---|---:|---:|---:|---:|---:|---:|
| PS plus PIR distance | 2393 | 2381 | 345.102 | 0.067 | -0.020 | -1.228 |
| Direct matching | 2417 | 2381 | 349.782 | 0.049 | 0.008 | -1.361 |
| Direct matching with calipers | 2413 | 2377 | 357.741 | 0.097 | 0.010 | -1.307 |

Direct matching without the extra limits kept all 2,417 active adults
and reduced the largest absolute SMD from 0.067 to 0.049. The BMI
difference was −1.36 kg/m², compared with −1.23 for the propensity-score
match. Adding limits to age and PIR improved age balance but made
education less balanced, raising the largest absolute SMD to 0.097. The
BMI difference stayed negative in all three comparisons. I retain the
original match as the main analysis and use direct matching to check
that the result does not depend on using a propensity score.

## 2. Missing PIR and the BMI comparison

PIR was missing for 451 of 5,319 adults (8.48%). This was the highest
missing rate among the variables in the analysis and was well above 5%.
Rather than leave all these adults out, I ask whether I can fill in PIR
and whether bringing them back changes the BMI comparison. To understand
who the complete-case analysis leaves out, I compare adults with and
without reported PIR, following [Pedersen et
al.](https://doi.org/10.2147/CLEP.S129785) and Erin Lake’s *Missing
Data: Mechanisms and Methods* (BST220 Topic 13).

``` r
missing_profile <- do.call(rbind, lapply(split(adult, is.na(adult$pir)), function(z) {
  avg <- function(x) weighted.mean(x[!is.na(x)], z$w[!is.na(x)])
  data.frame(PIR = if (all(is.na(z$pir))) "Missing" else "Observed", N = nrow(z),
    "Mean age" = avg(z$age), "Mean BMI" = avg(z$bmi),
    "Active (%)" = 100 * avg(z$active),
    "Broad income bracket known (%)" = 100 * avg(!is.na(z$bracket)), check.names = FALSE)
}))
table_out(missing_profile)
```

| PIR      |    N | Mean age | Mean BMI | Active (%) | Broad income bracket known (%) |
|:---------|-----:|---------:|---------:|-----------:|-------------------------------:|
| Observed | 4868 |   47.142 |   28.742 |     55.850 |                        100.000 |
| Missing  |  451 |   50.531 |   28.488 |     39.138 |                         52.524 |

Adults with missing PIR were older on average (50.5 versus 47.1 years),
and fewer reported recreational activity (39% versus 56%) in the
weighted summaries. About 53% of adults with missing PIR still had a
broad annual family-income bracket in the weighted summary. CDC does not
calculate PIR from that coarse bracket alone, but the bracket still
gives me some information about family resources. These patterns suggest
that filling PIR could change the mix of people available for matching.
They also give me a reason to compare prediction with and without a
bracket. Even among people with similar observed characteristics,
missingness could still depend on the unreported income.

### Predicting PIR accurately via model selection

I set aside about 20% of adults with observed PIR and compare the models
on the same five-fold splits of the remaining data. I use ten-fold
cross-validation to see whether the ranking changes. My main measure is
weighted mean absolute error (MAE), the average size of a prediction
error in PIR units. I also report root mean squared error and signed
error, defined as predicted minus observed.

I fit separate models within each known broad income bracket and also
test a model without bracket information. The evaluation populations
overlap because the analysis without brackets uses all eligible adults
with observed PIR. I use available information such as family size,
household size, BMI, and activity to predict PIR. The holdout checks
accuracy where PIR was reported. Accuracy for people who did not report
PIR is still uncertain.

I compare four models on the same splits. Linear regression is the
baseline. A natural spline with four degrees of freedom for each of age
and BMI allows these relationships to bend, while a generalized additive
model (GAM) estimates the amount of smoothing from the training data.
Random forest can capture interactions without specifying them in
advance. All four use the same predictors within each prediction
setting.

``` r
x <- adult
x$active <- factor(x$active, 0:1)
features <- c("age","sex","race","edu","born","family","household","bmi","active")
x <- x[complete.cases(x[features]),]
stopifnot(!anyDuplicated(x$id))
f_linear <- reformulate(features, response = "pir")
f_spline <- update(f_linear, . ~ . - age - bmi +
                    splines::ns(age, df = 4) + splines::ns(bmi, df = 4))
f_gam <- pir ~ s(age, k = 6) + sex + race + edu + born + family + household +
  s(bmi, k = 6) + active
s <- mgcv::s
methods <- c("linear", "spline", "GAM", "RF")
fit_predict <- function(method, tr, te) {
  training <- x[tr, ]
  testing <- x[te, ]
  p <- switch(method,
    linear = predict(lm(f_linear, data = training, weights = w), testing),
    spline = predict(lm(f_spline, data = training, weights = w), testing),
    GAM = predict(mgcv::gam(f_gam, data = training, weights = w / mean(w),
                            method = "REML"), testing),
    RF = predict(ranger::ranger(f_linear, data = training, case.weights = training$w,
                                num.trees = 250, min.node.size = 20, mtry = 5,
                                num.threads = 1, seed = 303), data = testing)$predictions)
  pmin(5, pmax(0, as.numeric(p)))
}
folds <- function(ids,k,seed) {
 set.seed(seed)
 strata <- cut(x$pir[ids],c(-Inf,.75,1.5,3,4.9,Inf))
 ans <- integer(length(ids))
 for (g in levels(strata)) {
  j <- which(strata==g)
  if(length(j)) ans[j] <- sample(rep(seq_len(k),length.out=length(j)))
 }
 ans
}
score <- function(p,ids) {
 d <- p-x$pir[ids]
 c(MAE=weighted.mean(abs(d),x$w[ids]),RMSE=sqrt(weighted.mean(d^2,x$w[ids])),bias=weighted.mean(d,x$w[ids]))
}

targets <- c("unknown", "below20k", "atleast20k")
rows_for <- function(g) {
  obs <- which(!is.na(x$pir))
  mis <- which(is.na(x$pir))
  if (g == "unknown") list(obs = obs, mis = mis[is.na(x$bracket[mis])])
  else list(obs = obs[which(x$bracket[obs] == g)], mis = mis[which(x$bracket[mis] == g)])
}
validate <- function(g) {
  ids <- rows_for(g)$obs
  split <- folds(ids, 5, 221)
  test <- ids[split == 1]
  dev <- ids[split != 1]
  out <- lapply(c(5, 10), function(k) {
    v <- folds(dev, k, 708 + k)
    scores <- lapply(methods, function(method) {
      oof <- numeric(length(dev))
      for (j in seq_len(k))
        oof[v == j] <- fit_predict(method, dev[v != j], dev[v == j])
      score(oof, dev)
    })
    data.frame(Scenario = g, Fold = k, Method = methods, N = length(dev),
      do.call(rbind, scores), row.names = NULL)
  })
  best <- out[[1]]$Method[which.min(out[[1]]$MAE)]
  holdout <- lapply(methods, function(method) score(fit_predict(method, dev, test), test))
  list(cv = do.call(rbind, out), test = data.frame(Scenario = g,
    Method = methods, N = length(test), do.call(rbind, holdout),
    Selected = methods == best, row.names = NULL), best = best)
}
validation <- setNames(lapply(targets, validate), targets)
cv <- do.call(rbind, lapply(validation, "[[", "cv"))
holdout <- do.call(rbind, lapply(validation, "[[", "test"))
arena <- holdout
for (k in c(5, 10)) {
  z <- cv[cv$Fold == k, ]
  arena[[paste0("CV MAE (", k, "-fold)")]] <- z$MAE[
    match(paste(arena$Scenario, arena$Method), paste(z$Scenario, z$Method))]
}
names(arena)[names(arena) == "Scenario"] <- "Income information"
names(arena)[names(arena) == "MAE"] <- "Test MAE"
names(arena)[names(arena) == "RMSE"] <- "Test RMSE"
names(arena)[names(arena) == "bias"] <- "Test bias"
names(arena)[names(arena) == "N"] <- "Test N"
arena[["Income information"]] <- c(unknown = "No bracket used",
  below20k = "Below $20,000",
  atleast20k = "$20,000 or more")[arena[["Income information"]]]
table_out(arena[c("Income information", "Method", "CV MAE (5-fold)",
  "CV MAE (10-fold)", "Test N", "Test MAE", "Test RMSE", "Test bias", "Selected")])
```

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

By five-fold MAE, the selected models were spline without a bracket, RF
below \$20,000, and spline at \$20,000 or more. I keep this selection
rule rather than switching models after seeing the test results. More
importantly, predicting reported PIR well is not the same as preserving
the BMI comparison. What matters for the main question is whether the
comparison changes when adults with imputed PIR are included.

### Re-matching after filling the value gap

A single predicted PIR can make an uncertain value look known. Instead,
I use the model selected in each setting to find ten observed donors
with similar predicted PIR and randomly draw one of their reported
values. I restrict donors to the same broad income bracket when it is
known. I fill in PIR first. Then, in each of the 12 completed datasets,
I re-estimate the propensity scores and match again from scratch using
the same rules. This lets me see how much the BMI difference varies
across plausible fills. As a separate check, I compare what happens if I
use a single prediction from each of the four models.

``` r
fill_pir <- function(draws = 12, method = NULL) {
  fills <- lapply(targets, function(g) {
    rows <- rows_for(g)
    if (!length(rows$mis)) return(NULL)
    chosen <- if (is.null(method)) validation[[g]]$best else method
    fit <- fit_predict(chosen, rows$obs, rows$mis)
    if (!draws) return(data.frame(id = x$id[rows$mis], value = fit))
    f <- folds(rows$obs, 5, 901)
    donor <- numeric(length(rows$obs))
    for (j in 1:5) donor[f == j] <- fit_predict(chosen, rows$obs[f != j], rows$obs[f == j])
    close <- lapply(fit, function(a) head(order(abs(donor - a)), 10))
    sampled <- replicate(draws, vapply(close,
      function(ix) x$pir[rows$obs[ix[sample.int(length(ix), 1)]]], numeric(1)))
    data.frame(id = x$id[rows$mis], sampled)
  })
  do.call(rbind, fills)
}
apply_fill <- function(fills, col) {
  updated <- adult
  ind <- match(fills$id, updated$id)
  stopifnot(!anyNA(ind), !anyDuplicated(ind), all(is.na(updated$pir[ind])))
  updated$pir[ind] <- fills[[col]]
  run_match(updated, .05)$summary
}
set.seed(2026)
donors <- fill_pir()
draw_fit <- do.call(rbind, lapply(names(donors)[-1], function(col) apply_fill(donors, col)))
fits <- do.call(rbind, lapply(methods, function(method) {
  z <- apply_fill(fill_pir(0, method), "value")
  z$method <- paste(method, "point fill")
  z
}))
table_out(show_match(rbind(m$summary[2, ], fits)))
```

| Distance | Eligible | Active retained | Inactive retained | Active weight retained (%) | Inactive ESS | Largest \|SMD\| before | Largest \|SMD\| after | PIR SMD after | BMI difference |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PS plus PIR distance | 4798 | 2393 | 2381 | 99.071 | 345.102 | 0.556 | 0.067 | -0.020 | -1.228 |
| linear point fill | 5229 | 2566 | 2637 | 99.129 | 405.381 | 0.545 | 0.072 | -0.017 | -0.944 |
| spline point fill | 5229 | 2566 | 2637 | 99.129 | 406.109 | 0.545 | 0.071 | -0.020 | -0.758 |
| GAM point fill | 5229 | 2566 | 2637 | 99.129 | 405.084 | 0.545 | 0.067 | -0.016 | -0.808 |
| RF point fill | 5229 | 2567 | 2637 | 99.167 | 400.973 | 0.545 | 0.070 | -0.019 | -0.794 |

``` r
draw_metrics <- draw_fit[c("complete_n", "active_retained_mec_pct", "inactive_ess",
                         "max_abs_smd_after", "pir_smd_after", "bmi_matched")]
table_out(data.frame(Metric = names(draw_metrics), Mean = sapply(draw_metrics, mean),
  Minimum = sapply(draw_metrics, min), Maximum = sapply(draw_metrics, max)))
```

| Metric                  |     Mean |  Minimum |  Maximum |
|:------------------------|---------:|---------:|---------:|
| complete_n              | 5229.000 | 5229.000 | 5229.000 |
| active_retained_mec_pct |   99.124 |   99.048 |   99.169 |
| inactive_ess            |  409.179 |  394.683 |  419.400 |
| max_abs_smd_after       |    0.078 |    0.067 |    0.093 |
| pir_smd_after           |   -0.023 |   -0.031 |   -0.016 |
| bmi_matched             |   -0.947 |   -1.068 |   -0.728 |

Filling PIR increased the number of adults eligible for matching from
4,798 to 5,229. The complete-case estimate was -1.23 kg/m² (active minus
inactive). Across the four single-prediction fits, estimates ranged from
-0.94 to -0.76 kg/m². Across the 12 donor fills, the estimate averaged
-0.95 kg/m² and ranged from -1.07 to -0.73. This range describes
variation across fills, not a confidence interval.

The BMI difference remained negative across the completed datasets, but
its size depended on how I handled missing PIR. Filling PIR changes both
who can enter the comparison and how some adults are matched. I
therefore put more weight on the direction that persists across these
choices than on any single estimate of its size.

## References and reproducibility

The code downloads the three public CDC files and reruns the analysis.
If the files are already downloaded, optionally set `NHANES_XPT_DIR` to
their directory.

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
- Granger, E., Sergeant, J. C., & Lunt, M. (2019). [Combining multiple
  imputation and propensity score analysis in observational
  studies](https://doi.org/10.1002/sim.8355). *Statistics in Medicine*,
  38, 5120–5132.

I used OpenAI ChatGPT to help revise this vignette, write and run
analysis code, and check the reported results.

``` r
sessionInfo()
```

    R version 4.5.2 (2025-10-31)
    Platform: aarch64-apple-darwin20
    Running under: macOS Tahoe 26.6.2

    Matrix products: default
    BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib
    LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

    locale:
    [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

    time zone: America/New_York
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base

    other attached packages:
    [1] ggplot2_4.0.4

    loaded via a namespace (and not attached):
     [1] Matrix_1.7-4       gtable_0.3.6       jsonlite_2.0.0     rlemon_0.2.1
     [5] dplyr_1.1.4        compiler_4.5.2     ranger_0.18.0      tidyselect_1.2.1
     [9] Rcpp_1.1.0         splines_4.5.2      scales_1.4.0       yaml_2.3.11
    [13] fastmap_1.2.0      lattice_0.22-7     readr_2.1.6        R6_2.6.1
    [17] labeling_0.4.3     generics_0.1.4     knitr_1.50         forcats_1.0.1
    [21] optmatch_0.10.8    tibble_3.3.0       tzdb_0.5.0         RColorBrewer_1.1-3
    [25] pillar_1.11.1      rlang_1.3.0        xfun_0.62          S7_0.2.1
    [29] cli_3.6.6          withr_3.0.2        magrittr_2.0.4     mgcv_1.9-3
    [33] digest_0.6.39      grid_4.5.2         rstudioapi_0.17.1  haven_2.5.5
    [37] hms_1.1.4          lifecycle_1.0.5    nlme_3.1-172       vctrs_0.6.5
    [41] evaluate_1.0.5     glue_1.8.0         farver_2.1.2       rmarkdown_2.30
    [45] tools_4.5.2        pkgconfig_2.0.3    htmltools_0.5.9   
