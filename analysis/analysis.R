# Sensitivity to resultative predicate constraints in L2 English
# Open the project in RStudio (working directory = repository root) and run this script line by line.
# Only the analyses, tables and figures reported in the article.

# install.packages(c("dplyr", "ggplot2", "lme4", "emmeans", "ordinal", "sjPlot", "MASS"))

library(dplyr)
library(ggplot2)
library(lme4)
library(emmeans)
library(ordinal)
library(sjPlot)

emm_options(lmer.df = "asymptotic")   # z tests for lmer contrasts, as in the article


##### TASK 1: MAZE #####

# One row per trial at the critical adjective; rt is empty for excluded trials
maze <- read.csv("data/maze.csv")
items <- read.csv("data/item_covariates.csv")   # critical adjective and SUBTLEX-US log frequency

## Table 4 (totals): excluded trials by group and construction
table(maze$group, maze$construction, is.na(maze$rt))[, , "TRUE"]
sum(is.na(maze$rt)); nrow(maze)

maze <- maze %>%
  filter(!is.na(rt)) %>%
  left_join(items %>% select(item, adjective, lg10wf), by = "item") %>%
  mutate(pid = factor(paste(group, participant)),
         item = factor(item),
         group = factor(group, levels = c("NIB", "IB", "NS")),
         cond = factor(construction, levels = c("RST", "DPC", "UR")),
         logRT = log(rt),
         cond_UR = as.numeric(cond == "UR"),
         adjlen_c = nchar(adjective) - mean(nchar(adjective)),
         lg10wf_c = lg10wf - mean(lg10wf))

nrow(maze); min(maze$rt)   # 1,400 valid trials; fastest RT 394 ms

## Table 3: mean RT by group and construction
maze %>% group_by(group, cond) %>% summarise(mean_rt = mean(rt)) %>% print()

## Figure 2: RT boxplot
ggplot(maze, aes(x = cond, y = rt, fill = group)) +
  geom_boxplot(alpha = 0.5) +
  labs(x = "Condition", y = "Reaction time (ms)", fill = "Profile") +
  theme_minimal()

## Transformation: Box-Cox lambda for raw RT (-0.43, so log RT)
bc <- MASS::boxcox(rt ~ 1, data = maze, lambda = seq(-2, 2, 0.001), plotit = FALSE)
bc$x[which.max(bc$y)]

# Initial model on raw RT with correlated slopes: degenerate correlation of -1.00
model_initial <- lmer(rt ~ group * cond + (1 + cond | pid) + (1 | item), data = maze)
VarCorr(model_initial)

# Both slopes, uncorrelated: the DPC-RST slope variance is estimated at zero
maze$cond_DPC <- as.numeric(maze$cond == "DPC")
model_two_slopes <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_DPC | pid) + (0 + cond_UR | pid) + (1 | item),
                         data = maze)
VarCorr(model_two_slopes)

## Table 5: final model (log RT)
model_maze <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item), data = maze)
summary(model_maze)
tab_model(model_maze, transform = NULL, show.se = TRUE, show.stat = TRUE)

# Likelihood ratio tests (ML fits)
model_maze_ml <- update(model_maze, REML = FALSE)
anova(update(model_maze_ml, . ~ group + cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item)), model_maze_ml)  # interaction
anova(update(model_maze_ml, . ~ cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item)), model_maze_ml)          # profile
anova(update(model_maze_ml, . ~ group + (1 | pid) + (0 + cond_UR | pid) + (1 | item)), model_maze_ml)         # construction

# Adjective length and frequency as covariates
anova(model_maze_ml, update(model_maze_ml, . ~ . + adjlen_c + lg10wf_c))

## Table 6: UR - RST within each group, and interaction contrasts between groups
contrast(emmeans(model_maze, ~ cond | group), method = list("UR - RST" = c(-1, 0, 1)))
interaction_maze <- contrast(emmeans(model_maze, ~ group * cond),
                             interaction = c("revpairwise", "revpairwise"), adjust = "none")
interaction_maze

# Standardized d of the interaction contrasts: estimate / total SD (all variance components, ML fit)
total_sd <- sqrt(sum(as.data.frame(VarCorr(model_maze_ml))$vcov))
subset(as.data.frame(interaction_maze), cond_revpairwise == "UR - RST") %>%
  mutate(d = estimate / total_sd)

# Sensitivity 1: by-item random slopes for group
model_maze_items <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 + group | item),
                         data = maze, control = lmerControl(optimizer = "bobyqa"))
contrast(emmeans(model_maze_items, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none")
contrast(emmeans(model_maze_items, ~ cond | group), method = list("UR - RST" = c(-1, 0, 1)))

# Sensitivity 2: raw RT
model_maze_raw <- lmer(rt ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item), data = maze)
contrast(emmeans(model_maze_raw, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none")
contrast(emmeans(model_maze_raw, ~ cond | group), method = list("UR - RST" = c(-1, 0, 1)))

## Figure 3: estimated marginal means, back-transformed to ms
fig3 <- as.data.frame(emmeans(model_maze, ~ cond | group)) %>%
  mutate(rt = exp(emmean), lower = exp(asymp.LCL), upper = exp(asymp.UCL))
ggplot(fig3, aes(x = cond, y = rt, colour = group, group = group)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 4, alpha = 0.35) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  labs(x = "Condition", y = "Reaction time (ms)", colour = "Profile") +
  theme_minimal()


##### TASK 2: TIMED ACCEPTABILITY JUDGMENT #####

# score: 1-5; X = no response within 5 s; Y = response faster than 1,500 ms
judg <- read.csv("data/judgment.csv", colClasses = c(score = "character"))

# Excluded trials, overall and by group (%)
table(judg$score)
judg %>% group_by(group) %>% summarise(excluded = 100 * mean(!score %in% as.character(1:5)))

judg <- judg %>%
  filter(score %in% as.character(1:5)) %>%
  mutate(pid = factor(paste(group, participant)),
         item = factor(item),
         group = factor(group, levels = c("NIB", "IB", "NS")),
         cond = factor(construction, levels = c("RST", "UR", "DPC")),
         score = as.integer(score),
         rating = factor(score, ordered = TRUE))
nrow(judg)   # 1,447 valid ratings

## Table 7: mean and median ratings
judg %>% group_by(group, cond) %>% summarise(mean = mean(score), median = median(score)) %>% print()

## Figure 4: rating boxplot with group means (crosses)
ggplot(judg, aes(x = group, y = score, fill = cond)) +
  geom_boxplot(alpha = 0.5) +
  stat_summary(fun = mean, geom = "point", shape = 4, size = 3, position = position_dodge(0.75)) +
  labs(x = "Profile", y = "Acceptability rating", fill = "Condition") +
  theme_minimal()

## Figure 5: proportion of each rating
ggplot(judg, aes(x = factor(score), fill = cond)) +
  geom_bar(aes(y = after_stat(prop), group = 1), alpha = 0.6) +
  facet_grid(cond ~ group) +
  scale_fill_manual(values = c(DPC = "#619CFF", RST = "#00BA38", UR = "#F8766D")) +
  labs(x = "Score", y = "Proportion", fill = "Construction") +
  theme_minimal()

## Table 8: cumulative link mixed model (odds ratios)
model_judg <- clmm(rating ~ group * cond + (1 | pid) + (1 | item), data = judg)
summary(model_judg)
tab_model(model_judg, show.se = TRUE, show.stat = TRUE)

# Likelihood ratio tests
anova(clmm(rating ~ group + cond + (1 | pid) + (1 | item), data = judg), model_judg)  # interaction
anova(clmm(rating ~ cond + (1 | pid) + (1 | item), data = judg), model_judg)          # profile
anova(clmm(rating ~ group + (1 | pid) + (1 | item), data = judg), model_judg)         # construction

## Table 9: groups within each construction (Tukey within each set of three)
pairs(emmeans(model_judg, ~ group | cond))

## Table 10: constructions within each group (Tukey within each set of three)
pairs(emmeans(model_judg, ~ cond | group))

# Sensitivity: random slopes
model_judg_slopes <- clmm(rating ~ group * cond + (1 + cond | pid) + (1 + group | item), data = judg)
pairs(emmeans(model_judg_slopes, ~ cond | group))

# Ratings z-scored within participants: IB vs NIB on the UR - RST difference
judg <- judg %>%
  group_by(pid) %>%
  mutate(z = if (sd(score) > 0) (score - mean(score)) / sd(score) else 0) %>%
  ungroup() %>%
  mutate(cond_DPC = as.numeric(cond == "DPC"), cond_UR = as.numeric(cond == "UR"))
model_z <- lmer(z ~ group * cond + (1 | pid) + (0 + cond_DPC | pid) + (0 + cond_UR | pid) + (1 | item),
                data = judg, REML = FALSE)
anova(update(model_z, . ~ group + cond + (1 | pid) + (0 + cond_DPC | pid) + (0 + cond_UR | pid) + (1 | item)), model_z)
contrast(emmeans(model_z, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none")

## Figure 6: expected rating (1-5) from the CLMM
fig6 <- as.data.frame(emmeans(model_judg, ~ group * cond, mode = "mean.class"))
ggplot(fig6, aes(x = cond, y = mean.class, colour = group, group = group)) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0, linewidth = 4, alpha = 0.35) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  labs(x = "Condition", y = "Acceptability rating (1-5)", colour = "Profile") +
  theme_minimal()
