# ==================================================================
# Sensitivity to resultative predicate constraints in L2 English
# Analysis script for the article (only what is reported in it)
#
# Open resultatives.Rproj in RStudio (working directory = repository root)
# and run this script line by line.
# ==================================================================

# install.packages(c("dplyr", "ggplot2", "lme4", "emmeans", "ordinal", "sjPlot"))

library(dplyr)
library(ggplot2)
library(lme4)
library(emmeans)
library(ordinal)
library(sjPlot)

# Contrasts from lmer models are tested with z tests (as in Tables 5 and 6)
emm_options(lmer.df = "asymptotic")


# ==================================================================
# TASK 1: MAZE
# ==================================================================

## ------------------------------------------------------------------
## Reading the data
## ------------------------------------------------------------------
# One row per trial at the critical adjective; rt is empty for excluded trials
maze  <- read.csv("data/maze.csv")
items <- read.csv("data/item_covariates.csv")   # critical adjective and its frequency (SUBTLEX-US)

## Table 4: excluded trials by group and construction
table(maze$group, maze$construction, is.na(maze$rt))[, , "TRUE"]
sum(is.na(maze$rt))   # excluded trials
nrow(maze)            # all trials

## ------------------------------------------------------------------
## Preparing the data
## ------------------------------------------------------------------
maze <- maze %>%
  filter(!is.na(rt)) %>%
  left_join(items %>% select(item, adjective, lg10wf), by = "item") %>%
  mutate(
    pid     = factor(paste(group, participant)),
    item    = factor(item),
    group   = factor(group, levels = c("NIB", "IB", "NS")),         # reference: NIB
    cond    = factor(construction, levels = c("RST", "DPC", "UR")),  # reference: RST
    logRT   = log(rt),                       # RTs are right-skewed, so we model log RT
    cond_UR = as.numeric(cond == "UR"),      # 1 = unlicensed resultative (used in the random slope)
    adjlen_c = nchar(adjective) - mean(nchar(adjective)),   # adjective length (centered)
    lg10wf_c = lg10wf - mean(lg10wf)                        # adjective frequency (centered)
  )

nrow(maze)      # 1,400 valid trials
min(maze$rt)    # fastest RT

## Table 3: mean RT by group and construction
maze %>%
  group_by(group, cond) %>%
  summarise(mean_rt = mean(rt), .groups = "drop") %>%
  print()

## Figure 2: boxplot of RTs
ggplot(maze, aes(x = cond, y = rt, fill = group)) +
  geom_boxplot(alpha = 0.5) +
  labs(x = "Condition", y = "Reaction time (ms)", fill = "Profile") +
  theme_minimal()

## ------------------------------------------------------------------
## Table 5: linear mixed-effects model on log RT
## ------------------------------------------------------------------
# Fixed effects: group, construction and their interaction
# Random effects: each participant and each item has its own speed (intercepts),
#                 and participants differ in how much the unlicensed condition slows them down
model.full <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item),
                   data = maze)
summary(model.full)
tab_model(model.full, transform = NULL, show.se = TRUE, show.stat = TRUE, show.r2 = FALSE)

# Does the interaction improve the model? (likelihood ratio test)
model.maineff <- lmer(logRT ~ group + cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item),
                      data = maze)
anova(model.maineff, model.full)

# Adjective length and frequency added as covariates: do they change anything?
model.cov <- lmer(logRT ~ group * cond + adjlen_c + lg10wf_c + (1 | pid) + (0 + cond_UR | pid) + (1 | item),
                  data = maze)
anova(model.full, model.cov)

## ------------------------------------------------------------------
## Table 6: construction effects within each group, and their comparison between groups
## ------------------------------------------------------------------
# Step 1: in each group, how much slower is each construction than RST?
effects_maze <- contrast(emmeans(model.full, ~ cond | group), method = "trt.vs.ctrl", adjust = "none")
effects_maze
summary(effects_maze) %>% mutate(percent = round(100 * (exp(estimate) - 1)))   # change in RT (%)

# Step 2: is that effect larger in one group than in another?
groups_maze <- pairs(effects_maze, by = "contrast", reverse = TRUE, adjust = "none")
groups_maze
summary(groups_maze) %>% mutate(percent = round(100 * (exp(estimate) - 1)))

## Check: the same comparisons in two other models
# (a) with by-item random slopes for group
model.items <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 + group | item),
                    data = maze, control = lmerControl(optimizer = "bobyqa"))
effects_items <- contrast(emmeans(model.items, ~ cond | group), method = "trt.vs.ctrl", adjust = "none")
effects_items
pairs(effects_items, by = "contrast", reverse = TRUE, adjust = "none")

# (b) on raw RT
model.raw <- lmer(rt ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item), data = maze)
effects_raw <- contrast(emmeans(model.raw, ~ cond | group), method = "trt.vs.ctrl", adjust = "none")
effects_raw
pairs(effects_raw, by = "contrast", reverse = TRUE, adjust = "none")

## Figure 3: estimated mean RT (back-transformed to ms) with 95% CI
fig3 <- as.data.frame(emmeans(model.full, ~ cond | group)) %>%
  mutate(rt = exp(emmean), lower = exp(asymp.LCL), upper = exp(asymp.UCL))
ggplot(fig3, aes(x = cond, y = rt, colour = group, group = group)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 4, alpha = 0.35) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  labs(x = "Condition", y = "Reaction time (ms)", colour = "Profile") +
  theme_minimal()


# ==================================================================
# TASK 2: TIMED ACCEPTABILITY JUDGMENT
# ==================================================================

## ------------------------------------------------------------------
## Reading and preparing the data
## ------------------------------------------------------------------
# score: 1-5; X = no response within 5 s; Y = response faster than 1,500 ms
judg <- read.csv("data/judgment.csv", colClasses = c(score = "character"))

# Excluded trials, overall and by group (%)
table(judg$score)
judg %>% group_by(group) %>% summarise(excluded = 100 * mean(!score %in% as.character(1:5)))

judg <- judg %>%
  filter(score %in% as.character(1:5)) %>%
  mutate(
    pid    = factor(paste(group, participant)),
    item   = factor(item),
    group  = factor(group, levels = c("NIB", "IB", "NS")),         # reference: NIB
    cond   = factor(construction, levels = c("RST", "UR", "DPC")),  # reference: RST
    score  = as.integer(score),
    rating = factor(score, ordered = TRUE)                          # ordinal response
  )
nrow(judg)   # 1,447 valid ratings

## Table 7: mean and median ratings
judg %>%
  group_by(group, cond) %>%
  summarise(mean = mean(score), median = median(score), .groups = "drop") %>%
  print()

## Figure 4: boxplot of ratings, with group means (crosses)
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

## ------------------------------------------------------------------
## Table 8: cumulative link mixed model (CLMM)
## ------------------------------------------------------------------
# Fixed effects: group, construction and their interaction
# Random effects: participants and items (intercepts)
model.judg <- clmm(rating ~ group * cond + (1 | pid) + (1 | item), data = judg)
summary(model.judg)
tab_model(model.judg, show.se = TRUE, show.stat = TRUE, show.r2 = FALSE)

# Does the interaction improve the model? (likelihood ratio test)
model.judg.maineff <- clmm(rating ~ group + cond + (1 | pid) + (1 | item), data = judg)
anova(model.judg.maineff, model.judg)

## Table 9: group differences within each construction (Tukey)
pairs(emmeans(model.judg, ~ group | cond))

## Table 10: construction differences within each group (Tukey)
pairs(emmeans(model.judg, ~ cond | group))

# Is the UR - RST difference larger in one group than in another? (same steps as Table 6)
effects_judg <- contrast(emmeans(model.judg, ~ cond | group), method = "trt.vs.ctrl", adjust = "none")
pairs(effects_judg, by = "contrast", reverse = TRUE, adjust = "none")

# Check: Table 10 with random slopes
model.judg.slopes <- clmm(rating ~ group * cond + (1 + cond | pid) + (1 + group | item), data = judg)
pairs(emmeans(model.judg.slopes, ~ cond | group))

## Figure 6: expected rating (1-5) from the CLMM, with 95% CI
fig6 <- as.data.frame(emmeans(model.judg, ~ group * cond, mode = "mean.class"))
ggplot(fig6, aes(x = cond, y = mean.class, colour = group, group = group)) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0, linewidth = 4, alpha = 0.35) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  labs(x = "Condition", y = "Acceptability rating (1-5)", colour = "Profile") +
  theme_minimal()
