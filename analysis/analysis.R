# =====================================================================
# Sensitivity to resultative predicate constraints in L2 English:
# offline and online measures by immersed and non-immersed bilinguals
# Analysis script. Run from the repository root:  Rscript analysis/analysis.R
# Reads only the anonymized files in data/. Writes figures to figures/.
# =====================================================================

suppressPackageStartupMessages({
  library(lme4)        # linear mixed models
  library(lmerTest)    # Satterthwaite tests for Table 5
  library(emmeans)     # estimated marginal means and contrasts
  library(ordinal)     # cumulative link mixed models
  library(performance) # R2 (Nakagawa)
  library(ggplot2)
})
options(width = 160)
emm_options(lmer.df = "asymptotic")

cat("R:", R.version.string, "\n")
for (p in c("lme4", "lmerTest", "emmeans", "ordinal", "performance", "ggplot2"))
  cat(sprintf("%-12s %s\n", p, as.character(packageVersion(p))))

# ---------------------------------------------------------------------
# 1. MAZE TASK
# ---------------------------------------------------------------------
items <- read.csv("data/item_covariates.csv")
items$adjlen <- nchar(items$adjective)

maze <- read.csv("data/maze.csv")
maze$excluded <- is.na(maze$rt)
cat("\n== Maze: excluded trials by group and construction (Table 4 totals)\n")
print(with(maze, tapply(excluded, list(group, construction), sum)))
cat("Total:", sum(maze$excluded), "of", nrow(maze), "\n")

m <- merge(maze[!maze$excluded, ], items[, c("item", "adjlen", "lg10wf")], by = "item")
m$pid   <- factor(paste(m$group, m$participant))
m$item  <- factor(m$item)
m$group <- factor(m$group, levels = c("NIB", "IB", "NS"))
m$cond  <- factor(m$construction, levels = c("RST", "DPC", "UR"))
m$logRT <- log(m$rt)
m$cond_UR  <- as.numeric(m$cond == "UR")
m$adjlen_c <- m$adjlen - mean(m$adjlen)
m$lg10wf_c <- m$lg10wf - mean(m$lg10wf)
stopifnot(nrow(m) == 1400, nlevels(m$pid) == 67)
cat("Valid trials:", nrow(m), " min RT:", min(m$rt), "ms\n")

cat("\n== Table 3: mean RT (ms) by group and construction\n")
print(round(with(m, tapply(rt, list(group, cond), mean)), 1))

cat("\n== Box-Cox lambda for raw RT\n")
bc <- MASS::boxcox(rt ~ group * cond, data = m, plotit = FALSE)
print(round(bc$x[which.max(bc$y)], 2))

# 1.1 Primary model (Table 5)
m_maze <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item), data = m)
cat("\n== Table 5: fixed effects (log RT)\n")
print(summary(m_maze)$coefficients, digits = 3)
print(VarCorr(m_maze))
print(r2_nakagawa(m_maze))

# 1.2 Likelihood ratio tests
ml <- function(f) lmer(f, data = m, REML = FALSE)
full <- ml(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item))
cat("\n== LRT: interaction\n");  print(anova(ml(logRT ~ group + cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item)), full))
cat("\n== LRT: profile\n");      print(anova(ml(logRT ~ cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item)), full))
cat("\n== LRT: construction\n"); print(anova(ml(logRT ~ group + (1 | pid) + (0 + cond_UR | pid) + (1 | item)), full))
cov_full <- update(full, . ~ . + adjlen_c + lg10wf_c)
cat("\n== Covariates (adjective length, SUBTLEX-US log frequency)\n"); print(anova(full, cov_full))

# 1.3 Contrasts (Table 6)
cat("\n== Table 6, upper panel: UR - RST within each group\n")
print(contrast(emmeans(m_maze, ~ cond | group), method = list("UR - RST" = c(-1, 0, 1))))
cat("\n== Table 6, lower panel: interaction contrasts (unadjusted)\n")
print(contrast(emmeans(m_maze, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none"))

# 1.4 Sensitivity analyses reported in the text
cat("\n== Sensitivity: by-item random slopes for group\n")
m_sens <- lmer(logRT ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 + group | item),
               data = m, control = lmerControl(optimizer = "bobyqa"))
print(contrast(emmeans(m_sens, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none"))
cat("\n== Sensitivity: raw RT\n")
m_raw <- lmer(rt ~ group * cond + (1 | pid) + (0 + cond_UR | pid) + (1 | item), data = m)
print(contrast(emmeans(m_raw, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none"))

# Figure 3: maze EMMs back-transformed to ms
e3 <- as.data.frame(emmeans(m_maze, ~ cond | group))
e3$rt <- exp(e3$emmean); e3$lo <- exp(e3$asymp.LCL); e3$hi <- exp(e3$asymp.UCL)
f3 <- ggplot(e3, aes(cond, rt, colour = group, group = group)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 4, alpha = .35) +
  geom_line(linewidth = .8) + geom_point(size = 2.2) +
  labs(x = "Condition", y = "Reaction time (ms)", colour = "Profile") + theme_minimal(base_size = 12)
ggsave("figures/Figure3_maze_EMM.png", f3, width = 6.5, height = 5.3, dpi = 300, bg = "white")

# ---------------------------------------------------------------------
# 2. JUDGMENT TASK
# score codes: 1-5 rating; X = no response within the 5-s limit; Y = response faster than 1,500 ms
# ---------------------------------------------------------------------
judg <- read.csv("data/judgment.csv", colClasses = c(score = "character"))
cat("\n== Judgment: response codes\n"); print(table(judg$score))
cat("Excluded by group (%):\n")
print(round(100 * tapply(!judg$score %in% as.character(1:5), judg$group, mean), 1))

j <- judg[judg$score %in% as.character(1:5), ]
j$pid   <- factor(paste(j$group, j$participant))
j$item  <- factor(j$item)
j$group <- factor(j$group, levels = c("NIB", "IB", "NS"))
j$cond  <- factor(j$construction, levels = c("RST", "UR", "DPC"))
j$score <- as.integer(j$score)
j$y     <- factor(j$score, ordered = TRUE)
stopifnot(nrow(j) == 1447, nlevels(j$pid) == 65)

cat("\n== Table 7: mean and median ratings\n")
print(round(with(j, tapply(score, list(group, cond), mean)), 2))
print(with(j, tapply(score, list(group, cond), median)))

# 2.1 Ordinal model (Table 8)
m_clmm <- clmm(y ~ group * cond + (1 | pid) + (1 | item), data = j)
cat("\n== Table 8: CLMM coefficients (exp() gives odds ratios)\n"); print(summary(m_clmm))
cat("\n== LRT: interaction\n");  print(anova(clmm(y ~ group + cond + (1 | pid) + (1 | item), data = j), m_clmm))
cat("\n== LRT: profile\n");      print(anova(clmm(y ~ cond + (1 | pid) + (1 | item), data = j), m_clmm))
cat("\n== LRT: construction\n"); print(anova(clmm(y ~ group + (1 | pid) + (1 | item), data = j), m_clmm))

# 2.2 Planned comparisons, Tukey within each family of three (Tables 9 and 10)
cat("\n== Table 9: groups within each construction\n"); print(pairs(emmeans(m_clmm, ~ group | cond)))
cat("\n== Table 10: constructions within each group\n"); print(pairs(emmeans(m_clmm, ~ cond | group)))
cat("\n== Interaction contrasts (unadjusted)\n")
print(contrast(emmeans(m_clmm, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none"))

# 2.3 Sensitivity: random slopes
cat("\n== Sensitivity: CLMM with random slopes\n")
m_clmm_s <- clmm(y ~ group * cond + (1 + cond | pid) + (1 + group | item), data = j)
print(pairs(emmeans(m_clmm_s, ~ cond | group)))

# 2.4 Robustness: ratings z-scored within participants
j$z <- ave(j$score, j$pid, FUN = function(s) if (sd(s) > 0) (s - mean(s)) / sd(s) else 0)
j$cond_DPC <- as.numeric(j$cond == "DPC"); j$cond_UR <- as.numeric(j$cond == "UR")
zf <- function(f, REML = FALSE) lmer(f, data = j, REML = REML)
m_z <- zf(z ~ group * cond + (1 | pid) + (0 + cond_DPC | pid) + (0 + cond_UR | pid) + (1 | item))
cat("\n== z-scores: interaction LRT\n")
print(anova(zf(z ~ group + cond + (1 | pid) + (0 + cond_DPC | pid) + (0 + cond_UR | pid) + (1 | item)), m_z))
print(contrast(emmeans(m_z, ~ group * cond), interaction = c("revpairwise", "revpairwise"), adjust = "none"))

# Figure 6: expected rating (1-5) from the CLMM
e6 <- as.data.frame(emmeans(m_clmm, ~ group * cond, mode = "mean.class"))
f6 <- ggplot(e6, aes(cond, mean.class, colour = group, group = group)) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0, linewidth = 4, alpha = .35) +
  geom_line(linewidth = .8) + geom_point(size = 2.2) +
  labs(x = "Condition", y = "Acceptability rating (1-5)", colour = "Profile") + theme_minimal(base_size = 12)
ggsave("figures/Figure6_judgment_EMM.png", f6, width = 6.5, height = 5.3, dpi = 300, bg = "white")

cat("\nDone.\n")
