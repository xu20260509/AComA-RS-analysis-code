# ============================================================
# AComA-RS 重分析一键脚本（回应 PLOS ONE 审稿人4）
# 使用方法：
#   1. 把 acom_data.xlsx 放到下面 workdir 指定的文件夹
#   2. 修改 workdir 为你的实际路径
#   3. RStudio 中点 Source 一键运行
# 输出：results_output.txt + 各 csv 表 + 校准曲线图(tiff)
# ============================================================

workdir <- "D:/acom"          # <<< 改成你的文件夹路径
setwd(workdir)

library(readxl); library(logistf); library(rms)
library(pROC);  library(ResourceSelection); library(writexl)

sink("results_output.txt", split = TRUE)   # 结果同时写入文件
cat("运行时间:", format(Sys.time()), "\n\n")

dat <- as.data.frame(read_excel("acom_data.xlsx"))
stopifnot(all(c("rupture","HTN","AR","LSA") %in% names(dat)))
cat("样本量:", nrow(dat), "; 破裂:", sum(dat$rupture), "\n\n")
# 若 LSA 是 0-1 小数请取消下一行注释
# dat$LSA <- dat$LSA * 100

# ---------- 第1步：二分类编码重跑 logistic ----------
cat("========== 第1步 二分类编码 logistic 回归 ==========\n")
dat$AR_bin  <- as.integer(dat$AR  > 1.6)
dat$LSA_bin <- as.integer(dat$LSA > 20)
cat("AR>1.6 例数:", sum(dat$AR_bin), "; LSA>20% 例数:", sum(dat$LSA_bin), "\n")
m_bin <- glm(rupture ~ HTN + AR_bin + LSA_bin, family = binomial, data = dat)
print(summary(m_bin))
or_tab <- exp(cbind(OR = coef(m_bin), suppressMessages(confint(m_bin))))
print(round(or_tab, 3))
cat("EPV =", round(sum(dat$rupture)/3, 1), "\n\n")

# ---------- 第2步：系数表 + 标准化β + 分值 ----------
cat("========== 第2步 系数表与分值分配 ==========\n")
sm   <- summary(m_bin)$coefficients
beta <- sm[-1, 1]; se <- sm[-1, 2]; pval <- sm[-1, 4]
sds  <- sapply(dat[, c("HTN","AR_bin","LSA_bin")], sd)
std_beta <- beta * sds
points   <- round(beta / min(beta))     # 取整规则: round(beta_i / beta_min)
coef_table <- data.frame(
  Variable = c("HTN","AR>1.6","LSA>20%"),
  raw_beta = round(beta,3), SE = round(se,3),
  OR = round(exp(beta),3),
  CI_low = round(or_tab[-1,2],3), CI_up = round(or_tab[-1,3],3),
  P = round(pval,4), SD = round(sds,3),
  std_beta = round(std_beta,3), Points = points)
print(coef_table); write.csv(coef_table, "table4_coefficients.csv", row.names = FALSE)
cat("[提示] 若 Points 不等于 1/2/2, 必须按新分值修改正文!\n\n")

# ---------- 第3步：校准斜率/截距 + H-L + 校正AUC ----------
cat("========== 第3步 校准指标 (bootstrap 2000) ==========\n")
dd <- datadist(dat); options(datadist = "dd")
m_rms <- lrm(rupture ~ HTN + AR_bin + LSA_bin, data = dat, x = TRUE, y = TRUE)
set.seed(2026)
v <- validate(m_rms, method = "boot", B = 2000)
print(v)
cat("\n表观AUC =", round(0.5 + v["Dxy","index.orig"]/2, 3),
    "; 校正后AUC =", round(0.5 + v["Dxy","index.corrected"]/2, 3),
    "\n校正后校准斜率 =", round(v["Slope","index.corrected"], 3),
    "; 校正后截距 =", round(v["Intercept","index.corrected"], 3), "\n")
hl <- hoslem.test(dat$rupture, fitted(m_bin), g = 10)   # 报错可改 g=5
print(hl)
set.seed(2026)
cal <- calibrate(m_rms, method = "boot", B = 2000)
tiff("calibration_plot.tiff", width = 6, height = 6, units = "in",
     res = 600, compression = "lzw")
plot(cal, xlab = "Predicted probability", ylab = "Observed probability")
dev.off()
cat("校准曲线已保存: calibration_plot.tiff\n\n")

# ---------- 第4步：Firth 惩罚回归 ----------
cat("========== 第4步 Firth 惩罚回归 ==========\n")
m_firth <- logistf(rupture ~ HTN + AR_bin + LSA_bin, data = dat)
print(summary(m_firth))
firth_tab <- data.frame(
  Variable = c("Intercept","HTN","AR>1.6","LSA>20%"),
  beta = round(coef(m_firth),3),
  OR = round(exp(coef(m_firth)),3),
  CI_low = round(exp(m_firth$ci.lower),3),
  CI_up  = round(exp(m_firth$ci.upper),3),
  P = round(m_firth$prob,4))
print(firth_tab); write.csv(firth_tab, "table_firth.csv", row.names = FALSE)
cat("[提示] 与第1步比较: 方向一致且相近→稳健性佐证; 差异大→建议改用Firth作主模型\n\n")

# ---------- 第5步：LSA 约登切点验证 + 阈值敏感性分析 ----------
cat("========== 第5步 切点来源与敏感性分析 ==========\n")
roc_lsa <- roc(dat$rupture, dat$LSA, quiet = TRUE)
cat("LSA 单变量 AUC =", round(auc(roc_lsa),3), "\n约登指数最佳切点:\n")
print(coords(roc_lsa, "best", ret = c("threshold","sensitivity","specificity")))
roc_ar <- roc(dat$rupture, dat$AR, quiet = TRUE)
cat("AR 约登最佳切点:\n")
print(coords(roc_ar, "best", ret = c("threshold","sensitivity","specificity")))

sens <- expand.grid(AR_cut = c(1.4,1.5,1.6,1.7,1.8),
                    LSA_cut = c(15,17.5,20,22.5,25))
res <- lapply(seq_len(nrow(sens)), function(i){
  a <- as.integer(dat$AR > sens$AR_cut[i])
  l <- as.integer(dat$LSA > sens$LSA_cut[i])
  m <- suppressWarnings(glm(dat$rupture ~ dat$HTN + a + l, family = binomial))
  s <- summary(m)$coefficients
  data.frame(sens[i,],
    OR_HTN = round(exp(s[2,1]),2), P_HTN = round(s[2,4],3),
    OR_AR  = round(exp(s[3,1]),2), P_AR  = round(s[3,4],3),
    OR_LSA = round(exp(s[4,1]),2), P_LSA = round(s[4,4],3),
    AUC = round(as.numeric(auc(roc(dat$rupture, fitted(m), quiet=TRUE))),3))
})
sens_table <- do.call(rbind, res)
print(sens_table); write.csv(sens_table, "sensitivity_table.csv", row.names = FALSE)
cat("AUC 范围:", min(sens_table$AUC), "-", max(sens_table$AUC), "\n\n")

# ---------- 第6步：分值→实际比例与预测概率 ----------
cat("========== 第6步 分值-概率映射 ==========\n")
pts <- points   # 来自第2步; 若你决定改分值, 在此手动覆盖: pts <- c(1,2,2)
cat("采用分值: HTN =", pts[1], ", AR>1.6 =", pts[2], ", LSA>20% =", pts[3], "\n")
dat$score <- pts[1]*dat$HTN + pts[2]*dat$AR_bin + pts[3]*dat$LSA_bin
m_score <- glm(rupture ~ score, family = binomial, data = dat)
a <- coef(m_score)[1]; b <- coef(m_score)[2]
cat(sprintf("换算公式: P = 1/(1+exp(-(%.3f + %.3f x score)))\n", a, b))
smax <- sum(pts)
map <- data.frame(score = 0:smax)
map$n          <- sapply(map$score, function(s) sum(dat$score == s))
map$n_ruptured <- sapply(map$score, function(s) sum(dat$rupture[dat$score == s]))
map$observed_prop <- ifelse(map$n > 0, round(map$n_ruptured/map$n, 3), NA)
map$predicted_prob <- round(plogis(a + b*map$score), 3)
print(map); write.csv(map, "table5_score_mapping.csv", row.names = FALSE)
cat("总分 AUC =", round(as.numeric(auc(roc(dat$rupture, dat$score, quiet=TRUE))),3), "\n")
grp <- cut(dat$score, c(-1,1,3,smax), labels = c("Low 0-1","Int 2-3","High 4+"))
print(table(grp, dat$rupture))

sink()
cat("\n全部完成! 结果见 results_output.txt 及各 csv/tiff 文件\n")
