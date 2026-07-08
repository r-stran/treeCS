pdf("demo_3_4_regions.pdf", width = 7, height = 3.2)

par(mfrow = c(1, 2), mar = c(1.5, 1.5, 0.5, 0.5), family = "serif")

# -----------------------------
# 1. Different covariates: four regions
# -----------------------------
plot(
  NA,
  xlim = c(-0.18, 1.05),
  ylim = c(-0.12, 1.05),
  xlab = "",
  ylab = "",
  axes = FALSE,
  asp = 1
)

# cutpoints
c1 <- 0.60
c2 <- 0.75

rect(0, 0, 1, 1, lwd = 1.2)
segments(c1, 0, c1, 1, lwd = 1.2)
segments(0, c2, 1, c2, lwd = 1.2)

text(c1 / 2,       c2 / 2,       expression(R["10"]), cex = 1.5)
text(c1 / 2,       (1 + c2) / 2, expression(R["00"]), cex = 1.5)
text((1 + c1) / 2, c2 / 2,       expression(R["11"]), cex = 1.5)
text((1 + c1) / 2, (1 + c2) / 2, expression(R["01"]), cex = 1.5)

text(c1, -0.06, expression(c), cex = 1.2)
text(-0.06, c2, expression(c^"'"), cex = 1.2)
text(0.50, -0.11, expression(bold(x)^k), cex = 1.2)
text(-0.12, 0.50, expression(bold(x)^{k*"'"}), cex = 1.2)


# -----------------------------
# 2. Same covariate: three regions
# -----------------------------
plot(
  NA,
  xlim = c(-0.18, 1.05),
  ylim = c(-0.12, 1.05),
  xlab = "",
  ylab = "",
  axes = FALSE,
  asp = 1
)

c <- 0.35
cp <- 0.70

rect(0, 0, 1, 1, lwd = 1.2)
segments(c, 0, c, 1, lwd = 1.2)
segments(cp, 0, cp, 1, lwd = 1.2)

text(c / 2,        0.5, expression(R["00"]), cex = 1.5)
text((c + cp) / 2, 0.5, expression(R["01"]), cex = 1.5)
text((1 + cp) / 2, 0.5, expression(R["10"]), cex = 1.5)

text(c,  -0.06, expression(c), cex = 1.2)
text(cp, -0.06, expression(c^"'"), cex = 1.2)
text(0.50, -0.11, expression(bold(x)^k), cex = 1.2)

dev.off()