# ==============================================================
# PCA of a correlation matrix: 7 physical measurements, n = 3000
# Base R only (no packages required)
# Usage: setwd() to your project folder, then source("pca_criminals.R")
# Outputs are saved in output/tables and output/figures
# ==============================================================
set.seed(2026)
options(digits = 4)
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

n <- 3000
vars <- c("Head length", "Head breadth", "Face breadth",
          "Left finger length", "Left forearm length",
          "Left foot length", "Height")
p <- length(vars)

# --- 1. Correlation matrix (lower triangle, entered row by row) ------------
# >>> CHECK EVERY VALUE AGAINST YOUR QUESTION PAPER AND EDIT IF NEEDED <<<
lower <- c(
  1.000,
  0.402, 1.000,
  0.396, 0.618, 1.000,
  0.301, 0.150, 0.321, 1.000,
  0.305, 0.135, 0.289, 0.846, 1.000,
  0.339, 0.206, 0.363, 0.759, 0.797, 1.000,
  0.340, 0.183, 0.345, 0.661, 0.800, 0.736, 1.000
)
R <- matrix(0, p, p, dimnames = list(vars, vars))
R[upper.tri(R, diag = TRUE)] <- lower   # column-major fill of upper triangle
R <- t(R)                               # = row-wise lower triangle
R[upper.tri(R)] <- t(R)[upper.tri(R)]   # mirror to full symmetric matrix

stopifnot(isSymmetric(R), all(diag(R) == 1), all(abs(R) <= 1))
cat("\n== Correlation matrix ==\n"); print(R)

# --- 2. Eigen-decomposition -------------------------------------------------
eig <- eigen(R, symmetric = TRUE)
lambda <- eig$values
stopifnot(all(lambda > 0))              # positive definite
V <- eig$vectors
dimnames(V) <- list(vars, paste0("PC", 1:p))

# Sign convention (eigenvector signs are arbitrary)
if (sum(V[, 1]) < 0) V[, 1] <- -V[, 1]
for (j in 2:p) if (V[which.max(abs(V[, j])), j] < 0) V[, j] <- -V[, j]

prop <- lambda / sum(lambda)            # sum(lambda) = p = 7
tab <- data.frame(PC = paste0("PC", 1:p), Eigenvalue = lambda,
                  Proportion = prop, Cumulative = cumsum(prop))
cat("\n== Eigenvalues and variance explained ==\n")
print(tab, row.names = FALSE)

cat("\n== Eigenvectors (coefficients of the principal components) ==\n")
print(round(V, 3))

# Loadings = correlation between each variable and each component
L <- sweep(V, 2, sqrt(lambda), `*`)
cat("\n== Variable-component correlations (loadings) ==\n")
print(round(L, 3))

# --- 3. Component retention rules --------------------------------------------
kaiser <- sum(lambda > 1)
cum80  <- which(cumsum(prop) >= 0.80)[1]

bs <- sapply(1:p, function(j) sum(1 / (j:p)) / p)      # broken-stick
broken <- which(!(prop > bs))[1] - 1
if (is.na(broken)) broken <- p

pa <- rowMeans(replicate(500, eigen(cor(matrix(rnorm(n * p), n, p)),
                                    only.values = TRUE)$values))
parallel <- which(!(lambda > pa))[1] - 1                # parallel analysis
if (is.na(parallel)) parallel <- p

rules <- data.frame(Rule = c("Kaiser (eigenvalue > 1)", "Cumulative >= 80%",
                             "Broken-stick", "Parallel analysis"),
                    Components = c(kaiser, cum80, broken, parallel))
cat("\n== How many components to retain? ==\n"); print(rules, row.names = FALSE)

k <- max(kaiser, 1)   # working choice; confirm with scree plot and table
comm <- rowSums(L[, 1:k, drop = FALSE]^2)
cat("\nCommunalities using first", k, "component(s):\n"); print(round(comm, 3))

# --- 4. Verification -----------------------------------------------------------
stopifnot(isTRUE(all.equal(crossprod(V), diag(p), check.attributes = FALSE)))
stopifnot(isTRUE(all.equal(V %*% diag(lambda) %*% t(V), R,
                           check.attributes = FALSE)))
pc <- princomp(covmat = R)
stopifnot(isTRUE(all.equal(unname(pc$sdev^2), lambda)))
cat("\nChecks passed: orthonormal vectors, R reconstructed, princomp agrees.\n")

# --- 5. Figures ------------------------------------------------------------------
png("output/figures/scree.png", 800, 550, res = 120)
plot(1:p, lambda, type = "b", pch = 19, lwd = 2, xlab = "Component",
     ylab = "Eigenvalue", main = "Scree plot")
lines(1:p, pa, type = "b", pch = 1, lty = 2, col = "blue")
abline(h = 1, lty = 3, col = "red")
legend("topright", c("Observed", "Parallel analysis", "Kaiser (=1)"),
       lty = c(1, 2, 3), pch = c(19, 1, NA), col = c("black", "blue", "red"))
dev.off()

png("output/figures/loadings_pc1_pc2.png", 800, 700, res = 120)
plot(L[, 1], L[, 2], pch = 19, xlim = c(-1, 1), ylim = c(-1, 1), asp = 1,
     xlab = sprintf("PC1 (%.1f%%)", 100 * prop[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * prop[2]), main = "Loadings: PC1 vs PC2")
symbols(0, 0, circles = 1, inches = FALSE, add = TRUE, fg = "grey60")
abline(h = 0, v = 0, lty = 3)
arrows(0, 0, L[, 1], L[, 2], length = 0.08, col = "steelblue")
text(L[, 1], L[, 2], vars, pos = 3, cex = 0.75)
dev.off()

png("output/figures/loadings_heatmap.png", 800, 600, res = 120)
par(mar = c(4, 10, 3, 1))
image(1:p, 1:p, t(L[p:1, ]), col = hcl.colors(21, "RdBu", rev = TRUE),
      zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "",
      main = "Loadings heatmap")
axis(1, 1:p, colnames(L)); axis(2, 1:p, rev(vars), las = 1, cex.axis = 0.8)
dev.off()

# --- 6. Export --------------------------------------------------------------------
write.csv(tab,         "output/tables/eigenvalues.csv", row.names = FALSE)
write.csv(round(V, 4), "output/tables/eigenvectors.csv")
write.csv(round(L, 4), "output/tables/loadings.csv")
write.csv(rules,       "output/tables/retention_rules.csv", row.names = FALSE)
cat("Tables and figures saved in output/.\n")
