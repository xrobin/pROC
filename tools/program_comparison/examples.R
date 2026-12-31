# The example files of ROC-kit: its library and LABROC4 against pROC
source("tools/program_comparison/lib.R")
jv <- function(cls, args) {
  o <- suppressWarnings(system2("timeout", c("60", "java", paste0("-Djava.library.path=", programs, "/jar"), "-cp", paste0(programs, "/jar:", programs, "/java"), cls, args), stdout = TRUE, stderr = TRUE, env = paste0("LD_LIBRARY_PATH=", programs, "/gf/usr/lib/x86_64-linux-gnu")))
  o[!grepl("Picked up|amd64", o)]
}
kit <- function(neg, pos) {
  f <- file.path(sw, c("kit_neg.txt", "kit_pos.txt"))
  writeLines(formatC(neg, format = "f", digits = 6), f[1])
  writeLines(formatC(pos, format = "f", digits = 6), f[2])
  jv("Kit", f)
}
pk <- function(o, model) {
  k <- o[grepl(paste0("^", model), o)]
  kn <- num(gsub("p1|p2|v11|v12|v22", "", k[1]))
  c(p1 = kn[1], p2 = kn[2], auc = kn[3], var.auc = kn[4], v11 = kn[5], v12 = kn[6], v22 = kn[7])
}
fits <- function(label, neg, pos) {
  neg <- neg[!is.na(neg)]
  pos <- pos[!is.na(pos)]
  o <- kit(neg, pos)
  r <- roc(controls = neg, cases = pos, direction = "<", quiet = TRUE)
  out <- NULL
  for (m in c("binormal", "proper")) {
    k <- pk(o, if (m == "binormal") "LabROC" else "PropROC")
    p <- quiet_try({
      s <- smooth(r, method = m)
      v <- vcov(s)
      c(p1 = unname(coef(s)[1]), p2 = unname(coef(s)[2]), auc = as.numeric(auc(s)), var.auc = var(s), v11 = v[1, 1], v12 = v[1, 2], v22 = v[2, 2])
    })
    out <- rbind(out, data.frame(data = label, model = m, n = paste(length(neg), length(pos), sep = "/"), kit.p1 = k[1], proc.p1 = p$value[1], kit.p2 = k[2], proc.p2 = p$value[2], kit.auc = k[3], proc.auc = p$value[3], kit.se = sqrt(k[4]), proc.se = sqrt(p$value[4]), max.diff.vcov = max(abs(k[5:7] - p$value[5:7])), warn = substr(paste(unique(p$warnings), collapse = "/"), 1, 40)))
  }
  out
}
np <- function(label, x, resp) {
  f <- file.path(sw, c("np_neg.txt", "np_pos.txt"))
  write.table(x[resp == 0, ], f[1], row.names = FALSE, col.names = FALSE, quote = FALSE)
  write.table(x[resp == 1, ], f[2], row.names = FALSE, col.names = FALSE, quote = FALSE)
  o <- jv("NP", c(f, "col"))
  o <- o[grepl("^roc", o)]
  k <- t(sapply(o, function(z) as.numeric(regmatches(z, gregexpr("-?[0-9]+\\.[0-9]+(E-?[0-9]+)?", z))[[1]])[c(1, 2, 5, 8, 6)], USE.NAMES = FALSE))
  r1 <- roc(resp, x[, 1], levels = 0:1, direction = "<", quiet = TRUE)
  r2 <- roc(resp, x[, 2], levels = 0:1, direction = "<", quiet = TRUE)
  pz <- c(auc(r1), auc(r2), var(r1), var(r2), suppressMessages(cov(r1, r2, method = "delong")))
  pu <- c(var(r1, method = "unbiased"), var(r2, method = "unbiased"))
  data.frame(data = label, missing = sum(is.na(x)), auc1 = pz[1], auc2 = pz[2], zhou.gatsonis.vs.delong = max(abs(k[2, ] - pz)), gallas.vs.unbiased.var = max(abs(k[1, 3:4] - pu)), gallas.cov = k[1, 5], proc.unbiased.cov = suppressMessages(cov(r1, r2, method = "unbiased")), delong.p = suppressMessages(roc.test(r1, r2, method = "delong"))$p.value)
}
F <- NULL
P <- NULL
# 1. LABROC example
l <- gsub("\r", "", readLines(file.path(code, "Example LABROC file.txt")))
st <- grep("\\*", l)
neg <- as.numeric(l[3:(st[1] - 1)])
pos <- as.numeric(l[(st[1] + 1):(st[2] - 1)])
F <- rbind(F, fits("LABROC example", neg, pos))
inp <- file.path(sw, "ex_labroc.in")
writeLines(c("LABROC example", "LARGE", formatC(neg, format = "f", digits = 6), "*", formatC(pos, format = "f", digits = 6), "*"), inp)
o <- suppressWarnings(system2("timeout", c("30", file.path(bin, "labroc4")), stdin = inp, stdout = TRUE, stderr = TRUE))
cat("LABROC4 on the LABROC example:\n")
print(grep("^ +A =|^ +B =|AREA +=|STD DEV OF AREA|PROGRAM|LABROC5|CATEG", o, value = TRUE))
# 2. ROCKIT example (rating data, two modalities, missing values)
l <- gsub("\r", "", readLines(file.path(code, "Example ROCKIT file.txt")))
st <- grep("\\*\\*", l)
rd <- function(i) {
  m <- do.call(rbind, strsplit(trimws(l[i]), "\t"))
  suppressWarnings(matrix(as.numeric(m), ncol = 2))
}
xn <- rd(4:(st[1] - 1))
xp <- rd((st[1] + 1):(st[2] - 1))
x <- rbind(xn, xp)
resp <- rep(0:1, c(nrow(xn), nrow(xp)))
F <- rbind(F, fits("ROCKIT example, Standard", xn[, 1], xp[, 1]), fits("ROCKIT example, Stereo", xn[, 2], xp[, 2]))
P <- rbind(P, np("ROCKIT example", x, resp))
# 3. LABMRMC example (6 readers, 2 modalities)
l <- gsub("\r", "", readLines(file(file.path(code, "Example LABMRMC file.txt"), encoding = "UTF-16LE")))
h <- grep("^[Rr]eader", l)
for (r in seq_along(h)) {
  b <- l[(h[r] + 1):(if (r < length(h)) h[r + 1] - 1 else length(l))]
  b <- b[!grepl("^\"|^Large|^#", b)]
  st <- grep("^\\*", b)
  rd <- function(i) t(sapply(strsplit(b[i], "\t"), function(z) as.numeric(z[1:2])))
  xn <- rd(1:(st[1] - 1))
  xp <- rd((st[1] + 1):(st[2] - 1))
  F <- rbind(F, fits(paste("LABMRMC reader", r, "without CAD"), xn[, 1], xp[, 1]), fits(paste("LABMRMC reader", r, "with CAD"), xn[, 2], xp[, 2]))
  P <- rbind(P, np(paste("LABMRMC reader", r), rbind(xn, xp), rep(0:1, c(nrow(xn), nrow(xp)))))
}
rownames(F) <- NULL
num_cols <- sapply(F, is.numeric)
F[num_cols] <- lapply(F[num_cols], signif, 5)
options(width = 250)
cat("\nParametric fits, ROC-kit library vs pROC\n")
print(F)
cat("\nNonparametric, ROC-kit library vs pROC\n")
P[sapply(P, is.numeric)] <- lapply(P[sapply(P, is.numeric)], signif, 5)
print(P)
# written by the ROC-kit library in the working directory
unlink("fort.1954")
