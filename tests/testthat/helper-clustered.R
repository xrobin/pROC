# The ratings of two readers of the left and right carotid arteries of 36
# patients: Obuchowski (1997), Table 3 (p. 574). Seven units were not rated.
mra <- local({
  unit <- function(disease, reader1, reader2) data.frame(disease, reader1, reader2)
  left <- rbind(
    unit(1, c(87, 88, 100, 65, 97, 100), c(87, 94, 100, 61, 97, 99)),
    unit(1, c(77, 94, 89, 95, 95, 100), c(77, 89, 92, 91, 95, 100)),
    unit(0, c(NA, 70, 26, 0, 6, 76, 44, 73, NA, 58, -2), c(NA, 73, 27, 8, 23, 79, 55, 67, NA, 60, -2)),
    unit(0, c(-3, 47, -16, 5, -6, 37, 42, 55, 4, 49, NA, 2, -48), c(-14, -3, 17, -22, -52, 38, 40, 23, -87, 24, NA, -15, -78))
  )
  right <- rbind(
    unit(1, c(79, 95, 68, 89, 100, 89), c(83, 93, 79, 91, 100, 88)),
    unit(0, c(NA, 45, -11, 30, 10, 19), c(NA, 44, -17, 14, -122, -3)),
    unit(1, c(75, 70, 86, 65, 100, 96, 100, 97, 85, 100, 100), c(75, 81, 93, 70, 100, 95, 100, 94, 86, 99, 100)),
    unit(0, c(0, -94, 75, -1, NA, 47, 4, 55, -13, 35, 53, NA, NA), c(-11, -90, 85, -14, NA, 35, 6, 45, -65, 9, 66, NA, NA))
  )
  data <- cbind(patient = rep(1:36, 2), rbind(left, right))
  data[!is.na(data$reader1), ]
})

c.reader1 <- clustered_roc(mra$disease, mra$reader1, mra$patient, quiet = TRUE)
c.reader2 <- clustered_roc(mra$disease, mra$reader2, mra$patient, quiet = TRUE)
c.reader1.percent <- clustered_roc(mra$disease, mra$reader1, mra$patient, percent = TRUE, quiet = TRUE)

# aSAH as if each patient had three observations, and smoothed
c.s100b <- clustered_roc(aSAH$outcome, aSAH$s100b, rep(1:38, 3)[1:113], quiet = TRUE)
c.ndka <- clustered_roc(aSAH$outcome, aSAH$ndka, rep(1:38, 3)[1:113], quiet = TRUE)
c.s100b.smooth <- smooth(c.s100b)
c.ndka.smooth <- smooth(c.ndka)
