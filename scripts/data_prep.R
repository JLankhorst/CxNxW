UWAdata_merged <- read_csv("~/Jarrah exp/Data/UWAdata_merged.csv")
rye <- subset(UWAdata_merged, Species == "Ryegrass")
Jarrah <- subset(UWAdata_merged, Species == "Jarrah")
Acacia <- subset(UWAdata_merged, Species == "Acacia")

find_outliers <- function(x) {
  q <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
  iqr <- q[2] - q[1]
  which(x < q[1] - 1.5*iqr | x > q[2] + 1.5*iqr)
}

o_dw  <- find_outliers(rye$TotDW)
o_vc  <- find_outliers(rye$Vcmax)

o_dw
o_vc

traits <- rye[, c("StemDW",  "LeafDW", "d13c.focal","TotDW", "Vcmax", "Jmax", "LMA","Cit", "TotLA", "Anet", "n.focal", "n.stem", "n.root")]  # adjust names

Z <- scale(traits)
row_dist <- sqrt(rowSums(Z^2, na.rm = TRUE))

plot(row_dist, ylab = "Multivariate distance", main = "Ryegrass outlier check")
abline(h = quantile(row_dist, 0.99, na.rm=TRUE), col = "red")
which(row_dist > quantile(row_dist, 0.99, na.rm=TRUE))

which(row_dist > quantile(row_dist, 0.99, na.rm=TRUE))



traits <- Jarrah[, c("StemDW", "RootDW","LeafDW", "d13c.focal","TotDW", "Vcmax", "Jmax", "LMA","Cit", "TotLA", "Anet", "n.focal", "n.stem", "n.root")]  # adjust names

Z <- scale(traits)
row_dist <- sqrt(rowSums(Z^2, na.rm = TRUE))

plot(row_dist, ylab = "Multivariate distance", main = "Jarrah outlier check")
abline(h = quantile(row_dist, 0.99, na.rm=TRUE), col = "red")
which(row_dist > quantile(row_dist, 0.99, na.rm=TRUE))

which(row_dist > quantile(row_dist, 0.99, na.rm=TRUE))



traits <- Acacia[, c("StemDW", "RootDW","LeafDW", "d13c.focal","TotDW", "Vcmax", "Jmax", "LMA","Cit", "TotLA", "Anet", "n.focal", "n.stem", "n.root")]  # adjust names

Z <- scale(traits)
row_dist <- sqrt(rowSums(Z^2, na.rm = TRUE))

plot(row_dist, ylab = "Multivariate distance", main = "Acacia outlier check")
abline(h = quantile(row_dist, 0.99, na.rm=TRUE), col = "red")
which(row_dist > quantile(row_dist, 0.99, na.rm=TRUE))

which(row_dist > quantile(row_dist, 0.99, na.rm=TRUE))


# Remove the row with ID == "AcHWw4R"
UWAdata_merged2 <- UWAdata_merged[UWAdata_merged$ID != "AcHWw4R", ]

# Set RootDW to NA for ID == "HcHWw3R"
UWAdata_merged2$RootDW[UWAdata_merged2$ID == "HcHWw3R"] <- NA




UWAdata_merged2



