install.packages("Hmisc")
install.packages("pheatmap")

library(dplyr)
library(tidyr)
library(Hmisc)      
library(pheatmap)   


traits_all <- c("vcmax", "jmax", "a.sat", "gs", "ci.ca", "focal.lma", "Narea.g", "leaf.wt", "root.wt", "stem.wt", "c.cost.n", "total.leaf.area", "plant.wt", "LAR")

dat0 <- main_file2 %>%
  dplyr::select(species, co2.trt, water.trt, nutrient.trt, all_of(traits_all)) %>%
  drop_na()

# species-normalize each trait: divide by species mean (across all treatments)
dat_norm <- dat0 %>%
  group_by(species) %>%
  mutate(across(all_of(traits_all), ~ .x / mean(.x, na.rm=TRUE))) %>%
  ungroup()

dat_norm <- dat0 %>%
  dplyr::group_by(species) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(traits_all),
      ~ .x / mean(.x, na.rm = TRUE)
    )
  ) %>%
  dplyr::ungroup()

# average to the 24 cells (Species × CO2 × Water × Nutrient)
cell_means <- dat_norm %>%
  group_by(species, co2.trt, water.trt, nutrient.trt) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(traits_all), ~ mean(.x, na.rm=TRUE)), .groups="drop")


X <- as.matrix(cell_means %>% dplyr::select(all_of(traits_all)))
X <- X[, apply(X, 2, \(v) all(is.finite(v)) ), drop=FALSE]

rc <- Hmisc::rcorr(X, type = "spearman")
R  <- rc$r
P  <- rc$P
P_adj <- matrix(p.adjust(P, method="BH"), nrow=nrow(P), dimnames=dimnames(P))


trait_order <- c("plant.wt", "total.leaf.area", "leaf.wt", "root.wt", "stem.wt", "a.sat",
                 "Narea.g", "vcmax", "jmax", "LAR", "gs", "c.cost.n", "ci.ca", "focal.lma")

R  <- R[trait_order, trait_order]
P_adj <- P_adj[trait_order, trait_order]
P <- P[trait_order, trait_order]
P_adj <- P_adj[trait_order, trait_order]



thr <- 0.2

# both p and q and asterisk
lab_pq <- matrix("", nrow = nrow(R), ncol = ncol(R), dimnames = dimnames(R))
idx <- upper.tri(R, diag = FALSE) & (P_adj < thr)
lab_pq[idx] <- ifelse(
  P_adj[idx] < 0.05,
  sprintf("p=%.3g\nq=%.3g*", P[idx], P_adj[idx]),
  sprintf("p=%.3g\nq=%.3g",  P[idx], P_adj[idx])
)

# only q
lab_q <- matrix("", nrow = nrow(R), ncol = ncol(R), dimnames = dimnames(R))
idx <- upper.tri(R, diag = FALSE) & (P_adj < thr)
lab_q[idx] <- sprintf("q=%.3f", P_adj[idx])

trait_labels <- c(
  plant.wt        = "Plant dry weight",
  total.leaf.area = "Total leaf area",
  stem.wt         = "Stem dry weight",
  root.wt         = "Root dry weight",
  leaf.wt         = "Leaf dry weight",
  c.cost.n        = "Carbon cost to acquire nitrogen",
  vcmax           = "Vcmax",
  jmax            = "Jmax",
  gs              = "gs",
  Narea.g         = "Narea",
  a.sat           = "Asat",
  ci.ca           = "ci/ca",
  focal.lma       = "focal LMA"
)

rename_dims <- function(M, map) {
  dn <- dimnames(M)
  dn[[1]] <- ifelse(dn[[1]] %in% names(map), map[dn[[1]]], dn[[1]])
  dn[[2]] <- ifelse(dn[[2]] %in% names(map), map[dn[[2]]], dn[[2]])
  dimnames(M) <- dn
  M
}

# apply to the correlation and p-value matrices and to the label matrix you use
R      <- rename_dims(R, trait_labels)
P      <- rename_dims(P, trait_labels)
P_adj  <- rename_dims(P_adj, trait_labels)
lab_pq <- rename_dims(lab_pq, trait_labels)

pheatmap(
  R,
  cluster_rows = FALSE, cluster_cols = FALSE,
  display_numbers = lab_pq, # or lab_q,
  number_color = "black",
  breaks = seq(-1,1,length=101),
  color = colorRampPalette(c("#3b4cc0","white","#b40426"))(100),
  border_color = NA, 
  main = "Trait–trait correlations (species-normalized)\nValues show for q < 0.2"
)



pdf(
  file = "Trait_trait_correlation.pdf",
  width = 14, height = 10
)


pheatmap(
  R,
  cluster_rows = FALSE, cluster_cols = FALSE,
  display_numbers = lab_pq,
  number_color = "black",
  breaks = seq(-1, 1, length = 101),
  color = colorRampPalette(c("#3b4cc0","white","#b40426"))(100),
  border_color = NA,
  main = "Trait-trait correlations (species-normalized)\nValues shown for q < 0.2"
)
dev.off()
