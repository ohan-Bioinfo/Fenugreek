# 37 — Population-genetic summary on the strict SNP set (geno Iter-3; 25 accessions, 3,474 SNPs)
#
# Diversity (Ho, He, Fis, % polymorphic) by region and by K=2 lineage, Weir & Cockerham FST
# (pairwise, bootstrap 95 % CI), AMOVA (poppr, individuals as units: within = FALSE, appropriate for
# inbred lines), DAPC find.clusters BIC for K, and a bootstrapped NJ tree (Provesti distance).
# Input : 03_Population_Genetics/Iter-3/popgen/strict.raw  (plink --recode A of 02_QC_Filtering/Iter-3)
#         03_Population_Genetics/Iter-3/admixture/fenugreek_admixture.2.Q, METADATA_CLEANED.csv
# Output: 03_Population_Genetics/Iter-3/popgen/*.csv, nj_bootstrap.nwk
# Env   : conda run -n r-main Rscript scripts/37_popgen_strict_geno3.R
suppressPackageStartupMessages({library(adegenet); library(hierfstat); library(poppr); library(ape)})
set.seed(20261127)
BASE <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
PG <- file.path(BASE, "03_Population_Genetics", "Iter-3"); O <- file.path(PG, "popgen")
nthreads <- 55

raw <- read.table(file.path(O, "strict.raw"), header = TRUE, check.names = FALSE)
X <- as.matrix(raw[, -(1:6)]); rownames(X) <- raw$IID
# additive 0/1/2 -> two-allele genotype strings for genind
gt <- apply(X, 2, function(v) ifelse(is.na(v), NA, c("11", "12", "22")[v + 1]))
rownames(gt) <- raw$IID
gi <- df2genind(gt, ncode = 1, ind.names = raw$IID, ploidy = 2, NA.char = NA)

meta <- read.csv(file.path(BASE, "METADATA_CLEANED.csv"), check.names = FALSE)
reg <- setNames(meta$Region, meta$Accession)[indNames(gi)]
fam <- read.table(file.path(PG, "admixture", "fenugreek_admixture.fam"))$V2
q <- setNames(read.table(file.path(PG, "admixture", "fenugreek_admixture.2.Q"))$V1, fam)[indNames(gi)]
# orient so that "L2" is the lineage holding the Egyptian checks (Giza-1 = Fen20)
if (q["Fen20"] < 0.5) q <- 1 - q
lin <- ifelse(q >= 0.8, "L2", ifelse(q <= 0.2, "L1", "admixed"))
strata(gi) <- data.frame(Region = reg, Lineage = lin)
write.csv(data.frame(Accession = indNames(gi), Region = reg, Q_L2 = round(q, 3), Lineage = lin),
          file.path(O, "lineage_assignment.csv"), row.names = FALSE)

# ---- diversity by group ------------------------------------------------------
# whole collection as one population (overall stats must not depend on the grouping)
pop(gi) <- factor(rep("All", nInd(gi))); bsa <- basic.stats(genind2hierfstat(gi))
all_row <- data.frame(group = "All", n = nInd(gi), pct_polymorphic = 100,
                      Ho = round(bsa$overall["Ho"], 4), He = round(bsa$overall["Hs"], 4), Fis = round(bsa$overall["Fis"], 3))
div_by <- function(f) {
  pop(gi) <- f
  bs <- basic.stats(genind2hierfstat(gi))
  res <- lapply(levels(pop(gi)), function(g) {
    sub <- gi[pop(gi) == g]
    a <- X[indNames(sub), , drop = FALSE]
    poly <- mean(apply(a, 2, function(v) { v <- v[!is.na(v)]; length(v) > 0 && length(unique(v)) > 1 }))
    data.frame(group = g, n = nInd(sub), pct_polymorphic = round(100 * poly, 1),
               Ho = round(mean(bs$Ho[, g], na.rm = TRUE), 4), He = round(mean(bs$Hs[, g], na.rm = TRUE), 4),
               Fis = round(mean(bs$Fis[, g], na.rm = TRUE), 3))
  })
  rbind(do.call(rbind, res),
        all_row)
}
d1 <- cbind(grouping = "Region", div_by(factor(reg)))
d2 <- cbind(grouping = "Lineage", div_by(factor(lin)))
write.csv(rbind(d1, d2), file.path(O, "diversity_by_group.csv"), row.names = FALSE)
print(rbind(d1, d2))

# ---- FST ----------------------------------------------------------------------
fst_pair <- function(f, keep) {
  sub <- gi[f %in% keep]; pop(sub) <- factor(f[f %in% keep])
  h <- genind2hierfstat(sub)
  w <- pairwise.WCfst(h)
  b <- boot.ppfst(h, nboot = 1000, quant = c(0.025, 0.975))
  out <- list()
  lv <- levels(pop(sub))
  for (i in seq_along(lv)) for (j in seq_along(lv)) if (i < j)
    out[[length(out) + 1]] <- data.frame(pop1 = lv[i], pop2 = lv[j], n1 = sum(pop(sub) == lv[i]),
      n2 = sum(pop(sub) == lv[j]), WC_FST = round(w[i, j], 4),
      CI_low = round(b$ll[i, j], 4), CI_high = round(b$ul[i, j], 4))
  do.call(rbind, out)
}
f_reg <- fst_pair(reg, c("Saudi-Central", "Saudi-South", "Saudi-East", "Foreign"))
f_lin <- fst_pair(lin, c("L1", "L2"))
fst <- rbind(cbind(grouping = "Region", f_reg), cbind(grouping = "Lineage", f_lin))
write.csv(fst, file.path(O, "pairwise_WC_FST.csv"), row.names = FALSE); print(fst)

# ---- AMOVA (individuals as units; inbred lines) ---------------------------------
am <- list()
for (fm in c("Region", "Lineage")) {
  keep <- if (fm == "Region") reg != "Unknown" else lin != "admixed"
  sub <- gi[keep]
  a <- poppr.amova(sub, as.formula(paste0("~", fm)), within = FALSE, threads = nthreads, quiet = TRUE)
  t <- randtest(a, nrepet = 9999)
  am[[fm]] <- data.frame(strata = fm, n = nInd(sub), source = rownames(a$componentsofcovariance),
                         sigma = round(a$componentsofcovariance$Sigma, 4),
                         pct_variation = round(a$componentsofcovariance$`%`, 2),
                         phi = c(round(a$statphi$Phi[1], 4), NA, NA)[seq_len(nrow(a$componentsofcovariance))],
                         p = c(t$pvalue[1], NA, NA)[seq_len(nrow(a$componentsofcovariance))])
}
amova <- do.call(rbind, am); write.csv(amova, file.path(O, "amova.csv"), row.names = FALSE); print(amova)

# ---- DAPC find.clusters BIC ------------------------------------------------------
Xi <- tab(gi, NA.method = "mean")
fc <- find.clusters(Xi, n.pca = 20, max.n.clust = 10, choose.n.clust = FALSE, criterion = "min", n.iter = 1e5, n.start = 50)
bic <- data.frame(K = as.integer(sub("K=", "", names(fc$Kstat))), BIC = round(as.numeric(fc$Kstat), 3))
write.csv(bic, file.path(O, "dapc_findclusters_BIC.csv"), row.names = FALSE); print(bic)
fc2 <- find.clusters(Xi, n.pca = 20, n.clust = 2, n.iter = 1e5, n.start = 50)
tab2 <- table(DAPC_K2 = fc2$grp[indNames(gi)], ADMIXTURE_lineage = lin); print(tab2)
write.csv(as.data.frame(tab2), file.path(O, "dapc_K2_vs_admixture_lineage.csv"), row.names = FALSE)

# ---- bootstrapped NJ tree (Provesti distance) -------------------------------------
tr <- aboot(gi, dist = provesti.dist, sample = 1000, tree = "nj", cutoff = 0, showtree = FALSE, quiet = TRUE)
write.tree(tr, file.path(O, "nj_bootstrap.nwk"))
cat("\nWrote outputs to", O, "\n")
