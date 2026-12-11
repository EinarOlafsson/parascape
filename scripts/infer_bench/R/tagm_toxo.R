# Ledger 136, literature-review item 6: the TAGM-MCMC posteriors (Crook et al. 2018) of the Barylyuk 2020
# T. gondii hyperLOPIT map, as published with the data (pRolocdata Barylyuk2020ToxoLopit, feature data
# tagm.mcmc.joint.* and tagm.mcmc.outlier -- the authors' own MCMC run, so it is read, not refitted).
# Env: ml136-proloc (envs/ml136-proloc.yml).      Rscript scripts/infer_bench/R/tagm_toxo.R OUT_CSV
suppressMessages({library(pRoloc); library(pRolocdata)})
out <- commandArgs(trailingOnly = TRUE)[1]
data(Barylyuk2020ToxoLopit)
x <- Barylyuk2020ToxoLopit
f <- fData(x)
joint <- grep("^tagm\\.mcmc\\.joint\\.", colnames(f), value = TRUE)
df <- data.frame(protein = featureNames(x), accession = as.character(f$Accession),
                 description = as.character(f$Description), marker = as.character(f$markers),
                 allocation = as.character(f$tagm.mcmc.allocation), probability = f$tagm.mcmc.probability,
                 outlier = f$tagm.mcmc.outlier, check.names = FALSE)
for (j in joint) df[[sub("^tagm\\.mcmc\\.joint\\.", "tagm:", j)]] <- f[[j]]
write.csv(df, out, row.names = FALSE)
cat("proteins", nrow(df), "niches", length(joint), "\n")
