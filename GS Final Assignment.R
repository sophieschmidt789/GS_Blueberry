
#####---------------------------------------------------------------------------
### 1. Loading the datasets and creating G Matrix
#####---------------------------------------------------------------------------

library(data.table)
library(AGHmatrix)
library(superheat)
library(ggfortify)

# 1. Working directory
setwd("C:/Users/lidys/UFL Dropbox/Lidysce Mata Cantarero/Lidysce - Heat Tolerance/Lidysce/Classes/HOS6236 - Molecular Marker Assisted Plant Breeding/Genomic Selection")

# 2. Phenotypes
Phenotypes <- fread("phenotype_filtered.tsv", sep = "\t", header = TRUE, data.table = FALSE)
plot(Phenotypes$V4)

# 3. SNPs and map
markers <- fread("geno_assignment_final.csv")   # fread also reads CSV

# Map = first 3 columns
map <- markers[, 1:3]
fwrite(map, "map_new.txt", sep = "\t")

# Keep marker + genotype columns (drop chr, pos)
dt <- as.data.table(markers)
dt <- dt[, -c(2, 3)]               # cols: marker, UFF_...

# Long → wide: rows = Taxa, cols = markers
dt_long <- melt(
  dt,
  id.vars      = "marker",
  variable.name = "Taxa",
  value.name    = "Genotype"
)

dt_wide <- dcast(
  dt_long,
  Taxa ~ marker,
  value.var = "Genotype",
  fill      = NA
)

# Keep only genotypes that have phenotypes
markers_filtered <- dt_wide[Taxa %in% Phenotypes$Taxa]

#####---------------------------------------------------------------------------
### 2. NA handling, marker filtering, subsetting 5000 markers
#####---------------------------------------------------------------------------

# Extract genotype matrix (no Taxa column)
geno_ids <- markers_filtered$Taxa
geno     <- as.matrix(markers_filtered[, -1, with = FALSE])

# 2.1 Drop markers with too much missing data (> 20%)
na_frac <- colMeans(is.na(geno))
geno    <- geno[, na_frac <= 0.20, drop = FALSE]

# 2.2 Mean imputation per marker (vectorized)
marker_means <- colMeans(geno, na.rm = TRUE)
na_idx       <- which(is.na(geno), arr.ind = TRUE)
geno[na_idx] <- marker_means[na_idx[, 2]]

# 2.3 Randomly select up to 5000 markers
set.seed(123)
nMarkers   <- 5000
sel_cols   <- sample(ncol(geno), nMarkers)
Mrk        <- geno[, sel_cols, drop = FALSE]
storage.mode(Mrk) <- "numeric"

# 2.4 Align genotype matrix to phenotype order
rownames(Mrk) <- geno_ids
Mrk_G <- Mrk[Phenotypes$Taxa, , drop = FALSE]
Mrk_G <- round(Mrk_G)

# There should be no NAs, but we just in case
all_na <- apply(Mrk_G, 1, function(x) all(is.na(x)))
if (any(all_na)) {
  Mrk_G     <- Mrk_G[!all_na, , drop = FALSE]
  Phenotypes <- Phenotypes[!all_na, , drop = FALSE]
}

#####---------------------------------------------------------------------------
### 3. Build G matrix (VanRaden) and PCA
#####---------------------------------------------------------------------------

GMat <- AGHmatrix::Gmatrix(
  SNPmatrix      = Mrk_G,
  maf            = 0.05,
  thresh.missing = 0.8,
  method         = "VanRaden",
  missingValue   = NA
)

# Quick checks
GMat[1:10, 1:5]
superheat::superheat(GMat)

# PCA on G matrix
pca_result <- prcomp(GMat, scale. = TRUE)

autoplot(pca_result,
         geom  = "point",
         shape = 20,
         size  = 3)

#####---------------------------------------------------------------------------
#### 4. Model 1: GBLUP
#####---------------------------------------------------------------------------

###----------- Linear predictor for BGLR
ETAGBLUP = list(A = list(K = GMat,         # K (relationship matrix)
                    model = 'RKHS'))  # Specify the model

###----------- Phenotypic data
Y = as.matrix(Phenotypes[,5])

###-----------  Model for trait 1
fmGBLUP = BGLR(y=Y,              # Phenotypic data
               ETA=ETAGBLUP,          # Model ETA
               nIter=10000,       # Number of iterations for the model
               burnIn=1000,       # Burnin iterations
               thin=5,           # Sampling throughout iterations
               verbose = FALSE)


# Estimated breeding values (Genotypic effect)
plot(fmGBLUP$ETA[[1]]$u, col=4, cex=.5, type='o', main='GBLUP')

# Predicted vs observed
plot(fmGBLUP$ETA[[1]]$u, Y)
cor(fmGBLUP$ETA[[1]]$u, Y)


#####---------------------------------------------------------------------------
#### 5. Model 2 - rrBLUP model 
#####---------------------------------------------------------------------------

# We already have Mrk_G aligned to Phenotypes$Taxa
# Use it as the base for marker models (BRR/BayesB)
Mrk_G
sum(is.na(Mrk_G)) ##  MUST be 0 NAs

###----------- Linear predictor 
ETArrBLUP = list(A = list(X = Mrk_G,   # change from K (relationship matrix) to X (Markers) in ETA
                    model = 'BRR'))  # Specify the model

###----------- Phenotypic data
Y = as.matrix(Phenotypes[,5])

###----------- Model for trait 1
fmrrBLUP = BGLR(y=Y,             # Phenotypic data
                ETA=ETArrBLUP,          # Model ETA
                nIter=10000,       # Number of iterations for the model
                burnIn=1000,       # Burnin iterations
                thin=5,           # Sampling throughout iterations
                verbose = FALSE)

# Estimated effect values (SNP effect)
plot(fmrrBLUP$ETA[[1]]$b, col=4, cex=.5, type='o', main='rrBLUP')

#####---------------------------------------------------------------------------
##### 6. RRBLUP vs BayesB
#####---------------------------------------------------------------------------

###----------- Phenotypic data
Y = as.matrix(Phenotypes[,5])

###-----------  Model for trait 1
fmBB <- BGLR(y=Y,            # Phenotypic data
             ETA=list(list(X=Mrk_G, model='BayesB')),          # Model ETA
             nIter=10000,       # Number of iterations for the model
             burnIn=1000,       # Burnin iterations
             thin=5,
             verbose = FALSE)           # Sampling throughout iterations


###-----------  Model for trait 1
fmBRR <- BGLR(y=Y,            # Phenotypic data
              ETA=list(list(X=Mrk_G, model='BRR')),          # Model ETA
              nIter=10000,       # Number of iterations for the model
              burnIn=1000,       # Burnin iterations
              thin=5,
              verbose = FALSE)           # Sampling throughout iterations


# Plotting the effects
BayesB_rrBLUP = data.frame("effect_BayesB" = fmBB$ETA[[1]]$b,
                           "effect_rrBLUP" = fmBRR$ETA[[1]]$b)

ggplot(BayesB_rrBLUP, aes(x = effect_BayesB, y = effect_rrBLUP))+
  geom_point()

#####---------------------------------------------------------------------------
##### 7. Cross-validation number 1 or CV1
#####---------------------------------------------------------------------------

nFolds <- 5

# Use same aligned phenotypes as above, as numeric vector
y <- as.numeric(Phenotypes[,5])
n <- length(y)

# Sanity check: dimensions must match
if (n != nrow(GMat) || n != nrow(Mrk_G)) {
  stop("Dimension mismatch: y, GMat, and Mrk_imp must have same number of individuals.")
}

# Empty vectors for predictions
yHat_GBLUP <- yHat_BRR <- yHat_BB <- rep(NA_real_, n)

# Balanced folds
set.seed(928761)
folds <- sample(rep(1:nFolds, length.out = n))
table(folds)   # optional check

for (i in 1:nFolds) {
  tst <- which(folds == i)
  yNA <- y
  yNA[tst] <- NA
  
  ## --- GBLUP (K = GMat) ---
  fm_G <- BGLR(
    y      = yNA,
    ETA    = list(list(K = GMat, model = 'RKHS')),
    nIter  = 10000,
    burnIn = 1000,
    thin   = 5,
    verbose = FALSE
  )
  yHat_GBLUP[tst] <- fm_G$yHat[tst]
  
  ## --- rrBLUP / BRR (X = Mrk_imp) ---
  fm_R <- BGLR(
    y      = yNA,
    ETA    = list(list(X = Mrk_G, model = 'BRR')),
    nIter  = 10000,
    burnIn = 1000,
    thin   = 5,
    verbose = FALSE
  )
  yHat_BRR[tst] <- fm_R$yHat[tst]
  
  ## --- BayesB (X = Mrk_imp) ---
  fm_B <- BGLR(
    y      = yNA,
    ETA    = list(list(X = Mrk_G, model = 'BayesB')),
    nIter  = 10000,
    burnIn = 1000,
    thin   = 5,
    verbose = FALSE
  )
  yHat_BB[tst] <- fm_B$yHat[tst]
}

# Helper to compute Cor and RMSE
acc_fun <- function(pred, y) {
  ok <- !is.na(pred)
  data.frame(
    Cor  = cor(pred[ok], y[ok]),
    rmse = sqrt(mean((pred[ok] - y[ok])^2))
  )
}

# Build summary table
pred <- rbind(
  cbind(Model = "GBLUP", acc_fun(yHat_GBLUP, y)),
  cbind(Model = "BRR",   acc_fun(yHat_BRR,   y)),
  cbind(Model = "BayesB",acc_fun(yHat_BB,    y))
)

pred

#heritability 
#gblup
sigma_g  <- mean(fm_G$ETA[[1]]$varU)
sigma_e  <- mean(fm_G$varE)
heritability1 <- sigma_g / (sigma_g + sigma_e)

#rrblup
sigma_g  <- mean(fm_R$ETA[[1]]$varB)
sigma_e  <- mean(fm_R$varE)
heritability2 <- sigma_g / (sigma_g + sigma_e) #Small

#BayesB
sigma_g  <- mean(fm_B$ETA[[1]]$varB)
sigma_e  <- mean(fm_B$varE)
heritability3 <- sigma_g / (sigma_g + sigma_e) #Small
