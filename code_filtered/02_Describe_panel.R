rm(list=ls());gc()
#library(vcfR)
#library(ggplot2)
#install.packages("~/Downloads/rutilstimflutre-0.170.0.tar.gz")
#library(rutilstimflutre)
#library(ASRgenomics)
#devtools::install_github('deruncie/GridLMM')
#library(GridLMM)
library(data.table)
#library(matrixStats)
#library(performance)
#library(lme4)
#library(AGHmatrix)
#library(qqman)

load('RData/Preparatory_GLMM_noLarge.RData')

pdf("plots/noLarge_panel_diagnostics.pdf")
## Create the population ID
population = tstrsplit(row.names(GRM_sub),"L")[[1]]
population[population==""]=paste0("L",tstrsplit(row.names(GRM_sub),"L")[[2]])[population==""]
population[population=="S"]="SL3"

population=as.factor(population)
levels(population)

## Do a PCA of the GRM matrix - with the HPD regions
pca.Matrix <- prcomp(GRM_sub)

barplot(pca.Matrix$sdev)
vect_color=c("black",rep("cornflowerblue",6),rep("darkgreen",3),rep("firebrick3",4),"yellow","magenta",rep("orange",3))
pdf("plots/noLarge_PCA_relationship_matrix.pdf")
plot(pca.Matrix$rotation[,1],pca.Matrix$rotation[,2],pch=16,col=vect_color[as.numeric(as.factor(population))],xlab="PCA axis 1 - GRM matrix",ylab="PCA axis 2 - GRM matrix",
     las=1,bty="n",ylim=c(-.1,0.08))
legend(.02,-0.07,col=c('black',"cornflowerblue","darkgreen","firebrick3","yellow","orange"),c("A6140","CA","GA","GT/GM","LR3","SMR"),pch=16,
       ncol=3)
dev.off()

## What if we remove LR/SMR lines ?

GRM_sub2 = GRM_sub[!population%in%c("SMR24","SMR25","SMR40","LR3"),!population%in%c("SMR24","SMR25","SMR40","LR3")]
population2=population[!population%in%c("SMR24","SMR25","SMR40","LR3")]

pca.Matrix2 <- prcomp(GRM_sub2)
barplot(pca.Matrix2$sdev)
vect_color=c("black",rep("cornflowerblue",6),rep("darkgreen",3),rep("firebrick3",4),"yellow","magenta",rep("orange",3))
pdf("plots/noLarge_PCA_relationship_matrix_noLR_SMR.pdf")
plot(pca.Matrix2$rotation[,1],pca.Matrix2$rotation[,2],pch=16,col=vect_color[as.numeric(as.factor(population2))],xlab="PCA axis 1 - GRM matrix",ylab="PCA axis 2 - GRM matrix",
     las=1,bty="n")
abline(a=0.014,b=-.7)
legend(.02,-0.07,col=c('black',"cornflowerblue","darkgreen","firebrick3","yellow","orange"),c("A6140","CA","GA","GT/GM","LR3","SMR"),pch=16,
       ncol=3)
dev.off()

### There are two groups.. that is surprising
x=pca.Matrix2$rotation[,1]
y=pca.Matrix2$rotation[,2]

lines_gp1 <- y>(0.014-0.7*x)
lines_gp2 <- y<(0.014-0.7*x)

plot(pca.Matrix2$rotation[,1],pca.Matrix2$rotation[,2],pch=16,col=c("black","red")[as.numeric(as.factor(lines_gp1))],xlab="PCA axis 1 - GRM matrix",ylab="PCA axis 2 - GRM matrix",
     las=1,bty="n")

id_l1 = colnames(GRM_sub2)[lines_gp1]
id_l2 = colnames(GRM_sub2)[lines_gp2]

geno_mat_l1 = genotype_matrix[rownames(genotype_matrix)%in%id_l1,]
geno_mat_l2 = genotype_matrix[rownames(genotype_matrix)%in%id_l2,]

geno_l1 <- colMeans(geno_mat_l1,na.rm=TRUE)
geno_l2 <- colMeans(geno_mat_l2,na.rm=TRUE)

plot(geno_l1,geno_l2,pch=16)


# ============================================================
# Genome-wide differentiation between two PCA-defined groups
# ============================================================

# Line identifiers in each group
id_l1 <- colnames(GRM_sub2)[lines_gp1]
id_l2 <- colnames(GRM_sub2)[lines_gp2]

# Match group membership to genotype matrix rows
i1 <- match(id_l1, rownames(genotype_matrix))
i2 <- match(id_l2, rownames(genotype_matrix))

stopifnot(
  !anyNA(i1),
  !anyNA(i2),
  length(intersect(id_l1, id_l2)) == 0
)

cat("Group 1:", length(i1), "lines\n")
cat("Group 2:", length(i2), "lines\n")

# Genotype matrix:
# rows = lines
# columns = SNPs
# values = alternative-allele dosage (0 to 2)

# Analyse SNPs in chunks to limit memory consumption
chunk_size <- 2000
n_snp <- ncol(genotype_matrix)

chunks <- split(
  seq_len(n_snp),
  ceiling(seq_len(n_snp) / chunk_size)
)

scan_list <- vector("list", length(chunks))

for (k in seq_along(chunks)) {
  
  j <- chunks[[k]]
  
  g1 <- genotype_matrix[i1, j, drop = FALSE]
  g2 <- genotype_matrix[i2, j, drop = FALSE]
  
  # Valid genotype observations
  ok1 <- is.finite(g1)
  ok2 <- is.finite(g2)
  
  n1 <- colSums(ok1)
  n2 <- colSums(ok2)
  n <- n1 + n2
  
  # Replace missing values temporarily for summation
  g1[!ok1] <- 0
  g2[!ok2] <- 0
  
  s1 <- colSums(g1)
  s2 <- colSums(g2)
  
  ss1 <- colSums(g1^2)
  ss2 <- colSums(g2^2)
  
  # Group means and allele frequencies
  m1 <- s1 / pmax(n1, 1)
  m2 <- s2 / pmax(n2, 1)
  
  p1 <- m1 / 2
  p2 <- m2 / 2
  
  delta_p <- p2 - p1
  
  # Pooled sample variance under the null
  SS <- ss1 + ss2 - (s1 + s2)^2 / pmax(n, 1)
  V <- pmax(SS / pmax(n - 1, 1), 0)
  
  # Pooled minor allele frequency
  pbar <- (s1 + s2) / (2 * pmax(n, 1))
  maf <- pmin(pbar, 1 - pbar)
  
  # Basic quality filters
  valid <- n1 >= 10 &
    n2 >= 10 &
    maf >= 0.01 &
    V > 0
  
  stat <- rep(NA_real_, length(j))
  pval <- rep(NA_real_, length(j))
  
  stat[valid] <- (m2[valid] - m1[valid])^2 /
    (V[valid] * (1/n1[valid] + 1/n2[valid]))
  
  pval[valid] <- pchisq(
    stat[valid],
    df = 1,
    lower.tail = FALSE
  )
  
  scan_list[[k]] <- data.frame(
    SNP = colnames(genotype_matrix)[j],
    n1 = n1,
    n2 = n2,
    freq1 = p1,
    freq2 = p2,
    delta_freq = delta_p,
    MAF = maf,
    statistic = stat,
    pvalue = pval
  )
  
  if (k %% 20 == 0) {
    cat("Processed", k, "/", length(chunks),
        "chunks\n")
  }
}

scan <- do.call(rbind, scan_list)
rownames(scan) <- NULL

# Position extraction from SNP IDs of form CHR_POSITION
scan$CHR <- sub("_.*$", "", scan$SNP)
scan$BP <- suppressWarnings(as.numeric(
  sub("^[^_]+_([0-9]+).*$", "\\1", scan$SNP)
))

# Number of tested SNPs
cat("Tested SNPs:", sum(is.finite(scan$pvalue)), "\n")

# Summarize strongest differences
top <- scan[order(scan$pvalue, na.last = TRUE), ]
head(top, 20)

# Export
write.table(
  scan,
  "output/noLarge_PCA_groups_genome_scan.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## Now the manhattan plot

library(ggplot2)

# C. elegans chromosome order
chr_order <- c("I", "II", "III", "IV", "V", "X")

# Keep mapped nuclear SNPs with valid test results
dplot <- subset(
  scan,
  CHR %in% chr_order &
    is.finite(BP) &
    is.finite(pvalue)
)

dplot$CHR <- factor(dplot$CHR, levels = chr_order)

# Chromosome lengths and cumulative coordinates
chr_info <- aggregate(BP ~ CHR, data = dplot, FUN = max)
chr_info <- chr_info[
  order(match(chr_info$CHR, chr_order)),
]

chr_info$offset <- c(
  0,
  head(cumsum(chr_info$BP), -1)
)

chr_info$center <- chr_info$offset +
  chr_info$BP / 2

dplot$chr_index <- match(dplot$CHR, chr_info$CHR)
dplot$BPcum <- dplot$BP +
  chr_info$offset[dplot$chr_index]

dplot$logP <- -log10(
  pmax(dplot$pvalue, .Machine$double.xmin)
)

# ------------------------------------------------------------
# A. Manhattan plot: genotype differentiation
# ------------------------------------------------------------

p1 <- ggplot(
  dplot,
  aes(
    x = BPcum,
    y = logP,
    color = factor(chr_index %% 2)
  )
) +
  geom_point(size = 0.35, alpha = 0.7) +
  scale_color_manual(
    values = c("grey30", "steelblue"),
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = chr_info$center,
    labels = as.character(chr_info$CHR)
  ) +
  labs(
    x = "Chromosome",
    y = expression(-log[10](italic(P))),
    title = "Genomic differentiation between PCA groups"
  ) +
  theme_classic(base_size = 12)

print(p1)

ggsave(
  "plots/noLarge_PCA_groups_Manhattan.pdf",
  p1, width = 12, height = 5
)

# ------------------------------------------------------------
# B. Allele-frequency differences
# ------------------------------------------------------------

p2 <- ggplot(
  dplot,
  aes(
    x = BPcum,
    y = abs(delta_freq),
    color = factor(chr_index %% 2)
  )
) +
  geom_point(size = 0.35, alpha = 0.7) +
  scale_color_manual(
    values = c("grey30", "steelblue"),
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = chr_info$center,
    labels = as.character(chr_info$CHR)
  ) +
  labs(
    x = "Chromosome",
    y = "Absolute allele-frequency difference",
    title = "Allele-frequency differentiation"
  ) +
  theme_classic(base_size = 12)

print(p2)

ggsave(
  "plots/noLarge_PCA_groups_frequency_difference.pdf",
  p2, width = 12, height = 5
)




dev.off()
