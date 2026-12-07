install.packages("tidyverse")

library(tidyverse)
library(matrixStats)
library(writexl)

phastcon_info <- read.table('phastcon_Scores/chr1.phastCons100way.wigFix',fill=TRUE,header=F)

start_locations <_ which(phastcon_info$V3=='start=',arr.ind = TRUE)