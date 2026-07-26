# portable working directory (this script's own folder) ----
local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(file_arg) == 1) {
    setwd(dirname(normalizePath(file_arg)))
  } else if (interactive() &&
             requireNamespace("rstudioapi", quietly = TRUE) &&
             rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
})

library(tidyverse)
library(related)
library(ggplot2)


# data input ----
temp <- read.csv("old_and_new_loci_genotype.csv", header = T, stringsAsFactors = FALSE)
str(temp)

# create pairwise relatedness tables ----
# select sample of focus bats (the ones we want pairwise relatedness for)
study_bats <- temp %>%
  filter(in_kinship_study == T) %>%
  arrange(ID) %>%
  select(-one_of(c("in_kinship_study","group", "captive_born","DNA.Isolation.number.")))

study_bats <- readgenotypedata(study_bats)

# allele frequencies derived from the analyzed set itself ----
# Every allele in the genotypes therefore has a frequency, for any sample size.
allele_freqs <- study_bats$freqs

# calculate pairwise relatedness for the focal bats
# the genotype data are stored in .$gdata, allele frequencies are in .$freqs
relatedness_full <- coancestry(study_bats$gdata, allele.freqs = allele_freqs,
                               dyadml =1,
                               trioml = 1,
                               wang = 1,
                               lynchli = 1,
                               lynchrd =1,
                               ritland = 1,
                               quellergt = 1)

str(relatedness_full$relatedness)

# get data into format for later analysis
rel_est <- relatedness_full$relatedness %>%
  mutate(dyad = paste(ind1.id,ind2.id, sep="_")) %>%
  select(-one_of(c("pair.no","group"))) %>%
  select("ind1.id", "ind2.id", "dyad", "trioml", "wang", "lynchli", "lynchrd", "ritland", "quellergt", "dyadml")

colnames(rel_est)[1] <- "bat1"
colnames(rel_est)[2] <- "bat2"
head(rel_est)
str(rel_est)


##### run simulation on which estimator performs best ------
# here is the tutorial for the related package and the simulations
# (which simulates different degrees of relatedness among an optional number of dyads (below for 100 simulated individuals)
# based on known allele frequencies and then uses different estimators to calculate the relatedness for the simulated dyads)
# https://github.com/timothyfrasier/related/blob/master/Tutorial.pdf
# the manual is really great. The pdf describes how to run the simulations for 4 selected estimators.
# I modified the script in a way that it compares all 7 estimators that are implemented in the related package
# On my (shitty) notebook the simulation takes about 3 h to run for 100 simlated individuals


simdata <- familysim(allele_freqs, 100)
output <- coancestry(simdata, dyadml =1, trioml =1, quellergt =1, wang =1, lynchli = 1, lynchrd =1, ritland = 1)
simrel <- cleanuprvals(output$relatedness, 100)

triomlpo <- simrel [1:100, 5]
triomlfs <- simrel [(100 + 1) : (2 * 100), 5]
triomlhs <- simrel [((2 * 100) + 1) : (3 * 100), 5]
triomlur <- simrel [((3 * 100) + 1) : (4 * 100), 5]
wangpo <- simrel [1:100 , 6]
wangfs <- simrel [(100 + 1) : (2 * 100) , 6]
wanghs <- simrel [((2 * 100) + 1) : (3 * 100), 6]
wangur <- simrel [((3 * 100) + 1) : (4 * 100), 6]
lynchlipo <- simrel [1:100 , 7]
lynchlifs <- simrel [(100 + 1) : (2 * 100) , 7]
lynchlihs <- simrel [((2 * 100) + 1) : (3 * 100), 7]
lynchliur <- simrel [((3 * 100) + 1) : (4 * 100), 7]
lynchrdpo <- simrel [1:100 , 8]
lynchrdfs <- simrel [(100 + 1) : (2 * 100) , 8]
lynchrdhs <- simrel [((2 * 100) + 1) : (3 * 100), 8]
lynchrdur <- simrel [((3 * 100) + 1) : (4 * 100), 8]
ritlandpo <- simrel [1:100 , 9]
ritlandfs <- simrel [(100 + 1) : (2 * 100) , 9]
ritlandhs <- simrel [((2 * 100) + 1) : (3 * 100), 9]
ritlandur <- simrel [((3 * 100) + 1) : (4 * 100), 9]
quellergtpo <- simrel [1:100 , 10]
quellergtfs <- simrel [(100 + 1) : (2 * 100), 10]
quellergths <- simrel [((2 * 100) + 1) : (3 * 100), 10]
quellergtur <- simrel [((3 * 100) + 1) : (4 * 100), 10]
dyadmlpo <- simrel [1:100 , 11]
dyadmlfs <- simrel [(100 + 1) : (2 * 100) , 11]
dyadmlhs <- simrel [((2 * 100) + 1) : (3 * 100), 11]
dyadmlur <- simrel [((3 * 100) + 1) : (4 * 100), 11]

trioml <- rep("tri", 100)
wang <- rep("W", 100)
lynchli <- rep("Lli", 100)
lynchrd <- rep("Lrd", 100)
ritland <- rep("Rit", 100)
quellergt <- rep ("QG", 100)
dyadml <- rep("di", 100)
estimator2 <- c(trioml ,wang , lynchli, lynchrd, ritland, quellergt, dyadml)
Estimator <- rep (estimator2, 4)

po <- rep ("Parent - Offspring", (7 * 100) )
fs <- rep ("Full - Sibs", (7 * 100) )
hs <- rep ("Half - Sibs", (7 * 100) )
ur <- rep ("Unrelated", (7 * 100) )
relationship <- c(po, fs, hs, ur)

relatednesspo <- c(triomlpo, wangpo, lynchlipo, lynchrdpo, ritlandpo, quellergtpo, dyadmlpo )
relatednessfs <- c(triomlfs, wangfs, lynchlifs, lynchrdfs, ritlandfs, quellergtfs, dyadmlfs )
relatednesshs <- c(triomlhs, wanghs, lynchlihs, lynchrdhs, ritlandhs, quellergths, dyadmlhs )
relatednessur <- c(triomlur, wangur, lynchliur, lynchrdur, ritlandur, quellergtur, dyadmlur )
Relatedness_Value <- c( relatednesspo, relatednessfs, relatednesshs, relatednessur)

combineddata <- as.data.frame(cbind(Estimator,relationship, Relatedness_Value))
combineddata$Relatedness_Value <- as.numeric(as.character(combineddata$Relatedness_Value))

#write.csv(combineddata, file = "20201015_simrel_7_est_17_loci_HW_LD_100_genotypes.csv", row.names = F)

#combineddata2 <- combineddata %>%
#  filter(Relatedness_Value < 1.5)

str(combineddata)
simulation.plot <-
  ggplot(combineddata, aes(x = Estimator, y = Relatedness_Value)) +
  geom_boxplot() +
  geom_hline(yintercept=0, linetype="dashed", color = "red") +
  geom_hline(yintercept=0.5, linetype="dashed", color = "red") +
  geom_hline(yintercept=0.25, linetype="dashed", color = "red") +
  facet_wrap (~relationship )

simulation.plot # I added horizontal dashed lines to see where the expected values sit. I was too lazy to figure out how to get different lines (0, 0.25, 0.5) for the different panels in the plot
ggsave("simulation_boxplots.png", simulation.plot, width = 9, height = 7, dpi = 150)

# get correlation between expected and observed:
urval <- rep (0 , 100)
hsval <- rep (0.25 , 100)
fsval <- rep (0.5 , 100)
poval <- rep (0.5 , 100)
relvals <- c( poval , fsval , hsval , urval )

# I am not sure if the correlations between ML-stimators and non-ML-estimators can be compared directly.
# ML estimators create a non-normal zero-truncated data distribution while the others should create normal distributions.
# Not sure how to account for that
cor(relvals, simrel[ , 5]) # trioml
cor(relvals, simrel[ , 6]) # wang
cor(relvals, simrel[ , 7]) # lynchli
cor(relvals, simrel[ , 8]) # lynchrd
cor(relvals, simrel[ , 9]) # ritland
cor(relvals, simrel[ , 10])# quellerGT
cor(relvals, simrel[ , 11])# dyadml


# create density plots - I actually like the density lots better than the boxplots; for me it's easier to get an impression of the data distribution
# define estimator
i = 11 # choose between 5-11; see above (5 = trioml, 6 = wang, etc.)
relvalues <- simrel[, i]
label1 <- rep ("PO", 100)
label2 <- rep ("Full", 100)
label3 <- rep ("Half", 100)
label4 <- rep ("Unrelated", 100)

labels <- c(label1, label2, label3, label4)

Relationship <- labels

newdata <- as.data.frame(cbind(Relationship, relvalues))
str(newdata$Relationship)
newdata$relvalues <- as.numeric(as.character(newdata$relvalues))

density.plot <- ggplot(newdata, aes(x = relvalues, colour = as.factor(Relationship))) +
  geom_density() +
  labs(x = "Relatedness Value", y = "Density", colour = "Relationship",
       title = names(simrel)[i])
density.plot
ggsave("density_plot.png", density.plot, width = 8, height = 6, dpi = 150)
