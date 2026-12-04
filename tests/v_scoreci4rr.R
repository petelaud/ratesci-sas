#   Validation of SAS SCORECI macro against R function
#    ratesci::scoreci()  (for stratified MN and SCAS intervals)
#    sasLM::RRmn() for stratified MN (binomial only)

install.packages('ratesci')
library(ratesci)
install.packages("pairwiseCI")
library(pairwiseCI)

SASCIs <- read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rrbin.csv")
nsamp <- max(SASCIs$sample)
head(SASCIs)

RCIs.a <- RCIs.b <- array(NA, dim = c(nsamp, 2))
dimnames(RCIs.a)[[2]] <- c("lclR.a", "uclR.a")
dimnames(RCIs.b)[[2]] <- c("lclR.b", "uclR.b")
i <- 1
for (i in 1:nsamp) {
  onesample <- SASCIs[SASCIs$sample == i, ]
  onesample$y1 <- onesample$e1
  onesample$y2 <- onesample$e0
  onesample$n2 <- onesample$n0
  
  try(RCIs.a[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast = "RR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE,
                                    skew = FALSE, precis=10, 
                                    weighting = "MN")$estimates[,c(1,3)])
  try(
    RCIs.b[i, ] <- 
  # RRmn function could not previously cope with zero event counts - fixed now?
  sasLM::RRmn(onesample[, c("y1", "n1", "y2", "n2")], conf.level = onesample[1, "CONFLEV"])$Common[4:5]
  )  
  
  #('try' function allows the loop to continue in the event of an error)
}

allCIs <- cbind(SASCIs[SASCIs$stratum == 1,], RCIs.a, RCIs.b)
head(allCIs)
attach(allCIs)

# Summarise differences between SAS and R (ratesci)
lcld <- L_BOUND - lclR.a
ucld <- U_BOUND - uclR.a

summary(lcld)
summary(ucld)

# hist(lcld)
# hist(ucld)

max(abs(lcld)) #maximum discrepancy between SAS macro & ratesci version
max(abs(ucld)) #maximum discrepancy between SAS macro & ratesci version


# Summarise differences between SAS and R (sasLM)
lcld <- L_BOUND - lclR.b
ucld <- U_BOUND - uclR.b

summary(lcld)
summary(ucld)

# hist(lcld)
# hist(ucld)

max(abs(lcld)) #maximum discrepancy between SAS macro & ratesci version
max(abs(ucld)) #maximum discrepancy between SAS macro & ratesci version

detach(allCIs)


# Now do the same with skewness corrected intervals
SASCIs2<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rrbinskew.csv")
nsamp <- max(SASCIs2$sample)
head(SASCIs2)

RCIs2 <- array(NA, dim = c(nsamp, 2))
dimnames(RCIs2)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIs2[SASCIs2$sample == i, ]
  try(RCIs2[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast="RR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE,
                                    skew = TRUE, precis=10,
                                    weighting = "MN")$estimates[,c(1,3)])
  #('try' function allows the loop to continue in the event of an error)
}

allCIs2 <- cbind(SASCIs2[SASCIs2$stratum == 1,], RCIs2)
head(allCIs2)

attach(allCIs2)

lcld <- L_BOUND - lclR
ucld <- U_BOUND - uclR

summary(lcld)
summary(ucld)

# hist(lcld)
# hist(ucld)

max(abs(lcld)) #maximum discrepancy between SAS macro & scoreci version
max(abs(ucld)) #maximum discrepancy between SAS macro & scoreci version

detach(allCIs2)


# Now do the same with Poisson intervals
SASCIsp<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rrpoi.csv")
nsamp <- max(SASCIsp$sample)
head(SASCIsp)

RCIsp <- array(NA, dim = c(nsamp, 2))
dimnames(RCIsp)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIsp[SASCIsp$sample == i, ]
  try(RCIsp[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast="RR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE,
                                    skew = FALSE, distrib = 'poi', precis=10,
                                    weighting = "MN")$estimates[,c(1,3)])
  #('try' function allows the loop to continue in the event of an error)
}

allCIsp <- cbind(SASCIsp[SASCIsp$stratum == 1,], RCIsp)
head(allCIsp)

attach(allCIsp)

lcld <- L_BOUND - lclR
ucld <- U_BOUND - uclR

max(abs(lcld)) #maximum discrepancy between SAS macro & scoreci version
max(abs(ucld)) #maximum discrepancy between SAS macro & scoreci version

detach(allCIsp)


# Now do the same with skewness corrected intervals
SASCIsp2<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rrpoiskew.csv")
nsamp <- max(SASCIsp2$sample)
head(SASCIsp2)

RCIsp2 <- array(NA, dim = c(nsamp, 2))
dimnames(RCIsp2)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIsp2[SASCIsp2$sample == i, ]
  try(RCIsp2[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast="RR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE,
                                    skew = TRUE, distrib = 'poi', precis=10,
                                    weighting = "MN")$estimates[,c(1,3)])
  #('try' function allows the loop to continue in the event of an error)
}

allCIsp2 <- cbind(SASCIsp2[SASCIsp2$stratum == 1,], RCIsp2)
head(allCIsp2)

attach(allCIsp2)

lcld <- L_BOUND - lclR
ucld <- U_BOUND - uclR

max(abs(lcld)) #maximum discrepancy between SAS macro & scoreci version
max(abs(ucld)) #maximum discrepancy between SAS macro & scoreci version

detach(allCIsp2)



