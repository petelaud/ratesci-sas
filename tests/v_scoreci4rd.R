#   Validation of SAS SCORECI macro against R function
#    ratesci::scoreci  (for stratified MN and SCAS intervals)
#    sasLM::RDmn (stratified MN)
#

# install.packages('ratesci')
# install.packages('sasLM')
pak::pak('petelaud/ratesci')

SASCIs <- read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rdbin.csv")
nsamp <- max(SASCIs$sample)
head(SASCIs)

RCIs.a <- RCIs.b <- array(NA, dim = c(nsamp, 2))
dimnames(RCIs.a)[[2]] <- c("lclR.a", "uclR.a")
dimnames(RCIs.b)[[2]]<-c("lclR.b","uclR.b")
for (i in 1:nsamp) {
  onesample <- SASCIs[SASCIs$sample == i, ]
  try(RCIs.a[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                            x2 = onesample[,"e0"], n2 = onesample[,"n0"],
                            level = onesample[,"CONFLEV"][1], stratified = TRUE,
                            skew = FALSE, precis=10,
                            weighting = "MN")$estimates[,c(1,3)])
  
  d0 <- onesample[, c("n1", "n0", "e1", "e0")] |>
        rename(y1 = e1, y2 = e0, n2 = n0)
  try(
    RCIs.b[i, ] <- sasLM::RDmn(d0, conf.level = c(onesample[,"CONFLEV"][1]))$Common[4:5]
  )
  #('try' function allows the loop to continue in the event of an error)
}

allCIs <- cbind(SASCIs[SASCIs$stratum == 1,], RCIs.a, RCIs.b)
head(allCIs)
#detach(allCIs)
attach(allCIs)

# Summarise differences between SAS and R (ratesci)
lcld <- L_BOUND - lclR.a
ucld <- U_BOUND - uclR.a

summary(lcld)
summary(ucld)

# hist(lcld)
# hist(ucld)

max(abs(lcld)) #maximum discrepancy between SAS macro & scoreci version
max(abs(ucld)) #maximum discrepancy between SAS macro & scoreci version

# Summarise differences between SAS and R (sasLM)
lcld2 <- L_BOUND - lclR.b
ucld2 <- U_BOUND - uclR.b

summary(lcld2)
summary(ucld2)

# hist(lcld)
# hist(ucld)

max(abs(lcld2)) #maximum discrepancy between SAS macro & sasLM version
max(abs(ucld2)) #maximum discrepancy between SAS macro & sasLM version


detach(allCIs)


# Now do the same with skewness corrected intervals (not available in sasLM)
SASCIs2<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rdbinskew.csv")
nsamp <- max(SASCIs2$sample)
head(SASCIs2)

RCIs2 <- array(NA, dim = c(nsamp, 2))
dimnames(RCIs2)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIs2[SASCIs2$sample == i, ]
  try(RCIs2[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"],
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
SASCIsp<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rdpoi.csv")
nsamp <- max(SASCIsp$sample)
head(SASCIsp)

RCIsp <- array(NA, dim = c(nsamp, 2))
dimnames(RCIsp)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIsp[SASCIsp$sample == i, ]
  try(RCIsp[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"],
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
SASCIsp2<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4rdpoiskew.csv")
nsamp <- max(SASCIsp2$sample)
head(SASCIsp2)

RCIsp2 <- array(NA, dim = c(nsamp, 2))
dimnames(RCIsp2)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIsp2[SASCIsp2$sample == i, ]
  try(RCIsp2[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"],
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



