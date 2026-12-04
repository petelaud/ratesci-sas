#   Validation of SAS SCORECI macro against R function
#    ratesci::scoreci  (for stratified MN and SCAS intervals)
#    sasLM::ORmn (stratified MN)
#    Also check the INV weights for OR match MN
#

install.packages('ratesci')
library(ratesci)

SASCIs <- read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4or.csv")
nsamp <- max(SASCIs$sample)
head(SASCIs)

RCIs.a <- RCIs.b <- RCIs.c <- array(NA, dim = c(nsamp, 2))
dimnames(RCIs.a)[[2]] <- c("lclR.a", "uclR.a")
dimnames(RCIs.b)[[2]] <- c("lclR.b", "uclR.b")
dimnames(RCIs.c)[[2]] <- c("lclR.c", "uclR.c")
# i <- 541
for (i in 1:nsamp) {
  onesample <- SASCIs[SASCIs$sample == i, ]
  onesample$y1 <- onesample$e1
  onesample$y2 <- onesample$e0
  onesample$n2 <- onesample$n0
  
  try(RCIs.a[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast = "OR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE, 
                                    or_bias = FALSE, skew = FALSE, bcf = TRUE, precis=20, 
                                    weighting = "MN")$estimates[,c(1,3)])
  try(RCIs.b[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast = "OR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE, 
                                    or_bias = FALSE, skew = FALSE, bcf = TRUE, precis=20, 
                                    weighting = "INV")$estimates[,c(1,3)])
  
  # ORmn function includes the OR bias correction from Laud 2018 so isn't the MN method
#  try(RCIs.c[i, ] <- sasLM::ORmn(onesample[, c("y1", "n1", "y2", "n2")], 
#                                 conf.level = onesample[1, "CONFLEV"])$Common[4:5])
  
  
  #('try' function allows the loop to continue in the event of an error)
}

allCIs <- cbind(SASCIs[SASCIs$stratum == 1,], RCIs.a, RCIs.b) #, RCIs.c)
head(allCIs)
attach(allCIs)

# Summarise differences between SAS and R
lcld <- L_BOUND - lclR.a
ucld <- U_BOUND - uclR.a
ucld[U_BOUND == Inf & uclR.a == Inf] <- 0

lcld2 <- L_BOUND - lclR.b
ucld2 <- U_BOUND - uclR.b
ucld2[U_BOUND == Inf & uclR.b == Inf] <- 0

lcld3 <- L_BOUND - lclR.c
ucld3 <- U_BOUND - uclR.c
ucld3[U_BOUND == Inf & uclR.c == Inf] <- 0

summary(lcld)
summary(ucld)
summary(lcld2)
summary(ucld2)

# hist(lcld)
# hist(ucld)

max(abs(lcld)) #maximum discrepancy between SAS macro & ratesci version
max(abs(ucld)) #maximum discrepancy between SAS macro & ratesci version
max(abs(lcld2)) #, na.rm=TRUE) #maximum discrepancy between SAS macro & ratesci INV version
max(abs(ucld2)) #, na.rm=TRUE) #maximum discrepancy between SAS macro & ratesci INV version

allCIs[ucld2 > 1E-4,]

detach(allCIs)


# Now do the same with skewness corrected intervals
SASCIs2<-read.csv("D:/Pete/Documents/GitHub/ratesci-sas-mnweights/tests/sasval4orskew.csv")
nsamp <- max(SASCIs2$sample)
head(SASCIs2)

RCIs2 <- array(NA, dim = c(nsamp, 2))
dimnames(RCIs2)[[2]] <- c("lclR", "uclR")
for (i in 1:nsamp) {
  onesample <- SASCIs2[SASCIs2$sample == i, ]
  try(RCIs2[i, ] <- ratesci::scoreci(x1 = onesample[,"e1"], n1 = onesample[,"n1"],
                                    x2 = onesample[,"e0"], n2 = onesample[,"n0"], contrast="OR",
                                    level = onesample[,"CONFLEV"][1], stratified = TRUE, 
                                    or_bias = TRUE, skew = TRUE, bcf = TRUE, precis=10,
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



