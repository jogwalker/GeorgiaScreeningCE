# ICER calculations (moved from processoutput.R 18 April 2024)


tSpan <- c(seq(1900,2014.5,0.5), seq(2015,2023.4,3.65/365), seq(2023.5,2041,0.1))

load("~/git/georgiaGilead/April_15_2024CErawdat.RData")

# by liver disease stage
g.mild <- list()
g.mod <- list()
g.cc <- list()
g.dc <- list()
g.hcc <- list()
sub.treat <- list()
# g.tot <- list()
for (i in 1:length(dat)) {
  g.mild[[i]] <- data.frame(dat[[i]][c(29),,]) 
  g.mod[[i]] <- data.frame(dat[[i]][c(30),,])
  g.cc[[i]] <- data.frame(dat[[i]][c(31),,])
  g.dc[[i]] <- data.frame(dat[[i]][c(32),,])
  g.hcc[[i]] <- data.frame(dat[[i]][c(33),,])
  sub.treat[[i]] <- data.frame(dat[[i]][c(34),,])
  # g.tot[[i]] <- data.frame(dat[[i]][c(14),,]) # 14 and 51 appear to be the same
}

names(g.mild) <- names(g.mod) <-names(g.cc) <- names(g.dc) <- names(g.hcc) <- names(sub.treat) <- names(dat)

# tests
# g.mild[[1]][931,1] + g.mod[[1]][931,1] + g.cc[[1]][931,1] + g.dc[[1]][931,1] + g.hcc[[1]][931,1]  
# g.mild[[5]][931,1] + g.mod[[5]][931,1] + g.cc[[5]][931,1] + g.dc[[5]][931,1] + g.hcc[[5]][931,1]  # more died here, more hcc
# # g.tot[[1]][931,1] # working now
# # totpop[[1]][931,1] - sub.treat[[1]][931,1] # found it
# sub.treat[[1]][931,1] - sub.treat[[2]][931,1]

# total person years in each stage in each scenario and run - to end dates
# end date beginning 2031 or beginning 2038
startdate <- 2018 # must start in 2018 because of how treatment costs were calculated
enddate <- 2040
nruns <- ncol(g.mild[[1]])
scens <- length(names(dat))
stages <- c("mild","mod","cc","dc","hcc")

# outputs as run x scenario for each stage then combine

py.out <- array(dim=c(nruns,scens,length(stages)))
ind <- tSpan >= startdate & tSpan <= enddate

for (i in 1:scens) {
  for (j in 1:nruns) {
    py.out[j,i,1] <- trapz(tSpan[ind], g.mild[[i]][ind,j])
    py.out[j,i,2] <- trapz(tSpan[ind], g.mod[[i]][ind,j])
    py.out[j,i,3] <- trapz(tSpan[ind], g.cc[[i]][ind,j])
    py.out[j,i,4] <- trapz(tSpan[ind], g.dc[[i]][ind,j])
    py.out[j,i,5] <- trapz(tSpan[ind], g.hcc[[i]][ind,j])
  }
}

# and by year from 2018
ys <- startdate:enddate
pyy.out <- array(dim=c(nruns,scens,length(stages)+1,length(ys)))

for (i in 1:scens) {
  for (j in 1:nruns) {
    for(k in 1:length(ys)) {
      ind.y <- floor(tSpan)==ys[k] | tSpan==ys[k]+1
      pyy.out[j,i,1,k] <- trapz(tSpan[ind.y], g.mild[[i]][ind.y,j])
      pyy.out[j,i,2,k] <- trapz(tSpan[ind.y], g.mod[[i]][ind.y,j])
      pyy.out[j,i,3,k] <- trapz(tSpan[ind.y], g.cc[[i]][ind.y,j])
      pyy.out[j,i,4,k] <- trapz(tSpan[ind.y], g.dc[[i]][ind.y,j])
      pyy.out[j,i,5,k] <- trapz(tSpan[ind.y], g.hcc[[i]][ind.y,j])
      pyy.out[j,i,6,k] <- max(sub.treat[[i]][ind.y,j]) - min(sub.treat[[i]][ind.y,j]) # number of treatments by year
    }
  }
}

save(pyy.out,file="../groupnumbersbyyear_18April2024.RData")

# # multiply by base case QALY weights
# qalys.out <- pyy.out
# qalys.out[,,1,] <- pyy.out[,,1,]*0.83
# qalys.out[,,2,] <- pyy.out[,,2,]*0.81
# qalys.out[,,3,] <- pyy.out[,,3,]*0.74
# qalys.out[,,4,] <- pyy.out[,,4,]*0.66
# qalys.out[,,5,] <- pyy.out[,,5,]*0.65
# 
# totalQ <- apply(qalys.out,c(1,2,4),sum)

# lapply(1:dim(totalQ)[3], \(i) {
#   as_tibble(totalQ[,,i]) %>% mutate(run=1:n(), year=i)
# }) %>% bind_rows()


# treatment numbers by year and scenario 
## in model runs the totals are correct but alignment by year based on the year in which they were treated - not when they were screened, so don't match these numbers
# treatn.centralized <- c(2255,1007,476,307,188)
# treatn.decentralized <- c(429,2477,1166,941,619)
# treatn.PHC <- c(120,185,87,36,31)
# treatn.HR <- c(25,186,100,88,70)
# treatn.HCVp <- c(1962,1342,655,523,407)


## sampling!
nsamp = 500

# Cost of liver disease
set.seed(12356)

ld <- c(280.58,420.08,830.49)
mod.cost <- rnorm(nsamp,mean=ld[1],sd=0.05*ld[1])
cc.cost <- rnorm(nsamp,mean=ld[2],sd=0.05*ld[2])
dc.hcc.cost <- rnorm(nsamp,mean=ld[3],sd=0.05*ld[3])

# cost of treatment by year - calculated in spreadsheet "all unit costs tables"
# c 2018-2022, overall 2022 # updated 20 April based on treatment per year
# DAA is treatment cost with DAAs included, treatment is MoH treatment cost plus copay without DAAs, 
centralized <- data.frame(DAA=c(4208.05,3846.82,1562.87,390.53,329.33),treatment=c(244.32,208.22,161.65,143.95,86.45),year=2018:2022)
decentralized <- data.frame(DAA=c(4227.88,3796.32,1401.59,349.55,329.67),treatment=c(246.19,214.44, 158.73, 140.80,88.85),year=2018:2022)
PHC <- data.frame(DAA=c(4031.83,3754.23,1223.52,375.47, 305.66),treatment=c(220.75, 197.61, 148.51, 129.59, 76.16),year=2018:2022)
HR <- data.frame(DAA=c(3942.03,3578.58, 1095.07,349.55,  299.83),treatment=c(216.63,177.85, 132.09, 110.68,72.38),year=2018:2022)
HCVp <- data.frame(DAA=c(4247.34,3727.88, 1425.31, 383.53, 337.56),treatment=c(241.70,215.91,161.65, 139.40, 85.76),year=2018:2022)

centralized$total <- centralized$DAA# + centralized$treatment
decentralized$total <- decentralized$DAA# + decentralized$treatment
PHC$total <- PHC$DAA# + PHC$treatment
HR$total <- HR$DAA# + HR$treatment
HCVp$total <- HCVp$DAA# + HCVp$treatment

# Hospital Centralized, Hospital Decentralized, PHC, HR, HCV Provider 
# numbers from all unit costs tables: numbers by year "Diagnosis cost"
# diagnosis is screening & diagnosis cost from decision tree for year.
diagnosis.costs <- matrix(nrow=length(2018:2022)+1,ncol=5,byrow=TRUE,
                          data=c(487359,82012,9638,1414,67727,
                                 307668,488452,24350,9128,49333,
                                 226351,333503,11384,4640,25206,
                                 209778,289905,8125,4505,19115,
                                 237281,282564, 7394,4392,17848,
                                 1487095,1461399,53660,23323,183269)) # 2022 costs and total diagnosis

cent.samp <- decent.samp <- PHC.samp <- HR.samp <- HCVp.samp <- matrix(nrow=nsamp,ncol=nrow(centralized))
cent.sampD <- decent.sampD <- PHC.sampD <- HR.sampD <- HCVp.sampD <- matrix(nrow=nsamp,ncol=nrow(centralized))

# without DAA costs
for (i in 1:ncol(cent.samp)) {
  cent.samp[,i] <- rnorm(nsamp,mean=centralized$treatment[i],sd=0.05*centralized$treatment[i])
  decent.samp[,i] <- rnorm(nsamp,mean=decentralized$treatment[i],sd=0.05*decentralized$treatment[i])
  PHC.samp[,i] <- rnorm(nsamp,mean=PHC$treatment[i],sd=0.05*PHC$treatment[i])
  HR.samp[,i] <- rnorm(nsamp,mean=HR$treatment[i],sd=0.05*HR$treatment[i])
  HCVp.samp[,i] <- rnorm(nsamp,mean=HCVp$treatment[i],sd=0.05*HCVp$treatment[i])
}

# with DAA costs
for (i in 1:ncol(cent.sampD)) {
  cent.sampD[,i] <- rnorm(nsamp,mean=centralized$total[i],sd=0.05*centralized$total[i])
  decent.sampD[,i] <- rnorm(nsamp,mean=decentralized$total[i],sd=0.05*decentralized$total[i])
  PHC.sampD[,i] <- rnorm(nsamp,mean=PHC$total[i],sd=0.05*PHC$total[i])
  HR.sampD[,i] <- rnorm(nsamp,mean=HR$total[i],sd=0.05*HR$total[i])
  HCVp.sampD[,i] <- rnorm(nsamp,mean=HCVp$total[i],sd=0.05*HCVp$total[i])
}

library(EnvStats)
Qmild <- rtri(nsamp,min = 0.81,max=0.85,mode=0.83)
Qmod <- rtri(nsamp,min = 0.77,max=0.85,mode=0.81)
Qcc <- rtri(nsamp,min = 0.68,max=0.8,mode=0.74)
Qdc <- rtri(nsamp,min = 0.46,max=0.86,mode=0.66)
Qhcc <- rtri(nsamp,min = 0.44,max=0.86,mode=0.65)
Qsvr <- rtri(nsamp,min = 0.77,max=0.9,mode=0.83) # not using yet

psets <- sample(nruns,size=nsamp,replace=TRUE)

scen.names <- c("Baseline","Centralized","Decentralized","HR","HCVprovider","PHC") # the order of scenarios needs to match names(dat)
outputs <- expand_grid(Year = ys, Run=1:nsamp,Scenario=scen.names) 
outputs$Treatment.Costs <- outputs$Treatment.CostsD <- outputs$Liver.costs <- outputs$QALYs <-outputs$Diagnosis.Costs <- outputs$Treatment.2022 <- 0 


for (i in 1:nsamp) {
  
  # Diagnosis costs
  # diagnosis - negative costs compared to baseline
  # not sampled!
  outputs$Diagnosis.Costs[outputs$Scenario=="Centralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- diagnosis.costs[1:5,1]
  outputs$Diagnosis.Costs[outputs$Scenario=="Decentralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- diagnosis.costs[1:5,2]
  outputs$Diagnosis.Costs[outputs$Scenario=="HR" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- diagnosis.costs[1:5,4]
  outputs$Diagnosis.Costs[outputs$Scenario=="PHC" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- diagnosis.costs[1:5,3]
  outputs$Diagnosis.Costs[outputs$Scenario=="HCVprovider" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- diagnosis.costs[1:5,5]

  
  # Treatment costs - no DAAs
  # baseline - scenario treatment numbers * costs from the scenario
  base.ind <- pyy.out[psets[i],1,6,1:5]
  outputs$Treatment.Costs[outputs$Scenario=="Centralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],2,6,1:5])*cent.samp[i,]
  outputs$Treatment.Costs[outputs$Scenario=="Decentralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],3,6,1:5])*decent.samp[i,]
  outputs$Treatment.Costs[outputs$Scenario=="HR" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],4,6,1:5])*HR.samp[i,]
  outputs$Treatment.Costs[outputs$Scenario=="PHC" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],6,6,1:5])*PHC.samp[i,]
  outputs$Treatment.Costs[outputs$Scenario=="HCVprovider" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],5,6,1:5])*HCVp.samp[i,]
  
  # Treatment costs - with DAAs
  outputs$Treatment.CostsD[outputs$Scenario=="Centralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],2,6,1:5])*cent.sampD[i,]
  outputs$Treatment.CostsD[outputs$Scenario=="Decentralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],3,6,1:5])*decent.sampD[i,]
  outputs$Treatment.CostsD[outputs$Scenario=="HR" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],4,6,1:5])*HR.sampD[i,]
  outputs$Treatment.CostsD[outputs$Scenario=="PHC" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],6,6,1:5])*PHC.sampD[i,]
  outputs$Treatment.CostsD[outputs$Scenario=="HCVprovider" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],5,6,1:5])*HCVp.sampD[i,]
  
  # Treatment costs - with DAAs, all 2022 costs + diagnosis - divide diagnosis costs by 5 to add to each year
  outputs$Treatment.2022[outputs$Scenario=="Centralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],2,6,1:5])*cent.sampD[i,5] + diagnosis.costs[6,1]/5
  outputs$Treatment.2022[outputs$Scenario=="Decentralized" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],3,6,1:5])*decent.sampD[i,5] + diagnosis.costs[6,2]/5
  outputs$Treatment.2022[outputs$Scenario=="HR" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],4,6,1:5])*HR.sampD[i,5] + diagnosis.costs[6,4]/5
  outputs$Treatment.2022[outputs$Scenario=="PHC" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],6,6,1:5])*PHC.sampD[i,5] + diagnosis.costs[6,3]/5
  outputs$Treatment.2022[outputs$Scenario=="HCVprovider" & outputs$Year %in% 2018:2022 & outputs$Run==i] <- (base.ind - pyy.out[psets[i],5,6,1:5])*HCVp.sampD[i,5] + diagnosis.costs[6,5]/5
  
  
  for (j in 1:scens) {
    
    # Liver disease costs
    t.mod <- pyy.out[psets[i],j,2,] * mod.cost[i] # moderate * year
    t.cc <- pyy.out[psets[i],j,3,] * cc.cost[i]
    t.dc <- pyy.out[psets[i],j,4,] * dc.hcc.cost[i]
    t.hcc <- pyy.out[psets[i],j,5,] * dc.hcc.cost[i]
    
    outputs$Liver.costs[outputs$Scenario==scen.names[j] & outputs$Run==i] <- t.mod + t.cc + t.dc + t.hcc
    
    # QALYs
    q.mild <- pyy.out[psets[i],j,1,] * Qmild[i]
    q.mod <- pyy.out[psets[i],j,2,] * Qmod[i] # moderate * year
    q.cc <- pyy.out[psets[i],j,3,] * Qcc[i]
    q.dc <- pyy.out[psets[i],j,4,] * Qdc[i]
    q.hcc <- pyy.out[psets[i],j,5,] * Qhcc[i]
    
    outputs$QALYs[outputs$Scenario==scen.names[j] & outputs$Run==i] <- q.mild + q.mod + q.cc + q.dc + q.hcc
    
  }
}

# Discounted after 2022

outputs.disc3 <- outputs
outputs.disc3$discyear <- outputs.disc3$Year - 2022
outputs.disc3$discyear[outputs.disc3$discyear < 0]  <- 0
df <- (1.03)^outputs.disc3$discyear
outputs.disc3$QALYs <- outputs.disc3$QALYs / df
outputs.disc3$Liver.costs <- outputs.disc3$Liver.costs / df
outputs.disc3$Treatment.CostsD <- outputs.disc3$Treatment.CostsD / df
outputs.disc3$Treatment.Costs <- outputs.disc3$Treatment.Costs / df
outputs.disc3$Treatment.2022 <- outputs.disc3$Treatment.2022 / df
outputs.disc3$Diagnosis.Costs <- outputs.disc3$Diagnosis.Costs / df

save(outputs,outputs.disc3,file="../CEoutputs20April2024.RData")

## format results
# Function to calculate mean and 95% CI
format_results <- function(x, n_digits = 1) {
  paste(format(mean(x,na.rm=T), digits = n_digits), " (",
        format(quantile(x, probs = 0.025,na.rm=T), digits = n_digits), ", ",
        format(quantile(x, probs = 0.975,na.rm=T), digits = n_digits), ")", sep = "")
}


# ICERs for full time horizon 2018-2040

totals <- outputs.disc3 %>% group_by(Scenario, Run) %>% summarise(totQALYs = sum(QALYs),totLiver.costs=sum(Liver.costs),totTreatment.costs = sum(Treatment.Costs),totTreatment2022=sum(Treatment.2022),totTreatmentD=sum(Treatment.CostsD),totDiagnosis=sum(Diagnosis.Costs))

totals$inc.liver.costs <- totals$totLiver.costs[totals$Scenario=="Baseline"] - totals$totLiver.costs # liver costs averted in baseline compared to intervention
totals$inc.QALYs <- totals$totQALYs[totals$Scenario=="Baseline"] - totals$totQALYs # QALYs averted in baseline compared to intervention

# treatment costs and diagnosis costs are already incremental to baseline

totals$inc.costs <- totals$inc.liver.costs + totals$totTreatment.costs + totals$totDiagnosis
totals$inc.costsD <- totals$inc.liver.costs + totals$totTreatmentD + totals$totDiagnosis
totals$inc.costs2022 <- totals$inc.liver.costs + totals$totTreatment2022
totals$inc.costs.noliver <- totals$totTreatment.costs + totals$totDiagnosis

totals$ICER <- (totals$inc.costs) / totals$inc.QALYs
totals$ICER.D <- totals$inc.costsD / totals$inc.QALYs
totals$ICER2022 <- totals$inc.costs2022 / totals$inc.QALYs
totals$ICER.noliver <- totals$inc.costs.noliver / totals$inc.QALYs

totals %>% filter(Scenario!="Baseline") %>% dplyr::select(Scenario, ICER.D) %>% group_by(Scenario)  %>% mutate(lowWTP=ICER.D > 1337, highWTP=ICER.D > 6685)%>% summarise (lowWTP = 1-sum(lowWTP/length(lowWTP)),highWTP=1-sum(highWTP/length(highWTP)))

totals %>% filter(Scenario!="Baseline") %>% dplyr::select(Scenario, ICER.noliver) %>% group_by(Scenario)  %>% mutate(lowWTP=ICER.noliver > 1337, highWTP=ICER.noliver > 6685)%>% summarise (lowWTP = 1-sum(lowWTP/length(lowWTP)),highWTP=1-sum(highWTP/length(highWTP)))


summaryICERs <- totals %>% group_by(Scenario) %>% summarise_at(c("totQALYs","totLiver.costs","totDiagnosis","totTreatment.costs","totTreatmentD","inc.costs","inc.costsD","inc.costs2022","inc.QALYs","ICER","ICER.D","ICER2022","ICER.noliver"),.funs=list(mean = ~mean(.,na.rm=T),low=~quantile(.,probs=0.025,na.rm=T),high=~quantile(.,probs=0.975,na.rm=T),format=format_results))

write.csv(summaryICERs,file="outputICERs_A_20April2024.csv")

# plot
totals.plot <- totals
totals.plot$Scenario[totals.plot$Scenario=="HCVprovider"] <- "Specialized"
pdf("fig3A_31Oct.pdf")
totals.plot %>% filter(Scenario!="Baseline") %>% ggplot(aes(y=inc.costs/1000,x=inc.QALYs,color=Scenario)) + geom_point() + theme_bw() + geom_hline(aes(yintercept=0)) + geom_vline(aes(xintercept=0)) + ylab("Incremental Costs (1000s USD)") + xlab("Incremental QALYs") + geom_abline(slope=6.685,intercept=0,linetype="dashed") + geom_abline(slope=1.337,intercept=0,linetype="dotted")
dev.off()

# new figure with 2022 costs
pdf("fig3_2022costs.pdf")
totals %>% filter(Scenario!="Baseline") %>% ggplot(aes(y=inc.costs2022/1000,x=inc.QALYs,color=Scenario)) + geom_point() + theme_bw() + geom_hline(aes(yintercept=0)) + geom_vline(aes(xintercept=0)) + ylab("Incremental Costs from 2022 (1000s USD)") + xlab("Incremental QALYs") + geom_abline(slope=6.685,intercept=0,linetype="dashed") + geom_abline(slope=1.337,intercept=0,linetype="dotted") 
dev.off()

pdf("fig3B_31Oct.pdf")
totals.plot %>% filter(Scenario!="Baseline") %>% ggplot(aes(y=inc.costsD/1000,x=inc.QALYs,color=Scenario)) + geom_point() + theme_bw() + geom_hline(aes(yintercept=0)) + geom_vline(aes(xintercept=0)) + ylab("Incremental Costs with DAA costs (1000s USD)") + xlab("Incremental QALYs") + geom_abline(slope=6.685,intercept=0,linetype="dashed") + geom_abline(slope=1.337,intercept=0,linetype="dotted")
dev.off()


# short time horizon
totals.short <- outputs.disc3 %>% filter(Year <= 2030) %>% group_by(Scenario, Run) %>% summarise(totQALYs = sum(QALYs),totLiver.costs=sum(Liver.costs),totTreatment.costs = sum(Treatment.Costs),totTreatment2022=sum(Treatment.2022),totTreatmentD=sum(Treatment.CostsD),totDiagnosis=sum(Diagnosis.Costs))


totals.short$inc.liver.costs <- totals.short$totLiver.costs[totals$Scenario=="Baseline"] - totals.short$totLiver.costs # liver costs averted in baseline compared to intervention
totals.short$inc.QALYs <- totals.short$totQALYs[totals.short$Scenario=="Baseline"] - totals.short$totQALYs # QALYs averted in baseline compared to intervention

totals.short$inc.costs <- totals.short$inc.liver.costs + totals.short$totTreatment.costs + totals.short$totDiagnosis
totals.short$inc.costsD <- totals.short$inc.liver.costs + totals.short$totTreatmentD + totals.short$totDiagnosis
totals.short$inc.costs2022 <- totals.short$inc.liver.costs + totals.short$totTreatment2022

totals.short$ICER <- (totals.short$inc.costs) / totals.short$inc.QALYs
totals.short$ICER.D <- totals.short$inc.costsD / totals.short$inc.QALYs
totals.short$ICER2022 <- totals.short$inc.costs2022 / totals.short$inc.QALYs

summaryICERs <- totals.short  %>% group_by(Scenario) %>% summarise_at(c("totQALYs","totLiver.costs","totTreatment.costs","inc.costs","inc.costsD","inc.costs2022","inc.QALYs","ICER","ICER.D","ICER2022"),.funs=list(mean = ~mean(.,na.rm=T),low=~quantile(.,probs=0.025,na.rm=T),high=~quantile(.,probs=0.975,na.rm=T),format=format_results))

write.csv(summaryICERs,file="outputICERs_Short_20April2024.csv")



#### Not discounted long time horizon 

totals.d0 <- outputs %>% group_by(Scenario, Run) %>% summarise(totQALYs = sum(QALYs),totLiver.costs=sum(Liver.costs),totTreatment.costs = sum(Treatment.Costs),totTreatment2022=sum(Treatment.2022),totTreatmentD=sum(Treatment.CostsD),totDiagnosis=sum(Diagnosis.Costs))

totals.d0$inc.liver.costs <- totals.d0$totLiver.costs[totals.d0$Scenario=="Baseline"] - totals.d0$totLiver.costs # liver costs averted in baseline compared to intervention
totals.d0$inc.QALYs <- totals.d0$totQALYs[totals.d0$Scenario=="Baseline"] - totals.d0$totQALYs # QALYs averted in baseline compared to intervention

# treatment costs and diagnosis costs are already incremental to baseline

totals.d0$inc.costs <- totals.d0$inc.liver.costs + totals.d0$totTreatment.costs + totals.d0$totDiagnosis
totals.d0$inc.costsD <- totals.d0$inc.liver.costs + totals.d0$totTreatmentD + totals.d0$totDiagnosis
totals.d0$inc.costs2022 <- totals.d0$inc.liver.costs + totals.d0$totTreatment2022

totals.d0$ICER <- (totals.d0$inc.costs) / totals.d0$inc.QALYs
totals.d0$ICER.D <- totals.d0$inc.costsD / totals.d0$inc.QALYs
totals.d0$ICER2022 <- totals.d0$inc.costs2022 / totals.d0$inc.QALYs

summaryICERs <- totals.d0 %>% group_by(Scenario) %>% summarise_at(c("totQALYs","totLiver.costs","totTreatment.costs","inc.costs","inc.costsD","inc.costs2022","inc.QALYs","ICER","ICER.D","ICER2022"),.funs=list(mean = ~mean(.,na.rm=T),low=~quantile(.,probs=0.025,na.rm=T),high=~quantile(.,probs=0.975,na.rm=T),format=format_results))

write.csv(summaryICERs,file="outputICERs_notdiscount_20April2024.csv")


