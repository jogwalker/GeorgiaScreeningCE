# 

setwd("~/git/georgiaGilead/mat")

library(tidyverse)
library(dplyr)
library(R.matlab)
library(ggplot2)
library(caTools)
library(EnvStats)

files_in1 <- list.files(pattern="scenarios_remove")
files_in <- files_in1[grep(pattern="filter2",files_in1)]
# files_in <- files_in[c(2,5,6,9)]

dat <- list()
for (i in 1:(length(files_in))) { 
  in. <- readMat(files_in[i])
  dat[[i]] <- in.[[1]]
}


names(dat) <- gsub(pattern=".mat","",gsub(pattern=("scenarios_"),"", files_in))

# dat[["stopnow"]] <- new_stopnow[[1]]

outputs_all <- c("prev_tot", "prev_idu", "prev_youngadult", "prev_adult", "prev_oldadult", "mort_hcv", "mort_idu", "sus_tot", "sus_idu", "inc_gen", "inc_idu", "inc_tot", "new_inf", "pop_tot", "prev_young", "prev_tot_m", "prev_idu_m", "prev_youngadult_m", "prev_adult_m", "prev_oldadult_m", "prev_young_m", "prev_tot_f", "prev_idu_f", "prev_youngadult_f", "prev_adult_f", "prev_oldadult_f", "prev_young_f", "prev_gen", "pop_mild", "pop_mod", "pop_cc", "pop_dc", "pop_hcc", "treated", "treatedidu", "idu_pop", "idu_former", "idu_ever", "idu_young", "idu_youngadult", "idu_adult", "idu_oldadult", "iduev_young", "iduev_youngadult", "iduev_adult", "iduev_oldadult", "youngpop", "yapop", "adultpop", "oldpop", "totpop", "youngmale", "yamale", "adultmale", "oldmale", "totmale", "prevyoungidu", "prevyaidu", "prevadultidu", "prevoldidu", "prev_tot_f_noy", "prev_tot_m_noy", "prev_tot_noy", "prev_idu_noy", "iduev_noy", "idu_f", "prev_age1", "prev_age2", "prev_age3", "prev_age4","prev_age5", "prev_age6", "prev_age7", "prev_age8", "prev_age1m","prev_age2m", "prev_age3m", "prev_age4m", "prev_age5m", "prev_age6m","prev_age7m", "prev_age8m", "prev_age1f", "prev_age2f", "prev_age3f","prev_age4f", "prev_age5f", "prev_age6f", "prev_age7f", "prev_age8f","prev_age1p", "prev_age2p", "prev_age3p", "prev_age4p", "prev_age5p","prev_age6p", "prev_age7p", "prev_age8p", "prev_age456789p","prev_exidu","inc_young_idu","inc_old_idu")

tSpan <- c(seq(1900,2014.5,0.5), seq(2015,2023.4,3.65/365), seq(2023.5,2041,0.1))

now <- 2023

# extract total prevalence, mort_hcv, new_inf,

sub.mort <- list()
sub.inf <- list()
sub.prev <- list()
sub.treat <- list()
sub.inc <- list()
totpop <- list()
for (i in 1:length(dat)) {
  sub.mort[[i]] <- data.frame(dat[[i]][c(6),,]) 
  sub.inf[[i]] <- data.frame(dat[[i]][c(13),,])
  sub.prev[[i]] <- data.frame(dat[[i]][c(63),,])
  sub.treat[[i]] <- data.frame(dat[[i]][c(34),,])
  sub.inc[[i]] <- data.frame(dat[[i]][c(12),,])
  totpop[[i]] <- data.frame(dat[[i]][c(51),,])
}

names(sub.mort) <- names(dat)
names(sub.inf) <- names(dat)
names(sub.prev) <- names(dat)
names(sub.treat) <- names(dat)
names(sub.inc) <- names(dat)
names(totpop) <- names(dat)

save(sub.mort,sub.inf,sub.prev,sub.treat,sub.inc,totpop,file="~/git/georgiaGilead/April_15_2024_CEoutput.RData")
save(dat,file="~/git/georgiaGilead/April_15_2024CErawdat.RData")

# moved calculations to new file - calc_ICERs.R

