#Generating crown competition factor for CTRN control plots

#load in packages
library(dplyr)
library(MEForLab)
library(nlme)
library(tidyr)

#load in data
trees <- read.csv("Trees2023.csv")
locs <- read.csv("Tree_locations_species.csv")
new.df<-read.csv("CTRN_distance.csv")[,c(2:6)]
tree_species <- locs[c(1:3,6)]
over <- left_join(trees, tree_species)
overstory <- over[c(2:9,27)]
overstory$DBH[is.na(overstory$DBH)] <- 0
overstory <- dplyr::filter(overstory,DBH>2.5)
overstory$SPP[is.na(overstory$SPP)] <- "OH"
overstory[overstory == "WB"]<-"PB"
overstory[overstory == "MA"]<-"OH"
ht.mod <- nlme(TOT_HT~4.5+exp(a+b/(DBH+1)), # nonlinear mixed model, fitting a different HT~DBH based on species
               data=overstory,fixed=a+b~1,random=a+b~1|SPP,na.action=na.pass,
               start=c(a=4.5,b=-6),control=nlmeControl(returnObject = TRUE,msMaxIter = 10000,maxIter = 5000))
ov <- overstory%>%
  mutate(ht.fit = predict(ht.mod,.),ba = DBH^2*0.005454,ef = 5,crown.width = mapply(MCW,SPP=SPP,DBH=DBH))
ht.40 <- ov%>%
  filter(.,SPP=="RS")%>%
  group_by(SITEid,PLOTid,YEAR,SPP)%>%
  top_n(8,DBH)%>%
  summarize(ht40 = mean(ht.fit))
overstory.summary <- ov%>%
  group_by(SITEid,PLOTid,YEAR)%>%
  summarize(bapa = sum(ba*ef),tpa = sum(ef),qmd = qmd(bapa,tpa),RD = bapa/sqrt(qmd),
            CCF = (sum((((crown.width/2)^2)*3.14)*ef))/43560)

ov$uid<-paste0(ov$SITEid,".",ov$PLOTid, ".", ov$YEAR)
ov$filter<-paste0(ov$SITEid,".",ov$PLOTid)

#filter for just control plots
ov<-filter(ov, filter=="AS.2"|filter=="DR.5"|filter=="GR.4"|filter=="HR.2"|filter=="KI.5"|filter=="LM.2"|filter=="LT.4"|
                  filter=="PA.5"|filter=="PE.1"|filter=="RC.7"|filter=="RR.3"|filter=="SA.1"|filter=="SC.1"|filter=="SR.1"|filter=="WB.4")


#make competition and focal tree distinction
comp<-ov[,c(1,2,3,5,9,10,14)]#comp dataframe
comp<-rename(comp, comp.DBH = DBH)%>%
  rename(.,comp.spp = SPP)%>%
  rename(.,comp.ht = ht.fit)%>%
  rename(.,competitor.tree = TREE)
ov2<-ov[,c(1,2,3,5,9,10,14)] #focal tree df
ov2<-rename(ov2, focal.ht = ht.fit)%>%
  rename(., focal.tree = TREE)
ctrn_join<-left_join(new.df,ov2) 
big.df<-left_join(ctrn_join,comp)

#calculate crown overlap 
big.df$MCW.focal<-MCW(SPP = big.df$SPP, DBH = big.df$DBH)
big.df$MCW.comp<-MCW(SPP = big.df$comp.spp, DBH = big.df$comp.DBH) #calculate crown width
big.df$CR.focal <- big.df$MCW.focal/2 #use crown width to estimate crown radius
big.df$CR.comp <- big.df$MCW.comp/2

big.df$CC.focal <- pi*(big.df$CR.focal^2)
big.df$CC.comp <- pi*(big.df$CR.comp^2)

big.df$overlap<-crown.overlap(crownradi = big.df$CR.comp,
                              crownradj = big.df$CR.focal,
                              distance = big.df$distance)


#########Heygi#################
heygi.list<-unique(big.df$uid) #make list of uid values

results.heygi <- vector("list", length(heygi.list)) #make place for results to go

for (j in seq_along(heygi.list)) {
  
  i <- heygi.list[j]
  
  sub <- subset(big.df, uid == i) #subset dataset
  
  results.heygi[[j]] <- sub %>% #save the results into the results vector that has already been created
    mutate(
      heygi = hegyi.index(DBH = sub$DBH, dbhi = sub$DBH.comp, distance = sub$distance)
    )

}

heygi.df<-bind_rows(results.heygi)


###########BAL############
ov$uid<-paste0(ov$SITEid,"-",ov$PLOTid)
ov.tpa<-left_join(ov, overstory.summary)
ov.tpa$BAL<-basal.area.larger(uid = ov.tpa$uid, dbh = ov.tpa$DBH, tpa = ov.tpa$tpa)

#####Glover and Hool##############
ov.tpa$hool<-glover.hool.index(DBH = ov.tpa$DBH, qmd = ov.tpa$qmd)



#test crown overlap on a smaller dataset
smaller<-filter(big.df, SITEid=="KI")
smaller$CR.focal <- smaller$MCW.focal/2 #use crown width to estimate crown radius
smaller$CR.comp <- smaller$MCW.comp/2

smaller$overlap<-crown.overlap(crownradi = smaller$CR.comp,
                               crownradj = smaller$CR.focal,
                               distance = smaller$distance)

#Rouvinens#################

#could add in defaults

#add heights to dataset
ov$uid<-paste0(ov$SITEid,".",ov$PLOTid, ".", ov$YEAR)
ov<-filter(ov, SITEid=="KI")
ov$focal.ht<-ov$ht.fit
ov$competitor.tree<-ov$TREE
ov$comp.ht<-ov$ht.fit
ov.comp<-ov[,c(14,17,18)]
ov.focal<-ov[,c(14,3,16)]

big.df2<-filter(big.df,SITEid=="KI")
big.ht1<-left_join(big.df2,ov.comp)
big.ht2<-left_join(big.ht1, ov.focal)
Rouvinen <- function(dbhi, dbhj, heighti, heightj, distance, type)
{
  if (type == "R1"){
    Rouvinen = atan(dbhi/distance)
  }
  if(type == "R2"){
    Rouvinen = (dbhi/dbhj)*atan(dbhi/distance)
  }
  if(type == "R3"){
    Rouvinen = atan(heighti/distance)
  }
  if(type == "R4"){
    Rouvinen = (heighti/heightj)*atan(heighti/distance)
  }
  return(Rouvinen)
}

#test on subset of data
big.ht2$R1<-Rouvinen(dbhi = big.ht2$comp.DBH, dbhj = big.ht2$DBH,
                     heighti = big.ht2$comp.ht, heightj = big.ht2$focal.ht, 
                     distance = big.ht2$distance, type = "R1")
big.ht2$R2<-Rouvinen(dbhi = big.ht2$comp.DBH, dbhj = big.ht2$DBH,
                     heighti = big.ht2$comp.ht, heightj = big.ht2$focal.ht, 
                     distance = big.ht2$distance, type = "R2")
big.ht2$R3<-Rouvinen(dbhi = big.ht2$comp.DBH, dbhj = big.ht2$DBH,
                     heighti = big.ht2$comp.ht, heightj = big.ht2$focal.ht, 
                     distance = big.ht2$distance, type = "R3")
big.ht2$R4<-Rouvinen(dbhi = big.ht2$comp.DBH, dbhj = big.ht2$DBH,
                     heighti = big.ht2$comp.ht, heightj = big.ht2$focal.ht, 
                     distance = big.ht2$distance, type = "R4")

#Lorimer#######################

lorimer<-function(dbhi, dbhj, distance)
{
  lorimer = (dbhi/dbhj)/distance
  return(lorimer)
}

big.df$lorimer<-lorimer(dbhi = big.df$DBH, dbhj = big.df$comp.DBH,
                        distance = big.df$distance)


#Reineke - stand density index##############
overstory.summary$SDI<-stand.density.index(tpa=overstory.summary$tpa, qmd = overstory.summary$qmd)

##Mingling###################

mingling<-function(n, focal.spp, comp.spp)
{
  v<-ifelse(focal.spp==comp.spp,0 ,1)
  mingling = (1/n)*sum(v)
}

#restructure dataset to try out the Mingling index (smaller version)
smaller_dat<-filter(big.df,SITEid=="KI")


species<-locs[,c(1:3,6)]
species$competitor.tree<-species$TREE
species$competitor.SPP<-species$SPP
species_comp<-species[,c(1,2,5,6)]

smaller_dat2<-left_join(smaller_dat,species_comp)


#number of trees in the plots shouldn't change for control plots really just treatment
trees$n<-1
n_trees<-trees%>%
  group_by(SITEid, PLOTid, YEAR)%>%
  summarise(n_trees = sum(n))

#just need the plot and the site
trees_2<-select(n_trees, "SITEid", "PLOTid", "n_trees")

smaller_dat3<-left_join(smaller_dat2,trees_2)


#try Mingling

smaller_dat3$v<-ifelse(smaller_dat3$SPP==smaller_dat3$competitor.SPP,0 ,1)

smaller_dat3<-smaller_dat3%>%
  drop_na(v)

#something like this? need to account for repeat measurements over year, only thing that will change is number of trees in plot
smaller_dat3$sum_v<-sum(smaller_dat3$v)
smaller_dat3$mingling<-(1/smaller_dat3$n_trees)*smaller_dat3$sum_v

#Bella - is the zone of influence just the crown area of the focal tree?
bella <-function(overlap, ZO, dbhi, dbhj)
{
  bella = (ZO*dbhi)/(overlap*dbhj)
}

big.df$bella<-bella(overlap = big.df$overlap, ZO = big.df$CC.focal, dbhi = big.df$comp.DBH,
                    dbhj = big.df$DBH)

#Brand competition index (height of comp./cover of competing species)/height of focal tree
brand <- function(hb, ht, n, c)
{
  brand = ((hb*c)/n)/ht
}


#testing crown overlap (is it producing NaN for trees that aren't overlapping?)
ov = (9.943203^2) * acos((24.760614^2 + 9.943203^2 - 9.957793^2)/(2 * 
                                                                    24.760614 * 9.943203)) + (9.957793^2) * acos((24.760614^2 + 
                                                                                                                    9.957793^2 - 9.943203^2)/(2 * 24.760614 * 9.957793)) - 
  0.5 * sqrt((-24.760614 + 9.943203 + 9.957793) * (24.760614 + 
                                                      9.943203 - 9.957793) * (24.760614 - 9.943203 + 
                                                                                9.957793) * (24.760614 + 9.943203 + 9.957793))

###Biging and Dobbertin
big.and.dob<-function(CCi, CCj, distance)
{
  big.and.dob = (CCi/CCj)*(distance+1)
}

big.df$big.and.dob<-big.and.dob(CCi = big.df$CC.comp, big.df$CC.focal, distance = big.df$distance)
