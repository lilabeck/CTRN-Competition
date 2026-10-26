#Generating crown competition factor for CTRN control plots

#load in packages
library(dplyr)
library(MEForLab)
library(nlme)

#load in data
trees <- read.csv("Trees2023.csv")
locs <- read.csv("Tree_locations_species.csv")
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

control<-filter(ov, filter=="AS.2"|filter=="DR.5"|filter=="GR.4"|filter=="HR.2"|filter=="KI.5"|filter=="LM.2"|filter=="LT.4"|
                  filter=="PA.5"|filter=="PE.1"|filter=="RC.7"|filter=="RR.3"|filter=="SA.1"|filter=="SC.1"|filter=="SR.1"|filter=="WB.4")

#prep for heygi
control$DBH.comp<-control$DBH #make a comp dbh variable
new.df<-rename(new.df, TREE = focal.tree) #rename focal tree for join
control$competitor.tree<-control$TREE 
comp<-ov[,c(1,2,14,15,16)] #comp dataframe
ov2<-ov[,c(1,2,3,5,16)] #focal tree df
ctrn_join<-left_join(new.df,ov2) 
big.df<-left_join(ctrn_join,comp)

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


#try basal area larger
ov$uid<-paste0(ov$SITEid,"-",ov$PLOTid)
ov.tpa<-left_join(ov, overstory.summary)
ov.tpa$BAL<-basal.area.larger(uid = ov.tpa$uid, dbh = ov.tpa$DBH, tpa = ov.tpa$tpa)

#try glover and hool 
ov.tpa$hool<-glover.hool.index(DBH = ov.tpa$DBH, qmd = ov.tpa$qmd)

#calculate crown overlap 
control$MCW.focal<-MCW(SPP = control$SPP, DBH = control$DBH)
control$MCW.comp<-MCW(SPP = control$SPP, DBH = control$DBH.comp) #calculate crown width
control$CR.focal <- control$MCW.focal/2 #use crown width to estimate crown radius
control$CR.comp <- control$MCW.comp/2

comp<-control[,c(1,2,14,15,16,19,21)] #comp dataframe
focal<-control[,c(1,2,3,5,16,18,20)] #focal tree df

join1<-left_join(new.df, comp)
join2<-left_join(join1,focal)

#crown overlap
join2$overlap<-crown.overlap(crownradi = join2$CR.comp, crownradj = join2$CR.focal, 
                             distance = join2$distance) #issues need to debug maybe try a loop if this isn't the best way to do it

overlap.list<-unique(join2$uid)

results.overlap <- vector("list", length(overlap.list)) #make place for results to go

for (j in seq_along(overlap.list)) {
  
  i <- overlap.list[j]
  
  sub <- subset(join2, uid == i) #subset dataset
  
  results.overlap[[j]] <- sub %>% #save the results into the results vector that has already been created
    mutate(
      overlap = crown.overlap(crownradi = sub$CR.comp, crownradj = sub$CR.focal, distance = sub$distance)
    )
  
}

overlap.df<-bind_rows(results.overlap)


#Rouvinens

Rouvinen1<-function (dbhi, distance) 
{
  R1 = atan(dbhi/distance)
  return(R1)
}


Rouvinen2<-function(dbhi, dbhj, distance)
{
  R2 = (dbhi/dbhj)*atan(dbhi/distance)
  return(R2)
}

Rouvinen3<-function(heighti, distance)
{
  R3 = atan(heighti/distance)
  return(R3)
}

Rouvinen4<-function(heighti, heightj, distance)
{
  R4 = (heighti/heightj)*atan(heighti/distance)
  return(R4)
}

Rouvinen <- function(dbhi, dbhij, heighti, heightj, distance, type)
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
