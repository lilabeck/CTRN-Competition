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

#calculate inter-tree distance of AS 2
names(locs)
ex <- locs
ex <- dplyr::filter(locs,SITEid=="AS",PLOTid=="2")
ex[is.na(ex)] <- 0
ex<- dplyr::filter(ex,DIST>0)
as <- ex
as <- as%>%
  mutate(k=1)
as <- as%>% 
  full_join(as, by = "k") %>% 
  #filter(TREE.x != TREE.y) %>%
  mutate(dist = sqrt((X.x - X.y)^2 + (Y.x - Y.y)^2)) %>%
  select(-k)
new.df.as <- data.frame(SITEid=as$SITEid.x,PLOTid=as$PLOTid.x,focal.tree=as$TREE.x,competitor.tree=as$TREE.y,distance=as$dist)
new.df.as <- arrange(new.df.as,SITEid,PLOTid,focal.tree,competitor.tree)
new.df.as <- dplyr::filter(new.df.as,distance>0)
plot(density(new.df.as$distance))

#try using heygi
ov18<-filter(ov, YEAR==2018)
ov18$DBH.comp<-ov18$DBH
new.df2.as<-rename(new.df.as, TREE = focal.tree)
ov18$competitor.tree<-ov18$TREE
comp<-ov18[,c(1,2,14,15)]
ov18<-ov18[,c(1:13)]
ctrn_join<-left_join(new.df2.as,ov18)
alder<-left_join(ctrn_join,comp)

alder$heygi<-hegyi.index(DBH = alder$DBH, dbhi = alder$DBH.comp, distance = alder$distance)

#now try writing a for loop for cycling through heygi
ov$uid<-paste0(ov$SITEid,".",ov$PLOTid, ".", ov$TREE, ".", ov$YEAR)
treelist<-unique(ov$uid)

for(i in treelist)
{
  hegyi.index(DBH = ov$DBH, ov$)
}


#try basal area larger
ov$uid<-paste0(ov$SITEid,"-",ov$PLOTid)
ov.tpa<-left_join(ov, overstory.summary)
ov.tpa$BAL<-basal.area.larger(uid = ov.tpa$uid, dbh = ov.tpa$DBH, tpa = ov.tpa$tpa)

#try glover and hool or braathe
