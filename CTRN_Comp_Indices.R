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

#calculate inter-tree distance (test just one plot)
names(locs)
ex <- locs
ex <- dplyr::filter(locs,SITEid=="KI",PLOTid=="5")
ex[is.na(ex)] <- 0
ex<- dplyr::filter(ex,DIST>0)
ki <- ex
ki <- ki%>%
  mutate(k=1)
ki <- ki%>% 
  full_join(ki, by = "k") %>% 
  #filter(TREE.x != TREE.y) %>%
  mutate(dist = sqrt((X.x - X.y)^2 + (Y.x - Y.y)^2)) %>%
  select(-k)
new.df <- data.frame(SITEid=ki$SITEid.x,PLOTid=ki$PLOTid.x,focal.tree=ki$TREE.x,competitor.tree=ki$TREE.y,distance=ki$dist)
new.df <- arrange(new.df,SITEid,PLOTid,focal.tree,competitor.tree)
new.df <- dplyr::filter(new.df,distance>0)
plot(density(new.df$distance))

#try using heygi
ov18<-filter(ov, YEAR==2018)
ov18$DBH.comp<-ov18$DBH
ov18$competitor.tree<-ov18$TREE
comp<-ov18[,c(1,2,14,15)]
new.df2<-rename(new.df, TREE = focal.tree)
ctrn_join<-left_join(new.df2,ov18)
ctrn_join2<-left_join(ctrn_join,comp)

ctrn_join2$heygi<-hegyi.index(DBH = ctrn_join2$DBH, dbhi = ctrn_join2$DBH.comp, distance = ctrn_join2$distance)
