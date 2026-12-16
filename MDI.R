#trying to figure out MDI 
#load in packages
library(dplyr)
library(MEForLab)
library(nlme)
library(tidyr)

#load in data
locs <- read.csv("Tree_locations_species.csv")
new.df<-read.csv("CTRN_distance.csv")[,c(2:6)]

#locs
comp_locs<-rename(locs, competitor.tree = TREE)%>%
  rename(.,comp.X = X)%>%
  rename(.,comp.Y = Y)

comp_locs<-select(comp_locs, c(SITEid, PLOTid, competitor.tree, comp.X, comp.Y))

focal_locs<-rename(locs, focal.tree = TREE)%>%
  rename(.,focal.X = X)%>%
  rename(.,focal.Y = Y)

focal_locs<-select(focal_locs, c(SITEid, PLOTid, focal.tree, focal.X, focal.Y))


together<-left_join(new.df, focal_locs)
together2<-left_join(together, comp_locs)

#MDItogether2$angle_deg <- (atan2(
together2$angle_deg <- (atan2(
  together2$comp.X - together2$focal.X, 
  together2$comp.Y - together2$focal.Y   
)) #DONT CONVERT TO DEGREES, sin and cos functions take angle in radians

test_set<-filter(together2,SITEid == "SA"&PLOTid==1&focal.tree==1)
test_set$MDI <- sqrt((cos(test_set$angle_deg))^2 + (sin(test_set$angle_deg))^2)

test_set2<-filter(together2,SITEid == "AS")
test_set3<-test_set2%>%
  group_by(PLOTid, focal.tree)%>%
  mutate(MDI = sqrt((cos(sum(test_set$angle_deg)))^2 + (sin(sum(test_set$angle_deg)))^2))

#test again
test_set3 <- together2 %>%
  filter(SITEid == "AS") %>%
  group_by(PLOTid, focal.tree) %>%
  mutate(
    MDI = sqrt(sum(cos(angle_deg))^2 + sum(sin(angle_deg))^2)) %>%
  ungroup()
#values way too large





