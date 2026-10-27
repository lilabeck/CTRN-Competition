#Script for calculating inter-tree distance of all control plots for CTRN

locs <- read.csv("Tree_locations_species.csv")
locs$uid<-paste0(locs$SITEid,".",locs$PLOTid) #create unique site-plot id
control<-filter(locs, uid=="AS.2"|uid=="DR.5"|uid=="GR.4"|uid=="HR.2"|uid=="KI.5"|uid=="LM.2"|uid=="LT.4"|
                  uid=="PA.5"|uid=="PE.1"|uid=="RC.7"|uid=="RR.3"|uid=="SA.1"|uid=="SC.1"|uid=="SR.1"|uid=="WB.4") #filter control plots
standlist<-unique(control$uid) #create list of unique site/plot combos

results <- vector("list", length(standlist)) #give the results a place to go

for (j in seq_along(standlist)) {
  
  i <- standlist[j] #each unique observation in standlist gets selected to be i
  
  ex <- subset(control, uid == i) #subset the dataframe
  ex[is.na(ex)] <- 0
  ex <- filter(ex, DIST > 0) %>%
    mutate(k = 1)
  
  ex <- ex %>%
    full_join(ex, by = "k", suffix = c(".x", ".y")) %>%
    mutate(
      dist = sqrt((X.x - X.y)^2 + (Y.x - Y.y)^2)
    ) %>%
    select(-k)
  
  results[[j]] <- ex %>% #save the results into the results vector that has already been created
    transmute(
      SITEid = SITEid.x,
      PLOTid = PLOTid.x,
      focal.tree = TREE.x,
      competitor.tree = TREE.y,
      distance = dist
    ) %>%
    filter(distance > 0) %>%
    arrange(SITEid, PLOTid, focal.tree, competitor.tree)
}

new.df<-bind_rows(results) #bind all results into dataframe

unique(new.df$SITEid)

write.csv(new.df, "CTRN_distance.csv")
