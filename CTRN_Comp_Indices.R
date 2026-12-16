#Generating competition indices for CTRN control plots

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
#make coefficient variable, group by focal tree, calculate 1/number of comp trees, multiply
#restructure dataset to try out the Mingling index (smaller version)

# species<-locs[,c(1:3,6)]
# species$competitor.tree<-species$TREE
# species$competitor.SPP<-species$SPP
# species_comp<-species[,c(1,2,5,6)]
# 
# smaller_dat<-filter(big.df,SITEid=="KI")
# smallest_dat<-filter(smaller_dat, uid == "KI.5.2009")
# smallest_dat$comp.dum<-1
# 
# smaller_sums<-smallest_dat%>%
#   group_by(focal.tree)%>%
#   summarise(n.comp.trees = sum(comp.dum))
# 
# KI_small<-left_join(smallest_dat, smaller_sums)
# 
# smaller_dat2<-left_join(KI_small,species_comp)
# 
# smaller_dat2$v<-ifelse(smaller_dat2$SPP==smaller_dat2$competitor.SPP,0 ,1)
# one.tree<-filter(smaller_dat2, focal.tree == 1)
# 
# mingling <-sum(one.tree$v)*(1/one.tree$n.comp.trees) #success

#need to loop over uid, group by plot and sum dummy variable to get number of comp trees
#then make sure to group by focal tree to sum v values
#loop for prep
big.df$comp.dum<-1
ming.list<-unique(big.df$uid) #make list of uid values

results.ming <- vector("list", length(ming.list))
for (j in seq_along(ming.list)) {
  
  i <- ming.list[j]
  
  sub <- subset(big.df, uid == i) #subset dataset
  
  results.ming[[j]] <- sub %>%
    dplyr::group_by(focal.tree) %>%
    dplyr::summarise(
      n.comp.trees = sum(comp.dum, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(uid = i)
  
}

ming.df<-bind_rows(results.ming)

big.df2<-left_join(big.df, ming.df)

big.df2$v<-ifelse(big.df2$SPP==big.df2$comp.spp,0 ,1)
#loops to calculate the index
uids <- unique(big.df2$uid)
results <- list()
k <- 1

for (uid_value in uids) {
  tree_ids <- unique(
    big.df2$focal.tree[big.df2$uid == uid_value]
  )
  
  for (tree_id in tree_ids) {
    one.tree <- dplyr::filter(
      big.df2,
      uid == uid_value,
      focal.tree == tree_id
    )
    
    results[[k]] <- data.frame(
      uid = uid_value,
      focal.tree = tree_id,
      mingling = sum(one.tree$v, na.rm = TRUE) /
        one.tree$n.comp.trees[1]
    )
    
    k <- k + 1
  }
}

results <- dplyr::bind_rows(results)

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


###Biging and Dobbertin
big.and.dob<-function(CCi, CCj, distance)
{
  big.and.dob = (CCi/CCj)*(distance+1)
}

big.df$big.and.dob<-big.and.dob(CCi = big.df$CC.comp, big.df$CC.focal, distance = big.df$distance)

##TDM#####
#filter for unique uid, then filter for focal each focal tree, feed in dbh focal and vector of comp dbhs
results <- big.df |>
  dplyr::group_by(uid, focal.tree) |>
  dplyr::summarise(
    tdm = TDM(DBH[1], comp.DBH),
    .groups = "drop"
  )

##SCI##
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
#need to convert azimuths

azimuth <- function(focal_x, focal_y, competitor_x, competitor_y) {
  dx <- competitor_x - focal_x
  dy <- competitor_y - focal_y
  
  (atan2(dx, dy) * 180 / pi + 360) %% 360 #gives angle in degrees
}


together2$azimuth<-azimuth(focal_x=together2$focal.X, focal_y=together2$focal.Y,
                           competitor_x = together2$comp.X,competitor_y = together2$comp.Y)

just_az<-select(together2, c(SITEid,PLOTid, focal.tree, competitor.tree, azimuth))

big.df<-left_join(big.df, just_az)


sci_by_plot <- big.df %>%
  group_by(uid, focal.tree) %>%
  summarise(
    sci = SCI(distance, azimuth, comp.DBH),
    .groups = "drop"
  )

#MDI##
#calculate angle
together2$angle_deg <- (atan2(
  together2$comp.X - together2$focal.X, 
  together2$comp.Y - together2$focal.Y   
)) #DONT CONVERT TO DEGREES, this should give angle in radians? sin and cos functions take angle in radians

#test for one plot and focal tree
test_set<-filter(together2,SITEid == "SA"&PLOTid==1&focal.tree==1)

test_set$MDI <- sqrt((cos(sum(test_set$angle_deg)))^2 + (sin(sum(test_set$angle_deg)))^2)

#break into parts
test_set$cos<-cos(test_set$angle_deg)
test_set$sin<-sin(test_set$angle_deg)

test_set$sum_cos<-sum(test_set$cos)
test_set$sum_sin<-sum(test_set$sin)

test_set$square_cos<-test_set$cos^2
test_set$square_sin<-test_set$sin^2

test_set$test_mdi<-test_set$square_cos+test_set$square_sin

test_set$MDI<-sqrt(test_set$square_cos+test_set$square_sin)

MDI <- sqrt(
  sum(cos(test_set$angle_deg))^2 +
    sum(sin(test_set$angle_deg))^2
)

#try different way of estimating bearing



#example

focal <- c(-15.474540, 31.7274111)  

neighbors <- data.frame(
  lon = c(-15.4739, -15.4752),
  lat = c(31.7280, 31.7269)
)

neighbors$bearing_deg <- geosphere::bearing(
  p1 = matrix(focal, nrow = 1),
  p2 = as.matrix(neighbors[, c("lon", "lat")])
) %% 360

neighbors$deg_radians<-neighbors$bearing_deg*(pi/180)

###Another test
test_set<-filter(together2,SITEid == "AS"&PLOTid==2&focal.tree==1)
test_set$MDI <- sqrt(sum(cos(test_set$angle_deg))^2 + sum(sin(test_set$angle_deg))^2)



#test with fake data
d <- data.frame(
  tree = c("B", "C", "D", "E"),
  angle = c(0, 45, 90, 180)
)

a <- d$angle * pi / 180
cos_a<-cos(a)

MDI <- sqrt(sum(cos(a))^2 + sum(sin(a))^2)

MDI <- sqrt(sum(cos(0.18))^2 + sum(sin(0.18))^2)
#Canham et al.###
#define the likelihood function
#R*(DBH^a)/(distance^b), using anneal function to optimize heygi
PE$y<-PE$comp.DBH/PE$distance
PE<-filter(PE, y<1)
plot(PE$y)
hist(PE$y)
library(likelihood)
likfunc = function(r,comp.DBH,a,distance,b){
  (r*(comp.DBH^a)/(distance^b))               
}


par<-list(r = 1, a = 1, b = 1)
var<-list(comp.DBH = "comp.DBH", distance = "distance")
par_lo<-list(r = 0, a = 0, b = 0)
par_hi<-list(r=1, a=1, b=1)
var$x <- "y"
var$shape1 <-"predicted"
var$shape2<-"predicted"
var$log<-TRUE
results<-anneal(model = likfunc, par = par, var = var, source_data = PE,
       par_lo = par_lo, par_hi = par_hi, pdf = dbeta, dep_var = "y",
       max_iter = 999)
results$best_pars

#test 2
mean_model <- function(r, a, b, comp.DBH, distance) {
  eta <- r * comp.DBH^a / distance^b
  plogis(eta) 
}

beta_from_mean <- function(x, mu, phi, log = FALSE) {
  dbeta(x, shape1 = mu * phi, shape2 = (1 - mu) * phi, log = log)
}

par <- list(r = 1, a = 1, b = 1, phi = 2)

var <- list(
  comp.DBH = "comp.DBH",
  distance = "distance",
  x = "y",
  mu = "predicted",
  log = TRUE
)

par_lo <- list(r = 0, a = 0, b = 0, phi = 1e-6)
par_hi <- list(r = 1, a = 1, b = 1, phi = 1000)

results <- anneal(
  model = mean_model,
  par = par,
  var = var,
  source_data = PE,
  par_lo = par_lo,
  par_hi = par_hi,
  pdf = beta_from_mean,
  dep_var = "y",
  max_iter = 1000
)
results$best_pars


#test 3
likfunc <- function(r, a, comp.DBH, distance) {
  eta <- r * comp.DBH^a / distance
  plogis(eta)  #this function keeps the estimated mean between 0 and 1, standard of the beta
}

shape1_fun <- function(predicted, phi) predicted * phi
shape2_fun <- function(predicted, phi) (1 - predicted) * phi

par <- list(r = 1, a = 1, phi = 10)

var <- list(
  comp.DBH = "comp.DBH",
  distance = "distance",
  x = "y",
  shape1 = shape1_fun,
  shape2 = shape2_fun,
  phi = "phi",
  log = TRUE
)

par_lo <- list(r = 0, a = 0, phi = 0.001)
par_hi <- list(r = 1, a = 1, phi = 100)

results <- anneal(
  model = likfunc,
  par = par,
  var = var,
  source_data = PE,
  par_lo = par_lo,
  par_hi = par_hi,
  pdf = dbeta,
  dep_var = "y",
  max_iter = 999
)


###canham local example#####
trees <- data.frame(
  tree = 1:6,
  species = c("BF", "RS", "BF", "RS", "BF", "RS"),
  dbh = c(25, 20, 15, 25, 18, 10),
  x = c(0, 2, 0, -4, 3, -3.6),
  y = c(0, 0, 3, 0, 4, -4.8),
  BAI = c(7.55, 6.74, 5.45, 6.92, 8.47, 6.51)
)

# do BF first
focal_BF <- trees[trees$species == "BF",]

# Pair every focal BF with every tree in the plot
pairs <- merge(
  focal_BF,
  trees,
  by = NULL,
  suffixes = c("_focal", "_neighbor")
)

# Remove each focal tree paired with itself
pairs <- pairs[  pairs$tree_focal != pairs$tree_neighbor,]

# Calculate distance
pairs$distance <- sqrt(
  (pairs$x_focal - pairs$x_neighbor)^2 +
    (pairs$y_focal - pairs$y_neighbor)^2
)

# Calculate each neighbor's unweighted NCI contribution
pairs$nci <-
  pairs$dbh_neighbor^2 /
  pairs$distance

# Sort the long focal-neighbor table
pairs <- pairs[order(pairs$tree_focal,pairs$tree_neighbor),]

# View the focal-neighbor calculations
pairs_view <- pairs[, c(
  "tree_focal",
  "tree_neighbor",
  "species_neighbor",
  "dbh_neighbor",
  "distance",
  "nci"
)]

# Sum neighbor contributions by focal tree and neighbor species
species_nci <- aggregate(
  nci ~
    tree_focal +
    species_neighbor,
  data = pairs,
  FUN = sum
)

# Convert to one row per focal tree
nci_wide <- reshape(
  species_nci,
  idvar = "tree_focal",
  timevar = "species_neighbor",
  direction = "wide"
)

# Rename the NCI columns
names(nci_wide) <- sub(
  "nci",
  "Z",
  names(nci_wide),
  fixed = TRUE
)

names(nci_wide)[
  names(nci_wide) == "tree_focal"
] <- "focal_tree"

# Add focal-tree DBH and BAI
model_data <- merge(
  focal_BF[, c(
    "tree",
    "dbh",
    "BAI"
  )],
  nci_wide,
  by.x = "tree",
  by.y = "focal_tree"
)

# Rename focal-tree columns
names(model_data)[
  names(model_data) == "tree"
] <- "focal_tree"

names(model_data)[
  names(model_data) == "dbh"
] <- "focal_dbh"

# Sort final modeling data
model_data <- model_data[
  order(model_data$focal_tree),
]

# Save the BF focal-tree results from this plot
plot1_data <- model_data

# For this one-plot teaching example
all_plots <- plot1_data

# ============================================================
# lambda_RS = 0.0
# ============================================================
all_plots$NCI_0 <-
  all_plots$Z.BF +
  0.0 * all_plots$Z.RS

fit_0 <- lm(log(BAI) ~ NCI_0,data = all_plots)

# ============================================================
# lambda_RS = 0.5
# ============================================================
all_plots$NCI_05 <-
  all_plots$Z.BF +
  0.5 * all_plots$Z.RS

fit_05 <- lm(log(BAI) ~ NCI_05,data = all_plots)

# ============================================================
# lambda_RS = 1.0
# ============================================================
all_plots$NCI_10 <-
  all_plots$Z.BF +
  1.0 * all_plots$Z.RS

fit_10 <- lm(log(BAI) ~ NCI_10,data = all_plots)

# ============================================================
# lambda_RS = 1.5
# ============================================================
all_plots$NCI_15 <- all_plots$Z.BF +
  1.5 * all_plots$Z.RS

fit_15 <- lm(log(BAI) ~ NCI_15,data = all_plots)

# ============================================================
# lambda_RS = 2.0
# ============================================================
all_plots$NCI_20 <-
  all_plots$Z.BF +
  2.0 * all_plots$Z.RS

fit_20 <- lm(log(BAI) ~ NCI_20,data = all_plots)

# ============================================================
# Compare the candidate lambda values
# ============================================================
profile <- data.frame(
  lambda_RS = c(0.0,0.5,1.0,1.5,2.0),
  C = c(
    -coef(fit_0)[["NCI_0"]],
    -coef(fit_05)[["NCI_05"]],
    -coef(fit_10)[["NCI_10"]],
    -coef(fit_15)[["NCI_15"]],
    -coef(fit_20)[["NCI_20"]]
  ),
  RSS = c(
    sum(residuals(fit_0)^2),
    sum(residuals(fit_05)^2),
    sum(residuals(fit_10)^2),
    sum(residuals(fit_15)^2),
    sum(residuals(fit_20)^2)
  ),
  logLik = c(
    as.numeric(logLik(fit_0)),
    as.numeric(logLik(fit_05)),
    as.numeric(logLik(fit_10)),
    as.numeric(logLik(fit_15)),
    as.numeric(logLik(fit_20))
  )
)

profile

# Candidate with the largest log-likelihood
best <- profile[
  which.max(profile$logLik),
]

# Final species-specific lambda values
lambda <- c(
  BF = 1,
  RS = best$lambda_RS
)
