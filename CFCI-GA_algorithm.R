# ---------------------------
# LIBRARY IMPORTS
# ---------------------------
# Load necessary libraries
library(arules)   # For Apriori algorithm (association rule mining)
library(dplyr)    # For data manipulation (e.g., mutate, filter)
library(ggplot2)  # For data visualization (plots)
library(tidyverse)# For data wrangling and visualization
library(GA)       # For genetic algorithm optimization

library(clusterCrit)
library(cluster)

library(openxlsx)
setwd("D:/R Codes/CIS Clustering")
# ---------------------------
# FUNCTION: RemoveSubsets
# Purpose: Remove redundant subsets from frequent itemsets
# Input: freqItemSets (frequent itemsets)
# Output: Unique itemsets without subsets
# ---------------------------
RemoveSubsets<- function(freqItemSets){
  
  lst <- unique(freqItemSets)
  lstu=as(items(lst),"list")
  m <- combn(lstu, 2)           # 2-row matrix of non-self pairwise combinations of values
  n <- combn(length(lstu), 2)   # 2-row matrix of non-self pairwise combination of index
  issubset <- t(sapply(list(c(1,2),c(2,1)), function(z) mapply(function(x,y) all(x %in% y), m[z[1],], m[z[2],])))
  discard <- c(n*issubset)[c(n*issubset)>0]
  ans <- lst[-discard]
  return(ans)
}
# ---------------------------
# FUNCTION: Preprocessing_Data
# Purpose: Generate frequent itemsets from data via Apriori algorithm
# Inputs:
#   D: Input dataset (data frame)
# Output: transformed data
# ---------------------------
PreprocessingData <- function(D,todiscretize=TRUE) {
  # Transform continuous features into intervals (assuming D is a data frame)
  #D_transformed <- D %>%
  ### discretize all numeric columns differently
  if (todiscretize){
    D_transformed<-D
    for (col in names(D)) {
      if (is.numeric(D[[col]])) {
        # Discretize continuous variables
        D_transformed[[col]] <- discretize(D[[col]], method = Bining, breaks = nbins # cluster, frequency,interval
        )
      } else if (is.factor(D[[col]]) || is.character(D[[col]])) {
        # Convert categorical variables to integer
        D_transformed[[col]] <- as.integer(factor(D[[col]]))
      }
    }
  }else{
    D_transformed<-D
    for (col in names(D)) {
      if (is.factor(D[[col]]) || is.character(D[[col]])) {
        # Convert categorical variables to integer
        D_transformed[[col]] <- as.integer(factor(D[[col]]))
      } 
    }   
  }
  
  #D_transformed <- discretizeDF(D, default = list(
  #  method = "interval", breaks = nbins # cluster, frequency,interval
  #))
  return(D_transformed)
}

# ---------------------------

# ---------------------------
# FUNCTION: CreateFreqItemSets
# Purpose: Generate frequent itemsets from data via Apriori algorithm
# Inputs:
#   D: Input dataset (data frame)
#   minsup: Minimum support threshold
#   nbins: Number of bins for discretizing numeric columns
#   targetIt: Apriori target type (e.g., "frequent", "closed")
# Output: List of frequent itemsets and transformed transactional data
# ---------------------------
CreateFreqItemSets <- function(D_transformed, minsup,nbins, Bining, targetIt="frequent") {
  
  # Convert the data set to a transactional data set
  D_transactions <- as(D_transformed, "transactions")
  trans <- transactions(D_transformed)
  # Run the Apriori algorithm to find frequent itemsets
  freqItemSets <- apriori(trans, parameter = list(minlen=1, support = minsup, target = targetIt))
  
  # Eliminate subsets from frequent itemsets
  #freqItemSets <- unique(freqItemSets)
  #  Remove One-Itemsets
  #freqItemSets <- subset(freqItemSets, length(items(freqItemSets)) > 1)
  
  
  # Order frequent itemsets by support
  freqItemSets <- sort(freqItemSets, by = "support", decreasing = TRUE)
  # Remove subset from frequent itemsets
  #freqItemSets <- RemoveSubsets(freqItemSets)
  return(list(fItems=freqItemSets,DS=trans))
}

# ---------------------------
# FUNCTION: CreateCentroids
# Purpose: Select k initial centroids using Fi-distance maximization
# Inputs:
#   freqItemSets: Frequent itemsets
#   k: Number of clusters/centroids
# Output: Selected centroid itemsets
# ---------------------------
CreateCentroids <- function(freqItemSets, k) {
  
  # Get the itemset with the maximum support
  index_c <- c(1)
  #centroids <- c(centroids, list(itemset1))
  
  # Add remaining centroids based on Fi-distance
  while (length(index_c) < k) {
    print(paste("Iteration for ",length(index_c)))
    max_distance <- -Inf
    best_itemset<-0
    for (i in seq_along(freqItemSets)) {
      itemset_i <- freqItemSets[i]
      centroids<-freqItemSets[index_c]
      # Calculate Fi-distance (assuming Fi-distance is defined as the maximum distance from existing centroids)
      # Compute pairwise distances and sum them
      best_distance <- -Inf
      for (j in 1:(length(centroids))) {
        if (!(i %in% index_c)){
          distance <- FiDistance(itemset_i, centroids[j])
          if (best_distance < distance){
            best_distance<-distance
          }
        }
      }
      
      if (best_distance > max_distance) {
        max_distance <- best_distance
        best_itemset <- i
      }
    }
    if (best_itemset>0){
      index_c<-c(index_c,best_itemset)}
    #centroids <- c(centroids, list(best_itemset))
  }
  print("\n🔹 Selected K Maximally Dispersed Centroids without GA:")
  print(index_c)
  return(index_c)
}

# ---------------------------
# FUNCTION: SelectCentroids
# Purpose: Manually select centroids by indices (for testing)
# Inputs:
#   freqItemSets: Frequent itemsets
#   k: Number of centroids (unused, kept for consistency)
#   i, j: Indices of centroids to select
# Output: Selected centroid itemsets
# ---------------------------
SelectCentroids <- function(freqItemSets, k,i,j) {
  centroids <- c(i,j)
  return(freqItemSets[centroids])
}

# ---------------------------
# FUNCTION: find_nearest_neighbors
# Purpose: Find m nearest neighbors for each centroid using Fi-distance
# Inputs:
#   centroids: Current centroids
#   freqItemSets: All frequent itemsets
#   m: Number of neighbors per centroid
# Output: Matrix of neighbor indices (one row per centroid)
# ---------------------------
find_nearest_neighbors <- function(centroids, freqItemSets, m) {
  centroid_neighbors <- matrix(0,nrow=length(centroids),ncol=m)
  if (m>0){
    for (j in seq_along(centroids)) {
      distances <- integer(length(freqItemSets))
      for (i in seq_along(freqItemSets)) {
        itemset_i <- freqItemSets[i]
        distances[i] <- FiDistance(itemset_i, freqItemSets[centroids[j]])
      }
      # Calculate Fi-distance (assuming Fi-distance is defined as the maximum distance from existing centroids)
      k<-2
      n<-1
      sorted_indices <- order(distances)
      neighbors=integer(m)
      while(k<=length(freqItemSets)&(n<=m)){
        if(!(sorted_indices[k] %in% centroid_neighbors) & !(sorted_indices[k] %in% centroids) ){
          neighbors[n]<-sorted_indices[k]
          n<-n+1
        }
        k<-k+1
      }
      
      print(paste("neighbors"))
      print(neighbors)
      centroid_neighbors[j,] <- neighbors
      
      #centroid_neighbors<- list(centroid_neighbors,freqItemSets[sorted_indices])
    }
  }
  return(centroid_neighbors)
}

# ---------------------------
# FUNCTION: CreateClusters
# Purpose: Assign data points to clusters based on centroid similarity
# Inputs:
#   D: Transactional data
#   freqItemSets: All frequent itemsets
#   centroids: Current centroids
#   centroid_neighbors: Nearest neighbors of centroids
# Output: Cluster assignments for each data point

# ---------------------------
# FUNCTION: CreateClusters_FiDistance
# Purpose: Assign data points to clusters based on FiDistance similarity
# Inputs:
#   D: Transactional data
#   freqItemSets: All frequent itemsets
#   centroids: Current centroids
#   centroid_neighbors: Nearest neighbors of centroids
# Output: Cluster assignments for each data point
# ---------------------------
CreateClusters_FiDistance <- function(D, freqItemSets, centroids, centroid_neighbors) {
  clusters <- list()
  dfdist<-data.frame(Center=c(1),Sim=c(0),Sim_n=c(0),Supp=c(0),Len=c(0))
  for (i in seq_len(nrow(D))) {
    print(paste(" Calculate distance to each centroid for data point ",i))
    datapoint <- D[i, ]
    # Calculate distance to each centroid using the provided formula
    for (j in seq_len(length(centroids))) {
      if (length(centroid_neighbors)>=0)
        neighbor_itemsets <-  freqItemSets[centroid_neighbors[j,]]
      max_distance <- -Inf
      best_itemset <- NULL
      best_length<- 0
      best_supp<- 0
      
      x<-freqItemSets[centroids[j]]
      x_supp<-quality(x)$support
      x_length=sum(as(items(x),"matrix"))
      #distance<-FiDistance(x,datapoint)
      distance<-Membership(x,datapoint)#*x_supp#/x_length
      if ((distance > max_distance)) {
        max_distance <- distance
        best_itemset <- x
        best_length=x_length
        best_supp=x_supp
      }
      
      max_distance_n <- -Inf
      best_itemset_n <- NULL
      best_length_n<- 0
      best_supp_n<- 0
      neighbor_sdist<-Inf
      for (jj in seq_len(length(neighbor_itemsets))){
        x<-neighbor_itemsets[jj]
        x_supp<-quality(x)$support
        x_length=sum(as(items(x),"matrix"))
        neighbor_sdist<-min(neighbor_sdist,Membership(x,datapoint))#*x_supp#/x_length
      }
      if(is.null(best_itemset))
        dfdist[j,] <- c(j,max_distance,neighbor_sdist,0)
      else
        dfdist[j,] <- c(j,max_distance,neighbor_sdist,best_supp,best_length)     
    }
    # Assign datapoint to the closest centroid
    dfdist<-dfdist[order(dfdist$Sim,dfdist$Sim_n, -dfdist$Supp,-dfdist$Len), ]
    closest_centroid <- head(dfdist$Center,1)#which.max(distances)  # Use which.max because higher value = closer
    clusters[i] <- closest_centroid}
  
  return(clusters)
}


# ---------------------------
# FUNCTION: FiDistance
# Purpose: Calculate dissimilarity between two itemsets (Jaccard-based)
# Inputs: Two itemsets
# Output: Fi-distance metric (higher >>>1: more Dissimilar , >>>0: Similar)
# ---------------------------
FiDistance <- function(itemset1, itemset2) {
  # Placeholder for Fi-distance calculation
  # Replace this with your actual Fi-distance implementation
  x=as(items(itemset1),"matrix")
  suppx=quality(itemset1)$support
  y=as(items(itemset2),"matrix")
  suppy=quality(itemset2)$support
  FiDist=(1-(2*sum(x&y)/(sum(x)+sum(y))))#*abs(suppx-suppy)#*sqrt(sum((x - y)^2))
  #FiDist= 1- sum(x & y) / sum(x | y)
  return(FiDist)
}

# ---------------------------
# FUNCTION: Membership
# Purpose: Calculate dissimilarity between two itemsets (Jaccard-based)
# Inputs: Two itemsets
# Output: Fi-distance metric (higher = more dissimilar)
# ---------------------------
Membership <- function(Centroid,DataPoint) {
  y=as(items(DataPoint),"matrix")
  x=as(items(Centroid),"matrix")
  # Placeholder for Fi-distance calculation
  # Replace this with your actual Fi-distance implementation
  #DegreeM= sum(x & y)/sum(x | y)*suppx
  
  suppx=quality(Centroid)$support
  #DegreeM=(2*sum(x&y)/(sum(x)+sum(y)))*suppx#*sqrt(sum((x - y)^2))
  DegreeM=(1-(2*sum(x&y)/(sum(x)+sum(y))))*sqrt(sum((x - y)^2))
  return(DegreeM)
}

# Fitness Function for GA (Maximizing Dispersion)
fitness_function <- function(freqItemSets,selected_indices) {
  selected <- freqItemSets[which(selected_indices==1)]  # Extract selected itemsets
  if (length(selected) < 2) return(0)  # Return 0 if less than 2 centroids
  
  # Compute pairwise distances and sum them
  total_distance <- 0
  for (i in 1:(length(selected) - 1)) {
    for (j in (i + 1):length(selected)) {
      total_distance <- total_distance + FiDistance(selected[i], selected[j])
    }
  }
  #message(paste("\nItemsets=",selected_indices,", Fit=", total_distance))
  
  return(total_distance/length(selected))  # Higher distance = better selection
}


# ---------------------------
# FUNCTION: CreateCentroids_wGA
# Purpose: Use genetic algorithm to find maximally dispersed centroids
# Inputs:
#   freqItemSets: All frequent itemsets
#   k: Number of centroids
# Output: Optimized centroids via GA
# ---------------------------
# Objective function (example: sum of selected indices)

# Custom function to generate initial population with exactly k ones
generate_population <- function(freqItemSets,N, pd, k) {
  population <- matrix(0, nrow = N, ncol = pd)
  for (i in 1:N) {
    ones_indices <- sample(1:pd, k)
    population[i, ones_indices] <- 1
  }
  if (k<5){
    # Get the itemset with the maximum support
    index_c <- c(1)
    #centroids <- c(centroids, list(itemset1))
    
    # Add remaining centroids based on Fi-distance
    while (length(index_c) < k) {
      print(paste("Iteration for ",length(index_c)))
      max_distance <- -Inf
      for (i in seq_along(freqItemSets)) {
        itemset_i <- freqItemSets[i]
        centroids<-freqItemSets[index_c]
        # Calculate Fi-distance (assuming Fi-distance is defined as the maximum distance from existing centroids)
        # Compute pairwise distances and sum them
        best_distance <- -Inf
        for (j in 1:(length(centroids))) {
          if (!(i %in% index_c)){
            distance <- FiDistance(itemset_i, centroids[j])
            if (best_distance < distance){
              best_distance<-distance
            }
          }
        }
        #distance <- max(sapply(centroids, function(c) FiDistance(itemset_i, c)))
        
        if (best_distance > max_distance) {
          max_distance <- best_distance
          best_itemset <- i
        }
      }
      index_c<-c(index_c,best_itemset)
    }
    population[1, ] <- 0
    population[1, index_c] <- 1
  }
  return(population)
}

# Mutation function that ensures exactly k ones
mutate_function <- function(object, parent) {
  pop <- parent <- as.vector(object@population[parent, ])
  if (runif(1) < object@pmutation) {
    ones_indices <- which(pop == 1)
    zeros_indices <- which(pop == 0)
    if (length(ones_indices) > 0 && length(zeros_indices) > 0) {
      pop[sample(ones_indices, 1)] <- 0
      pop[sample(zeros_indices, 1)] <- 1
    }
  }
  return(pop)
}

# Custom crossover function
crossover_function <- function(object, parents) {
  parents <- object@population[parents, , drop = FALSE]
  parent1<-parents[1, ]
  parent2<-parents[2, ]
  pd<-object@nBits
  cut_point <- sample(2:(pd - 1), 1)
  children <- matrix(as.double(NA), nrow = 2, ncol = pd)
  fitnessChildren <- rep(NA, 2)
  if(cut_point<pd){
    children[1,] <- c(parent1[1:cut_point], parent2[(cut_point + 1):pd])
    children[2,] <- c(parent2[1:cut_point], parent1[(cut_point + 1):pd])
  }else{
    children[1,] <- c(parent1[1:cut_point])
    children[2,] <- c(parent2[1:cut_point])
  }
  # Ensure exactly k ones in child
  for(j in seq(1:2)){
    child<-children[j,]
    while (sum(child) != k) {
      ones_indices <- which(child == 1)
      zeros_indices <- which(child == 0)
      if (sum(child) > k) {
        child[sample(ones_indices, 1)] <- 0
      } else {
        child[sample(zeros_indices, 1)] <- 1
      }
    }
    children[j,]<-child
  }
  out <- list(children = children, fitness = fitnessChildren)
  return(out)
}


CreateCentroids_wGA <- function(freqItemSets, k) {
  n_itemsets <- length(freqItemSets)  # Total number of itemsets
  # Parameters
  N <- 10  # Population size
  pd <- n_itemsets  # Number of centroids (chromosome length)
  max_iter <- 100  # Maximum generations
  mutation_rate = 0.1
  
  # Run the Genetic Algorithm
  GA_result <- ga(
    type = "binary",
    fitness = function(x) fitness_function(freqItemSets,x),
    nBits = pd,
    popSize = N,
    maxiter = max_iter,
    run = 50,
    mutation = mutate_function,
    crossover = crossover_function,
    suggestions = generate_population(freqItemSets,N, pd, k)
  )
  
  # Best solution found
  # 6️⃣ Extract Best Centroids
  best_solution <- which(GA_result@solution[1,]==1)
  best_centroids <- freqItemSets[best_solution]
  
  # Print Results
  print("\n🔹 Selected K Maximally Dispersed Centroids with GA:")
  print(best_solution)
  return(best_solution)
}

# ---------------------------
# MAIN CFI-ALGORITHM FUNCTIONS
# ---------------------------
CFI_algorithm_Select <- function(D, minsup, k,m, nbins,Bining,  targetIt,t_label,file) {
  # Step 1: Create frequent itemsets
  PData<-PreprocessingData(D,TRUE)
  Res<- CreateFreqItemSets(PData, minsup,nbins,Bining, targetIt)
  freqItemSets<- Res$fItems
  DT<- Res$DS
  Max_Acc<--Inf
  best_i<-0
  best_j<-0
  # Step 2: Create centroids
  for (i in 1:(length(freqItemSets)-1)){ 
    for (j in (i+1):length(freqItemSets)) {
      centroids <- c(i,j)#SelectCentroids(freqItemSets, k,i,j)  
      centroid_neighbors <- find_nearest_neighbors(centroids, freqItemSets, m)
      # Step 3: Create clusters
      clusters <- CreateClusters_FiDistance(DT, freqItemSets,centroids,centroid_neighbors)
      dt <- t_label$V3
      d3 <- as.integer(clusters)
      Acc<-sum(d3==dt)/length(dt)
      
      message(paste("Target=",targetIt," ,Bins=(",nbins[1],",",nbins[2], "),i=",i,",j=",j, " , m=",m, " ,Acc=",sum(d3==dt)/length(dt)))
      writeLines(paste("Target=",targetIt," ,Bins=(",nbins[1],",",nbins[2], "),i=",i,",j=",j," , m=",m, " ,Acc=",sum(d3==dt)/length(dt)), file)
      
      if (Acc>Max_Acc){
        Max_Acc<-Acc
        best_i<-i
        best_j<-j
      }
    }
  }
  
  message(paste("Best Target=",targetIt,", i=",best_i,",j=",best_j, " , m=",m, " ,Acc=",Max_Acc))
  # Step 2: Create centroids
  centroids <- c(best_i,best_j)  
  centroid_neighbors <- find_nearest_neighbors(centroids, freqItemSets, m)
  # Step 3: Create clusters
  clusters <- CreateClusters_FiDistance(DT, freqItemSets,centroids,centroid_neighbors)
  return(list(centroids = centroids, clusters = clusters, Data_T=DST))
}

# ---------------------------
# MAIN CFI-ALGORITHM FUNCTIONS
# ---------------------------
CFI_algorithm <- function(D, minsup, k,m, nbins,Bining, targetIt, t_label, file, GA=FALSE) {
  PData<-PreprocessingData(D,TRUE)
  # Step 1: Create frequent itemsets
  print("Create frequent itemsets")
  Res<- CreateFreqItemSets(PData, minsup,nbins,Bining, targetIt)
  freqItemSets<- Res$fItems
  if (length(freqItemSets)<k){
    print("\n🔹 Enough frequent itemsets to start clustering.")
    return(NULL)
  }
  
  DT<- Res$DS
  # Step 2: Create centroids
  print(length(freqItemSets))
  print("Create centroids")
  #centroids <- CreateCentroids(freqItemSets, k)
  if (GA) {
    centroids <- CreateCentroids_wGA(freqItemSets, k)
  }else{
    centroids <- CreateCentroids(freqItemSets, k)
  }
  print("Create centroid neighbors")
  centroid_neighbors <- find_nearest_neighbors(centroids, freqItemSets, m)
  # Step 3: Create clusters
  print("Assign data to centroid")
  clusters <- CreateClusters_FiDistance(DT, freqItemSets,centroids,centroid_neighbors)
  return(list(centroids = centroids, clusters = clusters))
}

#-------------------------------------------
get_dataset_params <- function(n_dataset) {
  # Validate input
  if (!is.numeric(n_dataset) || n_dataset < 1 || n_dataset > 15 || n_dataset %% 1 != 0) {
    stop("n_dataset must be an integer between 1 and 15")
  }
  
  # Use switch to return predefined values for each n_dataset
  result <- switch(
    as.character(n_dataset),
    "1" = list(fdata="data/flame.txt", ccol = 3, addcol = 0, sep = "\t", k = 2, w_Head = FALSE),
    "2" = list(fdata = "data/path.txt", ccol = 3, addcol = 0, sep = "\t", k = 3, w_Head = FALSE),
    "3" = list(fdata = "data/jain.txt", ccol = 3, addcol = 0, sep = "\t", k = 2, w_Head = FALSE),
    "4" = list(fdata = "data/blobs.data", ccol = 3, addcol = 0, sep = ",", k = 5, w_Head = TRUE),
    "5" = list(fdata = "data/leaf.csv", ccol = 1, addcol = 2, sep = ",", k = 30, w_Head = TRUE),
    "6" = list(fdata = "data/avila.txt", ccol = 11, addcol = 0, sep = ",", k = 10, w_Head = FALSE),
    "8" = list(fdata = "data/poker-hand.data", ccol = 11, addcol = 0, sep = ",", k = 11, w_Head = FALSE),
    "9" = list(fdata = "data/iris.data", ccol = 5, addcol = 0, sep = ",", k = 3, w_Head = FALSE),
    "10" = list(fdata = "data/ecoli.csv", ccol = 9, addcol = 0, sep = ",", k = 8, w_Head = FALSE),
    "11" = list(fdata = "data/seeds.txt", ccol = 8, addcol = 0, sep = ",", k = 3, w_Head = FALSE),
    "12" = list(fdata = "data/shuttle.csv", ccol = 11, addcol = 1, sep = ",", k = 7, w_Head = TRUE),
    "13" = list(fdata = "data/wine.data", ccol = 1, addcol = 0, sep = ",", k = 3, w_Head = FALSE),
    "14" = list(fdata = "data/Obesity.csv", ccol = 17, addcol = 0, sep = ",", k = 7, w_Head = TRUE),
    "15" = list(fdata = "data/yeast.data", ccol = 10, addcol = 1, sep = ",", k = 10, w_Head = FALSE),
    stop("Invalid n_dataset value")
  )
  
  return(result)
}
# ---------------------------
# EXAMPLE USAGE
# ---------------------------
# ---------------------------
# Get parameters for dataset 1

for (n_dataset in c(1)){
  params1 <- get_dataset_params(n_dataset)
  fdata<-params1$fdata  
  ccol<-params1$ccol
  addcol<-params1$addcol
  sep=params1$sep
  k <- params1$k
  w_Head=params1$w_Head


D <- read.table(fdata, sep=sep,header = w_Head)
#D <- na.omit(D)
Bining<-"frequency" # cluster, frequency,interval
if (Bining=="frequency"){
  path<-"Results/details_Freq.xlsx"
}else{
  path<-"Results/details_Interval.xlsx"  
}
data<-D[c(-ccol,-addcol)]
vec.na<-which(rowSums(is.na(data)) > 0)
data.na<-data
if (length(vec.na)>0)
  data.na<-data[-vec.na,]
t_label<-D[ccol]
# D <- data.frame(...)  # Replace with your dataset
#m<-2
with_GA<-FALSE
for (with_GA in c(TRUE,FALSE)){
  if (!with_GA)
    bins<-c(0)
  else
    bins<-c(0,1,2)
  
  for (m in bins){
    
    targetIt="closed" # Replace with generator, frequent, closed
    
    Max_Acc<--Inf
    Min_DBI<-Inf
    Min_CI<-Inf
    Max_Sil<--Inf
    Max_CH<--Inf
    
    best_i<-0
    best_c1<-0
    best_c2<-0
    best_c3<-0
    best_c4<-0
    
    best_j<-0
    for (i in seq(4,4,by=1)){
      PData<-PreprocessingData(data,FALSE)
      for(minsup in seq(0.2,0.2,by=0.1)){
        set.seed(129)
        file <- file("output.txt", "a")
        print(paste("Experiments for Bining=",Bining,", Bins=",m,", GA=",with_GA," , minsup=",minsup))
        nbins<-i#c(i,j)
        result <- CFI_algorithm(PData, minsup, k,m, nbins, Bining, targetIt,t_label,file,with_GA)
        if(is.null(result)){
          break
        }else{
          dt <- as.integer(as.factor(t_label[,1]))
          d3 <- as.integer(result$clusters)
          f_d3=paste0('d ',Bining,"-",n_dataset,'_',minsup,'_',i,'_',m,'_',with_GA,'.csv')
          write.csv(d3,file=f_d3,quote=FALSE)
          
          d3.na<-d3
          if (length(vec.na)>0)
            d3.na<-d3[-vec.na]
          df<-data
          df[] <- lapply(df, factor)
          # Convert the categorical data to a numeric matrix for evaluation
          numeric_df <- as.data.frame(lapply(df, function(x) as.numeric(x)))
          sil_can<-silhouette(d3, dist(numeric_df, "canberra"))
          sil_sc<-mean(sil_can[,3])
          CritT<-intCriteria(as(numeric_df,"matrix"),dt,c("C_index","Davies_Bouldin","Calinski_Harabasz","Silhouette"))
          CritP<-intCriteria(as(numeric_df,"matrix"),d3,c("C_index","Davies_Bouldin","Calinski_Harabasz","Silhouette"))
          print("Predicted result ------------")
          print(CritP)
          
          #print(ClusterDaviesBouldinIndex(d3,data)[1])
          #print(ClusterDaviesBouldinIndex(dt,data)[1])
          if (length(vec.na)>0)
            numeric_df<- numeric_df[-vec.na,]
          CritP.na<-intCriteria(as(numeric_df,"matrix"),d3.na,c("Calinski_Harabasz","Silhouette"))
          
          writeLines(paste(Sys.time()," ",fdata,", Target=",targetIt," Bining=",Bining," With GA=",with_GA,", MinSup=",minsup,", Bins(i=",i,") , m=",m, " ,\n Acc=",sum(d3==dt)/length(dt),"c_index =",CritP$c_index," davies_bouldin =",CritP$davies_bouldin," calinski_harabasz ( N,NA) =",CritP$calinski_harabasz,",",CritP.na$calinski_harabasz," silhouette =",CritP$silhouette," , ",CritP.na$silhouette,",",sil_sc), file)
          message(paste(Sys.time()," ",fdata,", Target=",targetIt," Bining=",Bining," With GA=",with_GA,", MinSup=",minsup,", Bins(i=",i,") , m=",m, " , \n Acc=",sum(d3==dt)/length(dt),"c_index =",CritP$c_index," davies_bouldin =",CritP$davies_bouldin," calinski_harabasz ( N,NA) =",CritP$calinski_harabasz,",",CritP.na$calinski_harabasz," silhouette =",CritP$silhouette," , ",CritP.na$silhouette,",",sil_sc))
          
          if (!is.nan(CritP$c_index) && !is.na(CritP$c_index)){
            if (CritP$c_index<Min_CI){
              Min_CI<-CritP$c_index
              best_c1<-i
            }
          }
          if (!is.nan(CritP$davies_bouldin) && !is.na(CritP$davies_bouldin)){
            
            if (CritP$davies_bouldin<Min_DBI){
              Min_DBI<-CritP$davies_bouldin
              best_c2<-i
            }
          }
          if (!is.nan(CritP.na$calinski_harabasz)&& !is.na(CritP.na$calinski_harabasz)){
            
            if (CritP.na$calinski_harabasz>Max_CH){
              Max_CH<-CritP.na$calinski_harabasz
              best_c3<-i
            }
          }
          
          if (!is.nan(sil_sc)&& !is.na(sil_sc)){
            if (sil_sc>Max_Sil){
              Max_Sil<-sil_sc
              best_c4<-i
            }
          }
          
          # write to XLS File
          wb <- loadWorkbook(path)
          Lig_Xls<-2+(i-1)+((minsup*10-1)*8)
          if (with_GA){
            writeData(wb, sheet = n_dataset,sum(d3==dt)/length(dt),startCol=3+(m+1),startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP$c_index,startCol=7+(m+1),startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP$davies_bouldin,startCol=11+(m+1),startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP.na$calinski_harabasz,startCol=15+(m+1),startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,sil_sc,startCol=19+(m+1),startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP$silhouette,startCol=23+(m+1),startRow=Lig_Xls)
            
          }else{
            writeData(wb, sheet = n_dataset,sum(d3==dt)/length(dt),startCol=3,startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP$c_index,startCol=7,startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP$davies_bouldin,startCol=11,startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP.na$calinski_harabasz,startCol=15,startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,sil_sc,startCol=19,startRow=Lig_Xls)
            writeData(wb, sheet = n_dataset,CritP$silhouette,startCol=23,startRow=Lig_Xls)
          }
          saveWorkbook(wb, file = path, overwrite = TRUE)
          #if (!is.nan(CritP$silhouette)&& !is.na(CritP$silhouette)){
          #  if (CritP$silhouette>Max_Sil){
          #    Max_Sil<-CritP$silhouette
          #    best_c4<-i
          #  }
          #}
          if ((sum(d3==dt)/length(dt))>Max_Acc){
            Max_Acc<-sum(d3==dt)/length(dt)
            best_i<-i
          }
          if (ncol(D)==3){
            colnames(D)<-c("V1", "V2","Labels")
            par(mfrow = c(1, 2))
            #d3 <- as.integer(result$clusters)
            plot(D$V1, D$V2,        # x variable, y variable
                 col = dt,                          # colour by species
                 pch = 16,                                    # type of point to use
                 cex = 1,                                     # size of point to use
                 xlab = "V1",                       # x axis label
                 ylab = "V2",                       # y axis label
                 main = "Flame true")     # plot title
            legend("bottomright", legend=1:k,col = 1:k, pch = 16)
            
            
            plot(D$V1, D$V2,        # x variable, y variable
                 col = d3,                          # colour by species
                 pch = 16,                                    # type of point to use
                 cex = 1,                                     # size of point to use
                 xlab = "V1",                       # x axis label
                 ylab = "V2",                       # y axis label
                 main = "Flame Pred")     # plot title
            legend("bottomright", legend=1:k,col = 1:k, pch = 16)
          }
        }
        close(file)
      }
    }
    message(paste("Best Target=",targetIt,", i=",best_i, " , m=",m, " ,Acc=",Max_Acc))
    message(paste("C_index Best Target=",targetIt,", i=",best_c1, " , m=",m, " ,Score=",Min_CI))
    message(paste("Davies_Bouldin Best Target=",targetIt,", i=",best_c2, " , m=",m, " ,Score=",Min_DBI))
    message(paste("Calinski_Harabasz Best Target=",targetIt,", i=",best_c3, " , m=",m, " ,Score=",Max_CH))
    message(paste("Silhouette Best Target=",targetIt,", i=",best_c4, " , m=",m, " ,Score=",Max_Sil))
  }
} 
}
