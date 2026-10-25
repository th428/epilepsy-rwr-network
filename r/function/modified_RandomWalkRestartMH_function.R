create.multiplex.modified <- function(LayersList, include_self_loops = FALSE, ...) {
  if (!class(LayersList) == "list") {
    stop("The input object should be a list of graphs.")
  }
  
  Number_of_Layers <- length(LayersList)
  SeqLayers <- seq(Number_of_Layers)
  Layers_Name <- names(LayersList)
  
  if (!all(sapply(SeqLayers, function(x) is.igraph(LayersList[[x]])))) {
    stop("Not igraph objects")
  }
  
  Layer_List <- lapply(SeqLayers, function (x) {
    if (is.null(V(LayersList[[x]])$name)) {
      LayersList[[x]] <- set_vertex_attr(LayersList[[x]], "name", value = seq(1, vcount(LayersList[[x]]), by = 1))
    } else {
      LayersList[[x]]
    }
  })
  
  ## We simplify the layers
  ## Remove multiple edges but keep/remove self-loops based on the include_self_loops parameter
  Layer_List <- lapply(SeqLayers, function(x) simplify(Layer_List[[x]], remove.multiple = TRUE, remove.loops = !include_self_loops))
  
  ## We set the names of the layers. 
  if (is.null(Layers_Name)) {
    names(Layer_List) <- paste0("Layer_", SeqLayers)
  } else {
    names(Layer_List) <- Layers_Name
  }
  
  ## We get a pool of nodes (Nodes in any of the layers.)
  Pool_of_Nodes <- sort(unique(unlist(lapply(SeqLayers, function(x) V(Layer_List[[x]])$name))))
  
  Number_of_Nodes <- length(Pool_of_Nodes)
  
  Layer_List <- lapply(Layer_List, add.missing.nodes, Number_of_Layers, Pool_of_Nodes)
  
  # We set the attributes of the layer
  counter <- 0 
  Layer_List <- lapply(Layer_List, function(x) { 
    counter <<- counter + 1; 
    set_edge_attr(x, "type", E(x), value = names(Layer_List)[counter])
  })
  
  MultiplexObject <- c(Layer_List, list(Pool_of_Nodes = Pool_of_Nodes,
                                        Number_of_Nodes_Multiplex = Number_of_Nodes, 
                                        Number_of_Layers = Number_of_Layers))
  
  class(MultiplexObject) <- "Multiplex"
  
  return(MultiplexObject)
}

add.missing.nodes <- function (Layers,Nr_Layers,NodeNames) {
  
  add_vertices(Layers,
               length(NodeNames[which(!NodeNames %in% V(Layers)$name)]),
               name=NodeNames[which(!NodeNames %in%  V(Layers)$name)])
}




Random.Walk.Restart.Multiplex.modified <- function(x, MultiplexObject, Seeds, 
                                                   r=0.7, tau, MeanType="Geometric", DispResults="TopScores", ...){
  
  ### We control the different values.
  if (!is(x,"dgCMatrix")){
    stop("Not a dgCMatrix object of Matrix package")
  }
  
  if (!isMultiplex(MultiplexObject)) {
    stop("Not a Multiplex object")
  }
  
  L <- MultiplexObject$Number_of_Layers
  N <- MultiplexObject$Number_of_Nodes
  
  if (!is.numeric(Seeds) || is.null(names(Seeds))) {
    stop("Seeds should be a named numeric vector with gene names as names and scores as values")
  }
  
  gene_names <- names(Seeds)
  
  if (length(Seeds) < 1 | length(Seeds) >= N){
    stop("The number of seeds is not correct")
  } else {
    if (!all(gene_names %in% MultiplexObject$Pool_of_Nodes)){
      stop("Some of the seeds are not nodes of the network")
    }
  }
  
  if (r >= 1 || r <= 0) {
    stop("Restart parameter should be between 0 and 1")
  }
  
  if(missing(tau)){
    tau <- rep(1, L) / L
  } else {
    tau <- as.numeric(tau)
    if (sum(tau) / L != 1) {
      stop("The sum of the components of tau divided by the number of layers should be 1")
    }
  }
  
  if(!(MeanType %in% c("Geometric","Arithmetic","Sum"))){
    stop("The type mean should be Geometric, Arithmetic or Sum")
  }
  
  if(!(DispResults %in% c("TopScores","Alphabetic"))){
    stop("The way to display RWRM results should be TopScores or Alphabetic")
  }
  
  ## We define the threshold and the number maximum of iterations for the random walker.
  Threeshold <- 1e-10
  NetworkSize <- ncol(x)
  
  ## We initialize the variables to control the flux in the RW algo.
  residue <- 1
  iter <- 1
  
  ## We compute the scores for the different seeds.
  Seeds_Score <- get.seed.scoresMultiplex.modified(Seeds, L, tau)
  #print(Seeds_Score)
  
  ## We define the prox_vector (The vector we will move after the first RWR iteration).
  prox_vector <- matrix(0, nrow = NetworkSize, ncol = 1)
  rownames(prox_vector) <- colnames(x)
  
  for (i in 1:nrow(Seeds_Score)) {
    gene <- Seeds_Score$Seeds_ID[i]
    
    if (gene %in% rownames(prox_vector)) {
      prox_vector[gene, 1] <- Seeds_Score$Score[i]
    }
  }
  
  #prox_vector[which(colnames(x) %in% Seeds_Score$Seeds_ID)] <- Seeds_Score$Score
  rownames(prox_vector) <- NULL
  prox_vector <- prox_vector / sum(prox_vector)
  restart_vector <- prox_vector
  
  while(residue >= Threeshold){
    old_prox_vector <- prox_vector
    prox_vector <- (1 - r) * (x %*% prox_vector) + r * restart_vector
    residue <- sqrt(sum((prox_vector - old_prox_vector)^2))
    iter <- iter + 1
  }
  
  NodeNames <- character(length = N)
  Score <- numeric(length = N)
  
  rank_global <- data.frame(NodeNames = NodeNames, Score = Score)
  rank_global$NodeNames <- gsub("_1", "", row.names(prox_vector)[seq_len(N)])
  
  if (MeanType == "Geometric"){
    rank_global$Score <- geometric.mean(as.vector(prox_vector[,1]), L, N)    
  } else if (MeanType == "Arithmetic") {
    rank_global$Score <- regular.mean(as.vector(prox_vector[,1]), L, N)    
  } else {
    rank_global$Score <- sumValues(as.vector(prox_vector[,1]), L, N)    
  }
  
  if (DispResults == "TopScores"){
    ## We sort the nodes according to their score.
    Global_results <- rank_global[with(rank_global, order(-Score, NodeNames)), ]
    
    ### We remove the seed nodes from the Ranking and we write the results.
    Global_results <- Global_results[which(!Global_results$NodeNames %in% gene_names),]
  } else {
    Global_results <- rank_global    
  }
  
  rownames(Global_results) <- c()
  
  RWRM_ranking <- list(RWRM_Results = Global_results, Seed_Nodes = Seeds, initial_distribution= restart_vector)
  
  class(RWRM_ranking) <- "RWRM_Results"
  return(RWRM_ranking)
}

#' @method print RWRM_Results
#' @export
print.RWRM_Results <- function(x, ...){
  cat("Top 10 ranked Nodes:\n")
  print(head(x$RWRM_Results, 10))
  cat("\nSeed Nodes used:\n")
  print(head(x$Seed_Nodes))
}

get.seed.scoresMultiplex.modified <- function(Seeds, Number_Layers, tau) {
  gene_names <- names(Seeds)
  Nr_Seeds <- length(Seeds)
  
  Seeds_Scores <- rep(tau / Nr_Seeds, Nr_Seeds) * Seeds
  Seed_Seeds_Layer_Labeled <- paste0(rep(gene_names, Number_Layers), sep = "_", rep(seq(Number_Layers), length.out = Nr_Seeds * Number_Layers, each = Nr_Seeds))
  
  Seeds_Score <- data.frame(Seeds_ID = Seed_Seeds_Layer_Labeled, Score = Seeds_Scores, stringsAsFactors = FALSE)
  
  return(Seeds_Score)
}






create.multiplexHet.modified <- function(Multiplex_object_1, Multiplex_object_2, Nodes_relations, ...) {
  
  ## We check that all the arguments are correct
  message("checking input arguments...")
  if (!isMultiplex(Multiplex_object_1)) {
    stop("First element should be a multiplex object")
  }
  
  if (!isMultiplex(Multiplex_object_2)) {
    stop("Second element should be a multiplex object")
  }
  
  all_nodes1 <- Multiplex_object_1$Pool_of_Nodes
  all_nodes2 <- Multiplex_object_2$Pool_of_Nodes
  
  if (!is.data.frame(Nodes_relations)) {
    stop("Third element should be a data frame")
  } else {
    if (!(ncol(Nodes_relations) %in% c(2, 3))) {
      stop("The data frame should contain two or three columns")
    } else {
      if (nrow(Nodes_relations) == 0) {
        stop("The data frame should contain any bipartite interaction")
      } else {
        names_1 <- unique(unlist(c(Nodes_relations[, 1])))
        names_2 <- unique(unlist(c(Nodes_relations[, 2])))
        if (!all(names_1 %in% all_nodes1)) {
          stop("Some of the nodes in the first column of the data frame are not present on the first multiplex network")
        } else {
          if (!all(names_2 %in% all_nodes2)) {
            stop("Some of the nodes in the second column of the data frame are not present on the second multiplex network")
          }
        }
        ## Now we take care of the weights.
        if (ncol(Nodes_relations) == 3) {
          b <- 1
          weights_bipartite <- as.numeric(Nodes_relations[, 3])
          if (min(weights_bipartite) != max(weights_bipartite)) {
            a <- min(weights_bipartite) / max(weights_bipartite)
            range01 <- (b - a) * (weights_bipartite - min(weights_bipartite)) / (max(weights_bipartite) - min(weights_bipartite)) + a
            Nodes_relations[, 3] <- range01
          } else {
            Nodes_relations[, 3] <- rep(1, length(Nodes_relations[, 3]))
          }
        } else {
          Nodes_relations$weight <- rep(1, nrow(Nodes_relations))
        }
      }
    }
  }
  
  ## Multiplex graph
  Nodes_Multiplex_1 <- Multiplex_object_1$Pool_of_Nodes
  Nodes_Multiplex_2 <- Multiplex_object_2$Pool_of_Nodes
  
  ## Multiplex graph features
  Number_Nodes_1 <- Multiplex_object_1$Number_of_Nodes
  Number_Layers_1 <- Multiplex_object_1$Number_of_Layers
  
  Number_Nodes_2 <- Multiplex_object_2$Number_of_Nodes
  Number_Layers_2 <- Multiplex_object_2$Number_of_Layers
  
  message("Generating bipartite matrix...")
  Bipartite_Matrix <- get.bipartite.graph.modified(Nodes_Multiplex_1, Nodes_Multiplex_2, Nodes_relations, Number_Nodes_1, Number_Nodes_2)
  
  message("Expanding bipartite matrix to fit the multiplex network...")
  Supra_Bipartite_Matrix <- expand.bipartite.graph(Number_Nodes_1, Number_Layers_1, Number_Nodes_2, Number_Layers_2, Bipartite_Matrix)
  
  Multiplex_HetObject <- list(Multiplex1 = Multiplex_object_1, Multiplex2 = Multiplex_object_2, BipartiteNetwork = Supra_Bipartite_Matrix)
  
  class(Multiplex_HetObject) <- "MultiplexHet"
  return(Multiplex_HetObject)
}

## Bipartite graph construction.
get.bipartite.graph.modified <- 
  function(Names_Mul_1, Names_Mul_2, Nodes_relation, Number_Nodes_1,
           Number_Nodes_2){
    
    
    Bipartite_matrix <- Matrix(data=0, nrow=Number_Nodes_1, ncol=Number_Nodes_2)
    Names_Mul1_order <- sort(Names_Mul_1)
    Names_Mul2_order <- sort(Names_Mul_2)
    rownames(Bipartite_matrix) <- Names_Mul1_order
    colnames(Bipartite_matrix) <- Names_Mul2_order
    
    for (i in seq_len(Number_Nodes_1)){
      current_node1 <- Names_Mul_1[i]
      current_node2 <- unlist(Nodes_relation[which(Nodes_relation[,1] == current_node1),2])
      
      if (length(current_node2) > 0){
        for (j in seq_len(length(current_node2))){
          if (!is.na(current_node2[j])){
            ## We need to identify the position on the matrix.
            index <- which(colnames(Bipartite_matrix) %in% 
                             current_node2[j]) 
            
            
            Bipartite_matrix[i,index] <- 1
          }
        }
      }
    }
    return(Bipartite_matrix)
  }

## Fitting the bipartite graph to the multiplex network.
expand.bipartite.graph <- 
  function(Number_Nodes_1, Number_Layers_1, Number_Nodes_2,
           Number_Layers_2, Bipartite_matrix){
    
    Supra_Bipartite_Matrix <- 
      do.call(rbind, replicate(Number_Layers_1,Bipartite_matrix,
                               simplify=FALSE))
    
    rownames(Supra_Bipartite_Matrix) <- 
      paste0(rownames(Bipartite_matrix), sep="_",rep(seq(Number_Layers_1),
                                                     each=Number_Nodes_1))
    
    
    Supra_Bipartite_Matrix <- 
      do.call(cbind, replicate(Number_Layers_2,Supra_Bipartite_Matrix,
                               simplify=FALSE))
    
    colnames(Supra_Bipartite_Matrix) <- 
      paste0(colnames(Bipartite_matrix), sep="_",rep(seq(Number_Layers_2),
                                                     each=Number_Nodes_2))
    
    return(Supra_Bipartite_Matrix)
  }


Random.Walk.Restart.MultiplexHet.modified <- function(x, MultiplexHet_Object, 
                                                      Multiplex1_Seeds,Multiplex2_Seeds, r=0.7,tau1,tau2,eta=0.5,
                                                      MeanType="Geometric", DispResults="TopScores",...){
  
  ## We control the different values.
  if (!"dgCMatrix" %in% class(x)){
    stop("Not a dgCMatrix object of Matrix package")
  }
  
  if (!isMultiplexHet(MultiplexHet_Object)) {
    stop("Not a Multiplex Heterogeneous object")
  }
  
  NumberLayers1 <- MultiplexHet_Object$Multiplex1$Number_of_Layers
  NumberNodes1 <- MultiplexHet_Object$Multiplex1$Number_of_Nodes_Multiplex
  NumberLayers2 <- MultiplexHet_Object$Multiplex2$Number_of_Layers
  NumberNodes2 <- MultiplexHet_Object$Multiplex2$Number_of_Nodes_Multiplex
  
  All_nodes_Multiplex1 <- MultiplexHet_Object$Multiplex1$Pool_of_Nodes
  All_nodes_Multiplex2 <- MultiplexHet_Object$Multiplex2$Pool_of_Nodes
  
  MultiplexSeeds1 <- Multiplex1_Seeds
  MultiplexSeeds2 <- Multiplex2_Seeds
  
  if (length(MultiplexSeeds1) < 1 & length(MultiplexSeeds2) < 1){
    stop("You did not provided any seeds")
  } else {
    if (length(MultiplexSeeds1) >= NumberNodes1 | length(MultiplexSeeds2) >= 
        NumberNodes2){
      stop("The length of some of the vectors containing the seed nodes 
           is not correct")
    }  else {
      if (!all(names(MultiplexSeeds1) %in% All_nodes_Multiplex1)){
        stop("Some of the  input seeds are not nodes of the first 
             input network")
      } else {
        if (!all(names(All_nodes_Multiplex2) %in% All_nodes_Multiplex2)){
          stop("Some of the inputs seeds are not nodes of the second
               input network")
        }
      }
    }
  }
  
  if (r >= 1 || r <= 0) {
    stop("Restart partameter should be between 0 and 1")
  }
  
  if (eta >= 1 || eta <= 0) {
    stop("Eta partameter should be between 0 and 1")
  }
  
  if(missing(tau1)){
    tau1 <- rep(1,NumberLayers1)/NumberLayers1
  } else {
    tau1 <- as.numeric(tau1)
    if (sum(tau1)/NumberLayers1 != 1) {
      stop("The sum of the components of tau divided by the number of 
           layers should be 1")}
  }
  
  if(missing(tau2)){
    tau2 <- rep(1,NumberLayers2)/NumberLayers2
  } else {
    tau2 <- as.numeric(tau2)
    if (sum(tau2)/NumberLayers2 != 1) {
      stop("The sum of the components of tau divided by the number of 
           layers should be 1")}
  }
  
  if(!(MeanType %in% c("Geometric","Arithmetic","Sum"))){
    stop("The type mean should be Geometric, Arithmetic or Sum")
  }
  
  if(!(DispResults %in% c("TopScores","Alphabetic"))){
    stop("The way to display RWRM results should be TopScores or
         Alphabetic")
  }
  
  ## We define the threshold and the number maximum of iterations
  ## for the random walker.
  Threeshold <- 1e-10
  NetworkSize <- ncol(x)
  
  ## We initialize the variables to control the flux in the RW algo.
  residue <- 1
  iter <- 1
  
  ## We compute the scores for the different seeds.
  Seeds_Score <- get.seed.scores.multHet.modified(Multiplex1_Seeds, Multiplex2_Seeds,eta,
                                                  NumberLayers1,NumberLayers2,tau1,tau2)
  
  ## 
  prox_vector <- matrix(0, nrow = NetworkSize, ncol = 1)
  rownames(prox_vector) <- colnames(x)
  
  for (i in 1:nrow(Seeds_Score)) {
    gene <- Seeds_Score$Seeds_ID[i]
    
    if (gene %in% rownames(prox_vector)) {
      prox_vector[gene, 1] <- Seeds_Score$Score[i]
    }
  }
  
  #prox_vector[which(colnames(x) %in% Seeds_Score$Seeds_ID)] <- Seeds_Score$Score
  prox_vector <- prox_vector / sum(prox_vector)
  
  
  ##
  ##
  #check
  output_initial_distribution <- data.frame(gene = rownames(prox_vector), 
                                            Score = prox_vector)
  
  
  rownames(prox_vector) <- NULL
  restart_vector <- prox_vector
  
  while(residue >= Threeshold){
    
    old_prox_vector <- prox_vector
    prox_vector <- (1-r)*(x %*% prox_vector) + r*restart_vector
    residue <- sqrt(sum((prox_vector-old_prox_vector)^2))
    iter <- iter + 1;
  }
  
  IndexSep <- NumberNodes1*NumberLayers1
  prox_vector_1 <- prox_vector[1:IndexSep,]
  prox_vector_2 <- prox_vector[(IndexSep+1):nrow(prox_vector),]
  
  NodeNames1 <- gsub("_1", "",names(prox_vector_1)[seq_len(NumberNodes1)])
  NodeNames2 <- gsub("_1", "",names(prox_vector_2)[seq_len(NumberNodes2)])
  
  if (MeanType=="Geometric"){
    rank_global1 <- geometric.mean(prox_vector_1,NumberLayers1,NumberNodes1)    
    rank_global2 <- geometric.mean(prox_vector_2,NumberLayers2,NumberNodes2)   
  } else {
    if (MeanType=="Arithmetic") {
      rank_global1 <- regular.mean(prox_vector_1,NumberLayers1,NumberNodes1)    
      rank_global2 <- regular.mean(prox_vector_2,NumberLayers2,NumberNodes2)     
    } else {
      rank_global1 <- sumValues(prox_vector_1,NumberLayers1,NumberNodes1)    
      rank_global2 <- sumValues(prox_vector_2,NumberLayers2,NumberNodes2) 
    }
  }
  
  Global_results <- data.frame(NodeNames = c(NodeNames1,NodeNames2), 
                               Score = c(rank_global1,rank_global2))
  
  Multiplex1_results <-data.frame(NodeNames = NodeNames1,Score = rank_global1)
  Multiplex2_results <-data.frame(NodeNames = NodeNames2,Score = rank_global2)
  Seeds <- c(Multiplex1_Seeds, Multiplex2_Seeds)
  
  if (DispResults=="TopScores"){
    ## We sort the nodes according to their score.
    Global_results <- 
      Global_results[with(Global_results, order(-Score, NodeNames)), ]
    Multiplex1_results <-
      Multiplex1_results[with(Multiplex1_results, order(-Score, NodeNames)),] 
    Multiplex2_results <-
      Multiplex2_results[with(Multiplex2_results, order(-Score, NodeNames)),] 
    
    ### We remove the seed from the individual networks 
    Multiplex1_results <- 
      Multiplex1_results[which(!Multiplex1_results$NodeNames %in% Seeds),]
    Multiplex2_results <- 
      Multiplex2_results[which(!Multiplex2_results$NodeNames %in% Seeds),]
    
  } else {
    Global_results <- Global_results
    Multiplex1_results <- Multiplex1_results
    Multiplex2_results <- Multiplex2_results
  }
  
  rownames(Global_results) <- c()
  
  RWRMH_ranking <- list(RWRMH_GlobalResults = Global_results, 
                        RWRMH_Multiplex1 = Multiplex1_results, 
                        RWRMH_Multiplex2 = Multiplex2_results,
                        Seed_Nodes = Seeds,
                        Initial_distribution = output_initial_distribution)
  
  class(RWRMH_ranking) <- "RWRMH_Results"
  return(RWRMH_ranking)
}

print.RWRMH_Results <- function(x,...)
{
  cat("Top 10 ranked global nodes:\n")
  print(head(x$RWRMH_GlobalResults,10))
  cat("\nTop 10 ranked nodes from the first Multiplex:\n")
  print(head(x$RWRMH_Multiplex1,10))
  cat("\nTop 10 ranked nodes from the second Multiplex:\n")
  print(head(x$RWRMH_Multiplex2,10))
  cat("\nTop 10 ranked nodes from the initial distribution:\n")
  print(head(x$Initial_distribution,10))
  cat("\nSeeds used:\n")
  print(head(x$Seed_Nodes))
  
}


get.seed.scores.multHet.modified <- function(Multiplex1_Seed_Nodes, Multiplex2_Seed_Nodes, eta, L1, L2, tau1, tau2) {
  n <- length(Multiplex1_Seed_Nodes)
  m <- length(Multiplex2_Seed_Nodes)
  
  if ((n != 0 && m != 0)) {
    Seed_Multiplex1_Layer_Labeled <- paste0(rep(names(Multiplex1_Seed_Nodes), each = L1), sep = "_", rep(seq(L1), times = n))
    Seed_Multiplex2_Layer_Labeled <- paste0(rep(names(Multiplex2_Seed_Nodes), each = L2), sep = "_", rep(seq(L2), times = m))
    
    Seeds_Multiplex1_Scores <- as.numeric(Multiplex1_Seed_Nodes) / sum(as.numeric(Multiplex1_Seed_Nodes))
    Seeds_Multiplex1_Scores <- rep(Seeds_Multiplex1_Scores, each = L1) * rep(tau1, n)
    
    Seeds_Multiplex2_Scores <- as.numeric(Multiplex2_Seed_Nodes) / sum(as.numeric(Multiplex2_Seed_Nodes))
    Seeds_Multiplex2_Scores <- rep(Seeds_Multiplex2_Scores, each = L2) * rep(tau2, m)
    
    Seeds_Multiplex1_Scores <- (1 - eta) * Seeds_Multiplex1_Scores
    Seeds_Multiplex2_Scores <- eta * Seeds_Multiplex2_Scores
  } else {
    eta <- 1
    if (n == 0) {
      Seed_Multiplex1_Layer_Labeled <- character()
      Seeds_Multiplex1_Scores <- numeric()
      Seed_Multiplex2_Layer_Labeled <- paste0(rep(names(Multiplex2_Seed_Nodes), each = L2), sep = "_", rep(seq(L2), times = m))
      Seeds_Multiplex2_Scores <- as.numeric(Multiplex2_Seed_Nodes) / sum(as.numeric(Multiplex2_Seed_Nodes))
      Seeds_Multiplex2_Scores <- rep(Seeds_Multiplex2_Scores, each = L2) * rep(tau2, m)
    } else {
      Seed_Multiplex1_Layer_Labeled <- paste0(rep(names(Multiplex1_Seed_Nodes), each = L1), sep = "_", rep(seq(L1), times = n))
      Seeds_Multiplex1_Scores <- as.numeric(Multiplex1_Seed_Nodes) / sum(as.numeric(Multiplex1_Seed_Nodes))
      Seeds_Multiplex1_Scores <- rep(Seeds_Multiplex1_Scores, each = L1) * rep(tau1, n)
      Seed_Multiplex2_Layer_Labeled <- character()
      Seeds_Multiplex2_Scores <- numeric()
    }
  }
  
  Seeds_Score <- data.frame(
    Seeds_ID = c(Seed_Multiplex1_Layer_Labeled, Seed_Multiplex2_Layer_Labeled),
    Score = c(Seeds_Multiplex1_Scores, Seeds_Multiplex2_Scores),
    stringsAsFactors = FALSE
  )
  
  return(Seeds_Score)
}


geometric.mean <- function(Scores, L, N) {
  
  FinalScore <- numeric(length = N)
  
  for (i in seq_len(N)){
    FinalScore[i] <- prod(Scores[seq(from = i, to = N*L, by=N)])^(1/L)
  }
  
  return(FinalScore)
}


regular.mean <- function(Scores, L, N) {
  
  FinalScore <- numeric(length = N)
  
  for (i in seq_len(N)){
    FinalScore[i] <- mean(Scores[seq(from = i, to = N*L, by=N)])
  }
  
  return(FinalScore)
}

sumValues <- function(Scores, L, N) {
  
  FinalScore <- numeric(length = N)
  
  for (i in seq_len(N)){
    FinalScore[i] <- sum(Scores[seq(from = i, to = N*L, by=N)])
  }
  
  return(FinalScore)
}