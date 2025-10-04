library("pcalg")
graph<-matrix(0, 10, 10)
graph[7, 1]<-1;
graph[4, 2]<-1;
graph[5, 2]<-2;
graph[7, 2]<-2;
graph[8, 2]<-3;
graph[9, 2]<-3;
graph[4, 3]<-2;
graph[8, 3]<-1;
graph[9, 3]<-1;
graph[2, 4]<-1;
graph[3, 4]<-3;
graph[5, 4]<-2;
graph[7, 4]<-2;
graph[9, 4]<-3;
graph[2, 5]<-2;
graph[4, 5]<-2;
graph[10, 5]<-2;
graph[7, 6]<-1;
graph[1, 7]<-2;
graph[2, 7]<-2;
graph[4, 7]<-2;
graph[6, 7]<-2;
graph[8, 7]<-2;
graph[10, 7]<-2;
graph[2, 8]<-2;
graph[3, 8]<-2;
graph[7, 8]<-2;
graph[2, 9]<-2;
graph[3, 9]<-2;
graph[4, 9]<-2;
graph[5, 10]<-2;
graph[7, 10]<-2;
adjustment(amat = graph, x = c(8, 9), y = 10, amat.type = "pag", set.type = "all")
