fg_lse<-function(x){m<-max(x);m+log(sum(exp(x-m)))}
fg_scores<-function(ll,dm,n,a){s<-a*(1-1/sqrt(n*a))*ll-.25*log(n*a)*dm;p<-nrow(s);s[cbind(1:p,2:(p+1))]<--Inf;s}
fg_valid<-function(a){p<-length(a);if(anyNA(a)||any(a<0|a>p)||any(a==1:p))return(FALSE);for(j in 1:p){v<-j;seen<-logical(p);while(v){if(seen[v])return(FALSE);seen[v]<-TRUE;v<-a[v]}};TRUE}
fg_reconstruct<-function(z,S,loss=NULL,check_support=TRUE){
 G<-z$parents;C<-z$stratum_counts;U<-nrow(G);p<-ncol(G);K<-length(S);n<-rowSums(C);N<-sum(n);quota<-as.integer(z$quota)
 stopifnot(nrow(C)==U,ncol(C)==K,all(C>=0),all(colSums(C)==quota),N==z$total_draws,N==K*quota,all(n>0))
 if(check_support)stopifnot(all(apply(G,1,fg_valid)))
 Q<-z$log_q_components;stopifnot(all(is.finite(Q)),identical(dim(Q),c(U,as.integer(K))))
 mx<-apply(Q,1,max);den<-mx+log(rowSums(exp(Q-mx)))-log(K)
 sc<-sapply(S,function(s){v<-numeric(U);for(j in 1:p)v<-v+s[cbind(j,G[,j]+1)];v});sc<-matrix(sc,U,K)
 means<-vector('list',K);ESS<-SE<-L<-numeric(K);mass<-vector('list',K)
 for(k in 1:K){
  lw<-sc[,k]-den;w<-exp(lw-fg_lse(lw+log(n)));v<-n*w;m<-matrix(0,p,p+1)
  for(j in 1:p){ss<-rowsum(v,G[,j],reorder=FALSE);m[j,as.integer(rownames(ss))+1]<-ss[,1]}
  ESS[k]<-1/sum(n*w*w);V<-matrix(0,p,p+1)
  for(h in 1:K){
   ix<-which(C[,h]>0);wh<-w[ix];ch<-C[ix,h];gh<-G[ix,,drop=FALSE]
   id<-rep(1:p,each=length(ix))+p*as.vector(gh)
   ss<-rowsum(cbind(rep(ch*wh,p),rep(ch*wh^2,p)),id,reorder=FALSE);sw<-sw2<-matrix(0,p,p+1);jj<-as.integer(rownames(ss));sw[jj]<-ss[,1];sw2[jj]<-ss[,2]
   first<-N*(sw-m*sum(ch*wh));second<-N^2*(sw2*(1-2*m)+m^2*sum(ch*wh^2));V<-V+pmax(0,(second-first^2/quota)/(quota-1))/quota/K^2
  }
  SE[k]<-sqrt(max(V));means[[k]]<-m;mass[[k]]<-v
  if(!is.null(loss)){d<-numeric(U);for(j in 1:p)d<-d+loss[[k]][cbind(j,G[,j]+1)];L[k]<-sum(v*d);stopifnot(abs(L[k]-sum(m*loss[[k]]))<1e-6)}
 }
 list(marginals=means,weight_ESS=ESS,max_stratified_SE=SE,fold_loss=L,graph_mass=mass,scores=sc,log_q_mix=den)
}
fg_atomic<-function(x,path){stopifnot(!file.exists(path));dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);tmp<-paste0(path,'.tmp.',Sys.getpid());saveRDS(x,tmp,compress='gzip');stopifnot(file.rename(tmp,path))}
