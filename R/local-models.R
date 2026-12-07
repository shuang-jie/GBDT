# Scientific helpers from the frozen gbtree_oos_pipeline.R.
.gbo_atomic <- function(x,path) {
 dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
 tmp<-paste0(path,'.tmp.',Sys.getpid());saveRDS(x,tmp)
 if(!file.rename(tmp,path))stop('Atomic save failed: ',path)
}
.gbo_hash <- function(x) {
 f<-tempfile('gbtree_object_');on.exit(unlink(f));saveRDS(x,f,compress=FALSE,version=3)
 unname(tools::md5sum(f))
}
.gbo_read <- function(path,signature) {
 if(!file.exists(path))return(NULL)
 z<-readRDS(path)
 if(!identical(z$signature,signature))stop('Checkpoint signature differs; preserved without overwrite: ',path)
 z
}
.gbo_validate <- function(data) {
 if(!is.list(data)||length(data)<2L)stop('Supply a list of at least two N x q compositional matrices.')
 ans<-lapply(data,function(Y){Y<-as.matrix(Y);storage.mode(Y)<-'double'
  if(nrow(Y)<3L||ncol(Y)<2L||any(!is.finite(Y))||any(Y<0)||any(rowSums(Y)<=0))stop('Invalid compositional matrix.')
  Y/rowSums(Y)})
 if(length(unique(vapply(ans,nrow,integer(1))))!=1L)stop('All nodes must have the same observations in the same order.')
 ans
}
.gbo_counts <- function(Y,total) {
 C<-matrix(0,nrow(Y),ncol(Y))
 for(i in seq_len(nrow(Y))){v<-Y[i,]*total;b<-floor(v);r<-total-sum(b)
  if(r>0)b[order(v-b,decreasing=TRUE)[seq_len(r)]]<-b[order(v-b,decreasing=TRUE)[seq_len(r)]]+1
  C[i,]<-b};C
}
.gbo_kl <- function(Y,P) {
 P<-pmax(P,1e-300);P<-P/rowSums(P);Z<-matrix(0,nrow(Y),ncol(Y));k<-Y>0
 Z[k]<-Y[k]*(log(Y[k])-log(P[k]));rowSums(Z)
}
.gbo_key <- function(j,pa)paste0(j,':',if(pa==0L)'root' else pa)
.gbo_predict <- function(m,D) {
 Y<-D[[m$child]]
 if(m$parent==0L)P<-matrix(m$eta,nrow(Y),ncol(Y),byrow=TRUE) else
  P<-matrix(m$w[1]*m$eta,nrow(Y),ncol(Y),byrow=TRUE)+m$w[2]*D[[m$parent]]%*%t(m$M)
 P/rowSums(P)
}
.gbo_models <- function(D,C,folder,task,backend) {
 p<-length(D);models<-list();caps<-task$settings$em_caps;eps<-task$settings$em_eps
 for(j in seq_len(p))for(pa in c(0L,setdiff(seq_len(p),j))){
  key<-.gbo_key(j,pa);path<-file.path(folder,sprintf('node_%03d_parent_%03d.rds',j,pa))
  saved<-.gbo_read(path,task$signature)
  if(is.null(saved)){
   Y<-D[[j]]
   if(pa==0L)m<-list(child=j,parent=pa,w=c(baseline=1,parent=0),eta=colMeans(Y),M=NULL,
    em=list(converged=TRUE,iterations=0L,hard_cap=tail(caps,1),last_change=0)) else {
    e<-backend$EMalgorithm_adaptive_cpp(list(D[[pa]]),Y,caps,eps)
    m<-list(child=j,parent=pa,w=setNames(as.numeric(e$w),c('baseline','parent')),eta=as.numeric(e$eta),M=e$M[[1]],
     em=e[c('converged','iterations','cap_used','hard_cap','limit_reached','last_change')])
   }
   P<-.gbo_predict(m,D);ol<-.gbo_kl(Y,P);P0<-pmax(P,1e-300);P0<-P0/rowSums(P0)
   m$fitted_compositions<-P;m$observation_loss<-ol;m$summed_loss<-sum(ol)
   m$num_parameters<-if(pa==0L)ncol(Y)-1L else (ncol(Y)-1L)+1L+ncol(D[[pa]])*(ncol(Y)-1L)
   m$multinomial_loglik<-sum(lgamma(rowSums(C[[j]])+1)-rowSums(lgamma(C[[j]]+1))+rowSums(C[[j]]*log(P0)))
   saved<-list(signature=task$signature,model=m);.gbo_atomic(saved,path)
  }
  m<-saved$model
  stopifnot(m$child==j,m$parent==pa,identical(dim(m$fitted_compositions),dim(D[[j]])))
  if(!isTRUE(m$em$converged)&&!task$settings$allow_capped_em)
   stop('EM hard cap reached for ',key,'; checkpoint retained at ',path,'. Review before enabling allow_capped_em.')
  models[[key]]<-m
 }
 models
}
.gbo_scores <- function(models,p,n,alpha) {
 S<-matrix(-Inf,p,p+1L)
 for(m in models)S[m$child,m$parent+1L]<--.25*m$num_parameters*log(n*alpha)+alpha*(1-1/sqrt(n*alpha))*m$multinomial_loglik
 S
}
.gbo_valid <- function(a) {
 p<-length(a);if(anyNA(a)||any(a<0L|a>p)||any(a==seq_len(p)))return(FALSE)
 for(j in seq_len(p)){seen<-logical(p);v<-j
  while(a[v]!=0L){if(seen[v])return(FALSE);seen[v]<-TRUE;v<-a[v]}}
 TRUE
}
.gbo_random_forest <- function(p) {
 # Rejection from uniform parent assignments gives uniform valid forests.
 repeat {a<-vapply(seq_len(p),function(j)sample(c(0L,setdiff(seq_len(p),j)),1L),integer(1));if(.gbo_valid(a))return(a)}
}
.gbo_greedy <- function(S) {
 p<-nrow(S);a<-integer(p);candidates<-expand.grid(child=seq_len(p),parent=seq_len(p))
 candidates<-candidates[candidates$child!=candidates$parent,,drop=FALSE]
 gains<-S[cbind(candidates$child,candidates$parent+1L)]-S[cbind(candidates$child,1L)]
 for(i in order(gains,decreasing=TRUE))if(gains[i]>0){j<-candidates$child[i]
  if(a[j]==0L){b<-a;b[j]<-candidates$parent[i];if(.gbo_valid(b))a<-b}}
 a
}
.gbo_pool <- function(chains) {
 all<-do.call(rbind,lapply(chains,function(c)as.matrix(c$parents)))
 keys<-apply(all,1,paste,collapse=',');parents<-all[!duplicated(keys),,drop=FALSE]
 parents<-parents[do.call(order,as.data.frame(parents)),,drop=FALSE]
 lookup<-apply(parents,1,paste,collapse=',');counts<-numeric(nrow(parents))
 for(ch in chains){ids<-match(apply(ch$parents,1,paste,collapse=','),lookup);counts[ids]<-counts[ids]+ch$counts}
 list(parents=parents,counts=counts,probability=counts/sum(counts),retained=sum(counts),
  posterior_mean_T=Reduce(`+`,lapply(chains,`[[`,'posterior_mean_T'))/length(chains),modal_index=which.max(counts))
}
.gbo_oos_loss <- function(draws,models,H) {
 n<-nrow(H[[1]]);local<-lapply(models,function(m).gbo_kl(H[[m$child]],.gbo_predict(m,H)))
 L<-matrix(0,nrow(draws$parents),n)
 for(r in seq_len(nrow(L)))for(j in seq_len(ncol(draws$parents)))L[r,]<-L[r,]+local[[.gbo_key(j,draws$parents[r,j])]]
 as.vector(crossprod(draws$probability,L))
}
.gbo_parent_T <- function(a) {T<-matrix(0,length(a),length(a));j<-which(a>0L);if(length(j))T[cbind(a[j],j)]<-1;T}
.gbo_em_diagnostics <- function(models) do.call(rbind,lapply(models,function(m)data.frame(
 child=m$child,parent=m$parent,converged=isTRUE(m$em$converged),iterations=as.integer(m$em$iterations),
 hard_cap=as.integer(m$em$hard_cap),last_change=as.numeric(m$em$last_change))))
.gbo_sample <- function(S,fold,alpha,task,backend,full=FALSE) {
 s<-task$settings;p<-nrow(S)
 set.seed(as.integer((s$seed+fold*1009+round(alpha*1e6))%%2147483000)+1L)
 starts<-rbind(integer(p),.gbo_greedy(S),.gbo_random_forest(p),.gbo_random_forest(p))
 nn<-if(full)s$full_iterations else s$cv_iterations;burn<-if(full)s$full_burnin else s$cv_burnin
 chains<-lapply(1:4,function(k){seed<-as.integer((s$seed+fold*1009+round(alpha*1e6)+k*1e7)%%2147483000)+1L
  z<-backend$CDT_large_block_gibbs_cached(S,starts[k,],nn,burn,s$thin,seed,.5,.5,.5)
  z$seed<-seed;z$initial_parents<-starts[k,];z})
 pooled<-.gbo_pool(chains);means<-do.call(rbind,lapply(chains,function(z)as.vector(z$posterior_mean_T)))
 list(chains=chains,pooled=pooled,diagnostics=list(
  chain_mean_T_max_range=max(apply(means,2,function(v)diff(range(v)))),
  retained_changes=vapply(chains,`[[`,numeric(1),'retained_changes'),
  caution='Cross-chain agreement does not guarantee mixing. Frequency-compressed samples are not time-ordered; no trajectory Rhat/ESS is claimed.'))
}
