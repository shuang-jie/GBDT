# Audit-only log-domain positive Schur elimination and exact forward derivatives.
# No inverse of a nearly singular double matrix; same superroot determinant.
stable_forest_reference_v1<-function(S){
 p<-nrow(S);stopifnot(ncol(S)==p+1,all(is.finite(S[,1])),all(is.finite(S)|S==-Inf));n<-length(S)
 make<-function(x,id){g<-numeric(n);if(is.finite(x))g[id]<-1;list(l=x,g=g)}
 add<-function(a,b){if(!is.finite(a$l))return(b);if(!is.finite(b$l))return(a);m<-max(a$l,b$l);wa<-exp(a$l-m);wb<-exp(b$l-m);list(l=m+log(wa+wb),g=(wa*a$g+wb*b$g)/(wa+wb))}
 proddiv<-function(a,b,d){if(!is.finite(a$l)||!is.finite(b$l))return(list(l=-Inf,g=numeric(n)));list(l=a$l+b$l-d$l,g=a$g+b$g-d$g)}
 roots<-lapply(1:p,function(j)make(S[j,1],j));E<-lapply(1:p,function(j)lapply(1:p,function(k)if(j==k)list(l=-Inf,g=numeric(n))else make(S[j,k+1],j+p*k)))
 active<-1:p;logZ<-0;grad<-numeric(n)
 for(k in 1:p){others<-setdiff(active,k);d<-roots[[k]];for(i in others)d<-add(d,E[[k]][[i]]);stopifnot(is.finite(d$l));logZ<-logZ+d$l;grad<-grad+d$g
  for(j in others){roots[[j]]<-add(roots[[j]],proddiv(E[[j]][[k]],roots[[k]],d));for(i in setdiff(others,j))E[[j]][[i]]<-add(E[[j]][[i]],proddiv(E[[j]][[k]],E[[k]][[i]],d))}
  active<-others
 }
 m<-matrix(grad,p,p+1);stopifnot(all(is.finite(m)),min(m)>-1e-9,max(m)<1+1e-9,max(abs(rowSums(m)-1))<1e-8)
 list(marginal_child_parent=m,posterior_mean_T=t(m[,-1,drop=FALSE]),log_normalizer=logZ,method='positive_log_Schur_forward_derivative_v1',no_double_inverse=TRUE)
}
