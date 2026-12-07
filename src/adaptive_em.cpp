#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

// Same updates/initialization as CDTtreeclean.cpp. Continuing preserves the
// parameter state and previous log likelihood at each stage boundary.
// [[Rcpp::export]]
List EMalgorithm_adaptive_cpp(const List& x, const mat& y,
                              IntegerVector caps, double eps=1e-8) {
  if(x.size()!=1) stop("Adaptive edge EM requires exactly one parent");
  if(caps.size()<1) stop("Supply increasing iteration caps");
  for(int i=0;i<caps.size();++i)
    if(caps[i]<1 || (i>0 && caps[i]<=caps[i-1])) stop("Invalid caps");
  mat parent=as<mat>(x[0]);
  const int N=y.n_rows,q=y.n_cols,p=parent.n_cols,limit=caps[caps.size()-1];
  if(parent.n_rows!=y.n_rows) stop("Mismatched row counts");
  vec w(2);w.fill(0.5);
  vec eta=mean(y,0).t();mat M(q,p);
  for(int c=0;c<p;++c)M.col(c)=eta;
  std::vector<double> g0(N*q,0),g1(N*q,0),trace;
  mat pi(N*q,p,fill::zeros);
  trace.reserve(limit);
  double prev=-1e300,delta=R_PosInf;
  bool converged=false;int stage=0;
  for(int iter=0;iter<limit;++iter) {
    double ll=0;
    for(int i=0;i<N;++i)for(int r=0;r<q;++r) {
      const int z=i*q+r;
      double contribution=0;
      for(int c=0;c<p;++c)contribution+=parent(i,c)*M(r,c);
      double prob=std::max(w(0)*eta(r)+w(1)*contribution,1e-300);
      ll+=y(i,r)*std::log(prob);
      g0[z]=w(0)*eta(r)/prob;g1[z]=w(1)*contribution/prob;
      if(contribution>eps) {
        for(int c=0;c<p;++c)pi(z,c)=parent(i,c)*M(r,c)/contribution;
      } else for(int c=0;c<p;++c)pi(z,c)=1.0/p;
    }
    trace.push_back(ll);
    w.fill(eps);
    for(int i=0;i<N;++i)for(int r=0;r<q;++r) {
      int z=i*q+r;w(0)+=y(i,r)*g0[z];w(1)+=y(i,r)*g1[z];
    }
    w/=sum(w);
    eta.fill(eps);
    for(int r=0;r<q;++r)for(int i=0;i<N;++i)eta(r)+=y(i,r)*g0[i*q+r];
    eta/=sum(eta);
    mat updated(q,p,fill::value(eps));
    for(int r=0;r<q;++r)for(int c=0;c<p;++c) {
      double s=0;for(int i=0;i<N;++i)s+=y(i,r)*g1[i*q+r]*pi(i*q+r,c);
      updated(r,c)=s+eps;
    }
    for(int c=0;c<p;++c) {
      double s=0;for(int r=0;r<q;++r)s+=updated(r,c);
      double inv=1.0/s;for(int r=0;r<q;++r)M(r,c)=updated(r,c)*inv;
    }
    delta=std::abs(ll-prev);
    if(iter>500 && delta<eps){converged=true;break;}
    prev=ll;
    if(iter+1==caps[stage] && stage+1<caps.size())++stage;
    if(iter%1000==0)checkUserInterrupt();
  }
  double loss=0;
  for(int i=0;i<N;++i)for(int r=0;r<q;++r)if(y(i,r)>0) {
    double prob=w(0)*eta(r);
    for(int c=0;c<p;++c)prob+=w(1)*M(r,c)*parent(i,c);
    loss+=y(i,r)*(std::log(y(i,r))-std::log(std::max(prob,1e-300)));
  }
  return List::create(_["w"]=w,_["eta"]=eta,_["M"]=List::create(M),
    _["loglik"]=wrap(trace),_["loss"]=loss,_["converged"]=converged,
    _["iterations"]=trace.size(),_["cap_used"]=caps[stage],
    _["hard_cap"]=limit,_["limit_reached"]=!converged,_["last_change"]=delta);
}
