#include "sampler_engine.hpp"
// Frozen sampler body above is included unchanged. Exports only.
// [[Rcpp::export]]
List pf_sample(List S,int quota,int seed){return endpoint_compact(S,quota,seed,.001);}
// [[Rcpp::export]]
List pf_density_audit(List S,IntegerMatrix G,NumericMatrix Q){return endpoint_density_audit(S,G,Q,.001);}
// [[Rcpp::export]]
NumericMatrix pf_logq(List S,IntegerMatrix G){
 NumericMatrix q(G.nrow(),S.size());
 for(int i=0;i<G.nrow();++i){std::vector<int>a(G.ncol());for(int j=0;j<G.ncol();++j)a[j]=G(i,j);
  for(int k=0;k<S.size();++k){auto d=grmh::informed(as<NumericMatrix>(S[k]),&a);q(i,k)=grmh::mixture_logq(d.logq,G.ncol(),.001);}}
 return q;
}
