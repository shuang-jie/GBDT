#include "frozen_stratified.hpp"
// Representation only: preserve every unique graph, actual proposal density,
// and independent-stratum multiplicity. Sampling code is included unchanged.
// [[Rcpp::export]]
List SMIS_pack(List z){
 IntegerMatrix G=z["parents"];IntegerVector h=z["strata"];NumericMatrix q=z["log_q_components"];
 int N=G.nrow(),p=G.ncol(),K=q.ncol();
 std::map<std::vector<int>,std::pair<int,std::vector<int>>> hist;
 for(int i=0;i<N;++i){std::vector<int>a(p);for(int j=0;j<p;++j)a[j]=G(i,j);auto it=hist.find(a);if(it==hist.end())it=hist.emplace(a,std::make_pair(i,std::vector<int>(K))).first;if(h[i]<1||h[i]>K)stop("Bad stratum");it->second.second[h[i]-1]++;}
 int U=hist.size(),r=0;IntegerMatrix P(U,p),C(U,K);NumericMatrix Q(U,K);
 for(auto& e:hist){for(int j=0;j<p;++j)P(r,j)=e.first[j];for(int k=0;k<K;++k){C(r,k)=e.second.second[k];Q(r,k)=q(e.second.first,k);}r++;}
 return List::create(_["parents"]=P,_["stratum_counts"]=C,_["log_q_components"]=Q,_["total_draws"]=N,_["seed"]=z["seed"],_["quota"]=z["quota"],_["marginals"]=z["marginals"],_["weight_ESS"]=z["weight_ESS"],_["max_stratified_SE"]=z["max_stratified_SE"],_["uniform_draws"]=z["uniform_draws"],_["proposal_roundoff_corrections"]=z["proposal_roundoff_corrections"],_["representation"]="Exact graph-by-stratum frequency compression; independent draws, not chronological chains");
}
