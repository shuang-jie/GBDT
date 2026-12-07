#include "exact_memo_frozen.hpp"
// Exact online histogram: no graph, probability, or RNG decisions are changed.
// [[Rcpp::export]]
List endpoint_compact(List folds,int quota,int seed,double eps=.001){
 Function setseed=Environment::base_env()["set.seed"];setseed(seed);
 int K=folds.size(),p=as<NumericMatrix>(folds[0]).nrow();
 std::vector<NumericMatrix>S;std::vector<ExactMemo> memo;
 for(SEXP x:folds){S.push_back(as<NumericMatrix>(x));memo.emplace_back(S.back());}
 struct Rec {std::vector<int> n;std::vector<double> q;};
 std::map<std::vector<int>,Rec> hist;int uniforms=0,corrections=0;
 for(int k=0;k<K;++k)for(int t=0;t<quota;++t){
  std::vector<int>a;
  if(R::runif(0,1)<eps){a=grmh::uniform_forest(p);uniforms++;}
  else{auto d=memo[k].eval();a=d.a;corrections+=d.corrections;}
  if(!valid(a))stop("Invalid forest");
  auto it=hist.find(a);
  if(it==hist.end()){
   Rec r;r.n.resize(K);r.q.resize(K);
   for(int h=0;h<K;++h){auto d=memo[h].eval(&a);corrections+=d.corrections;r.q[h]=grmh::mixture_logq(d.logq,p,eps);}
   it=hist.emplace(a,r).first;
  }
  it->second.n[k]++;
  if(t%1024==0)checkUserInterrupt();
 }
 int U=hist.size();IntegerMatrix G(U,p),C(U,K);NumericMatrix Q(U,K);int i=0;
 for(auto &v:hist){for(int j=0;j<p;++j)G(i,j)=v.first[j];for(int k=0;k<K;++k){C(i,k)=v.second.n[k];Q(i,k)=v.second.q[k];}i++;}
 return List::create(_["parents"]=G,_["stratum_counts"]=C,_["log_q_components"]=Q,_["total_draws"]=K*quota,_["quota"]=quota,_["seed"]=seed,_["uniform_draws"]=uniforms,_["proposal_roundoff_corrections"]=corrections);
}
// [[Rcpp::export]]
List endpoint_density_audit(List folds,IntegerMatrix G,NumericMatrix Q,double eps=.001){
 int K=folds.size(),p=G.ncol(),U=G.nrow();std::vector<NumericMatrix>S;std::vector<ExactMemo> memo;
 for(SEXP s:folds){S.push_back(as<NumericMatrix>(s));memo.emplace_back(S.back());}
 double err=0,rawerr=0;int rawchecks=0;
 for(int i=0;i<U;++i){std::vector<int>a(p);for(int j=0;j<p;++j)a[j]=G(i,j);if(!valid(a))stop("Invalid audit forest");
  for(int k=0;k<K;++k){auto d=memo[k].eval(&a);double q=grmh::mixture_logq(d.logq,p,eps);err=std::max(err,std::abs(q-Q(i,k)));
   if(i==0||i==U-1||i%1000==0){auto u=grmh::informed(S[k],&a);double raw=grmh::mixture_logq(u.logq,p,eps);rawerr=std::max(rawerr,std::abs(raw-Q(i,k)));rawchecks++;}}
  if(i%1024==0)checkUserInterrupt();
 }
 return List::create(_["max_all_density_error"]=err,_["all_density_values_checked"]=(double)U*K,_["max_uncached_error"]=rawerr,_["uncached_values_checked"]=rawchecks);
}
