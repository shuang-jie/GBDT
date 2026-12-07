#include "frozen_sampler_and_pack.hpp"
// Exact memoization of repeated reference(C) rows. The original reference,
// probabilities, cumulative categorical loop and RNG consumption are unchanged.
struct MemoRow {std::vector<double> prob;int corrections;};
class ExactMemo {
 NumericMatrix S;int p;std::map<std::vector<int>,MemoRow> rows;
 public:
 ExactMemo(NumericMatrix s):S(s),p(s.nrow()){}
 grmh::QDraw eval(const std::vector<int>*given=nullptr){
  NumericMatrix C=clone(S);std::vector<int>a(p),prefix;double lp=0;int corrections=0;
  for(int j=0;j<p;++j){
   auto it=rows.find(prefix);MemoRow tmp;
   if(it==rows.end()){
    auto r=grmh::reference(C);tmp.corrections=r.small_negative_corrections;tmp.prob.resize(p+1);for(int k=0;k<=p;++k)tmp.prob[k]=r.m(j,k);
    if(rows.size()<4096)it=rows.emplace(prefix,tmp).first;
   }
   const MemoRow& r=it==rows.end()?tmp:it->second;corrections+=r.corrections;int pa;
   if(given){pa=(*given)[j];if(r.prob[pa]<=0)return {*given,R_NegInf,corrections};}
   else{double u=R::runif(0,1),acc=0;pa=p;for(int k=0;k<=p;++k){acc+=r.prob[k];if(u<acc){pa=k;break;}}if(r.prob[pa]<=0)stop("Categorical roundoff selected zero probability");}
   a[j]=pa;lp+=std::log(r.prob[pa]);for(int k=0;k<=p;++k)if(k!=pa)C(j,k)=R_NegInf;prefix.push_back(pa);
  }
  if(!valid(a))stop("Memoized proposal generated invalid forest");return {a,lp,corrections};
 }
};
// [[Rcpp::export]]
List SMIS_memo_run(List folds,int quota=128,int seed=1,double eps=.001){
 if(quota<2||folds.size()<1||eps<=0||eps>=1)stop("Invalid settings");
 Function setseed=Environment::base_env()["set.seed"];setseed(seed);
 std::vector<NumericMatrix>S;for(SEXP s:folds)S.push_back(as<NumericMatrix>(s));
 int K=S.size(),p=S[0].nrow(),N=K*quota,corrections=0,uniforms=0;
 std::vector<ExactMemo> memo;for(auto&s:S)memo.emplace_back(s);
 std::map<std::vector<int>,std::vector<double>>cache;
 IntegerMatrix G(N,p);IntegerVector strata(N);NumericMatrix lq(N,K),sc(N,K);
 for(int k=0;k<K;++k)for(int t=0;t<quota;++t){
  int i=k*quota+t;std::vector<int>a;
  if(R::runif(0,1)<eps){a=grmh::uniform_forest(p);uniforms++;}else{auto d=memo[k].eval();a=d.a;corrections+=d.corrections;}
  if(!valid(a))stop("Invalid proposed forest");
  auto it=cache.find(a);if(it==cache.end()){
   std::vector<double>v(K);for(int h=0;h<K;++h){auto d=memo[h].eval(&a);corrections+=d.corrections;v[h]=grmh::mixture_logq(d.logq,p,eps);}it=cache.emplace(a,v).first;
  }
  strata[i]=k+1;for(int j=0;j<p;++j)G(i,j)=a[j];
  for(int h=0;h<K;++h){lq(i,h)=it->second[h];long double v=0;for(int j=0;j<p;++j)v+=S[h](j,a[j]);sc(i,h)=(double)v;}
  if(i%128==0)checkUserInterrupt();
 }
 List means(K);NumericMatrix weights(N,K);NumericVector ess(K),semax(K);NumericVector den(N);
 for(int i=0;i<N;++i){std::vector<double>v(K);for(int k=0;k<K;++k)v[k]=lq(i,k);den[i]=slse(v)-std::log((double)K);}
 for(int k=0;k<K;++k){std::vector<double>lw(N);for(int i=0;i<N;++i)lw[i]=sc(i,k)-den[i];double z=slse(lw);NumericMatrix m(p,p+1);double ss=0;
  for(int i=0;i<N;++i){double w=std::exp(lw[i]-z);weights(i,k)=w;ss+=w*w;for(int j=0;j<p;++j)m(j,G(i,j))+=w;}
  ess[k]=1/ss;
  double maxse=0;for(int j=0;j<p;++j)for(int pa=0;pa<=p;++pa){double vv=0;
   for(int h=0;h<K;++h){double sum=0,sum2=0;for(int t=0;t<quota;++t){int i=h*quota+t;double v=N*weights(i,k)*((G(i,j)==pa?1.:0.)-m(j,pa));sum+=v;sum2+=v*v;}vv+=(sum2-sum*sum/quota)/(quota-1)/quota/K/K;}
   maxse=std::max(maxse,std::sqrt(std::max(0.,vv)));}
  semax[k]=maxse;means[k]=m;
 }
 return List::create(_["parents"]=G,_["strata"]=strata,_["log_q_components"]=lq,_["log_q_mix"]=den,_["scores"]=sc,_["weights"]=weights,_["marginals"]=means,_["weight_ESS"]=ess,_["max_stratified_SE"]=semax,_["seed"]=seed,_["quota"]=quota,_["unique_graphs"]=(int)cache.size(),_["uniform_draws"]=uniforms,_["proposal_roundoff_corrections"]=corrections);
}
