#include "contracted_gibbs_v2_unchanged.hpp"
#include <queue>
// New, isolated kernel. Original local Gibbs implementation is included unchanged.
// Whole-forest proposals are corrected by MH; they are NOT an exact selector.
namespace grmh {
struct Node {double l;int a,b,c;double da,db,dc;};
struct Ref {NumericMatrix m;double logZ;int small_negative_corrections;};
struct Tape {
 std::vector<Node> t;
 Tape(){t.reserve(12000);t.push_back({R_NegInf,-1,-1,-1,0,0,0});}
 int input(double l){if(!std::isfinite(l))return 0;t.push_back({l,-1,-1,-1,0,0,0});return t.size()-1;}
 int add(int a,int b){if(!a)return b;if(!b)return a;double m=std::max(t[a].l,t[b].l),x=std::exp(t[a].l-m),y=std::exp(t[b].l-m);t.push_back({m+std::log(x+y),a,b,-1,x/(x+y),y/(x+y),0});return t.size()-1;}
 int pd(int a,int b,int c){if(!a||!b)return 0;if(!c)stop("Zero elimination pivot");t.push_back({t[a].l+t[b].l-t[c].l,a,b,c,1,1,-1});return t.size()-1;}
};
static Ref reference(const NumericMatrix&S){
 int p=S.nrow();if(p<2||p>16||S.ncol()!=p+1)stop("Invalid score dimensions");Tape t;std::vector<int> roots(p),E(p*p),inputs(p*(p+1)),pivots;
 for(int j=0;j<p;++j)for(int pa=0;pa<=p;++pa){double v=S(j,pa);if(std::isnan(v)||v==R_PosInf)stop("Invalid score");if(pa==j+1)continue;int id=t.input(v);inputs[j+p*pa]=id;if(pa==0)roots[j]=id;else E[j*p+pa-1]=id;}
 double logZ=0;
 for(int k=0;k<p;++k){int d=roots[k];for(int i=k+1;i<p;++i)d=t.add(d,E[k*p+i]);if(!d||!std::isfinite(t.t[d].l))stop("No valid forest completion");pivots.push_back(d);logZ+=t.t[d].l;
  for(int j=k+1;j<p;++j){roots[j]=t.add(roots[j],t.pd(E[j*p+k],roots[k],d));for(int i=k+1;i<p;++i)if(i!=j)E[j*p+i]=t.add(E[j*p+i],t.pd(E[j*p+k],E[k*p+i],d));}
 }
 std::vector<double> adj(t.t.size(),0);for(int d:pivots)adj[d]+=1;
 for(int i=(int)t.t.size()-1;i>0;--i){const Node&n=t.t[i];double w=adj[i];if(n.a>=0)adj[n.a]+=w*n.da;if(n.b>=0)adj[n.b]+=w*n.db;if(n.c>=0)adj[n.c]+=w*n.dc;}
 NumericMatrix m(p,p+1);int corrections=0;
 for(int j=0;j<p;++j){double sum=0;for(int pa=0;pa<=p;++pa){int id=inputs[j+p*pa];double v=id?adj[id]:0;if(!std::isfinite(v)||v< -1e-10||v>1+1e-10)stop("Proposal marginal numerical failure");if(v<0){v=0;corrections++;}m(j,pa)=v;sum+=v;}if(std::abs(sum-1)>1e-8||sum<=0)stop("Proposal row normalization failure");for(int pa=0;pa<=p;++pa)m(j,pa)/=sum;}
 return {m,logZ,corrections};
}
static double ladd(double a,double b){if(a==R_NegInf)return b;if(b==R_NegInf)return a;double m=std::max(a,b);return m+std::log1p(std::exp(std::min(a,b)-m));}
struct QDraw {std::vector<int>a;double logq;int corrections;};
static QDraw informed(const NumericMatrix&S,const std::vector<int>*given=nullptr){
 int p=S.nrow();NumericMatrix C=clone(S);std::vector<int>a(p);double lp=0;int corrections=0;
 for(int j=0;j<p;++j){Ref r=reference(C);corrections+=r.small_negative_corrections;int pa;
  if(given){pa=(*given)[j];if(r.m(j,pa)<=0)return {*given,R_NegInf,corrections};}
  else{double u=R::runif(0,1),acc=0;pa=p;for(int k=0;k<=p;++k){acc+=r.m(j,k);if(u<acc){pa=k;break;}}if(r.m(j,pa)<=0)stop("Categorical roundoff selected zero probability");}
  a[j]=pa;lp+=std::log(r.m(j,pa));for(int k=0;k<=p;++k)if(k!=pa)C(j,k)=R_NegInf;
 }
 if(!valid(a))stop("Informed proposal generated an invalid forest");return {a,lp,corrections};
}
static std::vector<int> uniform_forest(int p){
 int n=p+1;std::vector<int>degree(n,1),sequence(p-1);std::vector<std::vector<int>>adj(n);
 for(int&i:sequence){i=std::min(p,(int)(R::runif(0,1)*n));degree[i]++;}
 auto edge=[&](int a,int b){adj[a].push_back(b);adj[b].push_back(a);degree[a]--;degree[b]--;};
 for(int q:sequence){int leaf=0;while(degree[leaf]!=1)leaf++;edge(leaf,q);}int a=0;while(degree[a]!=1)a++;int b=a+1;while(degree[b]!=1)b++;edge(a,b);
 std::vector<int>pa(n,-1);pa[0]=0;std::queue<int>todo;todo.push(0);while(!todo.empty()){int v=todo.front();todo.pop();for(int w:adj[v])if(pa[w]<0){pa[w]=v;todo.push(w);}}
 return std::vector<int>(pa.begin()+1,pa.end());
}
static double mixture_logq(double informed_logq,int p,double eps){return ladd(std::log1p(-eps)+informed_logq,std::log(eps)-(p-1)*std::log(p+1.0));}
static double log_acceptance(const NumericMatrix&S,const std::vector<int>&a,const std::vector<int>&b,double logqa,double logqb){long double ds=0;for(int j=0;j<(int)a.size();++j)ds+=(long double)S(j,b[j])-(long double)S(j,a[j]);return std::min(0.0,(double)ds+logqa-logqb);}
static bool refresh(std::vector<int>&a,const NumericMatrix&S,double eps,int&corrections,bool&uniform){
 int p=a.size();uniform=R::runif(0,1)<eps;QDraw draw;
 if(uniform){auto b=uniform_forest(p);draw=informed(S,&b);}else draw=informed(S);
 QDraw reverse=informed(S,&a);corrections+=draw.corrections+reverse.corrections;
 double forward=mixture_logq(draw.logq,p,eps),backward=mixture_logq(reverse.logq,p,eps);
 double logratio=log_acceptance(S,a,draw.a,backward,forward);bool accept=std::log(R::runif(0,1))<logratio;if(accept)a=std::move(draw.a);return accept;
}
}
// [[Rcpp::export]]
List GRMH_reference_summary(NumericMatrix S){auto r=grmh::reference(S);return List::create(_["marginal_child_parent"]=r.m,_["log_normalizer"]=r.logZ,_["explicit_small_negative_corrections"]=r.small_negative_corrections);}
// [[Rcpp::export]]
double GRMH_proposal_logq(NumericMatrix S,IntegerVector parents,double uniform_mix=.001){std::vector<int>a(parents.begin(),parents.end());check(S,a);if(uniform_mix<=0||uniform_mix>=1)stop("Invalid mixture");return grmh::mixture_logq(grmh::informed(S,&a).logq,a.size(),uniform_mix);}
// [[Rcpp::export]]
IntegerVector GRMH_uniform_forest(int p){if(p<2||p>16)stop("Invalid p");return wrap(grmh::uniform_forest(p));}
// [[Rcpp::export]]
double GRMH_log_acceptance(NumericMatrix S,IntegerVector current,IntegerVector proposed,double uniform_mix=.001){std::vector<int>a(current.begin(),current.end()),b(proposed.begin(),proposed.end());check(S,a);if(a.size()!=b.size()||!valid(b)||uniform_mix<=0||uniform_mix>=1)stop("Invalid acceptance inputs");double qa=grmh::mixture_logq(grmh::informed(S,&a).logq,a.size(),uniform_mix),qb=grmh::mixture_logq(grmh::informed(S,&b).logq,b.size(),uniform_mix);return grmh::log_acceptance(S,a,b,qa,qb);}
// [[Rcpp::export]]
List CDT_global_refresh_mh_v1(NumericMatrix S,IntegerVector initial,int ndraws=10000,int burnin=5000,int thin=5,int seed=1,double pair_probability=.5,double large_probability=.5,double five_probability=.5,int refresh_interval=20,double uniform_mix=.001){
 std::vector<int>a(initial.begin(),initial.end());check(S,a);int p=a.size();if(ndraws<2||burnin<0||burnin>=ndraws||thin<1||seed<1||refresh_interval<1||!std::isfinite(uniform_mix)||uniform_mix<=0||uniform_mix>=1)stop("Invalid run settings");for(double x:{pair_probability,large_probability,five_probability})if(!std::isfinite(x)||x<0||x>1)stop("Invalid block probabilities");
 Function setseed=Environment::base_env()["set.seed"];setseed(seed);Cache cache;std::map<std::vector<int>,std::vector<int>>hist;std::vector<int>prev;NumericMatrix eb(10,p*p);IntegerVector bn(10);int kept=0,changes=0,attempts=0,accepts=0,uniforms=0,corrections=0;
 for(int it=0;it<ndraws;++it){for(int j=0;j<p;++j)update(a,S,std::vector<int>{j},cache);if(pair_probability>0&&R::runif(0,1)<pair_probability)update(a,S,block(p,2),cache);if(large_probability>0&&R::runif(0,1)<large_probability)update(a,S,block(p,std::min(p,R::runif(0,1)<.5?3:4)),cache);if(five_probability>0&&R::runif(0,1)<five_probability)update(a,S,block(p,std::min(p,5)),cache);
  if((it+1)%refresh_interval==0){bool u=false;attempts++;if(grmh::refresh(a,S,uniform_mix,corrections,u))accepts++;if(u)uniforms++;}
  if(it>=burnin&&(it-burnin)%thin==0){int b=std::min(9,(int)(10.0*(it-burnin)/(ndraws-burnin)));auto&v=hist[a];if(v.empty())v.resize(10);v[b]++;bn[b]++;kept++;if(!prev.empty()&&a!=prev)changes++;prev=a;for(int j=0;j<p;++j)if(a[j])eb(b,a[j]-1+p*j)++;}
  if(it%100==0)checkUserInterrupt();
 }
 IntegerMatrix parents(hist.size(),p),bc(hist.size(),10);IntegerVector counts(hist.size());NumericMatrix mean(p,p);int r=0;for(auto&h:hist){for(int j=0;j<p;++j)parents(r,j)=h.first[j];for(int b=0;b<10;++b){bc(r,b)=h.second[b];counts[r]+=h.second[b];}for(int j=0;j<p;++j)if(h.first[j])mean(h.first[j]-1,j)+=(double)counts[r]/kept;r++;}for(int b=0;b<10;++b)if(bn[b])for(int e=0;e<p*p;++e)eb(b,e)/=bn[b];
 return List::create(_["parents"]=parents,_["counts"]=counts,_["block_counts"]=bc,_["retained"]=kept,_["posterior_mean_T"]=mean,_["block_edge_means"]=eb,_["block_n"]=bn,_["retained_changes"]=changes,_["final_parents"]=wrap(a),_["implementation"]="global_refresh_MH_v1_model_unchanged",_["global_attempts"]=attempts,_["global_accepts"]=accepts,_["uniform_proposals"]=uniforms,_["explicit_proposal_roundoff_corrections"]=corrections,_["refresh_interval"]=refresh_interval,_["uniform_mix"]=uniform_mix);
}
