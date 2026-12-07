// Kept in the same translation unit as the MIS kernel to avoid duplicate
// copies of the shared frozen graph helpers. This forward declaration only
// exposes an already compiled routine to the generated R wrapper.
#include <Rcpp.h>

Rcpp::List CDT_global_refresh_mh_v1(
    Rcpp::NumericMatrix S, Rcpp::IntegerVector initial, int ndraws,
    int burnin, int thin, int seed, double pair_probability,
    double large_probability, double five_probability, int refresh_interval,
    double uniform_mix);

// [[Rcpp::export]]
Rcpp::List gbtree_full_native(Rcpp::NumericMatrix S, Rcpp::IntegerVector initial,
    int ndraws, int burnin, int thin, int seed, double pair_probability,
    double large_probability, double five_probability) {
    return CDT_global_refresh_mh_v1(S, initial, ndraws, burnin, thin, seed,
                                   pair_probability, large_probability,
                                   five_probability, 20, .001);
}
