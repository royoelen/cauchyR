#include <RcppArmadillo.h>
#include <boost/math/distributions/cauchy.hpp>
#include <math.h>

//' Cauchy computation from C++
//'
//' @param pval A numeric vector of p-values
//' @return Numeric result from the cauchy test
//' @export
// [[Rcpp::export]]
double cauchy(arma::vec & pval){
    double cauchyp, cctstat;
    uint np = pval.n_elem;    
    //check if there is NA	
    bool isna = pval.has_nan();
    if(isna){
        std::cout << "Cannot have NAs in the p-values!" << std::endl;
    }
    //check if all p-values are between 0 and 1
    arma::uvec between0and1Indice = arma::find(pval <= 1 && pval >= 0);
    if (between0and1Indice.n_elem != np){
        exit(EXIT_FAILURE); 
    }
    //if any of the p-value is zero
    bool isnonzero = arma::all(pval);
    // if there are no non-zero p-values, then the cauchy p-value is zero
    if(!isnonzero){
       cauchyp = 0;  
    }

    // find indices of p-values that are not exactly 1.0
    arma::uvec notoneIndice = arma::find(pval != 1.0);
    // if the number of non-one p-values is less than total, at least one pval == 1
    if(notoneIndice.n_elem < np){
        // use the minimum p-value
        double minpval = pval.min();
        // and scal by the number of tests (simple Bonferroni-like fallback)
        minpval = minpval * np;
        // make the number 1 if larger than 1
        cauchyp = std::min(1.0, minpval);
    // if all numbers are smaller than 1, go with the Cauchy combination
    }else{
        // set equal weight for each p-value
        double weight = 1.0/double(np);
        // make vector to store weights
        arma::vec weights(np, arma::fill::zeros);
        // fill the weight vector with the computed equal weight
        weights.fill(weight);
        // detect very small p-values (below threshold) to avoid numerical instability
        arma::uvec issmallIndice = arma::find(pval < 1e-16);
        arma::uvec isNotSmallIndice = arma::find(pval >= 1e-16);
        // if no extremely small p-values
        if(issmallIndice.n_elem == 0){
            // compute transformed values t_i = tan((0.5 - p_i) * pi)
            arma::vec tantemp = arma::tan((0.5 - pval) * M_PI);
            // multiply elementwise by weights
            arma::vec weighttantemp = tantemp % weights;
            // sum to obtain the Cauchy statistic
            cctstat = arma::sum(weighttantemp);
        // some p-values are extremely small (p < 1e-16)
        } else {
            // For tiny p, tan((0.5 - p) * pi) ~ 1 / (pi * p), so use the asymptotic approximation to avoid numerical overflow when evaluating tan()
            arma::vec weightsub = weights.elem(issmallIndice);
            arma::vec pvalsub = pval.elem(issmallIndice);
            // approximate contribution of tiny p-values using 1/(pi * p)
            cctstat = arma::sum((weightsub / pvalsub) / M_PI);
            // extract non-tiny p-values
            arma::vec pvalsub_b = pval.elem(isNotSmallIndice);
            // corresponding weights
            arma::vec weightsub_b = weights.elem(isNotSmallIndice);
            // evaluate tan((0.5 - p) * pi)
            arma::vec tantemp_b = (0.5 - pvalsub_b) * M_PI;
            tantemp_b = arma::tan(tantemp_b);
            // weight transformed values elementwise
            arma::vec weighttantemp_b = tantemp_b % weightsub_b;
            // add contributions to cctstat
            cctstat = cctstat + arma::sum(weighttantemp_b);
        }

        // if cauchy statistic is large, the tail becomes tiny and direct evaluation may give underflow
        // use the asymptotic approximation for the Cauchy upper tail: P(X > x) ≈ 1 / (π * x) for large x.
        if(cctstat > 1e+15){
            cauchyp = (1.0 / cctstat) / M_PI;
        // Otherwise compute the exact upper-tail probability using Boost
        } else {            
            boost::math::cauchy cauchy_dist(0,1);
            cauchyp = boost::math::cdf(complement(cauchy_dist, cctstat));
        }
    }
    return(cauchyp);    
}
