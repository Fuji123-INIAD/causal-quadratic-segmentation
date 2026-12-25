# Prior work and scope

*Causal Approximation for Convex Quadratic Interval Losses* studies penalized segmentation with independently fitted parameters on successive intervals. Its principal claim concerns the quality and total computational cost of solutions reported as observations arrive. The comparisons below follow the preprint’s “Related work and scope” and its bibliography.

## Approximate piecewise polynomial regression

The closest comparison for polynomial regression is Lokshtanov, Suri, and Xue, [*Efficient algorithms for least square piecewise polynomial regression*](https://doi.org/10.4230/LIPIcs.ESA.2021.63), ESA 2021, LIPIcs 204, article 63.

For unweighted, sorted, univariate data and fixed polynomial degree, their Theorem 1 and Section 3 give a relative approximation in $O((n/\varepsilon)\log(1/\varepsilon))$ time in the small-$\varepsilon$ regime. Their Algorithm 1 computes approximate dynamic programming values and minimizing starts at right endpoints. The present preprint observes that, with strictly increasing abscissae, the arguments of their Lemmas 7 and 8 extend to the corresponding prefixes. Approximate prefix solutions therefore form part of the overlap.

The present paper claims a deterministic total time of


$$
O_d\!\left(
n\min\{n,\varepsilon^{-1/2}\log^2(2+1/\varepsilon)\}
\right)
$$


for nonnegative convex quadratic losses in any fixed dimension $d$. Its regression specialization permits arbitrary positive weights and repeated abscissae. It also specifies when each parent becomes final and requires the reported cost to equal the true cost of the partition obtained by following those parents.

## Approximate transition costs

Miller, Peng, Schwartz, and Tsourakakis, [*Approximate dynamic programming using halfspace queries and multiscale Monge decomposition*](https://arxiv.org/abs/1003.4942), 2010 preprint, give an $O(n\log^2 n/\varepsilon)$ relative approximation for piecewise constant squared-error fitting in Section 3.2, particularly equation (6). Their decomposition classifies interval lengths. Their Theorem 2 accommodates row additions in Monge optimization, and Theorem 3 analyzes additive errors at successive prefixes.

The present preprint constructs an approximate matrix from quadratic coefficients and minimum costs. Its entrywise guarantee holds independently of the row potentials. For arbitrary signed potentials, cancellation can prevent a relative guarantee for the minimum after addition. A separate argument uses the positive segment penalty to reduce the number of candidate starts maintained for segmentation.

## Exact pruning and scalar search

Killick, Fearnhead, and Eckley, [*Optimal detection of changepoints with a linear computational cost*](https://arxiv.org/abs/1101.1438), *Journal of the American Statistical Association* 107, 1590–1598, 2012, give the PELT pruning rule in Theorem 3.1. It uses an inequality relating adjacent interval costs to eliminate candidates safely. Their expected linear time result in Theorem 3.2 requires probabilistic and moment assumptions, including conditions on segment lengths and the expected likelihood improvement relative to the penalty.

Maidstone, Hocking, Rigaill, and Fearnhead, [*On optimal multiple changepoint algorithms for large data*](https://arxiv.org/abs/1409.1842), *Statistics and Computing* 27, 519–533, 2017, discuss additional candidate exclusion through functional pruning in Theorem 6.1.

The present paper allows controlled approximation when discarding starts and claims a time bound for each deterministic input sequence. Its independent scalar construction uses the lower envelope of quadratic functions to claim exact causal prefix optimization in $O(n\log^2(2n))$ total time and linear space.

## Limits of the comparison

The preprint charges a penalty for every segment, including the first. Charging per change subtracts a constant from every nonempty partition cost, which can alter a multiplicative guarantee. The compression argument also depends on a constant positive penalty and does not establish the same bound for a prescribed segment count.

The computational model uses exact real arithmetic. The stated bounds do not address numerical stability or worst-case delay at an individual arrival. The representation lower bounds concern additive rectangles and do not establish unrestricted search-time lower bounds. These comparisons are limited to the references and interpretations supplied in the preprint. Independent verification of its mathematical claims remains open.

## Related preprints by the author

[Principal angles of interval designs for predetermined queries and causal segmentation](https://doi.org/10.83249/srtn-5s76) (alphaXiv AI Track, v1, 2026). The interval-design paper derives a principal-angle estimate and an online regression algorithm. For scalar responses and two design columns its precision term has three logarithmic factors. Here a mixed-difference argument gives two for general fixed-dimensional nonnegative convex quadratic losses. Its separate scalar-query problem is outside our input model.

[Offline Approximation for Penalized Piecewise Regression via Exact Geometric Search](https://doi.org/10.83249/m6j9-zs65) (alphaXiv AI Track, v1, 2026). The offline transfer method uses access to future data for static searches. Its precision exponents do not give a causal guarantee.
