# Getting started with BayesianBenter

``` r

library(tidyverse)
library(reshape2)
library(gridExtra)
library(BayesianBenter)
set.seed(1)
```

## The Benter model

The Benter model (1994) is a generalization of the Plackett-Luce model
for rankings. A ranking is built sequentially: at stage r the next item
is drawn from those still available with probability proportional to
\lambda_j^{\alpha_r}, where \lambda_j \> 0 is an item’s *worth* and
\alpha_r \in (0, 1\] is a stage-specific *dampening* (noise) exponent.
Setting all \alpha_r = 1 recovers well-known Plackett-Luce model;
smaller \alpha_r flattens the choice probabilities, encoding the idea
that rankers discriminate less sharply at later stages.

For identifiability we fix \alpha_1 = 1 and report the worths on the
sum-to-one scale, i.e., \sum\_{j=1}^J \lambda_j = 1.

## Simulate some rankings

``` r

lambda <- c(10, 5, 2.5, 1.5, 1)
lambda <- lambda / sum(lambda)
alpha  <- c(1, 0.9, 0.8, 0.7)   # length J - 1, alpha[1] = 1

pi <- rBenter(500, lambda, alpha)
head(pi)
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    2    4    5    3
#> [2,]    1    5    4    3    2
#> [3,]    2    1    3    4    5
#> [4,]    2    1    4    3    5
#> [5,]    2    5    1    4    3
#> [6,]    4    1    3    2    5
```

## Fit the model

[`gibbsBenter()`](https://pearce790.github.io/BayesianBenter/reference/gibbsBenter.md)
is the single entry point. Supply the data `pi`, the number of items
`J`, the Gamma(`a`, `b`) prior on the worths, and the Beta(`c`, `d`)
prior on the dampening exponents.

``` r

fit <- gibbsBenter(pi, J = 5, a = 1, b = 1, c = 1, d = 1,
                   iters = 2000, burnin = 0.5, verbose = FALSE)

rbind(truth = lambda, posterior_mean = colMeans(fit$lambda))
#>                     [,1]      [,2]      [,3]       [,4]       [,5]
#> truth          0.5000000 0.2500000 0.1250000 0.07500000 0.05000000
#> posterior_mean 0.5296306 0.2248717 0.1208214 0.07394403 0.05073227
rbind(truth = alpha,  posterior_mean = colMeans(fit$alpha))
#>                [,1]      [,2]      [,3]      [,4]
#> truth             1 0.9000000 0.8000000 0.7000000
#> posterior_mean    1 0.9051494 0.7555801 0.8037519
```

The returned object stores the posterior draws (`fit$lambda`,
`fit$alpha`), plus runtime in seconds (`fit$time_secs`) and sampler
diagnostics (`fit$parameters`).

``` r

grid.arrange(
  ggplot(fit$lambda %>% melt(),
       aes(x=Var1,y=value,group=Var2,color=factor(Var2)) ) +
  geom_line()+theme_bw(base_size=12)+
  labs(x="Iteration (post burn-in)",y=expression(lambda),
       color="Item") +
    theme(legend.position = "bottom"),
  ggplot(fit$alpha %>% melt(),
         aes(x=Var1,y=value,group=Var2,color=factor(Var2)) ) +
    geom_line()+theme_bw(base_size=12)+
    labs(x="Iteration (post burn-in)",y=expression(alpha),
         color="Rank") +
    theme(legend.position = "bottom"),
  nrow=1
)
```

![](getting-started_files/figure-html/trace-1.png)

``` r

grid.arrange(
  ggplot(fit$lambda %>% melt(),
         aes(x=factor(Var2),y=value) ) +
    geom_violin()+theme_bw(base_size=12)+
    labs(x="Item",y=expression(lambda)),
  ggplot(fit$alpha %>% melt(),
         aes(x=factor(Var2),y=value) ) +
    geom_violin()+theme_bw(base_size=12)+
    labs(x="Rank",y=expression(alpha)),
  nrow=1
)
```

![](getting-started_files/figure-html/trace-2.png)

## Partial rankings

Partial (top-R) rankings are handled by the same function: leave the
unranked positions as `NA` (or pass a matrix with fewer than `J`
columns).

``` r

pi_partial <- pi
pi_partial[, 4:5] <- NA        # keep only the top 3 of each ranking
fit_p <- gibbsBenter(pi_partial, J = 5, a = 1, b = 1, c = 1, d = 1,
                     iters = 1000, burnin = 0.5, verbose = FALSE)

# only dampening parameters up to the deepest observed rank are estimated
colMeans(fit_p$alpha)
#> [1] 1.0000000 0.9128785 0.7516501        NA
fit_p$parameters$R_obs
#> [1] 3
```

Here only the top 3 items are observed, so `alpha_4` is not identified
and is returned as `NA`; the item worths for all five items are still
estimated.
