ODE model of post-transcriptional control of T-cell cytokine production
================
Eden Black
2026-07-07

## Description & parameters

This document implements a minimal ordinary differential equation model
of the population of a cytokine mRNA (`M`) & protein (`P`) in response
to a dampening RNA-binding protein (`R`) (Popović et al., 2023). The
input is the binary activation signal (`a(t)`), which is 0 in the
resting T-cell and 1 in the activated T-cell.

The cell begins with a pool of cytokine mRNA carried over from rest. In
addition, cytokine mRNA is transcribed when the cell is activated
($\alpha$) and decays at both a baseline rate ($\delta_M$) and at an
additional rate imposed by the RNA-binding protein ($k_R$). Cytokine
protein is translated from available mRNA only when the cell is
activated, as mRNA is held translationally repressed in non-active
T-cells ($\beta$), and decays at a baseline rate ($\delta_P$) (Salerno
et al., 2018). The dampening protein is likewise induced by activation
($\gamma$) and lost at its decay rate ($\delta_R$).

## Rate equations

The population of each element is a result of a production-minus-decay
equation:

$$\frac{dM}{dt} = \alpha\,a(t) - \left(\delta_M + k_R R\right) M, \qquad
\frac{dP}{dt} = \beta\,a(t)\,M - \delta_P P, \qquad
\frac{dR}{dt} = \gamma\,a(t) - \delta_R R .$$
For this simple initial model, the production & decay rates as well as
the decay-enhancement rate of the RNA-binding protein are treated as
linear and the cytokine production term is treated as inactive when the
T-cell is resting ($\alpha\,a(t)$), with cytokine production at rest
being accounted for by the value of `M(0)`.

## Two-variable model

The model will be built in steps. To start, a simple transcription &
translation model will be constructed excluding `R` entirely.

The model begins at the moment of T-cell activation. Using a `t_on`
parameter, activation can be sustained (`t_on = Inf`) or transient. For
now, the pool of mRNA from rest `M0` is arbitrarily set at 0.25.

``` r
model_2var = function(t, y, p) {
  with(as.list(c(y, p)), {
    a = if (t < t_on) 1 else 0
    dM = alpha * a - delta_M * M
    dP = beta * a * M - delta_P * P
    list(c(dM, dP))
  })
}

# Initial conditions
M0 = 0.25
y0_2var = c(M = M0, P = 0)
```

Parameters are defined below, deriving decay rates from half-lives using
`rate = ln2 / half-life`. Pre-calibration, mRNA half life is set to 30
minutes and protein half-life is set to 3 hours. For the purpose of
inspecting the model’s behaviour, the mRNA production rate $\alpha$ is
set to be identical to the mRNA decay rate $\delta_M$, and the protein
production rate $\beta$ is set to be triple the protein decay rate
$\delta_P$, giving steady states of 1 and 3 respectively.

``` r
params_2var = c(
  alpha = log(2) / 0.5,     # Transcription rate
  beta = 3 * log(2) / 3,    # Translation rate
  delta_M = log(2) / 0.5,   # mRNA decay, half-life = 30 min
  delta_P = log(2) / 3,     # Protein decay, half-life = 3 h
  t_on = Inf
)
```

Under sustained activation, the model should show mRNA rising from its
preformed pool of 0.25 to a plateau at 1, and the protein should follow
it up to its own plateau at 3. These steady state values are explicitly
shown on the plot as `Mbar` & `Pbar`.

``` r
times = seq(0, 24, by = 0.05)
# Convert ODE output to data frame to allow extraction of values
out_2var = as.data.frame(ode(y0_2var, times, model_2var, params_2var)) 

Mbar2 = as.numeric(params_2var['alpha'] / params_2var['delta_M'])
Pbar2 = as.numeric(params_2var['beta'] * Mbar2 / params_2var['delta_P'])

matplot(out_2var$time, out_2var[, c('M', 'P')], type = 'l', lty = 1, lwd = 2,
        col = c('red', 'blue'),
        xlab = 'time (h)', ylab = 'concentration (a.u.)',
        main = '2-variable model: transcription/translation only')
abline(h = c(Mbar2, Pbar2), lty = 3, col = c('red', 'blue'))
legend('right', c('mRNA (M)', 'protein (P)', 'analytical steady states'),
       col = c('red', 'blue', 'grey'), lty = c(1, 1, 3), bty = 'n')
```

<img src="odemodel_files/figure-gfm/2var-model-execution-1.png" alt="" style="display: block; margin: auto;" />

The 2 variable equation looks as expected; the next step is to add the
regulatory RNA-binding layer.

## Three-variable model

``` r
model_3var = function(t, y, p) {
  with(as.list(c(y, p)), {
    a = if (t < t_on) 1 else 0
    dM = alpha * a - (delta_M + k_R * R) * M
    dP = beta * a * M - delta_P * P
    dR = gamma * a - delta_R * R
    list(c(dM, dP, dR))
  })
}

# Initial conditions
M0 = 0.25
y0_3var = c(M = M0, P = 0, R = 0)
```

For the new parameters, the half-life of the RNA-binding protein was set
as 2 hours. In order to produce an easily-verifiable plateau, the RBP
induction rate $\gamma$ was set as the same as $\delta_R$. $k_R$ was set
as equal to $\alpha$ & $\delta_M$.

``` r
params_3var = c(
  alpha = log(2) / 0.5,     # Transcription rate
  beta = 3 * log(2) / 3,    # Cytokine translation rate
  gamma = log(2) / 2,       # RBP translation rate
  delta_M = log(2) / 0.5,   # mRNA decay, half-life = 30 min
  delta_P = log(2) / 3,     # Cytokine decay, half-life = 3 h
  delta_R = log(2) / 2,     # RBP decay, half-life = 2 h
  k_R = log(2) / 0.5,       # RBP decay enhancement strength
  t_on = Inf
)
```

Under sustained T-cell activation, `R` should rise to a plateau at 1
a.u., causing `M` and `P` to eventually settle at concentration plateaus
1/2 of what they were without the inclusion of `R`.

``` r
out_3var = as.data.frame(ode(y0_3var, times, model_3var, params_3var))

Rbar3 = as.numeric(params_3var['gamma'] / params_3var['delta_R'])
Mbar3 = as.numeric(params_3var['alpha'] /
                     (params_3var['delta_M'] + params_3var['k_R'] * Rbar3))
Pbar3 = as.numeric(params_3var['beta'] * Mbar3 / params_3var['delta_P'])

matplot(out_3var$time, out_3var[, c('M', 'P', 'R')],
        type = 'l', lty = 1, lwd = 2,
        col = c('red', 'blue', 'green'),
        xlab = 'time (h)', ylab = 'concentration (a.u.)',
        main = '3-variable model:')
abline(h = c(Mbar3, Pbar3, Rbar3), lty = 3, col = c('red', 'blue', 'green'))
legend('right', c('mRNA (M)', 'cytokine protein (P)', 
                  'RNA-binding protein (R)', 'analytical plateaus'),
       col = c('red', 'blue', 'green', 'grey'),
       lty = c(1, 1, 1, 3), lwd = c(2, 2, 2, 1), bty = 'n')
```

<img src="odemodel_files/figure-gfm/3var-model-execution-1.png" alt="" style="display: block; margin: auto;" />

## In-silico knockout experiment - comparing the models

By comparing the output of the two models, we can perform an in-silico
knockout experiment on the RNA-binding protein in this simple
hypothetical system. First, we can examine the shapes of the cytokine
mRNA and protein populations over time either with (WT) or without (KO)
the RNA-binding protein under sustained T-cell activation.

``` r
par(mfrow = c(1, 2))
plot(out_3var$time, out_3var$M, type = 'l', lwd = 2, col = 'red', lty = 1,
     ylim = c(0, 1.1), xlab = 'time (h)', ylab = 'mRNA concentration (a.u.)',
     main = 'mRNA')
lines(out_2var$time, out_2var$M, lwd = 2, col = 'red', lty = 2)
legend('bottomright', c('WT', 'KO'), 
       lty = c(1, 2), lwd = 2, col = 'red', bty = 'n')

plot(out_3var$time, out_3var$P, type = 'l', lwd = 2, col = 'blue', lty = 1,
     ylim = c(0, 3.1), xlab = 'time (h)', ylab = 'protein concentration (a.u.)',
     main = 'protein')
lines(out_2var$time, out_2var$P, lwd = 2, col = 'blue', lty = 2)
legend('bottomright', c('WT', 'KO'),
       lty = c(1, 2), lwd = 2, col = 'blue', bty = 'n')
```

<img src="odemodel_files/figure-gfm/sustained-KO-charts-1.png" alt="" style="display: block; margin: auto;" />

We can also use the model to investigate the effects of RBP KO under
other conditions, such as a 6-hour burst of T-cell activation

``` r
params_pulse <- params_3var
params_pulse['t_on'] = 6
params_pulse_ko <- params_pulse
params_pulse_ko['gamma'] = 0

out_pulse_wt = as.data.frame(ode(y0_3var, times, model_3var, params_pulse))
out_pulse_ko = as.data.frame(ode(y0_3var, times, model_3var, params_pulse_ko))

par(mfrow = c(1, 2))
plot(out_pulse_wt$time, out_pulse_wt$M, 
     type = 'l', lwd = 2, col = 'red', lty = 1, ylim = c(0, 1.1), 
     xlab = 'time (h)', ylab = 'mRNA concentration (a.u.)', main = 'mRNA')
lines(out_pulse_ko$time, out_pulse_ko$M, lwd = 2, col = 'red', lty = 2)
abline(v = 6, lty = 3, col = 'grey')
legend('topright', c('WT', 'KO', 'End of activation'),lty = c(1, 2, 3),
       lwd = c(2, 2, 1), col = c('red', 'red', 'grey'), bty = 'n')

plot(out_pulse_wt$time, out_pulse_wt$P,
     type = 'l', lwd = 2, col = 'blue', lty = 1, ylim = c(0, 3.1), 
     xlab = 'time (h)', ylab = 'protein concentration (a.u.)', main = 'protein')
lines(out_pulse_ko$time, out_pulse_ko$P, lwd = 2, col = 'blue', lty = 2)
abline(v = 6, lty = 3, col = 'grey')
legend('topright', c('WT', 'KO', 'End of activation'),lty = c(1, 2, 3),
       lwd = c(2, 2, 1), col = c('blue', 'blue', 'grey'), bty = 'n')
```

<img src="odemodel_files/figure-gfm/burst-KO-charts-1.png" alt="" style="display: block; margin: auto;" />

As well as giving the overall shape of the response, we can extract
values from the computed model results to quantify the responses

``` r
ko_vs_wt = data.frame(
  metric = c('peak cytokine production', 'total cytokine produced (AUC of P)'),
  WT = c(max(out_pulse_wt$P), 
         DescTools::AUC(out_pulse_wt$time, out_pulse_wt$P,
                        method = 'trapezoid')),
  KO = c(max(out_pulse_ko$P),
         DescTools::AUC(out_pulse_ko$time, out_pulse_ko$P,
                        method = 'trapezoid'))
)
ko_vs_wt$`KO/WT` = ko_vs_wt$KO / ko_vs_wt$WT

kable(ko_vs_wt, digits = 3, caption = 'Cytokine production over 24 hours beginning with a 6 hour pulse of T-cell activation')
```

| metric                             |     WT |     KO | KO/WT |
|:-----------------------------------|-------:|-------:|------:|
| peak cytokine production           |  1.350 |  2.138 | 1.584 |
| total cytokine produced (AUC of P) | 10.942 | 16.233 | 1.484 |

Cytokine production over 24 hours beginning with a 6 hour pulse of
T-cell activation

## Summary & next steps

This notebook builds a functioning 3-variable model of the interactions
between a hypothetical cytokine mRNA, cytokine protein, and
translation-inhibiting RNA-binding protein, with parameters designed to
give checkable behaviour. It reproduces the response to T-cell
activation, the curtailment of that response by the RBP even during
sustained activation, and observable differences between WT and RBP-KO
cells in silico.

The model as it stands is a simple prototype, which confounds various
regulatory elements into the single linear-enhancing variable `R` and
with parameters which are illustrative rather than calibrated. A
continuation of this work would begin by adding models with growth and
decay rates based on Hill saturation functions rather than linear rates.
These models could then be calibrated against real data, e.g. from the
TNF-a/ZFP36L1 system (Popović et al., 2023), to determine which model
best fits and to calibrate the parameters to observed biology. From
there, steady expansion of the model’s scope to include more elements of
the regulatory network (e.g. HuR), disentangling `R` from a single
variable standing in for an entire regulatory network to several which
more accurately reflect their distinct mechanisms, would gradually
increase model complexity and completeness.

## Citations

Popović B, Nicolet BP, Guislain A, et al. Time-dependent regulation of
cytokine production by RNA-binding proteins defines T cell effector
function. Cell Rep. 2023;42(5):112419.
<doi:10.1016/j.celrep.2023.112419>

Salerno F, Engels S, van den Biggelaar M, et al. Translational
repression of pre-formed cytokine-encoding mRNA prevents chronic
activation of memory T cells. Nat Immunol. 2018;19(8):828–837.
<doi:10.1038/s41590-018-0155-6>

    ## R version 4.5.3 (2026-03-11 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26200)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United Kingdom.utf8 
    ## [2] LC_CTYPE=English_United Kingdom.utf8   
    ## [3] LC_MONETARY=English_United Kingdom.utf8
    ## [4] LC_NUMERIC=C                           
    ## [5] LC_TIME=English_United Kingdom.utf8    
    ## 
    ## time zone: Europe/Budapest
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] DescTools_0.99.60 deSolve_1.42      knitr_1.51       
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Matrix_1.7-4      expm_1.0-0        compiler_4.5.3    Rcpp_1.1.2       
    ##  [5] boot_1.3-32       gld_2.6.8         yaml_2.3.12       fastmap_1.2.0    
    ##  [9] readxl_1.5.0      lattice_0.22-9    readr_2.2.0       R6_2.6.1         
    ## [13] forcats_1.0.1     MASS_7.3-65       tibble_3.3.1      tzdb_0.5.0       
    ## [17] pillar_1.11.1     rlang_1.2.0       xfun_0.58         fs_2.1.0         
    ## [21] otel_0.2.0        cli_3.6.6         withr_3.0.3       magrittr_2.0.5   
    ## [25] class_7.3-23      digest_0.6.39     grid_4.5.3        rstudioapi_0.19.0
    ## [29] mvtnorm_1.4-1     rootSolve_1.8.2.4 haven_2.5.5       hms_1.1.4        
    ## [33] Exact_3.3         lifecycle_1.0.5   vctrs_0.7.3       proxy_0.4-29     
    ## [37] evaluate_1.0.5    glue_1.8.1        data.table_1.18.4 cellranger_1.1.0 
    ## [41] lmom_3.3          e1071_1.7-17      httr_1.4.8        rmarkdown_2.31   
    ## [45] tools_4.5.3       pkgconfig_2.0.3   htmltools_0.5.9
