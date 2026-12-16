<div id="main" class="col-md-9" role="main">

# Fit a block-constant reduced VCMoE model

<div class="ref-description section level2">

Refits a VCMoE object under the same block-constant constraint and with
the same null method as the corresponding test in `vcmoe_glrt()`. For
joint-path fits, the default plug-in method fixes each constrained path
at the mean of its full-fit values interpolated at the observed modifier
values. Local slopes of constrained paths are fixed at zero. The
remaining parameters are refitted conditional on those levels, which are
estimated from the full fit. Local-grid fits use constrained BFGS.

</div>

<div class="section level2">

## Usage

<div class="sourceCode">

``` r
vcmoe_fit_reduced(
  fit,
  constrain = c("gating_constant", "expert_constant", "all_constant"),
  control = list()
)
```

</div>

</div>

<div class="section level2">

## Arguments

-   fit:

    A `vcmoe` fit.

-   constrain:

    Constraint to impose. `"gating_constant"` freezes the gating
    contrast functions in `u`; `"expert_constant"` freezes expert mean
    functions and family dispersion paths; `"all_constant"` freezes all
    fitted coefficient functions.

-   control:

    Controls for constrained null fitting. For joint-path fits,
    `null_method = "projection"` reproduces the VCMoE 0.3.0 default.
    Supplying `null_projection` (`"uniform"` or `"sample_weighted"`)
    also selects projection and conflicts with an explicit
    `null_method = "plugin"`. By default (`strict = FALSE`), a fit that
    reaches the iteration limit is returned with a warning. Set
    `strict = TRUE` to raise an error.

</div>

<div class="section level2">

## Value

A reduced object of class `vcmoe` with recomputed posterior and
likelihood caches. `reduced_model$null_method` records the fitted method
(`"plugin"`, `"projection"`, or `"bfgs"`).

</div>

</div>
