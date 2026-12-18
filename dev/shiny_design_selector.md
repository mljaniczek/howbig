# Shiny "design selector": plan (not built)

A thin front end over the existing API (`power_for()`, `n_for()`,
`howbig_compare()`, `simulate_power()`), for applied users who would rather
answer questions than write code. No new statistics: every number comes from
the same calls, and each screen shows the equivalent R code so users can
copy it into a script.

## Flow: one question per step

1. **What do you want to know?**
   "What power will my planned study have?" -> `power_for()`
   "How many samples do I need?" -> `n_for()`
   "Which method should I use?" -> `howbig_compare()`
2. **How many features will you analyze?** Numeric input for `p`, with
   a note that analyzing fewer features (one pathway rather than the whole
   transcriptome) is often the cheapest way to gain power.
3. **How many samples per group?** (power / compare) Single number, or a
   toggle for unequal groups (`n = c(n1, n2)`).
   **What power do you need?** (sample size) Slider, default 0.8.
4. **What kind of change do you expect?** Three cards with the
   biological examples from `vignette("choosing-a-perturbation")`, plus a
   "Not sure" card that runs both Deletion and Magnitude and reports the
   harder one.
5. **Which method?** Dropdown of `howbig_methods()` with the one-line
   descriptions and an "in grid / simulate only" badge; "Compare all" jumps
   to `howbig_compare()`.
6. **FDR target.** Default 5%, under an "Advanced" disclosure; changing it
   explains that the answer will need simulation.

## Result screen

- The plain-language sentence from `print()` as the headline.
- The `plot()` output (power curve, design marked; all methods for compare).
- A provenance badge (in grid / interpolated / simulated / off grid) and the
  grid provenance line from `howbig_grid_info()`.
- Off-grid designs: the nearest simulated design, the runtime estimate, and
  a "Simulate this design" button that runs `simulate_power()` in a
  background process (callr or future) with a progress bar and a cancel
  button, refusing runs above a site-wide `max_minutes`.
- "Copy R code" showing the exact call.

## Implementation notes

- Package it as `howbig::run_app()` with shiny and bslib in Suggests, so the
  core package keeps its light dependencies.
- Keep all logic in the package functions; the app only collects inputs and
  renders outputs. Unit-test the input-to-call mapping as a plain function.
- Deploy a public instance (shinyapps.io or Posit Connect) with simulation
  disabled or capped; local installs allow full simulation.
- Wait until the production grid is in: the screens quote grid numbers, and
  the method roster may change with the rebuild.
