# Which perturbation matches my study?

Every `howbig` answer depends on the kind of change you expect between
your two groups, given by the `perturbation` argument. The three choices
are the perturbations in the simulation study. In each one the change is
confined to a module of 25 features (think: one pathway); the rest of
the network is the same in both groups.

| `perturbation` | What changes in group 2 | Biological picture |
|----|----|----|
| `"deletion"` | Every edge in one module is removed | A pathway is switched off: its genes stop co-regulating each other |
| `"magnitude"` | Every edge in one module gets 1.5 times stronger; no edge appears or disappears | A pathway is turned up: its genes keep the same partners but interact more strongly |
| `"deletion_magnitude"` | One module’s edges are removed **and** a second module’s edges strengthen | Several things change at once, as in many disease contrasts |

## Examples

**Deletion.** A tumor suppressor’s pathway is silenced in tumors, so the
regulatory links among its genes, present in normal tissue, disappear. A
knockout experiment that removes a regulator has the same shape. Most
simulations in the methods literature use this kind of change.

**Magnitude.** In proliferating tumors the cell-cycle pathway is more
active: its genes are connected to the same partners as in normal
tissue, but the conditional dependencies between them are stronger. A
drug treatment that amplifies an existing signaling cascade, or a
metabolic pathway running at higher flux, look similar. Nothing is
gained or lost, only strengthened.

**Deletion + Magnitude.** One pathway is lost while another is
amplified, for example a tumor that silences an apoptosis pathway and
upregulates a growth pathway.

## Why it matters

Magnitude is the harder signal. Many methods penalize the two groups
toward the same edges, which suits a change in which edges exist but can
blur a change in edge strength. Some methods also call too many false
edges under a magnitude change, so `howbig` reports the achieved FDR
next to the power.

| Method         | Power, deletion | Power, magnitude | Achieved FDR, magnitude |
|:---------------|----------------:|-----------------:|------------------------:|
| FGL            |            0.69 |             0.82 |                   0.250 |
| GGL            |            0.64 |             0.69 |                   0.067 |
| DSS-FGL        |            0.63 |             0.41 |                   0.054 |
| DSS-GGL        |            0.62 |             0.44 |                   0.049 |
| DiffNetFDR     |            0.54 |             0.40 |                   0.045 |
| ONDSA          |            0.49 |             0.12 |                   0.030 |
| scale-multiGGM |            0.63 |             0.40 |                   0.057 |
| mGHS           |            0.63 |             0.41 |                   0.036 |
| InvCov         |            0.48 |             0.16 |                   0.094 |

Power at FDR 0.05 with p = 100 and n = 1000 per group, from the
simulation grid. {.table}

## Not sure? Try both

If you can’t say whether the change you care about is a loss of
connections or a strengthening of them, ask both questions and plan for
the harder one:

``` r

power_for(p = 100, n = 500, method = "GGL", perturbation = "deletion")
power_for(p = 100, n = 500, method = "GGL", perturbation = "magnitude")
```

Magnitude designs are simulated at single designs rather than along the
sweeps, so for most `p` and `n` the magnitude question needs
`simulate = TRUE`. `howbig` prints the exact call when it does.

## What none of these cover

All three perturbations put the change in one or two modules of 25
features and leave the rest of the network alone. If you expect diffuse
change spread thinly across many pathways, or edges that switch sign,
`howbig`’s answers may be optimistic or pessimistic, and are best
treated as a rough guide.
