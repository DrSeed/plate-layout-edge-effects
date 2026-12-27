# Plate Layout and Edge Effects

> Treatment in columns 1-6, control in 7-12. It is the fastest layout to pipette and it gives you a significant result 87% of the time with no treatment effect at all.

## Demo Output

![Demo](figures/demo.png)

Produced by `demo.py`: the simulated plate artefact on its own, false positive rates for three layouts under three analyses, and the effect size each combination recovers.

## Why This Exists

Microplate edge wells evaporate faster, equilibrate to temperature differently and get pipetted first. That produces a systematic offset across the plate which has nothing to do with the samples. Whether it ruins your experiment is decided before you touch a pipette, by where the samples go. This repo simulates the artefact, three common layouts and three common analyses, and measures the result.

## How It Works

| Function | What it does |
|----------|--------------|
| `plate_artefact` | An outer-ring bump plus a smooth left-to-right gradient — deterministic, the same plate each time |
| `column_layout` | Treatment left, control right. Fast to pipette, perfectly confounded |
| `checkerboard_layout` | Alternating columns |
| `random_layout` | Wells assigned at random, groups kept equal |
| `interior_only_mask` | Analyse the 60 interior wells, fill the ring with buffer |
| `median_polish` | Tukey's iterative row/column median stripping — the core of the B-score |

## Results

500 simulated plates per cell. "False positives" uses no real effect; "estimated effect" uses a true effect of 0.40.

| Layout | Analysis | False positives | Mean estimate | Power |
|--------|----------|-----------------|---------------|-------|
| columns (left vs right) | raw | 86.8% | 0.616 | 100% |
| columns | interior wells only | 61.4% | 0.585 | 100% |
| columns | median polish | 0.2% | -0.001 | 0% |
| alternating columns | raw | 3.4% | 0.433 | 100% |
| alternating columns | interior wells only | 5.6% | 0.368 | 99% |
| alternating columns | median polish | 0.2% | -0.000 | 0.4% |
| fully randomised | raw | 3.8% | 0.398 | 100% |
| fully randomised | interior wells only | 4.8% | 0.400 | 100% |
| fully randomised | median polish | 5.0% | 0.319 | 100% |

Read it in three passes.

**The layout decides everything.** Column layout with a raw analysis: 87% false positives and a 54% overestimate of the real effect. Alternating columns or full randomisation with the same raw analysis: 3.4% and 3.8%, essentially unbiased. Nothing changed but where the samples sat.

**Dropping the edge wells is not enough.** It takes the column layout from 86.8% to 61.4%. The ring is the most visible part of the artefact, not all of it — the gradient continues inside, and it is still aligned with the design.

**Normalisation cannot rescue a confounded design, and it will take your effect with it.** Median polish removes the plate's row and column structure. In the column layout the treatment *is* a column structure, so it removes that too: false positives fall to 0.2% and power falls to 0%, with the estimated effect at -0.001 when the truth is 0.40. The same happens with alternating columns. Only with a randomised layout does median polish keep the effect (power 100%, estimate 0.319 — still shrunk by 20%).

## When NOT to Use This

- **As a substitute for randomising.** The whole table says the same thing: fix the layout, do not fix the analysis.
- **Plates where controls are deliberately in fixed wells.** Some assays need them there. Then model the position explicitly rather than median-polishing.
- **Small plates or few samples per group.** Median polish needs enough wells per row and column for the medians to mean anything; on a 24-well plate it mostly fits noise.
- **Real screening pipelines.** Use the B-score and the Z'-factor as implemented in established HTS packages, and check plate QC per run rather than assuming a fixed artefact.

## The Uncomfortable Truth

Median polish looks like the responsible choice: it removes a known artefact, and the false positive rate drops to almost nothing. In two of the three layouts here it also drops power to zero, and nothing in the output would tell you. A confounded design offers only two outcomes — keep the artefact and call it biology, or remove the artefact and remove the biology with it. The choice between them was made at the pipetting stage.

## Further Reading

- Tukey J. W. "Exploratory Data Analysis." Addison-Wesley (1977).
- Brideau C., Gunter B., Pikounis B. & Liaw A. "Improved statistical methods for hit selection in high-throughput screening." Journal of Biomolecular Screening (2003).
- Lundholt B. K., Scudder K. M. & Pagliaro L. "A simple technique for reducing edge effect in cell-based assays." Journal of Biomolecular Screening (2003).
- Malo N., Hanley J. A., Cerquozzi S., Pelletier J. & Nadon R. "Statistical practice in high-throughput screening data analysis." Nature Biotechnology (2006).
- Caraus I., Alsuwailem A. A., Nadon R. & Makarenkov V. "Detecting and overcoming systematic bias in high-throughput screening technologies." Briefings in Bioinformatics (2015).
