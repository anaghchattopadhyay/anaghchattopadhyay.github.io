---
title: "Borrowing instruments: what a second outcome can teach Mendelian randomization"
subtitle: "Pleiotropy between exposure and outcome is a curse. Pleiotropy across outcomes turns out to be useful."
description: "An intuitive walk through instrument borrowing: using a related outcome trait to find the valid instruments in a Mendelian randomization analysis."
tags: [Mendelian Randomization, Causal Inference, Statistical Genetics]
paper:
  title: "Improving Mendelian Randomization Analysis by Instrument Borrowing from Auxiliary Outcome Traits"
  authors: "Anagh Chattopadhyay, Nilanjan Chatterjee"
  venue: "arXiv:2607.16086"
  url: "https://arxiv.org/abs/2607.16086"
  code: "https://github.com/achatto4/IBMR"
---

Does vitamin D protect your heart? Ask the standard Mendelian randomization estimator and it says yes, firmly. Ask the large randomized trials and they find no clear benefit. One of these is wrong, and it is probably not the trials. This post is about why genetic studies get fooled in this way, and about a simple idea, developed with [Nilanjan Chatterjee](https://malonecenter.jhu.edu/people/nilanjan-chatterjee), for fooling them less: when you study one outcome, look at a second, related outcome at the same time.

## The problem in one paragraph

Mendelian randomization (MR) uses genetic variants as natural experiments. If a variant raises an exposure $$X$$ (say, BMI) and does nothing else, then its association with an outcome $$Y$$ (say, heart disease) must flow through $$X$$. Each such variant $$k$$ gives its own estimate of the causal effect, the Wald ratio

$$
\hat\theta_k = \frac{\hat\beta_{Y,k}}{\hat\beta_{X,k}},
$$

the variant's effect on the outcome divided by its effect on the exposure. If every variant were a valid instrument, all the ratios would scatter around one number, the true causal effect, and averaging them (the IVW estimator) would be the efficient thing to do.

The trouble is the phrase "does nothing else". Genetic variants are busy. Many of them also act on some other trait $$U$$ that affects both exposure and outcome. Those variants are *invalid* instruments, and their ratios are pushed away from the truth. We never get to see which variants are which.

## The standard escape, and its price

Most robust MR methods make some version of the same bet: hidden among the instruments is a group of valid ones, and they agree with each other. Invalid instruments are wrong in many different ways, so they do not agree.

[MR-Mode](https://doi.org/10.1093/ije/dyx102) takes this literally. It estimates the density of the Wald ratios and reports the location of the tallest peak. [MR-PRESSO](https://doi.org/10.1038/s41588-018-0099-7) goes the other way and throws out the instruments that look like outliers before averaging the rest.

Both bets can fail. Finding the mode of a noisy one-dimensional cloud is hard, so MR-Mode is honest but often underpowered. And when invalid instruments act through a shared confounder, they can agree with *each other*, forming a second peak or dragging the average, which is exactly the situation in which outlier removal and many model-based methods start reporting effects that are not there.

## The idea: add a dimension

Here is the observation the paper is built on. Related diseases tend to share confounders. Whatever muddies the path from BMI to coronary artery disease probably muddies the path from BMI to type 2 diabetes too. So a variant that is invalid for one outcome is likely to be invalid for the other, and a variant that is valid for one is likely to be valid for both.

That means a second outcome carries information about *which instruments to trust* for the first, even if we do not care about the second outcome at all.

To use it, compute two Wald ratios for every variant, one per outcome, and plot each variant as a point in the plane.

<figure>
  <img src="/assets/img/blog/instrument-borrowing/joint-mode.png" alt="Scatterplot of Wald ratios for two outcome traits. A dense cluster marked joint mode sits in the middle, with smaller clusters around it. Marginal densities are drawn on the top and right edges. One point is marked as a joint outlier.">
  <figcaption>Each point is one genetic variant, placed by its Wald ratio for outcome 1 (horizontal) and outcome 2 (vertical). Valid instruments pile up in one place. The curves on the edges are what a one-outcome analysis sees. (Panel D of the paper's graphical summary.)</figcaption>
</figure>

Look at the curve along the top edge. That is all a standard analysis of outcome 1 has to work with: a lumpy density where the valid peak and its neighbours blur together. In two dimensions the same data separate. Clusters that overlap in the horizontal direction sit at different heights, and the valid instruments stand out as a single dense blob.

The same picture explains the outlier story. The circled variant has an unremarkable ratio for either outcome alone (p = 0.21 and p = 0.12). Jointly, it is nowhere near the main cluster. Two weak hints become one strong one.

We call this **instrument borrowing** (IB): the primary outcome borrows the auxiliary outcome's opinion about the instruments.

## Which outcome should you borrow from?

Borrowing only helps if the two outcomes really do share their invalid instruments. So the first thing the paper builds is a way to check, from summary statistics alone.

Write each variant's ratio for outcome $$l$$ as truth plus pleiotropic bias plus noise, $$\hat\theta_{l,k} = \theta_l + \alpha_{l,k} + \epsilon_{l,k}$$. If two outcomes share confounders, their biases $$\alpha_{1,k}$$ and $$\alpha_{2,k}$$ should move together across variants. The **coheterogeneity** statistic is the correlation of those biases:

$$
\hat\rho_{CH} = \frac{\hat C_{12}}{\hat\tau_1\,\hat\tau_2},
\qquad
\hat C_{12} = \sum_k \hat w_k\left(\Delta_{1,k}\Delta_{2,k} - \hat\sigma_{12,k}\right),
\qquad
\hat\tau_l^2 = \Big[\sum_k \hat w_k\left(\Delta_{l,k}^2 - \hat\sigma_{l,k}^2\right)\Big]_+ .
$$

Here $$\Delta_{l,k}$$ is how far variant $$k$$'s ratio sits from the weighted average for outcome $$l$$, and $$\hat w_k$$ are precision weights. The important part is what gets subtracted. Ratios vary across variants partly because of pleiotropy and partly because GWAS estimates are noisy. Subtracting the sampling variances $$\hat\sigma_{l,k}^2$$, and the sampling covariance $$\hat\sigma_{12,k}$$ that arises when the two outcome GWAS share participants, removes the noise and leaves the pleiotropy. The name is a nod to the heterogeneity parameter $$\tau^2$$ of random-effects meta-analysis: $$\tau^2$$ asks whether the instruments disagree, coheterogeneity asks whether they disagree *in the same way* for two outcomes.

Two theoretical results make this usable:

<div class="theorem" markdown="1">
**It tracks what we care about.** Under a polygenic model, the limit of $$\hat\rho_{CH}$$ is monotone in the fraction of invalid instruments shared by the two outcomes. More overlap, larger coheterogeneity (in absolute value; the sign depends on whether the shared confounder pushes the two outcomes the same way).

**It comes with a standard error.** The estimator is consistent and asymptotically normal in a regime where the number of instruments grows with the GWAS sample size, which is how GWAS actually behave. That gives a test of $$\rho_{CH} = 0$$ and a confidence interval.
</div>

Applied to cardiometabolic outcomes from the Million Veteran Program, the statistic shows something I find interesting in its own right: shared confounding is common, and it depends on the exposure.

<figure>
  <img src="/assets/img/blog/instrument-borrowing/coheterogeneity-heatmaps.png" alt="Two heatmaps of coheterogeneity between pairs of outcomes. With BMI as the exposure almost every pair is strongly positive. With LDL as the exposure many pairs are near zero.">
  <figcaption>Coheterogeneity between pairs of outcomes, for two exposures. Two stars mark p &lt; 0.001. (Figure 4A of the paper.)</figcaption>
</figure>

With BMI as the exposure, coronary artery disease and type 2 diabetes have a coheterogeneity of 0.62. With LDL cholesterol as the exposure, the same two diseases score 0.05. The outcomes have not changed; the confounding structure around the exposure has. So the choice of auxiliary trait should be made per exposure, from the data, and that is what the workflow does: rank candidate auxiliaries by $$\lvert\hat\rho_{CH}\rvert$$, keep the significant ones, and borrow from the top.

## Two methods that borrow

**IB-Mode** replaces MR-Mode's one-dimensional density with a two-dimensional one. It fits a weighted bivariate kernel density to the pairs of Wald ratios and reports the first coordinate of the peak. Standard errors come from a parametric bootstrap that redraws both ratios jointly, so sample overlap between the outcome GWAS is respected.

**IB-PRESSO** replaces MR-PRESSO's one-dimensional residual with a two-dimensional one. For each variant it measures the Mahalanobis distance between the observed pair of outcome effects and the pair predicted when that variant is left out. Variants that are jointly too far away are removed. The auxiliary outcome is then set aside: the final estimate is an ordinary IVW fit of the primary outcome on the surviving instruments.

A natural worry is leakage. If the exposure truly affects the auxiliary outcome, could that effect bleed into the estimate for the primary one? In our simulations it does not. The type I error for the primary outcome stays at its nominal level whether or not the exposure affects the auxiliary trait. The auxiliary trait helps locate the valid instruments; the effect itself is still read off the primary outcome.

## Does it work?

**In simulations**, IB-Mode has more power than MR-Mode across a wide range of settings while both keep their type I error, and the gain grows with the overlap in invalid instruments, as it should. IB-PRESSO has lower type I error than MR-PRESSO in nearly every setting, though it does not fully cure MR-PRESSO's inflation when confounders are heritable.

**On real data**, we re-examined 46 exposure-outcome pairs that [Morrison et al.](https://doi.org/10.1038/s41588-020-0631-4) had sorted by prior evidence: 19 thought to be causal, 15 correlated but disputed, 10 unsupported, and 2 that randomized trials indicate are *not* causal (HDL cholesterol on coronary disease and on stroke).

<figure>
  <img src="/assets/img/blog/instrument-borrowing/controls.png" alt="Bar chart of the percentage of exposure-outcome pairs each MR method calls significant, split into four panels: non-causal, unsupported, correlated and causal.">
  <figcaption>Share of pairs each method calls causal at p &lt; 0.001, by category of prior evidence. Low is good in the first three panels, high is good in the last. (Figure 4B of the paper.)</figcaption>
</figure>

The first panel is the uncomfortable one. Several widely used methods call both HDL relationships causal. IB-Mode is the only method that calls neither. In the disputed group, IB-Mode flags about a quarter of the pairs, well below MR-Mode, and only MR-Egger is more conservative. And it does not buy this caution with blindness: among the 19 established causal pairs it finds as many as MR-Mode does, with a stronger test statistic for several exposures.

## Back to vitamin D

Now the question we started with. Using a large GWAS of 25-hydroxyvitamin D ([Revez et al.](https://doi.org/10.1038/s41467-020-15421-7)) and eight outcomes, here are three methods on three of them. Estimates are per standard deviation of vitamin D (log odds ratios for the two diseases), with 95% intervals.

| Method | Coronary artery disease | Type 2 diabetes | HDL cholesterol |
|---|---|---|---|
| IVW | −0.16 (−0.24, −0.09) | −0.07 (−0.13, −0.01) | −0.05 (−0.25, 0.15) |
| MR-Egger | 0.06 (−0.05, 0.18) | 0.04 (−0.05, 0.13) | 0.06 (−0.25, 0.37) |
| IB-Mode | 0.04 (−0.03, 0.11) | −0.03 (−0.09, 0.03) | 0.17 (0.01, 0.33) |

IVW reports a protective effect on coronary disease that survives multiple-testing correction. Most of the other robust methods in the paper's full table also find significant effects on one outcome or another. After correcting for the eight outcomes, only two methods find nothing: MR-Egger and IB-Mode. Egger gets there with wide intervals. IB-Mode's interval for coronary disease is about as tight as IVW's, and it sits on the other side of zero.

The randomized evidence the paper compares against, the [VITAL](https://doi.org/10.1056/NEJMoa1809944) and [D2d](https://doi.org/10.1056/NEJMoa1900906) trials, did not show a clear effect of supplementation on cardiovascular disease or type 2 diabetes. The reading we give in the paper is that the IVW signal is most likely pleiotropy, and that looking at two outcomes at once was enough to see through it.

## Where it stops working

Borrowing is not free, and the paper is explicit about the costs.

- **Two dimensions are harder than one.** Estimating a density in the plane needs more data. When the GWAS are small (around 50,000 people in our simulations), IB-Mode can lose a little power relative to MR-Mode.
- **The gain is uneven across methods.** IB-Mode improves on MR-Mode in both robustness and efficiency. IB-PRESSO's improvement over MR-PRESSO is real but more modest.
- **The target is conditional.** Coheterogeneity is defined for the instruments you selected, which themselves depend on GWAS noise. We recommend treating that conditional quantity as the estimand, and the paper gives conditions under which it converges to a genome-wide version.

## What I take from this

MR has spent two decades treating pleiotropy as the enemy. For a single exposure and a single outcome, it is. But the same biology that makes instruments invalid also makes them invalid *together* across related outcomes, and that regularity is information. A second outcome costs nothing to add, since the summary statistics are already public, and it changes a hard one-dimensional problem into an easier two-dimensional one.

There is more to do. The same construction should extend to other robust methods (MR-Mix, MR-ConMix and MR-cML all have natural bivariate versions) and to more than two outcomes. And the coheterogeneity map is worth studying for its own sake, as a picture of which diseases share hidden causes with respect to which risk factors.

The methods are in the R package [IBMR](https://github.com/achatto4/IBMR) ([documentation](https://achatto4.github.io/IBMR/index.html)), and the code for every simulation and analysis is [here](https://github.com/achatto4/Robust_Mendelian_Randomization_via_Instrument_Borrowing). The full paper, with proofs and many more comparisons, is on [arXiv](https://arxiv.org/abs/2607.16086). If you try it on your own traits, I would like to hear what the coheterogeneity map looks like.
