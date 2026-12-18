---
title: "Improving Mendelian randomization by borrowing instruments from auxiliary outcomes"
description: "An exposition of instrument borrowing for Mendelian randomization: the geometry of Wald ratios for two outcomes, the coheterogeneity statistic, and bivariate versions of MR-Mode and MR-PRESSO."
tags: [Mendelian Randomization, Causal Inference, Statistical Genetics]
paper:
  title: "Improving Mendelian Randomization Analysis by Instrument Borrowing from Auxiliary Outcome Traits"
  authors: "Anagh Chattopadhyay, Nilanjan Chatterjee"
  venue: "arXiv:2607.16086"
  url: "https://arxiv.org/abs/2607.16086"
  code: "https://github.com/achatto4/IBMR"
---

[Nilanjan Chatterjee](https://malonecenter.jhu.edu/people/nilanjan-chatterjee) and I have uploaded to the arXiv our paper "[Improving Mendelian Randomization Analysis by Instrument Borrowing from Auxiliary Outcome Traits](https://arxiv.org/abs/2607.16086)". The paper concerns the problem of invalid instruments in Mendelian randomization (MR), and proposes to attack it by analysing a second, related outcome trait jointly with the outcome of interest. The purpose of this post is to explain the main idea. I will emphasise a geometric picture which is implicit in the paper's model but which, I think, makes it clearer both why the method should work and when it should not.

## 1. The one-outcome problem

We begin with the standard setup. We have an exposure $$X$$, an outcome $$Y$$, and $$K$$ independent genetic variants (SNPs) that are associated with $$X$$. From genome-wide association studies we are given estimates $$\hat\beta_{X,k}$$ and $$\hat\beta_{Y,k}$$ of the effect of the $$k$$-th variant on $$X$$ and on $$Y$$. If $$\theta$$ denotes the causal effect of $$X$$ on $$Y$$, a linear structural model gives

$$
\beta_{Y,k} = \theta\,\beta_{X,k} + \pi_k, \tag{1}
$$

where $$\pi_k$$ collects every route from the variant to the outcome that does not pass through $$X$$ (horizontal pleiotropy). Dividing by $$\beta_{X,k}$$, the *Wald ratio* $$\hat\theta_k := \hat\beta_{Y,k}/\hat\beta_{X,k}$$ admits, to first order, the decomposition

$$
\hat\theta_k = \theta + \alpha_k + \epsilon_k, \qquad \alpha_k := \pi_k/\beta_{X,k}, \tag{2}
$$

in which $$\epsilon_k$$ is mean-zero sampling noise of size $$O(N^{-1/2})$$, with $$N$$ the GWAS sample size. A variant is a *valid* instrument when $$\alpha_k = 0$$. If all instruments were valid, the ratios would be noisy copies of a single number, and the precision-weighted mean (the IVW estimator) would be efficient.

Of course, they are not all valid. The weighted mean remains consistent if the $$\alpha_k$$ average to zero and are independent of the instrument strengths $$\beta_{X,k}$$ (the InSIDE assumption), but this is exactly what fails in the most natural mechanism for pleiotropy, namely a heritable confounder $$U$$ of $$X$$ and $$Y$$. A variant acting on $$U$$ contributes to $$\beta_{X,k}$$ and to $$\pi_k$$ at once, so that $$\alpha_k$$ and $$\beta_{X,k}$$ are dependent, and such variants push the mean in a common direction.

The alternative is to abandon the mean. Under the *zero modal pleiotropy assumption*, the value $$\alpha = 0$$ is the most common one among the $$\alpha_k$$, so the empirical distribution of the $$\hat\theta_k$$ has its mode near $$\theta$$, however the invalid instruments behave. This is the basis of [MR-Mode](https://doi.org/10.1093/ije/dyx102), which estimates the mode by kernel smoothing, and in spirit also of [MR-PRESSO](https://doi.org/10.1038/s41588-018-0099-7), which deletes variants that are outlying relative to the rest and averages what remains. The price is statistical: a mode is a far more delicate functional of a distribution than a mean, and with a few hundred noisy ratios the valid peak is frequently blurred into its neighbours. In our simulations MR-Mode was the only existing method that kept its type I error in every scenario; it is also among the least powerful.

The question we asked is whether there is additional information, outside the pair $$(X,Y)$$, that sharpens the separation between valid and invalid instruments.

## 2. Two outcomes, and a picture in the plane

Suppose now that we have two outcomes, a primary one $$Y_1$$ and an auxiliary one $$Y_2$$, with causal effects $$\theta_1, \theta_2$$ of $$X$$. Each variant now yields a pair of Wald ratios, which we view as a point in the plane:

$$
\hat{\boldsymbol\theta}^{(k)} = (\hat\theta_{1,k}, \hat\theta_{2,k}) = (\theta_1,\theta_2) + (\alpha_{1,k},\alpha_{2,k}) + (\epsilon_{1,k},\epsilon_{2,k}).
$$

To say something about the pleiotropy vectors $$(\alpha_{1,k},\alpha_{2,k})$$ we need a model. The one used in the paper has three latent confounders: $$U_0$$, which affects both outcomes, and $$U_1, U_2$$, which affect only $$Y_1$$ and only $$Y_2$$ respectively. Each invalid variant acts on exactly one of them. Writing $$\psi_{a,k}$$ for the effect of variant $$k$$ on $$U_a$$ and $$\eta_{l,k}$$ for any remaining direct effect on $$Y_l$$, both on the ratio scale (that is, divided by $$\beta_{X,k}$$), and $$\theta_{U,l}$$ for the effect of a confounder on $$Y_l$$, one has

$$
\alpha_{l,k} = \eta_{l,k} + \theta_{U,l}\,\psi_{0,k}\,\mathbf{1}\{k \in \mathcal U_0\} + \theta_{U,l}\,\psi_{l,k}\,\mathbf{1}\{k \in \mathcal U_l\}, \qquad l = 1,2, \tag{3}
$$

where $$\mathcal U_a$$ is the set of variants that are invalid through $$U_a$$.

It is instructive to ignore the direct effects $$\eta$$ and the noise $$\epsilon$$ for a moment and ask where (3) places the points. There are four kinds of variant:

- A **valid** variant sits at the single point $$(\theta_1,\theta_2)$$.
- A variant acting on the $$Y_1$$-specific confounder is displaced by $$(\theta_{U,1}\psi_{1,k}, 0)$$: it lies on the **horizontal** line through $$(\theta_1,\theta_2)$$.
- A variant acting on the $$Y_2$$-specific confounder lies on the **vertical** line through that point.
- A variant acting on the **shared** confounder is displaced by $$\psi_{0,k}\,(\theta_{U,1},\theta_{U,2})$$: it lies on a line of slope $$\theta_{U,2}/\theta_{U,1}$$ through the same point.

So the cloud of ratios is, up to noise, a point mass together with three lines, and the point we want to estimate is where the three lines cross. The picture below, from the graphical summary of the paper, is a schematic of such a cloud.

<figure>
  <img src="/assets/img/blog/instrument-borrowing/joint-mode.png" alt="Scatterplot of pairs of Wald ratios for two outcome traits, with a dense central cluster marked as the joint mode, smaller clusters around it, marginal densities on the top and right edges, and one point marked as a joint outlier.">
  <figcaption>Pairs of Wald ratios for two outcomes (schematic). The marginal densities on the edges are what a one-outcome analysis sees.</figcaption>
</figure>

A one-outcome analysis of $$Y_1$$ sees only the projection of this picture to the horizontal axis. Two things can be read off.

**Remark 1 (what the second coordinate buys).** Consider a variant in $$\mathcal U_0$$. In the projection it is displaced from $$\theta_1$$ by $$\theta_{U,1}\psi_{0,k}$$, which must be detected against noise of standard deviation $$\sigma_{1,k}$$. In the plane it is displaced in both coordinates by the *same* latent quantity $$\psi_{0,k}$$, so the two coordinates are two noisy measurements of one thing, and the squared signal-to-noise ratios add:

$$
\frac{\theta_{U,1}^2\psi_{0,k}^2}{\sigma_{1,k}^2} \quad\longrightarrow\quad \frac{\theta_{U,1}^2\psi_{0,k}^2}{\sigma_{1,k}^2} + \frac{\theta_{U,2}^2\psi_{0,k}^2}{\sigma_{2,k}^2}
$$

(for independent errors). A variant that is unremarkable for each outcome separately can be clearly anomalous jointly; this is the "joint outlier" marked in the figure. Heuristically, this is the source of the gain: shared invalid instruments are easier to tell apart from valid ones in two dimensions than in one.

**Remark 2 (what it costs).** A variant in $$\mathcal U_1$$ has second coordinate exactly $$\theta_2$$. The auxiliary outcome says nothing about its invalidity, and we have paid for a second dimension of smoothing without receiving anything. One should therefore expect instrument borrowing to help in proportion to the share of invalid instruments that is shared, and to be mildly harmful when that share is small and the data are noisy. Both predictions are borne out in the simulations (Section 5).

The relevant parameter is thus the overlap

$$
D_{\mathrm{ov}} := \frac{\lvert \mathcal I_1 \cap \mathcal I_2\rvert}{\lvert \mathcal I_1 \cup \mathcal I_2 \rvert},
$$

where $$\mathcal I_l$$ is the set of instruments invalid for $$Y_l$$; in the model above this is the fraction $$q_0$$ of invalid instruments that act through $$U_0$$. The difficulty is that $$D_{\mathrm{ov}}$$ refers to sets we cannot observe.

## 3. Coheterogeneity

We would like a statistic, computable from summary data, that tells us whether a candidate auxiliary trait has large overlap with the primary one. The geometric picture suggests what to compute. Horizontal and vertical lines contribute no correlation between the two coordinates of $$\alpha$$; the slanted line contributes perfect correlation. So we should look at the *correlation of the pleiotropic deviations across instruments*.

Indeed, if the fraction of invalid instruments is $$\bar\pi$$, split as $$q_0 + q_1 + q_2 = 1$$ among the three confounders, then under a random-effects model for the SNP effects, (3) gives

$$
\operatorname{Cov}(\alpha_1,\alpha_2) = \bar\pi\, q_0\, ab, \qquad \operatorname{Var}(\alpha_1) = c^2 + \bar\pi (q_0+q_1)\, a^2, \qquad \operatorname{Var}(\alpha_2) = d^2 + \bar\pi(q_0+q_2)\, b^2,
$$

with $$a = \theta_{U,1}\sigma_{U}$$, $$b = \theta_{U,2}\sigma_{U}$$ ($$\sigma_U$$ being the standard deviation of the $$\psi$$'s) and $$c, d$$ the standard deviations of the direct effects $$\eta_1, \eta_2$$. Hence the correlation is

$$
\rho_{CH} = \frac{\bar\pi\, q_0\, ab}{\sqrt{\left[c^2 + \bar\pi(q_0+q_1)a^2\right]\left[d^2 + \bar\pi(q_0+q_2)b^2\right]}}. \tag{4}
$$

Several features of (4) are worth recording. Only the shared category enters the numerator, so $$\rho_{CH} = 0$$ when $$q_0 = 0$$. Its sign is that of $$\theta_{U,1}\theta_{U,2}$$, that is, of the slope of the slanted line. In the extreme case of no direct effects and no outcome-specific confounding ($$c = d = q_1 = q_2 = 0$$) one has $$\lvert\rho_{CH}\rvert = 1$$. And a short calculation (Lemma 1 of the paper) shows that $$\lvert\rho_{CH}\rvert$$ is strictly increasing in $$q_0 = D_{\mathrm{ov}}$$ when the split between $$q_1$$ and $$q_2$$ is held fixed. We call $$\rho_{CH}$$ the *coheterogeneity* of the two outcomes with respect to $$X$$. Note that it is a monotone proxy for the overlap, not an estimate of it: the constants $$a,b,c,d$$ are unknown. This is enough for our purposes, which are to test whether there is any sharing at all and to rank candidate auxiliary traits.

It remains to estimate $$\rho_{CH}$$, and here there is a small obstruction: we observe $$\hat\theta_{l,k}$$, not $$\alpha_{l,k}$$, and by (2) the empirical second moments of the ratios are inflated by the noise. If $$\Delta_{l,k} := \hat\theta_{l,k} - \bar\theta_l$$ denotes the deviation from the weighted mean, then roughly

$$
\mathbb E\,\Delta_{l,k}^2 \approx \tilde\alpha_{l,k}^2 + \sigma_{l,k}^2, \qquad \mathbb E\,\Delta_{1,k}\Delta_{2,k} \approx \tilde\alpha_{1,k}\tilde\alpha_{2,k} + \sigma_{12,k},
$$

where the tilde denotes centring. The remedy is the one familiar from the DerSimonian–Laird estimator of the heterogeneity $$\tau^2$$ in random-effects meta-analysis: subtract the known noise contribution. This leads to

$$
\hat\rho_{CH} := \frac{\hat C_{12}}{\hat\tau_1\hat\tau_2}, \qquad \hat C_{12} := \sum_k \hat w_k\left(\Delta_{1,k}\Delta_{2,k} - \hat\sigma_{12,k}\right), \qquad \hat\tau_l^2 := \Big[\sum_k \hat w_k\left(\Delta_{l,k}^2 - \hat\sigma_{l,k}^2\right)\Big]_+, \tag{5}
$$

with precision weights $$\hat w_k \propto (\hat\sigma_{1,k}\hat\sigma_{2,k})^{-1}$$. The variances $$\hat\sigma_{l,k}^2$$ come from the GWAS standard errors by the delta method. The covariance $$\hat\sigma_{12,k}$$ matters when the two outcome GWAS share participants, as they do when both come from the same biobank; it can be estimated from genome-wide summary statistics by bivariate LD score regression.

The main theoretical result is the following.

<div class="theorem" markdown="1">
**Theorem 1.** Let $$\rho_{CH}^{(N)}$$ denote the weighted correlation of the $$\alpha$$'s over the selected instruments. Suppose that the number of instruments $$K = K_N \to \infty$$ with $$K_N = o(N)$$, that the instrument strengths $$\lvert\beta_{X,k}\rvert$$ are bounded above and away from zero, and that some further regularity conditions hold. Then $$\hat\rho_{CH}$$ is consistent for $$\rho_{CH}^{(N)}$$, and

$$
\sqrt{N K_N}\,\big(\hat\rho_{CH} - \rho_{CH}^{(N)}\big) \to \mathcal N(0, \sigma^{*2})
$$

in distribution, where $$\sigma^{*2}$$ admits a consistent plug-in estimator.
</div>

The rate $$\sqrt{NK}$$ can be understood as follows. The statistic is a smooth function of the $$3K$$ GWAS estimates, each of which carries noise of size $$N^{-1/2}$$ and enters with a weight of size $$1/K$$. The linear term in a Taylor expansion is therefore an average of $$K$$ independent contributions of size $$N^{-1/2}$$, which has size $$(NK)^{-1/2}$$; the Lindeberg condition holds because no single weight dominates. The quadratic remainder is of size $$N^{-1}$$, and this is negligible relative to the linear term precisely when $$K = o(N)$$. The lower bound on instrument strength is needed because we are differentiating a ratio; the paper also sketches consistency in a weak-instrument regime in which the strengths are allowed to decay slowly.

**Remark 3.** The target $$\rho_{CH}^{(N)}$$ is defined on the selected instruments, and the selection itself depends on GWAS noise, so strictly speaking the estimand is random. Under further assumptions it converges to the genome-wide quantity (4). Since an MR analysis is in any case conducted on a fixed selected set, we regard the conditional quantity as the natural target.

It is interesting to see what this statistic does on real data. The figure shows it for pairs of cardiometabolic outcomes from the Million Veteran Program, for two exposures.

<figure>
  <img src="/assets/img/blog/instrument-borrowing/coheterogeneity-heatmaps.png" alt="Two heatmaps of estimated coheterogeneity between pairs of outcomes. With BMI as the exposure almost every pair is strongly positive. With LDL as the exposure many pairs are close to zero.">
  <figcaption>Estimated coheterogeneity between pairs of outcomes, for BMI (left) and LDL cholesterol (right) as the exposure. Two stars indicate p &lt; 0.001. (Figure 4A of the paper.)</figcaption>
</figure>

With BMI as the exposure, coronary artery disease and type 2 diabetes have coheterogeneity 0.62; with LDL as the exposure, the same pair has 0.05. This dependence on the exposure is what (4) predicts, since $$q_0$$ and the $$\theta_U$$'s describe confounders of the relationship between $$X$$ and the outcomes, not a property of the outcomes alone. In particular the auxiliary trait should be chosen separately for each exposure, and from the data.

## 4. Two estimators that borrow

Given an auxiliary trait with significant coheterogeneity, it is straightforward to make existing methods bivariate.

**IB-Mode.** Following the picture of Section 2, we estimate the point where the cloud is densest. Let

$$
\hat f(\boldsymbol\theta) := \sum_{k=1}^K w_k\, \frac{1}{2\pi \lvert H\rvert^{1/2}} \exp\!\Big(-\tfrac12 \big(\boldsymbol\theta - \hat{\boldsymbol\theta}^{(k)}\big)^{\top} H^{-1} \big(\boldsymbol\theta - \hat{\boldsymbol\theta}^{(k)}\big)\Big) \tag{6}
$$

be the weighted bivariate kernel density estimate, with $$w_k \propto (\sigma_{1,k}\sigma_{2,k})^{-1}$$ and bandwidth matrix $$H = \phi\,\operatorname{diag}(s_1^2, s_2^2)\,K^{-1/3}$$, where $$s_l^2$$ is the empirical variance of the ratios for outcome $$l$$ (Silverman's rule in dimension two) and $$\phi$$ is a tuning parameter, equal to 1 by default as in MR-Mode. The estimator of $$(\theta_1,\theta_2)$$ is the maximiser of (6), and the IB-Mode estimate of $$\theta_1$$ is its first coordinate. Standard errors are obtained by a parametric bootstrap in which each pair $$\hat{\boldsymbol\theta}^{(k)}$$ is redrawn from a bivariate normal with the estimated sampling covariance.

**IB-PRESSO.** Here we work with the effect estimates themselves. For each variant $$k$$ let $$\mathbf r^{(k)}$$ be the pair of residuals of $$\hat\beta_{Y_1,k}$$ and $$\hat\beta_{Y_2,k}$$ from the IVW fits that leave variant $$k$$ out, and let

$$
D_k^2 := \mathbf r^{(k)\top}\,(\Sigma_k^r)^{-1}\,\mathbf r^{(k)} \tag{7}
$$

be its squared Mahalanobis distance, which is approximately $$\chi^2_2$$ when the variant is valid for both outcomes. This is Remark 1 turned into a test: $$D_k^2$$ is the sum of the two one-outcome signals. A global test based on $$\sum_k D_k^2$$ is calibrated by parametric bootstrap; if it rejects, variants with $$K\,p_k \le \alpha$$ are removed, and $$\theta_1$$ is re-estimated by IVW on the remainder. The auxiliary outcome enters only the outlier detection.

**Remark 4 (no leakage).** One might worry that a non-zero effect $$\theta_2$$ of the exposure on the auxiliary trait could contaminate the estimate of $$\theta_1$$. The construction does not suggest this, since $$\theta_2$$ is merely the second coordinate of the point being located, and nothing assumes it to vanish. The simulations confirm it: the type I error for $$\theta_1 = 0$$ is unaffected when $$\theta_2 = 0.3$$.

## 5. What one sees in practice

I will be brief here and refer to the paper for the details.

*Simulations.* With the tuning parameter of each method set to the largest value that keeps type I error at 5%, IB-Mode is more powerful than MR-Mode over a wide range of sample sizes and proportions of invalid instruments, and the gain increases with $$D_{\mathrm{ov}}$$, in accordance with Remarks 1 and 2. At the smallest sample size considered ($$N = 50{,}000$$) it is sometimes slightly less powerful, which is the cost of the extra dimension. IB-PRESSO has lower type I error than MR-PRESSO in nearly every setting, though neither is fully protected when the InSIDE assumption fails. The confidence intervals of Theorem 1 attain their nominal coverage once $$N$$ exceeds about 20,000 and $$K$$ exceeds about 20.

*Control hypotheses.* We analysed 46 exposure-outcome pairs classified by [Morrison et al.](https://doi.org/10.1038/s41588-020-0631-4) according to prior evidence, including two (HDL cholesterol on coronary artery disease and on stroke) regarded as non-causal on the basis of randomized trials. Most existing methods declare one or both of these causal at $$p < 0.001$$; IB-Mode is the only method that declares neither. Among the 19 pairs regarded as causal, IB-Mode detects the same number as MR-Mode, with larger test statistics for several exposures.

*Vitamin D.* Using the 25-hydroxyvitamin D GWAS of [Revez et al.](https://doi.org/10.1038/s41467-020-15421-7) as exposure, IVW estimates a protective effect on coronary artery disease of $$-0.16$$ log odds per standard deviation (95% interval $$-0.24$$ to $$-0.09$$), which survives correction over the eight outcomes examined. IB-Mode gives $$0.04$$ ($$-0.03$$ to $$0.11$$), an interval of about the same width located on the other side of zero. After correction, IB-Mode and MR-Egger are the only methods that find no effect of vitamin D on any of the eight outcomes, and MR-Egger does so with much wider intervals. This agrees with the absence of a clear effect in the [VITAL](https://doi.org/10.1056/NEJMoa1809944) and [D2d](https://doi.org/10.1056/NEJMoa1900906) supplementation trials.

## 6. Further remarks

**Remark 5.** The heuristic of Remark 1 is not a theorem. The paper establishes the efficiency gain of the joint mode empirically, and I do not know a clean statement of the form "the bivariate modal estimator of $$\theta_1$$ has smaller asymptotic variance than the univariate one when $$D_{\mathrm{ov}}$$ exceeds some threshold". The competition between the two effects in Remarks 1 and 2 suggests that such a threshold exists and depends on the sample size.

**Remark 6.** Nothing in Section 2 is special to modes or to outlier removal. Methods that model the pleiotropic effects of invalid instruments by a normal distribution (MR-Mix, MR-ConMix) or select valid instruments by constrained likelihood (MR-cML) have evident bivariate versions. One can also use more than two outcomes, though kernel methods will then run into the usual difficulties of density estimation in higher dimensions.

**Remark 7.** The coheterogeneity (4) may be of interest independently of instrument borrowing, as a summary of how much hidden confounding two outcomes share with respect to a given exposure. If the exposure is itself heterogeneous (BMI, for instance, combines fat and lean mass, and fat in different depots), a large coheterogeneity might instead reflect that two outcomes respond to the same component of the exposure.

The methods are implemented in the R package [IBMR](https://github.com/achatto4/IBMR) ([documentation](https://achatto4.github.io/IBMR/index.html)), and code reproducing the simulations and data analyses is available [here](https://github.com/achatto4/Robust_Mendelian_Randomization_via_Instrument_Borrowing).
