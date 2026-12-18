---
title: "Minimax theory, I: the statistician's game against Nature"
description: "First post in a series on minimax theory in statistics: risk functions, the minimax risk as the value of a game, least favorable priors, and two worked examples (the binomial proportion and the normal mean)."
tags: [Minimax Theory, Decision Theory, Mathematical Statistics]
---

This is the first in a planned series of posts on minimax theory in statistics. The eventual aim is to reach the parts of the subject that are in daily use in modern nonparametric and high-dimensional statistics: the reduction of estimation to testing, the methods of Le Cam, Fano and Assouad, Pinsker's theorem, adaptation, and the minimax theory of functionals that underlies much of semiparametric and causal inference. All of these rest on a small number of ideas from classical decision theory, and the purpose of this first post is to set those ideas out carefully in the simplest setting where everything can be computed by hand.

The one-sentence summary is the following. An estimator does not have a single number attached to it that measures its quality; it has a *function*, and two such functions usually cross. Minimax theory is what one obtains by insisting on comparing estimators through the worst point of that function. The surprise is that this pessimistic and apparently non-Bayesian criterion is controlled almost entirely by Bayesian calculations.

## 1. Risk functions do not come with an ordering

We fix a statistical model, that is to say a family $$\{P_\theta : \theta \in \Theta\}$$ of probability distributions on a sample space, and we observe $$X \sim P_\theta$$ for some unknown $$\theta$$. An *estimator* is a measurable function $$\delta$$ of the data, and we measure its error by a loss function $$L(\theta, d) \geq 0$$; throughout this post the loss will be squared error, $$L(\theta,d) = (d-\theta)^2$$. Since $$\delta(X)$$ is random, the natural object to attach to $$\delta$$ is its *risk function*

$$
R(\theta, \delta) := \E_\theta\, L(\theta, \delta(X)), \qquad \theta \in \Theta. \tag{1}
$$

The difficulty with (1) as a measure of quality is already visible in the simplest example. Let $$X \sim \mathrm{Bin}(n,\theta)$$ with $$\theta \in [0,1]$$. The sample proportion $$\delta_0(X) = X/n$$ is unbiased with risk

$$
R(\theta, \delta_0) = \frac{\theta(1-\theta)}{n},
$$

while the estimator $$\delta_{1/2} \equiv 1/2$$, which ignores the data entirely, has risk $$(\theta - 1/2)^2$$. The second estimator is absurd, and yet near $$\theta = 1/2$$ it is better than the first. At $$\theta = 1/2$$ exactly its risk vanishes, so no estimator can beat it there. The lesson is that asking for an estimator whose risk is smallest *simultaneously for all* $$\theta$$ is asking for too much: the partial order on risk functions has no least element.

There are two classical ways to collapse a function to a number. One can *average* it against a probability measure $$\pi$$ on $$\Theta$$, obtaining the Bayes risk

$$
r(\pi, \delta) := \int_\Theta R(\theta, \delta)\, d\pi(\theta),
$$

or one can take its *supremum*. The first requires a choice of $$\pi$$; the second does not, and leads to the central definition of this series.

## 2. The minimax risk

**Definition 1.** The *minimax risk* of the model $$\{P_\theta\}$$ under the loss $$L$$ is

$$
R^* := \inf_{\delta}\, \sup_{\theta \in \Theta} R(\theta, \delta), \tag{2}
$$

where the infimum is over all estimators. An estimator $$\delta^*$$ is *minimax* if $$\sup_\theta R(\theta, \delta^*) = R^*$$.

It is helpful to read (2) as the description of a two-player zero-sum game. The statistician moves first and announces a procedure $$\delta$$. Nature, having seen $$\delta$$ (but not the data, which have not yet been generated), chooses the parameter $$\theta$$ so as to make the statistician's expected loss as large as possible. The quantity $$R^*$$ is the smallest loss the statistician can guarantee in this game. This is the point of view of [Wald (1945)](https://doi.org/10.2307/1969022), who recognised that the theory of games of [von Neumann (1928)](https://doi.org/10.1007/BF01448847) could be transplanted to statistics more or less wholesale.

Two features of (2) should be kept in mind. First, $$R^*$$ is a property of the *problem* (the model, the parameter space and the loss) and not of any estimator; it is a measure of how hard the problem is. Second, the definition involves an infimum over *all* measurable functions of the data, which is not something one can compute by exhaustive search. To evaluate $$R^*$$ one has to produce two separate arguments:

* an *upper bound*, by exhibiting some particular $$\delta$$ and bounding its worst-case risk; and
* a *lower bound*, by showing that *every* estimator, including ones we have not thought of, has large risk somewhere.

Upper bounds are constructive and usually the easier half. The whole art of the subject is in the lower bounds, and essentially every lower bound in minimax theory comes from the following observation.

## 3. A supremum dominates every average

Let $$\pi$$ be any prior on $$\Theta$$, and write $$r(\pi) := \inf_\delta r(\pi,\delta)$$ for its Bayes risk, attained (when it is attained) by the Bayes estimator $$\delta_\pi$$, which for squared error loss is the posterior mean. Since a supremum is at least as large as any average, we have for every estimator $$\delta$$

$$
\sup_{\theta} R(\theta,\delta) \;\geq\; \int R(\theta,\delta)\,d\pi(\theta) \;\geq\; r(\pi),
$$

and taking the infimum over $$\delta$$ on the left and then the supremum over $$\pi$$ on the right gives

$$
\sup_{\pi}\, r(\pi) \;\leq\; R^*. \tag{3}
$$

This is the easy direction of the minimax theorem ("max-min is at most min-max"), and it holds with no assumptions whatsoever. In the language of the game, the left-hand side of (3) is the value of the game in which *Nature* moves first, announcing a randomised strategy $$\pi$$ for choosing $$\theta$$, after which the statistician responds optimally with $$\delta_\pi$$. Moving second can only help.

The inequality (3) converts the problem of proving a lower bound for all estimators into the problem of *choosing a prior* and computing one Bayes risk. The statistician who is suspicious of priors should note that here the prior is not a belief; it is a device, a strategy placed in the hands of an adversary. A prior $$\pi$$ for which (3) holds with equality is called *least favorable*.

When is there equality? The following criterion is the workhorse of the exact theory.

<div class="theorem" markdown="1">
**Theorem 1 (Bayes estimators that are no worse than their own average).** Let $$\pi$$ be a prior with Bayes estimator $$\delta_\pi$$, and suppose that

$$
R(\theta, \delta_\pi) \;\leq\; r(\pi) \quad \text{for all } \theta \in \Theta. \tag{4}
$$

Then $$\delta_\pi$$ is minimax, $$\pi$$ is least favorable, and $$R^* = r(\pi)$$. In particular, a Bayes estimator with constant risk is minimax.
</div>

*Proof.* For any estimator $$\delta$$, by (3) and then (4),

$$
\sup_\theta R(\theta,\delta) \;\geq\; r(\pi) \;\geq\; \sup_\theta R(\theta, \delta_\pi),
$$

so $$\delta_\pi$$ is minimax and $$R^* = \sup_\theta R(\theta,\delta_\pi)$$. Since also $$R^* \geq r(\pi)$$ by (3), all three quantities agree. If the risk of $$\delta_\pi$$ is a constant $$c$$, then $$r(\pi) = \int c \, d\pi = c$$ and (4) holds with equality. $$\Box$$

**Remark 1 (why the risk has to be flat).** The condition (4) looks artificial until one reads it through the game. The Bayes risk $$r(\pi)$$ is the $$\pi$$-average of the function $$\theta \mapsto R(\theta,\delta_\pi)$$, and (4) says that this function never exceeds its own average. That is only possible if it *equals* its maximum $$\pi$$-almost everywhere: Nature's prior puts all of its mass on the points where the statistician's response is weakest. This is an equilibrium condition. If the risk of $$\delta_\pi$$ were higher at some $$\theta_1$$ than on the support of $$\pi$$, Nature would want to move mass to $$\theta_1$$; the statistician would then shrink towards $$\theta_1$$ to compensate, and the process continues until Nature has no profitable deviation left. At the fixed point the statistician is indifferent among Nature's choices and Nature is indifferent among the parameters it actually uses. A pair $$(\delta_\pi, \pi)$$ satisfying (4) is a *saddle point* of $$r(\pi,\delta)$$.

**Remark 2.** Theorem 1 suggests a recipe: guess a family of priors, compute the Bayes estimators, and tune the prior until the risk function is flat. This is an "equaliser" strategy, and when it works it gives the *exact* value of $$R^*$$ and an exact minimax estimator in one stroke. It works rarely, but it is worth seeing once.

## 4. The binomial proportion

We return to $$X \sim \mathrm{Bin}(n,\theta)$$ and compute its minimax risk exactly, following [Hodges and Lehmann (1950)](https://doi.org/10.1214/aoms/1177729838). Under a $$\mathrm{Beta}(a,b)$$ prior the posterior is $$\mathrm{Beta}(a+X,\, b+n-X)$$, so the Bayes estimator is the posterior mean

$$
\delta_{a,b}(X) = \frac{X+a}{n+a+b}.
$$

This is a linear function of $$X$$, so its risk is elementary. Its variance is $$n\theta(1-\theta)/(n+a+b)^2$$ and its bias is $$(a - (a+b)\theta)/(n+a+b)$$, whence

$$
R(\theta, \delta_{a,b}) = \frac{n\theta(1-\theta) + \bigl(a-(a+b)\theta\bigr)^2}{(n+a+b)^2}. \tag{5}
$$

The numerator of (5) is a quadratic polynomial in $$\theta$$, with

$$
\text{coefficient of } \theta^2:\ (a+b)^2 - n, \qquad \text{coefficient of } \theta:\ n - 2a(a+b), \qquad \text{constant term: } a^2 .
$$

We want the risk to be constant, so both of the first two coefficients must vanish. The first forces $$a + b = \sqrt n$$, and the second then forces $$a = \sqrt n/2$$, hence $$b = \sqrt n /2$$ also. With this choice the risk is $$a^2/(n+\sqrt n)^2$$, and Theorem 1 gives the following.

<div class="theorem" markdown="1">
**Proposition 2.** For $$X \sim \mathrm{Bin}(n,\theta)$$, $$\theta\in[0,1]$$, under squared error loss, the estimator

$$
\delta^*(X) = \frac{X + \sqrt n/2}{n + \sqrt n} \tag{6}
$$

is minimax, the prior $$\mathrm{Beta}(\sqrt n/2, \sqrt n/2)$$ is least favorable, and

$$
R^* = \frac{1}{4(1+\sqrt n)^2}. \tag{7}
$$

</div>

It is instructive to write (6) as a convex combination,

$$
\delta^*(X) = \frac{\sqrt n}{1+\sqrt n}\cdot \frac{X}{n} \;+\; \frac{1}{1+\sqrt n}\cdot\frac12 ,
$$

which exhibits $$\delta^*$$ as the sample proportion shrunk towards $$1/2$$ by an amount of relative size $$n^{-1/2}$$. The two estimators with which we began, $$X/n$$ and the constant $$1/2$$, were each good in a different region; the minimax estimator is a specific mixture of them, with the weight chosen so that the variance lost by one is exactly compensated by the squared bias of the other at *every* $$\theta$$.

<figure>
  <img src="/assets/img/blog/minimax-1/risk-functions.png" alt="Risk functions of the sample proportion and of the minimax estimator for a binomial proportion">
  <figcaption>Risk, multiplied by n, of the sample proportion (the parabola θ(1−θ), the same for every n) and of the minimax estimator (6) (flat, at n/(4(1+√n)²)) for n = 25, 100 and 400.</figcaption>
</figure>

**Remark 3 (where Nature hides).** The least favorable prior is symmetric about $$1/2$$ with variance $$1/(4(1+\sqrt n))$$, so its standard deviation is about $$n^{-1/4}/2$$. This has a clean interpretation. Nature wants $$\theta$$ near $$1/2$$, because that is where a binomial observation is noisiest. But if Nature committed to $$\theta = 1/2$$ exactly the statistician would simply answer $$1/2$$ and lose nothing. So Nature must randomise, and the least favorable prior is the result of this tension: concentrated enough around $$1/2$$ to keep the variance high, spread out enough that knowledge of the prior is of little use. The scale $$n^{-1/4}$$ at which the balance occurs is much *wider* than the scale $$n^{-1/2}$$ at which the data resolve $$\theta$$, and this is why the prior helps so little.

**Remark 4 (how much is gained, and at what price).** Comparing (7) with $$\sup_\theta R(\theta,\delta_0) = 1/(4n)$$, the worst-case risk of the sample proportion exceeds the minimax risk by the factor $$(1+n^{-1/2})^2$$, which is $$1.44$$ for $$n = 25$$, $$1.10$$ for $$n=400$$, and tends to one. On the other hand, a short calculation with (7) shows that $$X/n$$ has *smaller* risk than $$\delta^*$$ except when

$$
\lvert \theta - 1/2 \rvert \;<\; \tfrac12\sqrt{1 - \bigl(1 - \tfrac{1}{1+\sqrt n}\bigr)^2} \;\approx\; \frac{n^{-1/4}}{\sqrt 2},
$$

an interval that shrinks to the single point $$1/2$$ (this is the window visible in the figure, and of course it is the same $$n^{-1/4}$$ scale as in Remark 3). So for large $$n$$ the exact minimax estimator buys a vanishing improvement on a vanishing set, and pays for it everywhere else. This is the standard objection to the minimax criterion taken literally, and I think it is a fair one. The modern response is to change the question: rather than asking for the exact minimax estimator, one asks for the *order of magnitude* of $$R^*$$ as a function of the sample size and the complexity of $$\Theta$$, or for its leading constant. In that looser sense $$X/n$$ is perfectly minimax here, since its worst-case risk is $$(1+o(1))R^*$$, and the theory becomes far more robust. Most of this series will be about minimax *rates*.

## 5. The normal mean, and priors that escape to infinity

Now let $$X_1,\dots,X_n$$ be independent $$N(\theta,\sigma^2)$$ with $$\sigma^2$$ known and $$\theta \in \R$$. The sample mean $$\bar X$$ has constant risk $$\sigma^2/n$$, which by Theorem 1 would make it minimax if it were a Bayes estimator. It is not: under squared error loss an unbiased estimator cannot be the Bayes estimator for any proper prior, except in the degenerate case where its Bayes risk is zero. The natural candidate for the prior, Lebesgue measure on $$\R$$, is not a probability measure. Nature's optimal strategy does not exist, because Nature would like to spread $$\theta$$ out "uniformly over the line".

The remedy is to approximate. The proof of Theorem 1 used very little, and the same argument gives:

<div class="theorem" markdown="1">
**Theorem 3 (least favorable sequences).** Let $$\delta$$ be an estimator and $$(\pi_k)$$ a sequence of priors such that

$$
\lim_{k\to\infty} r(\pi_k) \;=\; \sup_{\theta} R(\theta,\delta).
$$

Then $$\delta$$ is minimax and $$R^* = \sup_\theta R(\theta, \delta)$$.
</div>

*Proof.* For any estimator $$\delta'$$ and every $$k$$ we have $$\sup_\theta R(\theta,\delta') \geq r(\pi_k)$$ by (3). Let $$k \to \infty$$. $$\Box$$

Take $$\pi_\tau = N(0,\tau^2)$$. The posterior of $$\theta$$ given the data is normal with variance $$(1/\tau^2 + n/\sigma^2)^{-1}$$, which does not depend on the data and is therefore also the Bayes risk:

$$
r(\pi_\tau) = \frac{\sigma^2}{n}\cdot\frac{\tau^2}{\tau^2 + \sigma^2/n} \;\longrightarrow\; \frac{\sigma^2}{n} \qquad (\tau\to\infty).
$$

By Theorem 3, $$\bar X$$ is minimax and $$R^* = \sigma^2/n$$.

**Remark 5 (the shape of the argument).** This proof has exactly the form that every later lower bound in this series will have. One constructs a family of priors that is "hard" (here: so diffuse that the prior carries essentially no information relative to the data), computes or bounds the Bayes risk, and observes that it matches the risk of a concrete procedure. In nonparametric problems neither the Bayes estimator nor its risk can be computed in closed form, and the content of the methods of Le Cam, Fano and Assouad is that one can bound $$r(\pi)$$ from below *without* computing it, for priors supported on a finite, cleverly chosen set of parameters.

**Remark 6 (the parameter space matters).** If the mean is known to lie in a bounded interval, $$\Theta = [-M,M]$$, then $$\bar X$$ is no longer minimax (truncating it to the interval already improves it everywhere), the minimax risk is strictly smaller than $$\sigma^2/n$$, and the least favorable prior changes character completely: [Casella and Strawderman (1981)](https://doi.org/10.1214/aos/1176345527) showed that when $$M$$ is small relative to $$\sigma/\sqrt n$$ it is supported on the two points $$\pm M$$. So for a tightly constrained parameter, the hardest thing Nature can do is to force the statistician to decide between two hypotheses that the data cannot reliably distinguish. This is the germ of Le Cam's two-point method, which is the subject of the next post.

**Remark 7 (does the game have a value?).** We have used only the trivial inequality (3). The assertion that it is an equality, $$\sup_\pi r(\pi) = R^*$$, is a genuine minimax theorem, and it requires hypotheses: typically some compactness of $$\Theta$$ or of the set of risk functions, together with convexity, which is supplied by allowing randomised estimators (for convex losses such as squared error, Jensen's inequality shows that randomisation is unnecessary). In the binomial example the supremum is attained; in the normal example it is approached but not attained. For the purposes of this series the question is mostly academic, since in every problem we consider the lower bound from (3) and the upper bound from an explicit estimator will be shown to match directly, up to constants.

## 6. Where this is going

The two examples above are essentially the complete list of problems in which the equaliser strategy can be carried out by hand. As soon as the parameter is a function (a density, a regression curve) or a high-dimensional vector with structure (sparsity, low rank), exact minimax estimators are out of reach, and the question becomes: *at what rate does $$R^*$$ tend to zero as the sample size grows, and how does that rate depend on the size of $$\Theta$$?*

The answer to this question has a remarkably uniform shape. The inequality (3) remains the only source of lower bounds, but the prior is taken to be uniform on a finite set of parameters $$\theta_1,\dots,\theta_N$$ chosen so that (a) they are far apart in the loss, so that confusing one for another is costly, while (b) the distributions $$P_{\theta_1},\dots,P_{\theta_N}$$ are close together, so that the data cannot tell them apart. An estimator that did well would in particular be able to *test* which $$\theta_j$$ generated the data, and information-theoretic inequalities show that no test can. In the next post we carry this out for $$N=2$$, which already gives the correct rates for a surprising range of problems; the standard reference for what follows is the second chapter of [Tsybakov (2009)](https://doi.org/10.1007/b13794).
