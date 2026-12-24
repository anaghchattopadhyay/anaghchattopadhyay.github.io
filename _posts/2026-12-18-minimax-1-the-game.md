---
title: "Minimax theory, I: can anything beat the sample proportion?"
description: "First post in a series on minimax theory. A sample-size question for a binomial proportion cannot be answered by comparing estimators one at a time; the attempt to answer it forces the definition of the minimax risk, the idea of a least favorable prior, and an exact solution."
tags: [Minimax Theory, Decision Theory, Mathematical Statistics]
---

Here is a problem. A fraction $$\theta$$ of a large population has some attribute (carries an allele, responds to a treatment, intends to vote a certain way), and we are going to observe the number $$X$$ of individuals with the attribute in a random sample of size $$n$$, so that $$X \sim \mathrm{Bin}(n,\theta)$$. We are asked to choose $$n$$, and a rule for turning $$X$$ into an estimate of $$\theta$$, so that the root mean squared error of the estimate is at most $$0.05$$ *whatever $$\theta$$ turns out to be*. How small can $$n$$ be?

The answer one learns in a first course uses the sample proportion $$X/n$$. Its mean squared error is $$\theta(1-\theta)/n$$, which is largest at $$\theta = 1/2$$, where it equals $$1/(4n)$$; setting $$1/(4n) \leq (0.05)^2$$ gives $$n = 100$$. But the problem did not ask us to use $$X/n$$. It asked for the smallest $$n$$ for which *some* function of $$X$$ meets the guarantee, and this raises two questions of quite different character. Is there a cleverer function of $$X$$ that gets by with fewer than $$100$$ observations? And if, at some point, the answer becomes "no", how could one possibly prove it, given that the claim concerns every function of the data, including all the ones that nobody has thought of?

The answers turn out to be "yes" and "by a short argument involving a Bayesian prior that nobody believes in": the smallest possible sample size is $$n = 81$$, and no estimator of any kind can do with $$80$$. The concepts needed to see this are those of minimax theory, and this is the first in a planned series of posts on that subject. The eventual aim is to reach the parts of it that are in daily use in nonparametric and high-dimensional statistics (the reduction of estimation to testing, the methods of Le Cam, Fano and Assouad, minimax rates, adaptation, and the minimax theory of functionals that underlies much of semiparametric and causal inference). I have tried to arrange this first post so that the problem comes first, and each definition appears only at the moment the problem demands it.

## 1. Three estimators, and no winner

Let us begin by taking the first question seriously and trying to beat $$X/n$$. Two well-known competitors are Laplace's rule of succession $$(X+1)/(n+2)$$, and the estimate $$(X+2)/(n+4)$$ obtained by adding two successes and two failures to the sample. All three belong to the one-parameter family

$$
\delta_a(X) := \frac{X+a}{n+2a}, \qquad a \geq 0,
$$

which adds $$a$$ fictitious successes and $$a$$ fictitious failures before taking the proportion; equivalently, $$\delta_a$$ pulls $$X/n$$ towards $$1/2$$.

To compare them we need a measure of error. Since an estimator $$\delta(X)$$ is random, the natural object is its mean squared error as a function of the unknown parameter, its *risk function*

$$
R(\theta, \delta) := \E_\theta\, (\delta(X) - \theta)^2, \qquad \theta \in [0,1]. \tag{1}
$$

For $$\delta_a$$ this is elementary, because $$\delta_a$$ is linear in $$X$$. Its variance is $$n\theta(1-\theta)/(n+2a)^2$$ and its bias is $$a(1-2\theta)/(n+2a)$$. Using the identity $$(1-2\theta)^2 = 1 - 4\theta(1-\theta)$$ we obtain

$$
R(\theta, \delta_a) = \frac{a^2 + (n - 4a^2)\,\theta(1-\theta)}{(n+2a)^2}. \tag{2}
$$

Here are some values of (2) for $$n = 25$$, multiplied by $$1000$$ for legibility.

<table>
  <thead>
    <tr><th>Estimator</th><th>&theta; = 0.5</th><th>&theta; = 0.25</th><th>&theta; = 0.1</th><th>&theta; = 0</th></tr>
  </thead>
  <tbody>
    <tr><td>X/n &nbsp;(a = 0)</td><td>10.00</td><td>7.50</td><td>3.60</td><td>0.00</td></tr>
    <tr><td>(X+1)/(n+2) &nbsp;(a = 1)</td><td>8.57</td><td>6.77</td><td>3.96</td><td>1.37</td></tr>
    <tr><td>(X+2)/(n+4) &nbsp;(a = 2)</td><td>7.43</td><td>6.76</td><td>5.72</td><td>4.76</td></tr>
  </tbody>
</table>

Reading across the rows, the three risk functions cross. Each increase in $$a$$ buys accuracy in the middle of the parameter space and pays for it near the ends, and none of the three estimators is better than another for every $$\theta$$.

One might hope that this is an accident of the family $$\delta_a$$, and that a sufficiently ingenious estimator would lie below all three curves at once. It cannot. Consider the estimator $$\delta \equiv 1/2$$, which ignores the data entirely. It is absurd, and its risk $$(\theta - 1/2)^2$$ is terrible for most $$\theta$$; but at $$\theta = 1/2$$ its risk is exactly zero. An estimator that was best for every $$\theta$$ simultaneously would need zero risk at $$\theta = 1/2$$, and by the same argument at every other point, which is impossible. So the question "which estimator of $$\theta$$ is best?" has no answer as it stands. Risk functions are functions, and functions are only partially ordered.

## 2. What the problem is actually asking

Fortunately our problem did not ask for the best estimator. It asked for a *guarantee*: an estimator and a sample size for which

$$
R(\theta,\delta) \leq \varepsilon^2 \quad \text{for every } \theta \in [0,1], \qquad \varepsilon = 0.05.
$$

For this purpose the relevant feature of a risk function is a single number, its supremum, and suprema *are* totally ordered. From (2), when $$a \leq \sqrt n/2$$ the coefficient of $$\theta(1-\theta)$$ is non-negative, so the risk is largest at $$\theta = 1/2$$, and

$$
\sup_{\theta} R(\theta,\delta_a) = \frac{n}{4(n+2a)^2} \qquad (0 \leq a \leq \sqrt n/2).
$$

For $$n = 25$$ this is $$10.00$$, $$8.57$$ and $$7.43$$ (again in units of $$10^{-3}$$) for $$a = 0, 1, 2$$, so by this criterion both competitors do beat the sample proportion. In terms of the original problem, the guarantee $$\varepsilon = 0.05$$ requires $$n = 100$$ with $$X/n$$, but only $$n = 96$$ with Laplace's rule and $$n = 92$$ with $$(X+2)/(n+4)$$.

So the first question has the answer "yes", and it is immediately replaced by a harder one: where does this stop? Increasing $$a$$ further helps for a while. But once $$a$$ exceeds $$\sqrt n/2$$ the coefficient of $$\theta(1-\theta)$$ in (2) turns negative, the worst case moves from the centre to the endpoints $$\theta \in \{0,1\}$$, where the risk is $$a^2/(n+2a)^2$$, and this *increases* with $$a$$. Within the family, then, the best worst-case risk is attained at $$a = \sqrt n/2$$ and equals $$1/(4(1+\sqrt n)^2)$$. But there is no reason to stay within the family. An arbitrary estimator is an arbitrary assignment of $$n+1$$ numbers to the outcomes $$X = 0,1,\dots,n$$, and perhaps some strange nonlinear assignment does better still.

The quantity we are after is therefore the following.

**Definition 1.** Let $$\{P_\theta : \theta\in\Theta\}$$ be a statistical model and let $$R(\theta,\delta)$$ be the risk of an estimator $$\delta$$ under a given loss. The *minimax risk* is

$$
R^* := \inf_{\delta}\, \sup_{\theta \in \Theta} R(\theta, \delta), \tag{3}
$$

where the infimum is over all estimators. An estimator $$\delta^*$$ is *minimax* if $$\sup_\theta R(\theta, \delta^*) = R^*$$.

Our sample-size problem is exactly the problem of finding the smallest $$n$$ for which the minimax risk $$R^*_n$$ of the model $$\mathrm{Bin}(n,\theta)$$ is at most $$\varepsilon^2$$. I want to stress that we did not arrive at (3) by adopting a pessimistic philosophy of inference. We arrived at it because the problem contained the words "whatever $$\theta$$ turns out to be", and because the phrase "the smallest $$n$$ that suffices" quantifies over all procedures.

Two features of (3) should be kept in mind. First, $$R^*$$ is a property of the *problem* (the model, the parameter space and the loss) and not of any estimator; it measures how hard the problem is. Second, to evaluate it one needs two separate arguments:

* an *upper bound*, obtained by exhibiting a particular $$\delta$$ and computing its worst-case risk; and
* a *lower bound*, showing that *every* estimator has risk at least this large somewhere.

Everything we have done so far is an upper bound: we know that $$R^*_n \leq 1/(4(1+\sqrt n)^2)$$. We have no lower bound at all, beyond $$R^*_n \geq 0$$.

**Remark 1 (the game).** It is helpful to read (3) as a two-player zero-sum game. The statistician moves first and announces a procedure $$\delta$$. Nature, having seen $$\delta$$ (but not the data, which have not yet been generated), chooses $$\theta$$ so as to make the statistician's expected loss as large as possible. Then $$R^*$$ is the smallest loss the statistician can guarantee. This is the point of view of [Wald (1945)](https://doi.org/10.2307/1969022), who recognised that the theory of games of [von Neumann (1928)](https://doi.org/10.1007/BF01448847) could be transplanted to statistics more or less wholesale. The picture earns its keep in the next section, where we let Nature move first instead.

## 3. How to say something about every estimator

We need a statement of the form "every estimator has large risk at some $$\theta$$". The difficulty is that the bad $$\theta$$ depends on the estimator: the constant $$1/2$$ is bad far from $$1/2$$, and $$X/n$$ is bad near $$1/2$$. The device that gets around this is to stop looking for the bad $$\theta$$ and to *average* over $$\theta$$ instead.

Let $$\pi$$ be any probability measure on $$\Theta$$, which we shall call a prior, and define the *Bayes risk* of $$\delta$$ and the Bayes risk of $$\pi$$ by

$$
r(\pi, \delta) := \int_\Theta R(\theta, \delta)\, d\pi(\theta), \qquad r(\pi) := \inf_\delta r(\pi,\delta).
$$

Unlike (3), the infimum defining $$r(\pi)$$ is one that we can actually compute: minimising an average over $$\theta$$ and $$X$$ jointly can be done separately for each value of $$X$$, and for squared error loss the minimiser $$\delta_\pi$$ is the posterior mean. Now a supremum is at least as large as any average, so for every estimator $$\delta$$,

$$
\sup_{\theta} R(\theta,\delta) \;\geq\; \int R(\theta,\delta)\,d\pi(\theta) \;\geq\; r(\pi).
$$

The right-hand side does not depend on $$\delta$$. Taking the infimum over $$\delta$$ on the left and then the supremum over $$\pi$$ on the right gives

$$
\sup_{\pi}\, r(\pi) \;\leq\; R^*. \tag{4}
$$

This is the whole trick, and essentially every lower bound in minimax theory is an instance of it. The problem of proving something about all estimators has been converted into the problem of *choosing one prior* and computing one Bayes risk. The statistician who is suspicious of priors should note that here the prior is not a belief; it is a device, a randomised strategy placed in the hands of an adversary. In the language of Remark 1, the left-hand side of (4) is the value of the game in which Nature moves first, announcing $$\pi$$, after which the statistician responds optimally with $$\delta_\pi$$. Moving second can only help, which is (4).

A prior for which (4) holds with equality is called *least favorable*. The following criterion tells us when we have found one.

<div class="theorem" markdown="1">
**Theorem 1.** Let $$\pi$$ be a prior with Bayes estimator $$\delta_\pi$$, and suppose that

$$
R(\theta, \delta_\pi) \;\leq\; r(\pi) \quad \text{for all } \theta \in \Theta. \tag{5}
$$

Then $$\delta_\pi$$ is minimax, $$\pi$$ is least favorable, and $$R^* = r(\pi)$$. In particular, a Bayes estimator with constant risk is minimax.
</div>

*Proof.* For any estimator $$\delta$$, by the display preceding (4) and then (5),

$$
\sup_\theta R(\theta,\delta) \;\geq\; r(\pi) \;\geq\; \sup_\theta R(\theta, \delta_\pi),
$$

so $$\delta_\pi$$ is minimax and $$R^* = \sup_\theta R(\theta,\delta_\pi)$$. Since also $$R^* \geq r(\pi)$$ by (4), all three quantities agree. If the risk of $$\delta_\pi$$ is a constant $$c$$, then $$r(\pi) = \int c \, d\pi = c$$ and (5) holds with equality. $$\Box$$

**Remark 2 (why the risk has to be flat).** The condition (5) looks artificial until one reads it through the game. The Bayes risk $$r(\pi)$$ is the $$\pi$$-average of the function $$\theta \mapsto R(\theta,\delta_\pi)$$, and (5) says that this function never exceeds its own average. That is only possible if it equals its maximum $$\pi$$-almost everywhere: Nature's prior puts all of its mass where the statistician's response is weakest. This is an equilibrium condition. If the risk of $$\delta_\pi$$ were higher at some $$\theta_1$$ than on the support of $$\pi$$, Nature would want to move mass to $$\theta_1$$; the statistician would then shrink towards $$\theta_1$$ to compensate, and so on until Nature has no profitable deviation left.

## 4. The answer

We can now finish the problem, following [Hodges and Lehmann (1950)](https://doi.org/10.1214/aoms/1177729838). In Section 2 we found that the best member of the family $$\delta_a$$ is the one with $$a = \sqrt n/2$$. Look again at (2): this is precisely the value of $$a$$ at which the coefficient of $$\theta(1-\theta)$$ vanishes, so that the risk is *constant* in $$\theta$$. In view of Theorem 1, the only thing left to check is that this estimator is a Bayes estimator. It is: under a $$\mathrm{Beta}(a,a)$$ prior the posterior distribution of $$\theta$$ is $$\mathrm{Beta}(a+X,\,a+n-X)$$, whose mean is $$(X+a)/(n+2a) = \delta_a(X)$$. The fictitious successes and failures of Section 1 were a prior all along.

<div class="theorem" markdown="1">
**Proposition 2.** For $$X \sim \mathrm{Bin}(n,\theta)$$, $$\theta\in[0,1]$$, under squared error loss, the estimator

$$
\delta^*(X) = \frac{X + \sqrt n/2}{n + \sqrt n} \tag{6}
$$

is minimax, the prior $$\mathrm{Beta}(\sqrt n/2, \sqrt n/2)$$ is least favorable, and

$$
R^*_n = \frac{1}{4(1+\sqrt n)^2}. \tag{7}
$$

</div>

The requirement $$R^*_n \leq (0.05)^2$$ is $$1 + \sqrt n \geq 10$$, that is, $$n \geq 81$$. So the answer to the problem is $$n = 81$$: with the estimator $$(X + 4.5)/90$$ the root mean squared error is exactly $$0.05$$ for every $$\theta$$, and with $$80$$ observations no function of the data whatsoever achieves the guarantee. The second half of that sentence is the part that could not have been obtained by trying estimators, however many.

It is instructive to write (6) as a convex combination,

$$
\delta^*(X) = \frac{\sqrt n}{1+\sqrt n}\cdot \frac{X}{n} \;+\; \frac{1}{1+\sqrt n}\cdot\frac12 ,
$$

which exhibits $$\delta^*$$ as the sample proportion shrunk towards $$1/2$$ by an amount of relative size $$n^{-1/2}$$. The sensible estimator $$X/n$$ and the absurd estimator $$1/2$$ of Section 1 were each good in a different region; the minimax estimator is a specific mixture of them, with the weight chosen so that the variance lost by one is exactly compensated by the squared bias of the other at *every* $$\theta$$.

<figure>
  <img src="/assets/img/blog/minimax-1/risk-functions.png" alt="Risk functions of the sample proportion and of the minimax estimator for a binomial proportion">
  <figcaption>Risk, multiplied by n, of the sample proportion (the parabola θ(1−θ), the same for every n) and of the minimax estimator (6) (flat, at n/(4(1+√n)²)) for n = 25, 100 and 400.</figcaption>
</figure>

**Remark 3 (where Nature hides).** The least favorable prior is symmetric about $$1/2$$ with variance $$1/(4(1+\sqrt n))$$, so its standard deviation is about $$n^{-1/4}/2$$. This has a clean interpretation. Nature wants $$\theta$$ near $$1/2$$, because that is where a binomial observation is noisiest. But if Nature committed to $$\theta = 1/2$$ exactly, the statistician would simply answer $$1/2$$ and lose nothing. So Nature must randomise, and the least favorable prior is the result of this tension: concentrated enough around $$1/2$$ to keep the variance high, spread out enough that knowing the prior is of little use. The scale $$n^{-1/4}$$ at which the balance occurs is much *wider* than the scale $$n^{-1/2}$$ at which the data resolve $$\theta$$, and this is why the prior helps so little.

**Remark 4 (how much was gained, and at what price).** Saving $$19$$ observations out of $$100$$ is not nothing. But the saving is a feature of the modest accuracy we asked for. Had we asked for $$\varepsilon = 0.005$$, the sample proportion would need $$n = 10{,}000$$ and the minimax estimator $$n = 9{,}801$$, a saving of two percent. In general the worst-case risk $$1/(4n)$$ of $$X/n$$ exceeds (7) by the factor $$(1+n^{-1/2})^2$$, which is $$1.44$$ for $$n = 25$$, about $$1.10$$ for $$n=400$$, and tends to one. Moreover a short calculation with (7) shows that $$X/n$$ has *smaller* risk than $$\delta^*$$ except when

$$
\lvert \theta - 1/2 \rvert \;<\; \tfrac12\sqrt{1 - \bigl(1 - \tfrac{1}{1+\sqrt n}\bigr)^2} \;\approx\; \frac{n^{-1/4}}{\sqrt 2},
$$

an interval that shrinks to the single point $$1/2$$ (this is the window visible in the figure, and it is the same $$n^{-1/4}$$ scale as in Remark 3). So for large $$n$$ the exact minimax estimator buys a vanishing improvement on a vanishing set, and pays for it everywhere else. This is the standard objection to the minimax criterion taken literally, and I think it is a fair one. The modern response is to change the question: rather than asking for the exact minimax estimator, one asks for the *order of magnitude* of $$R^*$$ as a function of the sample size and of the complexity of $$\Theta$$, or for its leading constant. In that looser sense $$X/n$$ is perfectly minimax here, since its worst-case risk is $$(1+o(1))R^*_n$$. Most of this series will be about minimax *rates*, for this reason.

## 5. A second problem: can anything beat the sample mean?

Let us test the method on a second problem. Let $$X_1,\dots,X_n$$ be independent $$N(\theta,\sigma^2)$$ with $$\sigma^2$$ known and $$\theta \in \R$$ unrestricted. The sample mean $$\bar X$$ has risk $$\sigma^2/n$$ for every $$\theta$$. Is there an estimator whose worst-case risk is smaller?

The risk of $$\bar X$$ is already constant, so by Theorem 1 it would be minimax if it were a Bayes estimator. Here the method hits an obstacle: it is not one. Under squared error loss an unbiased estimator cannot be the Bayes estimator for any proper prior, except in the degenerate case where its Bayes risk is zero. The natural candidate for the prior, Lebesgue measure on $$\R$$, is not a probability measure. Nature's optimal strategy does not exist, because Nature would like to spread $$\theta$$ out "uniformly over the line".

The remedy is to approximate. The proof of Theorem 1 used very little, and the same argument gives:

<div class="theorem" markdown="1">
**Theorem 3 (least favorable sequences).** Let $$\delta$$ be an estimator and $$(\pi_k)$$ a sequence of priors such that

$$
\lim_{k\to\infty} r(\pi_k) \;=\; \sup_{\theta} R(\theta,\delta).
$$

Then $$\delta$$ is minimax and $$R^* = \sup_\theta R(\theta, \delta)$$.
</div>

*Proof.* For any estimator $$\delta'$$ and every $$k$$ we have $$\sup_\theta R(\theta,\delta') \geq r(\pi_k)$$ by (4). Let $$k \to \infty$$. $$\Box$$

Take $$\pi_\tau = N(0,\tau^2)$$. The posterior of $$\theta$$ given the data is normal with variance $$(1/\tau^2 + n/\sigma^2)^{-1}$$, which does not depend on the data and is therefore also the Bayes risk:

$$
r(\pi_\tau) = \frac{\sigma^2}{n}\cdot\frac{\tau^2}{\tau^2 + \sigma^2/n} \;\longrightarrow\; \frac{\sigma^2}{n} \qquad (\tau\to\infty).
$$

By Theorem 3, $$\bar X$$ is minimax and $$R^* = \sigma^2/n$$. So the answer to the question is "no": in the worst case, nothing beats the sample mean.

**Remark 5 (the shape of the argument).** This proof has exactly the form that every later lower bound in this series will have. One constructs a family of priors that is "hard" (here: so diffuse that the prior carries essentially no information relative to the data), computes or bounds the Bayes risk, and observes that it matches the risk of a concrete procedure. In nonparametric problems neither the Bayes estimator nor its risk can be computed in closed form, and the content of the methods of Le Cam, Fano and Assouad is that one can bound $$r(\pi)$$ from below *without* computing it, for priors supported on a finite, cleverly chosen set of parameters.

**Remark 6 (the parameter space is part of the problem).** If the mean is known to lie in a bounded interval, $$\Theta = [-M,M]$$, the answer changes: $$\bar X$$ is no longer minimax (truncating it to the interval already improves it everywhere), the minimax risk is strictly smaller than $$\sigma^2/n$$, and the least favorable prior changes character completely. [Casella and Strawderman (1981)](https://doi.org/10.1214/aos/1176345527) showed that when $$M$$ is small relative to $$\sigma/\sqrt n$$ it is supported on the two points $$\pm M$$. So for a tightly constrained parameter, the hardest thing Nature can do is to force the statistician to decide between two hypotheses that the data cannot reliably distinguish. This is the germ of Le Cam's two-point method, which is the subject of the next post.

**Remark 7 (does the game have a value?).** We have used only the trivial inequality (4). The assertion that it is an equality, $$\sup_\pi r(\pi) = R^*$$, is a genuine minimax theorem, and it requires hypotheses: typically some compactness of $$\Theta$$ or of the set of risk functions, together with convexity, which is supplied by allowing randomised estimators (for convex losses such as squared error, Jensen's inequality shows that randomisation is unnecessary). In the binomial problem the supremum is attained; in the normal problem it is approached but not attained. For the purposes of this series the question is mostly academic, since in every problem we consider the lower bound from (4) and the upper bound from an explicit estimator will be shown to match directly, up to constants.

## 6. Where this is going

The two problems above are essentially the complete list of those in which a flat-risk Bayes estimator can be found by hand. The problems one actually meets look different. How many observations are needed to estimate a density at a point to within $$\varepsilon$$, if all we know is that the density is smooth? How does the answer change if we want the whole regression function, or a sparse vector in a thousand dimensions, or a single causal parameter in a model with infinite-dimensional nuisance components? In none of these can an exact minimax estimator be written down, and the question becomes: *at what rate does $$R^*$$ tend to zero as the sample size grows, and how does that rate depend on the size of $$\Theta$$?*

The answer has a remarkably uniform shape. The inequality (4) remains the only source of lower bounds, but the prior is taken to be uniform on a finite set of parameters $$\theta_1,\dots,\theta_N$$ chosen so that (a) they are far apart in the loss, so that confusing one for another is costly, while (b) the distributions $$P_{\theta_1},\dots,P_{\theta_N}$$ are close together, so that the data cannot tell them apart. An estimator that did well would in particular be able to *test* which $$\theta_j$$ generated the data, and information-theoretic inequalities show that no test can. In the next post we carry this out for $$N=2$$, starting once more from a concrete problem; the standard reference for what follows is the second chapter of [Tsybakov (2009)](https://doi.org/10.1007/b13794).
