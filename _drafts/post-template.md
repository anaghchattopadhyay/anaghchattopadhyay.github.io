---
title: "Title of the post"
subtitle: "Optional one-line subtitle"
tags: [Causal Inference, Mendelian Randomization]
---

<!--
HOW TO PUBLISH
1. Copy this file into the _posts/ folder.
2. Rename it YYYY-MM-DD-short-title.md, e.g. 2027-01-05-why-instruments-fail.md
   (the date in the file name is the post's date).
3. git add -A && git commit -m "New post" && git push origin master

Files in _drafts/ are never published. Delete this comment block in real posts.
The first paragraph becomes the preview text on the blog page and in RSS.
-->

The first paragraph is the hook: say what the post is about and why someone should care.

## Math

Inline math works with single dollars, like $\beta_{XY} = \beta_{ZY} / \beta_{ZX}$.
Display math uses double dollars on their own lines:

$$
\hat\beta_{\mathrm{IVW}} = \frac{\sum_j \hat\beta_{X_j}\hat\beta_{Y_j}\,\sigma_{Y_j}^{-2}}{\sum_j \hat\beta_{X_j}^2\,\sigma_{Y_j}^{-2}}
$$

Shortcuts already defined: `\E`, `\P`, `\R`, and `\indep` for independence, e.g. $Z \indep U$.
If inline math contains `*`, `|` or `\{`, write it with double dollars instead: $$\{x : x > 0\}$$.
Avoid bare dollar signs for money in posts (write "USD 700"), since `$` starts math.

<div class="theorem" markdown="1">
**Proposition 1.** Under relevance, independence and exclusion, the Wald ratio identifies the causal effect.
</div>

## Code

```r
library(MendelianRandomization)
mr_ivw(mr_input(bx = bx, bxse = bxse, by = by, byse = byse))
```

## Figures

Put images in `assets/img/blog/` and include them like this:

<figure>
  <img src="/assets/img/blog/example.png" alt="Describe the figure">
  <figcaption>Figure 1. A short caption.</figcaption>
</figure>

## Footnotes and links

You can cite a paper inline[^1] or link to [arXiv](https://arxiv.org/abs/2607.16086).

[^1]: Footnotes appear at the bottom of the post.
