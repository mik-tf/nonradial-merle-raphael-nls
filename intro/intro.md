---
title: "What is missing from the Spectral Property above dimension ten?"
description: "A plain-language companion introduction to a repair of the Merle-Raphaël Spectral Property in dimensions 11 and 12, and to the exponential growth of what is missing in high dimension"
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "What is missing from the Spectral Property?"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** The proof that a self-focusing wave collapses at the log-log rate needs a positivity statement, the Spectral Property. It is known to hold up to dimension 10 and to fail from dimension 11 on, because a wave can lower its energy by changing its shape from round to oval. In dimensions 11 and 12 the property comes back if one forbids the natural oval deformations, and no shorter list of extra conditions does the job. In high dimension the number of conditions needed grows exponentially, by a factor of about 1.2 per dimension. This text explains these results without proofs. It accompanies the research paper *The Merle-Raphaël Spectral Property beyond dimension ten: a sharp repair and the count of nonradial obstructions*.

**Keywords.** Nonlinear Schrödinger equation; self-focusing; blow-up; spectral property; spherical harmonics; interval arithmetic.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643735](https://doi.org/10.5281/zenodo.25643735). This text is licensed under CC BY 4.0.*

# A wave that collapses {#sec.collapse}

A strong laser beam in glass acts as its own lens. The nonlinear Schrödinger equation
$$i\,\partial_t\psi+\Delta\psi+|\psi|^{4/d}\psi=0$$
describes this in dimension $d=2$, and it makes sense in every dimension $d$. The power $4/d$ is the one for which focusing and spreading are exactly balanced when the wave is squeezed.

One special wave, the *ground state* $Q$, sits on the border. A wave with less mass than $Q$ never collapses [Wei83]. For waves with slightly more mass and negative energy, Merle and Raphaël proved that the collapse follows a precise law, called the log-log law after the double logarithm in it [MR05, MR06]. Their proof works in every dimension where a certain condition holds, the Spectral Property.

# The Spectral Property {#sec.property}

Near the collapse the wave looks like a rescaled copy of $Q$ plus a small disturbance. The proof has to show that the disturbance stays small. For this it uses an energy of the disturbance, made of two parts: the cost of bending the wave, which is positive, and the gain from sitting in a well around the centre, which is negative.

The gain can win. But some disturbances can be ruled out. Those that only move $Q$, rescale it or turn its phase are absorbed by choosing the copy of $Q$ well, and others are excluded because mass, energy and momentum are conserved. This gives a short list of $2(d+2)$ conditions that the disturbance may be assumed to satisfy. The Spectral Property says that under these conditions the energy is positive.

The property was established for $d=1$ in [MR05], for $d=2,3,4$ in [FMR06] and for $5\le d\le10$ in [YRZ18], in the last two cases with the help of numerical computation. In December 2026 two rigorous proofs showed that it holds exactly up to dimension 10 [Ano26, Per26]. If only round (radial) disturbances are allowed, it holds exactly up to dimension 12 [Per26].

# Round, shifted, oval {#sec.oval}

Every disturbance can be split according to how it varies when one walks around the centre at a fixed distance. The first type is round. The second type has opposite signs on opposite sides, like a shift. The third type is positive along some axes and negative along others: it turns a round wave into an oval one. The pattern goes on, with finer and finer variation. The number that labels the type is called the degree: 0, 1, 2 and so on.

The classical conditions are all of degree 0 or 1. An oval disturbance satisfies them automatically. In dimensions 11 and 12 this is the only gap: an oval disturbance of the right width has negative energy, and nothing in the list forbids it.

# The repair in dimensions 11 and 12 {#sec.repair}

There is a natural way to say that a disturbance does not make the wave oval, namely that its *quadrupole moments* against $Q$ vanish. These are the weighted averages of
$$y_iy_j-\frac{\delta_{ij}}d|y|^2,$$
where $y$ is the position, and $\delta_{ij}$ is 1 for $i=j$ and 0 otherwise. In dimension $d$ there are $(d-1)(d+2)/2$ independent ones: 65 in dimension 11 and 77 in dimension 12.

The first theorem of the paper says that with these conditions added the Spectral Property is true again in dimensions 11 and 12. It also says that the list cannot be shortened. An oval disturbance can be turned in space without changing its energy, so the bad ones form a space of dimension 65 or 77, and each condition can remove only one dimension. This second part was already observed in [Ano26].

![The number of conditions on the real part of the disturbance. Up to dimension 10 the classical conditions suffice. In dimensions 11 and 12 the shape conditions must be added, and their number is the smallest possible.](figures/conditions.png){width=68%}

<!-- audio-description
Three horizontal bars. Dimension ten has twelve classical conditions. Dimension eleven has thirteen classical and sixty-five new ones, seventy-eight in all. Dimension twelve has fourteen classical and seventy-seven new ones, ninety-one in all.
-->

From dimension 13 on the repair does not work, because there even round disturbances cause trouble.

There is no formula for $Q$, so the proof uses a computer. The program works with *interval arithmetic*: every number is kept as a lower and an upper bound, and every step rounds outward. When it reports that a number is negative, rounding errors cannot be the reason. The program was run in two different builds with identical output, deliberately damaged copies of it were checked to fail, and a separate program in another language recomputed the key numbers.

# High dimension {#sec.high}

For larger $d$ more and more types of disturbance become dangerous. The second theorem says exactly how many, up to small errors. The dangerous degrees are those up to about $0.0443\,d$, and the number $0.0443\ldots$ is $\sqrt{8/27}-1/2$.

This constant comes from the shape of the well. If distance is measured on a logarithmic scale, the well settles down to a fixed curve as the dimension grows, and the highest point of this curve is $4/27$. The cost of a disturbance of degree $\ell$ in dimension $d$ is about $(\ell/d+1/2)^2$ on the same scale, and the gain is at most $2\cdot4/27$. The two are equal at the constant above.

![The scaled strength $S$ of the well against the logarithm of the distance from the centre, for three dimensions. The curves approach the dashed limit curve, whose maximum is 4/27, the height of the dotted line.](figures/well.png){width=68%}

<!-- audio-description
Four bell-shaped curves almost on top of each other. The one for dimension five is the highest, at about 0.162. The curves for dimensions twelve and forty are lower, and the dashed limit curve has its maximum at four twenty-sevenths, about 0.148.
-->

Each degree comes in many independent versions, turned in different ways in space, and in high dimension their number is enormous. Adding them up, the paper finds that the smallest number of conditions that would restore the property grows like
$$e^{0.1834\ldots\,d},$$
a factor of about 1.2 for every new dimension. The classical list grows only like $2d$. In dimension 80 a floating-point count gives more than 36 million dangerous directions against 164 conditions. This part of the paper is proved by hand, except for that illustration.

# What this does not say {#sec.limits}

The classical conditions can be assumed because of the free choice of the copy of $Q$ and the conserved quantities. Nothing of this kind is known for the oval conditions. So the repair is a statement about the energy, and it does not prove the log-log law in dimensions 11 and 12. In the other direction, a missing Spectral Property does not mean that the law is false. It means that this road to a proof is closed, and that a new one would have to deal with exponentially many directions.

# Concluding remarks {#sec.conclusion}

Just above dimension 10 the Spectral Property fails for one reason, oval disturbances, and one natural set of conditions repairs it. In high dimension it fails for a growing range of reasons, and the paper gives the rate.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

This introductory text accompanies *The Merle-Raphaël Spectral Property beyond dimension ten: a sharp repair and the count of nonradial obstructions*, by Michaël Perreault, where the proofs, the code and the data are described.

# References {#sec.references .unnumbered}

**[Ano26]** Anonymous, *The Merle-Raphaël spectral property for mass-critical NLS holds exactly in dimensions $d\le10$*, preprint, version 0.1.0-candidate, Zenodo (23 December 2026), doi:10.5281/zenodo.25575538.

**[FMR06]** G. Fibich, F. Merle, P. Raphaël, *Proof of a Spectral Property related to the singularity formation for the $L^2$ critical nonlinear Schrödinger equation*, Physica D **220** (2006), 1-13, doi:10.1016/j.physd.2006.06.010.

**[MR05]** F. Merle, P. Raphaël, *The blow-up dynamic and upper bound on the blow-up rate for critical nonlinear Schrödinger equation*, Ann. of Math. **161** (2005), 157-222, doi:10.4007/annals.2005.161.157.

**[MR06]** F. Merle, P. Raphaël, *On a sharp lower bound on the blow-up rate for the $L^2$ critical nonlinear Schrödinger equation*, J. Amer. Math. Soc. **19** (2006), 37-90, doi:10.1090/S0894-0347-05-00499-6.

**[Per26]** M. Perreault, *The radial Merle-Raphaël Spectral Property holds exactly up to dimension 12*, version 1.0.1, Zenodo (2026), doi:10.5281/zenodo.25619397.

**[Wei83]** M. I. Weinstein, *Nonlinear Schrödinger equations and sharp interpolation estimates*, Comm. Math. Phys. **87** (1983), 567-576, doi:10.1007/BF01208265.

**[YRZ18]** K. Yang, S. Roudenko, Y. Zhao, *Blow-up dynamics and spectral property in the $L^2$-critical nonlinear Schrödinger equation in high dimensions*, Nonlinearity **31** (2018), 4354-4392, doi:10.1088/1361-6544/aacc41, arXiv:1712.07647.
