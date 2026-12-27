---
title: "The Merle-Raphaël Spectral Property beyond dimension ten: a sharp repair and the count of nonradial obstructions"
description: "The Merle-Raphaël Spectral Property fails for nonradial functions above dimension 10. We restore it in dimensions 11 and 12 with the minimal quadrupole conditions, and prove that the number of conditions needed in high dimension grows exponentially at a computed rate."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "DejaVu Sans Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "The Spectral Property beyond dimension ten"
header-includes:
  - \newtheorem{proposition}{Proposition}
  - \usepackage{float}
  - \usepackage{needspace}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** The proof by Merle and Raphaël of the log-log blow-up law for the mass-critical nonlinear Schrödinger equation in $\mathbb R^d$ uses a coercivity statement for two Schrödinger operators, the Spectral Property. For all functions it is known to hold exactly for $d\le10$, and for radial functions exactly for $d\le12$. We study what is missing in between and beyond. In dimensions 11 and 12 we prove that the property is restored, with explicit constants $1/100$ and $1/500$, if the real part is also required to be orthogonal to the functions $(y_iy_j-\delta_{ij}|y|^2/d)Q$, where $Q$ is the ground state. These are $(d-1)(d+2)/2$ real conditions, and no smaller number of additional real linear conditions suffices. The proof uses interval arithmetic with outward rounding. For high dimensions we determine by hand, for both operators, which spherical harmonics carry negative directions: up to an error $o(d)$, exactly the degrees $\ell\le\lambda_*d$ with $\lambda_*=\sqrt{8/27}-1/2=0.0443\ldots$, which is positive. For $d\ge1000$ every degree $\ell\ge\lambda_*d+86$ is free of them. It follows that the least number of linear conditions that restores the property is $e^{(h+o(1))d}$ with $h=0.1834\ldots$, while the classical conditions number only $2(d+2)$. No symmetry of the equation is known to produce the quadrupole conditions, so the result in dimensions 11 and 12 is a statement about the quadratic forms and not a blow-up theorem.

**Keywords.** Nonlinear Schrödinger equation, mass-critical, log-log blow-up, ground state, spectral property, spherical harmonics, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643735](https://doi.org/10.5281/zenodo.25643735). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

The focusing nonlinear Schrödinger equation with mass-critical power,
$$i\,\partial_t\psi+\Delta\psi+|\psi|^{4/d}\psi=0,\qquad \psi(0)=\psi_0\in H^1(\mathbb R^d),\tag{1}$$
has solutions that become infinite in finite time. In dimension two it is the standard model for the self-focusing of a laser beam. The threshold is set by the ground state $Q$, the unique positive radial solution in $H^1$ of
$$\Delta Q-Q+Q^{1+4/d}=0,\tag{2}$$
which exists and strictly decreases in $r=|y|$ [BL83] and is unique by the theorem of Kwong [Kwo89]. Solutions with mass below that of $Q$ are global [Wei83]. For masses slightly above it, and negative energy, Merle and Raphaël proved in a series of papers [MR03, MR04, MR05, Rap05, MR06] that the solution blows up at the log-log rate
$$\|\nabla\psi(t)\|_{L^2}\sim\left(\frac{\log|\log(T^*-t)|}{T^*-t}\right)^{1/2}$$
up to an explicit constant, where $T^*$ is the blow-up time. Their proof rests on one coercivity hypothesis for the linearisation of (1) near $Q$, which is the subject of this paper.

Write $\Lambda f=(d/2)f+y\cdot\nabla f$ and define two Schrödinger operators with decaying potentials,
$$L_1=-\Delta+\frac2d\Big(\frac4d+1\Big)Q^{4/d-1}\,y\cdot\nabla Q,\qquad L_2=-\Delta+\frac2d\,Q^{4/d-1}\,y\cdot\nabla Q.\tag{3}$$
Both potentials are negative. For $\varepsilon=\varepsilon_1+i\varepsilon_2\in H^1(\mathbb R^d)$ consider the orthogonality conditions
$$(\varepsilon_1,Q)=(\varepsilon_1,\Lambda Q)=(\varepsilon_1,yQ)=0,\qquad(\varepsilon_2,\Lambda Q)=(\varepsilon_2,\Lambda^2Q)=(\varepsilon_2,\nabla Q)=0.\tag{4}$$
The *Spectral Property* in dimension $d$, written SP($d$), says that there is a $\delta>0$ such that all $\varepsilon\in H^1$ with (4) satisfy
$$(L_1\varepsilon_1,\varepsilon_1)+(L_2\varepsilon_2,\varepsilon_2)\ \ge\ \delta\left(\int|\nabla\varepsilon|^2+\int|\varepsilon|^2e^{-|y|}\right).\tag{5}$$
The *radial* Spectral Property is the same statement for radial $\varepsilon$; the conditions with $yQ$ and $\nabla Q$ are then empty. The weight $e^{-|y|}$ may be replaced by $e^{-\gamma|y|}$ for any $\gamma>0$ without changing the truth of either property, because each such weighted integral is bounded by a constant times the bracket in (5).

**What is known.** The property was proved for $d=1$ by Merle and Raphaël [MR05], and with the help of numerical computation for $d=2,3,4$ by Fibich, Merle and Raphaël [FMR06] and for $5\le d\le10$ by Yang, Roudenko and Zhao [YRZ18]. The preprint [Ano26] of 23 December 2026 proved with rigorous arithmetic that SP($d$) holds for $d\le10$ and fails for every $d\ge11$. The paper [Per26] gave a second proof of this and showed that the radial property holds exactly for $d\le12$. So the sharp dimension for all functions is 10, and this is not a result of the present paper. The restriction $d\le10$ also appears in other work that uses these quadratic forms, for example in the spectral analysis of Li [Li25]. In particular SP(11) and SP(12) are false. The failure comes from one place: in these dimensions $L_1$ has a negative direction among functions $g(r)Y_2$ of angular degree two, where the conditions (4) say nothing.

**A sharp repair in dimensions 11 and 12.** The natural conditions of degree two are those against the quadrupole moments of $Q$,
$$\big(\varepsilon_1,\,(y_iy_j-\tfrac{\delta_{ij}}d|y|^2)\,Q\big)=0,\qquad1\le i\le j\le d.\tag{6}$$
They span a space of dimension $(d-1)(d+2)/2$, which is 65 for $d=11$ and 77 for $d=12$.

```{=latex}
\begin{theorem}[repair]\label{thm:repair}
```

Let $d=11$ or $d=12$. All $\varepsilon\in H^1(\mathbb R^d)$ that satisfy (4) and (6) satisfy (5), with $\delta=1/100$ for $d=11$ and $\delta=1/500$ for $d=12$. If (6) is replaced by any family of fewer than $(d-1)(d+2)/2$ continuous real-linear scalar conditions $\ell_k(\varepsilon)=0$ ($\ell_k:H^1(\mathbb R^d;\mathbb C)\to\mathbb R$), then (5) fails for every $\delta>0$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-repair
label: PROVED
-->

The lower bound on the number of conditions is a remark of [Ano26]; that the conditions (6) are enough is new. Since the radial property fails for $d\ge13$ [Per26] and (6) does not act on radial functions, we have the following complete statement.

```{=latex}
\begin{corollary}\label{cor:range}
```

Let $d\ge2$. The conditions (4) and (6) together imply (5) for some $\delta>0$ if and only if $d\le12$.

```{=latex}
\end{corollary}
```

<!-- statement
id: cor-range
label: PROVED
-->

**High dimension.** For $d\ge13$ more is missing, and we ask how much. A *sector* is the restriction of the form of $L_1$ or $L_2$ to functions $g(|y|)Y_\ell(y/|y|)$ with a fixed spherical harmonic of degree $\ell$. Let $N(d)$ be the least number of continuous real-linear scalar conditions on $\varepsilon\in H^1(\mathbb R^d;\mathbb C)$ under which (5) holds for some $\delta>0$. Put
$$\lambda_*=\sqrt{\tfrac8{27}}-\tfrac12=0.04433\ldots,\qquad h=(1+\lambda_*)\ln(1+\lambda_*)-\lambda_*\ln\lambda_*=0.18343\ldots\tag{7}$$

```{=latex}
\begin{theorem}[high dimension]\label{thm:asym}
```

(i) Let $d\ge1000$ and $\ell\ge\lambda_*d+86$. Then the sectors of degree $\ell$ of $L_1$ and of $L_2$ are nonnegative, and (5) holds on all of them together, without any condition, with one $\delta>0$ that depends only on $d$.

(ii) Let $0<\lambda<\lambda_*$. There are $c>0$ and $d_0$ such that for $d\ge d_0$ and every $\ell\le\lambda d$ the sectors of degree $\ell$ of $L_1$ and of $L_2$ are each negative on a space of radial profiles $g$ of dimension at least $cd$.

(iii) $N(d)=e^{(h+o(1))d}$ as $d\to\infty$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-asym
label: PROVED
-->

The conditions (4) number $2(d+2)$. Hence no fixed list of conditions drawn from finitely many degrees $\ell$, such as those that come from the symmetries of (1), can restore (5) in high dimension. The proof of Theorem \ref{thm:asym} uses no computer. Behind it is a limit profile. In the variable $x=\ln r$ the well of both potentials converges to the curve $a^2(1-a)$ with $a_x=2a(1-a)$, whose maximum is $4/27$, and $\lambda_*$ is the solution of $(\lambda+\frac12)^2=2\cdot\frac4{27}$.

Figure 1 compares the number of negative directions, computed in floating-point arithmetic, with the conditions (4).

![Total number of negative directions of $L_1$ and $L_2$, counted with the multiplicity of the spherical harmonics, for $2\le d\le160$ (floating-point values, not part of the proofs). The lower curve is the number $2(d+2)$ of conditions in (4). The dashed line has the slope $h$ of Theorem \ref{thm:asym}.](figures/count.png){width=80%}

<!-- audio-description
A logarithmic plot against the dimension from two to one hundred and sixty. The number of negative directions rises in steps along a straight line to about ten to the thirteenth power, close to a dashed line of the predicted slope. The number of classical conditions stays below four hundred.
-->

**Limits of the results.** The Spectral Property is a sufficient condition within one method. In the work of Merle and Raphaël the conditions (4) are obtained along the flow, up to small errors, from the free parameters of the modulated ground state and from the conservation laws of (1). We know of no parameter or conservation law that gives (6), so Theorem \ref{thm:repair} does not prove log-log blow-up in dimensions 11 and 12. Similarly, Theorem \ref{thm:asym} says that the quadratic forms (3) have too many negative directions. It does not say that the log-log law is false, nor that another functional could not work.

**Search for earlier work.** We searched the public web and arXiv on 25 December 2026 for a repair by quadrupole conditions and for counts of negative directions in high dimension, and found none. Google Scholar, MathSciNet and zbMATH were not searched. A different change of (4), with $|y|^2Q$ in place of $\Lambda Q$, is studied in [YRZ18] and [Ano26]; it changes only the radial conditions and therefore does not remove the failure in degree two.

# Reduction to radial problems {#sec.reduction}

Put $u=Q^{4/d}$ and $p=Q'/Q<0$. The potentials in (3) are
$$V_1=\Big(1+\frac4d\Big)\frac2d\,r\,p\,u,\qquad V_2=\frac2d\,r\,p\,u.\tag{8}$$
We expand $\varepsilon_1$ and $\varepsilon_2$ in spherical harmonics. The forms in (5) do not mix harmonics. The conditions (4) act only on the degrees $\ell=0,1$, and (6) acts only on the degree $\ell=2$ of $\varepsilon_1$: the functions $y_iy_j-\delta_{ij}|y|^2/d$ span $r^2$ times the space of harmonics of degree two. So the statements to be proved split into one statement for each operator and each $\ell$, provided that one $\delta$ serves for all.

For $f=g(r)Y_\ell$ with $g=r^{-(d-2)/2}\eta(x)$, $x=\ln r$, one has
$$\frac{(L_if,f)}{\|Y_\ell\|^2}=\int_{-\infty}^\infty\Big[\eta_x^2+k_\ell^2\,\eta^2+r^2V_i\,\eta^2\Big]dx,\qquad k_\ell=\ell+\frac{d-2}2,\tag{9}$$
and $\int|\nabla f|^2$ is the same expression without the potential. The form increases with $\ell$. Therefore, if a sector satisfies (5) without conditions, so do all higher ones, with the same $\delta$.

*The lower bound in Theorem \ref{thm:repair}.* For $d\ge11$ there is a real radial profile $g$ with $(L_1gY_2,gY_2)<0$ for each real spherical harmonic $Y_2$ of degree two [Ano26, Per26]. As real perturbations $\varepsilon=\varepsilon_1$ (with $\varepsilon_2=0$), the functions $gY_2$ form a real subspace of dimension $(d-1)(d+2)/2$ on which (4) holds and $L_1$ is negative. Fewer than that many real-linear scalar conditions leave a nonzero element of this space, and (5) fails for it. $\square$

# The well for every dimension $d\ge5$ {#sec.well}

We use from the literature that $Q$ exists, is unique and has $Q'<0$ for $r>0$ [Kwo89], and that $Q$ decays exponentially with $Q'/Q\to-1$ [BL83]. Let $d\ge5$, and put
$$m=1-\frac2d,\qquad a=-\frac{rp}d,\qquad T=\frac{r^2}{d^2},\qquad P=Tu,\qquad S=aP.$$
Then $a,T,P,S>0$, and the wells in (9) are
$$r^2V_1=-2\Big(1+\frac4d\Big)d^2S,\qquad r^2V_2=-2d^2S.\tag{10}$$
Everything depends on the size and the shape of $S$. With $x=\ln r$ and $y=a_x$, equation (2) becomes
$$y=d\,[P-T-a(m-a)],\qquad P_x=2(1-2a)P,\qquad T_x=2T,\tag{11}$$
and by differentiating once more and eliminating $P$,
$$y_x=d\,\big[(1-2a)\big(2a(m-a)-y\big)-4aT\big]+4(1-a)\,y.\tag{12}$$
As $x\to-\infty$, $a\to0$ and $y=2a+O(a^2)$. As $x\to\infty$, $a\to\infty$, and $a$ is finite for every finite $x$. We call the last fact *no blow-up*; several arguments below end by contradicting it. (From here on $y$ denotes $a_x$ and no longer a point of $\mathbb R^d$.)

```{=latex}
\begin{lemma}[bounds from below]\label{lem:below}
```

For all $x$ we have $y>0$ and $y>2a(m-a)$. Hence $a$ increases strictly from $0$ to $\infty$, and $S>a^2(m-a)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-below
label: PROVED
-->

*Proof of Lemma \ref{lem:below}.* Let $\Phi(Q)=-\frac12Q^2+Q^{2+4/d}/(2+\frac4d)$ and
$$\mathcal P=r^d\Big[\tfrac12Q'^2+\Phi(Q)\Big]+\frac{d-2}2r^{d-1}QQ'.$$
By (2), $\mathcal P'=r^{d-1}Q^2\big[\frac{2u}{d+2}-1\big]$. This is the Pohozaev identity. Since $u$ decreases, $\mathcal P'$ changes sign at most once, from positive to negative. As $\mathcal P$ vanishes at $r=0$ and at infinity, $\mathcal P>0$ in between. Division by $\frac12d^2r^{d-2}Q^2$ gives $a^2-ma-T+P/(1+\frac2d)>0$. With (11),
$$y>d\Big(P-\frac P{1+2/d}\Big)=\frac{2P}{1+2/d}>0.$$

Now let $z=y-2a(m-a)$. From (12),
$$z_x=-d(1-2a)z-4adT+\Big(2+\frac4d\Big)y.\tag{13}$$
Near $x=-\infty$ we have $z=\frac4da+O(a^2)>0$. Suppose $z$ has a first zero. At any zero of $z$, (13) reads $z_x=2ab$ with $b=(2+\frac4d)(m-a)-2dT$, and $b$ decreases strictly in $x$. At the first zero $z_x\le0$, so $b\le0$. If $b=0$ there, then $z_x=0$ and $z_{xx}=2ab_x<0$, so $z$ would be negative just before, which is false. Hence $b<0$ and $z$ becomes negative. It cannot return to zero, because at such a point $z_x=2ab<0$. But $z>0$ as soon as $a>m$, a contradiction. So $z>0$ everywhere. By (11), $P=T+a(m-a)+y/d>a(m-a)$, and $S=aP>a^2(m-a)$. $\square$

```{=latex}
\begin{lemma}[one well]\label{lem:onewell}
```

$S$ has exactly one critical point, a maximum. Its position $a_c$ satisfies $a_c>\frac12$, and with $T_c$ the value of $T$ there,
$$\max S=a_cT_c+\Big(1-\frac4d\Big)a_c^2(1-a_c).\tag{14}$$
If $a_0>\frac12$ is a value with $2T\le(1-\frac4d)(2a_0-1)(3a_0-2)$ at the point where $a=a_0$, then $a_c\le a_0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-onewell
label: PROVED
-->

*Proof of Lemma \ref{lem:onewell}.* By (11), $S_x=Pv$ with $v=y-2a(2a-1)$, and $v>0$ for $a\le\frac12$. Put
$$s=\Big(1-\frac4d\Big)(2a-1)(3a-2)-2T.$$
Inserting $y=2a(2a-1)$ in (12) shows that at every zero of $v$
$$v_x=2ad\,s.\tag{15}$$
Consider the region $v\ge0$, $s\ge0$, $a>\frac12$. In it $a>\frac23$, since $T>0$, and
$$s_x=\Big(1-\frac4d\Big)(12a-7)y-4T\ \ge\ 4\Big(1-\frac4d\Big)(2a-1)^2(3a-1)>0,$$
where we used $y\ge2a(2a-1)$ and $2T\le(1-\frac4d)(2a-1)(3a-2)$. So $s$ increases there. On the part of the boundary with $v=0$ and $s>0$, $v$ increases by (15). At a point with $v=s=0$ we have $v_x=0$ and $v_{xx}=2ad\,s_x>0$. Therefore a solution that enters the region stays in it. Then $a_x\ge2a(2a-1)$ for all later $x$, and $a$ becomes infinite at a finite $x$, which is impossible. Hence the solution never meets this region.

If $v$ had no zero, then $a_x>2a(2a-1)$ for all $x$ with $a>\frac12$, again a blow-up. So $v$ has a zero, there $a>\frac12$, and $s<0$ since the region is avoided. By (15) $v_x<0$ at every zero, so there is exactly one, and $v$ passes from positive to negative. This is the first statement. At the zero, $y=2a(2a-1)$ and (11) gives $P=T+a(m-a)+\frac2da(2a-1)=T+(1-\frac4d)a(1-a)$, which is (14). For the last statement, if $a_c>a_0$ then $v>0$ at $a=a_0$, and $s\ge0$ there by assumption, so the solution is in the forbidden region. $\square$

```{=latex}
\begin{proposition}[a centrifugal threshold]\label{prop:centrifugal}
```

Let $d\ge5$. The sectors of degree $\ell$ of $L_1$ are nonnegative as soon as $\big(\ell+\frac{d-2}2\big)^2\ge2\big(1+\frac4d\big)d^2\max S$, and those of $L_2$ as soon as $\big(\ell+\frac{d-2}2\big)^2\ge2d^2\max S$. If the first inequality is strict for some $\ell_0$, then (5) holds with one $\delta>0$ for all sectors of degree $\ell\ge\ell_0$ of both operators.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-centrifugal
label: PROVED
-->

*Proof of Proposition \ref{prop:centrifugal}.* The first part is (9) and (10). For the second, let $\Sigma=2(1+\frac4d)d^2\max S<k_{\ell_0}^2$ and let $C$ be the maximum of $r^2e^{-r}$. The integrand of the left side of (5) minus the right side is at least $(1-\delta)\eta_x^2+[(1-\delta)k_\ell^2-\Sigma-\delta C]\eta^2$. For small $\delta$ the bracket is positive at $\ell=\ell_0$, hence for all $\ell\ge\ell_0$. $\square$

Figure 2 displays the scaled well $S$ as a function of $\ln r$ for $d=5$, $12$ and $40$ alongside the limiting curve $a^2(1-a)$.

![The well $S$ as a function of $\ln r$, shifted so that $a=\frac12$ at $\ln r=0$, for $d=5,12,40$, with the limit $a^2(1-a)$, $a_x=2a(1-a)$. The dotted line is the height $4/27$ (floating-point values).](figures/well.png){width=80%}

<!-- audio-description
Four bell-shaped curves of nearly the same form. The curve for dimension five is the highest, at about zero point one six. As the dimension grows the curves descend to the limit curve, whose maximum is four twenty-sevenths.
-->

As $d$ increases, the maximum of $S$ descends toward $4/27$ and the profile narrows onto the limiting shape, which governs the large-dimension threshold proved in the next section.

# The threshold in high dimension {#sec.asym}

We write $T(a_0)$ for the value of $T$ at the point where $a=a_0$. By Lemma \ref{lem:below} this makes sense for every $a_0>0$.

```{=latex}
\begin{lemma}[$T$ is small in the well]\label{lem:T}
```

For $d\ge5$ and $a\le\frac12$ we have $y\le4a-2a^2$, and $dT(\frac14)<6.68$. For $\frac14\le a_0<m$,
$$T(a_0)\le T(\tfrac14)\Big[\frac{a_0\,(m-\frac14)}{\frac14\,(m-a_0)}\Big]^{1/m}.\tag{16}$$
For $d\ge1000$ this gives $T(\frac34)\le61/d$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-T
label: PROVED
-->

*Proof of Lemma \ref{lem:T}.* For $a\le\frac12$ the bracket in (12) is negative, by $y>2a(m-a)$. So $y_x\le4(1-a)y$, that is $dy/da\le4(1-a)$, and $y\le4a-2a^2$. In particular $y\le\frac78$ at $a=\frac14$ and $y\le\frac32$ up to $a=\frac12$. The passage of $a$ from $\frac14$ to $\frac12$ therefore takes at least $\frac16$ in $x$. During it $4a\ge1$, $4(1-a)\le3$ and $T\ge T(\frac14)$, so (12) gives $y_x\le-\tau+3y$ with $\tau=dT(\frac14)$. Since $y>0$ at the end, $\tau<3\cdot\frac78/(1-e^{-1/2})<6.68$. Next, $d\ln T/da=2/y<1/(a(m-a))$ for $a<m$, and integration gives (16). For $d\ge1000$ we have $m\ge0.998$. Since both $\frac{m-1/4}{m-3/4}=1+\frac{1/2}{m-3/4}$ and $1/m$ decrease with $m$ for $m>\frac34$, the factor in (16) at $a_0=\frac34$ is largest at the limiting endpoint $m=0.998$, where it is about $9.08842$, hence at most $9.1$; the product with $6.68$ is less than $61$. $\square$

*Proof of Theorem \ref{thm:asym} (i).* Let $d\ge1000$. At $a=\frac34$ we have $2T\le0.122$, while $(1-\frac4d)(2a-1)(3a-2)=\frac18(1-\frac4d)\ge0.1245$. By Lemma \ref{lem:onewell}, $a_c\le\frac34$, hence $T_c\le61/d$. The maximum of $a^2(1-a)$ is $\frac4{27}$, and (14) yields
$$\max S\le\frac4{27}\Big(1-\frac4d\Big)+\frac{45.75}d.\tag{17}$$
Therefore
$$2\Big(1+\frac4d\Big)d^2\max S\le\frac8{27}d^2+91.5\,d+366\le\frac8{27}d^2+91.9\,d,$$
and the square root of the right side is less than $\sqrt{8/27}\,d+84.5$. If $\ell\ge\lambda_*d+86$, then $\ell+\frac{d-2}2\ge\sqrt{8/27}\,d+85$, and Proposition \ref{prop:centrifugal} applies with strict inequality. $\square$

In the other direction, Lemma \ref{lem:below} at $a=\frac23$ gives $\max S>\frac4{27}-\frac8{9d}$. So $\max S=\frac4{27}+O(1/d)$.

*Proof of Theorem \ref{thm:asym} (ii).* We first show that for large $d$
$$y<9a^2\qquad\text{when }0.6\le a\le0.75.\tag{18}$$
Suppose $w=y-9a^2\ge0$ at such a point. As long as $w\ge0$ afterwards, $d\ln T/da\le2/(9a^2)$, so $T$ stays below a constant times $1/d$. At a zero of $w$, (12) gives
$$w_x=d\,\big[(2a-1)\,a\,(11a-2m)-4aT\big]+36a^2(1-a)-162a^3.$$
For $a\ge0.6$ the first product is at least a positive constant times $a^3$. Thus $w_x>0$ for large $d$, and $w$ stays nonnegative for ever. Then $a_x\ge9a^2$ and $a$ becomes infinite at a finite $x$, which is impossible. This proves (18).

Let $\lambda<\lambda_*$. Then $(\lambda+\frac12)^2<\frac8{27}$. By Lemma \ref{lem:below}, there are $c_1>0$ and $\rho\in(0,0.06)$ such that for large $d$ and $|a-\frac23|\le\rho$ we have $2S\ge(\lambda+\frac12)^2+c_1$. By (18) this set is an interval $J$ of the variable $x$ of length at least $2\rho/5.1$. For $\ell\le\lambda d$ we have $k_\ell\le(\lambda+\frac12)d$, so on $J$ the coefficient of $\eta^2$ in (9) is at most $-c_1d^2$, for $L_2$ and hence for $L_1$. The functions $\sin(k\pi(x-x_1)/|J|)$ on $J=[x_1,x_1+|J|]$ with $k\pi/|J|\le d\sqrt{c_1/2}$ span a space on which the form is negative, and there are at least $cd$ of them. $\square$

*Proof of Theorem \ref{thm:asym} (iii).* The space of spherical harmonics of degree $\ell$ in $\mathbb R^d$ has dimension
$$D_\ell=\binom{d+\ell-1}\ell-\binom{d+\ell-3}{\ell-2},\tag{19}$$
which increases with $\ell$. By Stirling's formula, $\ln D_\ell=d\,[(1+\theta)\ln(1+\theta)-\theta\ln\theta]+O(\ln d)$ for $\theta=\ell/d$ in a compact subset of $(0,\infty)$, and the bracket is increasing in $\theta$.

*Lower bound.* Let $\lambda<\lambda_*$ and $\ell=\lfloor\lambda d\rfloor$. By (ii), $L_1$ is negative on a real subspace of real perturbations $\varepsilon=\varepsilon_1$ ($\varepsilon_2=0$) of real dimension at least $D_\ell$. Fewer than $D_\ell$ real-linear scalar conditions leave a nonzero element of it, and (5) fails. So $N(d)\ge D_{\lfloor\lambda d\rfloor}$. Now let $\lambda\to\lambda_*$.

*Upper bound.* By (i), the degrees $\ell\ge\lambda_*d+86$ need no condition. Let $\ell$ be smaller, and let $I$ be the interval of $x$ where $0.4\le a\le0.9$. By (16), $T=O(1/d)$ on $I$. By Lemma \ref{lem:onewell}, $a_c\in I$ for large $d$ and $S$ is monotone on each side of $I$. At $a=0.4$, (11) gives $S=0.096+O(1/d)$. At $a=0.9$ we are past the maximum, so $y\le2a(2a-1)$ and $S=0.081+O(1/d)$. Hence outside $I$ the coefficient of $\eta^2$ in (9) is at least $\big[\frac14-0.192-O(\frac1d)\big]d^2\ge0.05d^2$. On $I$ it is at least $\big[\frac14-\frac8{27}-O(\frac1d)\big]d^2\ge-0.06d^2$. By $y>2a(m-a)$ the length of $I$ is at most $\frac12\ln13.5+O(\frac1d)<1.4$. We require that $\eta$ is orthogonal on $I$ to the functions $\cos(k\pi(x-x_1)/|I|)$ with $(k\pi/|I|)^2\le0.12d^2$. There are at most $1+0.155d$ of them. Then $\int_I\eta_x^2\ge0.12d^2\int_I\eta^2$, and
$$\int\Big[\eta_x^2+k_\ell^2\eta^2+r^2V_i\eta^2\Big]dx\ge\frac14\int\eta_x^2\,dx+(0.09-0.06)\,d^2\int_I\eta^2\,dx+0.05\,d^2\int_{I^c}\eta^2\,dx.$$
Since $r^2e^{-r}$ is bounded and only finitely many $\ell$ occur, (5) holds for these $\ell$ with some $\delta>0$. The conditions are continuous on $H^1$, because $I$ corresponds to a bounded annulus. Their total number is at most
$$2\,(1+0.155\,d)\sum_{\ell<\lambda_*d+86}D_\ell=e^{(h+o(1))d}.\qquad\square$$

**Remark.** On compact sets of $a\in(0,1)$, (11) and $T=O(1/d)$ lead in the limit to $a_x=2a(1-a)$ and $S\to a^2(1-a)$, giving $a=1/(1+e^{-2(x-x_0)})$ up to an undetermined translation $x_0$ (which (11) alone does not fix, nor does it determine the prefactor of $u$). Since $r^2V_1=-2(1+4/d)d^2S$ and $r^2V_2=-2d^2S$, the wells of $L_1$ and $L_2$ agree to leading order $O(d^2)$, which is why both operators have the same $\lambda_*$.

**Numerical values.** Table 1 gives floating-point counts, which illustrate the theorem and are not used in any proof. For each operator, $\mu$ is the real value of $\ell$ at which the last negative direction disappears. It grows by about $0.0444$ per dimension, close to $\lambda_*$. The number of negative radial profiles is listed for $\ell=0,1,2,\ldots$

```{=latex}
\Needspace{14\baselineskip}
```

| $d$ | $\mu$, $L_1$ | profiles by $\ell$, $L_1$ | $\mu$, $L_2$ | profiles by $\ell$, $L_2$ | total | conditions (4) |
|----:|----------:|:---------------------|----------:|:-------------------|------------:|---------------:|
| 10 | 1.987 | 2, 1 | 0.970 | 1 | 13 | 24 |
| 11 | 2.038 | 2, 1, 1 | 1.016 | 1, 1 | 90 | 26 |
| 12 | 2.089 | 2, 1, 1 | 1.062 | 1, 1 | 104 | 28 |
| 20 | 2.475 | 3, 2, 1 | 1.425 | 2, 1 | 274 | 44 |
| 40 | 3.389 | 3, 3, 2, 1 | 2.320 | 2, 2, 1 | 14102 | 84 |
| 80 | 5.178 | 5, 4, 3, 2, 2, 1 | 4.099 | 4, 3, 2, 1, 1 | 36568800 | 164 |

: Negative directions of $L_1$ and $L_2$ by degree (floating-point values).

Figure 3 shows the threshold degree $\mu(d)$ for both operators over $2\le d\le160$, together with the asymptotic line $\lambda_*d$.

![The value $\mu$ of the degree at which the last negative direction disappears, for $L_1$ and $L_2$, as a function of $d$, and the line $\lambda_*d$ (floating-point values). The two curves cross 2 and 1 between $d=10$ and $d=11$.](figures/thresholds.png){width=80%}

<!-- audio-description
Two nearly straight and parallel curves rise with the dimension, the one for L one about one unit above the one for L two. A dashed line through the origin has the same slope.
-->

Both curves track the slope $\lambda_*$ closely across the computed range and cross $\mu=2$ for $L_1$ and $\mu=1$ for $L_2$ between $d=10$ and $d=11$, matching the onset of the degree-two obstruction in dimension 11.

# The repair in dimensions 11 and 12 {#sec.repair}

It remains to prove (5) under (4) and (6) for $d=11$, $\delta=\frac1{100}$ and $d=12$, $\delta=\frac1{500}$. We use the method of [Per26], which goes back to [FMR06] and [YRZ18].

**The index method.** Fix an operator $L=-\Delta+V$, a degree $\ell$ and $\delta$, and let
$$A=(1-\delta)(-\Delta)+V-\delta e^{-r}$$
act on functions $r^\ell G(r)Y_\ell$. With $n=d+2\ell$, the equation $A(r^\ell GY_\ell)=r^\ell FY_\ell$ reads
$$G''+\frac{n-1}rG'=\frac{V-\delta e^{-r}}{1-\delta}G-\frac F{1-\delta}.\tag{20}$$
Let $\varphi$ be the solution for $F=0$ with $\varphi(0)=1$, $\varphi'(0)=0$. To remove dependence on $Q(0)=u(0)^{d/4}$, define the normalized ground state $\widetilde Q=Q/Q(0)$ (so $\widetilde Q(0)=1$) and use the normalized radial weights $F_j$ listed in Table 2. For each condition in the sector, with weight $F_j$ decaying exponentially, let $W_j$ be the solution of (20) that is regular at $0$ and decays like $r^{-(n-2)}$. It exists when $\varphi$ does not decay. Put
$$K_{ij}=\int_0^\infty W_iF_j\,r^{n-1}dr=\frac{(AW_i,W_j)}{\|Y_\ell\|^2}.$$
Relative to the unnormalized weights $Q$, $\Lambda Q$, $\Lambda^2Q$, $Q'/r$ (so $F_j^{\mathrm{raw}}=Q(0)F_j$), linearity gives $W_j=W_j^{\mathrm{raw}}/Q(0)$, hence $K_{ij}=K_{ij}^{\mathrm{raw}}/Q(0)^2$ and, for $2\times2$ blocks, $\det K=\det K^{\mathrm{raw}}/Q(0)^4$, where $Q(0)^2=u(0)^{d/2}$ (about $2.6477608\times10^7$ for $d=11$ and $2.0817251\times10^8$ for $d=12$). Dividing each weight by the positive constant $Q(0)$ preserves the orthogonal complement $\ker(\cdot,F_j)$, all signs of $K$ and $\det K$, the linear combination coefficient $\alpha$, and the repair constants $\delta$.

```{=latex}
\begin{lemma}[index, {[Per26]}]\label{lem:index}
```

If $\varphi$ has at most $z$ zeros in $(0,\infty)$ and does not tend to zero, then the form of $A$ is negative on no space of dimension $z+1$. If moreover the form $K$ is negative definite on a $z$-dimensional space of combinations of the $W_j$, then $(Af,f)\ge0$ for every $f$ in the sector that is orthogonal to all weights $F_j$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-index
label: PROVED
-->

*Proof of Lemma \ref{lem:index}.* The first part is Sturm oscillation theory. For the second, a vector $f$ orthogonal to the $F_j$ is $A$-orthogonal to the $W_j$. If $(Af,f)<0$, then $f$ and the $z$-dimensional space would span a space of dimension $z+1$ on which $A$ is negative. The statement $(Af,f)\ge0$ is exactly (5) in the sector, with the chosen $\delta$. $\square$

```{=latex}
\begin{proposition}[computer-assisted]\label{prop:cert}
```

For $d=11$, $\delta=\frac1{100}$ and for $d=12$, $\delta=\frac1{500}$, the numbers of zeros in Table 2 are upper bounds, $\varphi$ does not tend to zero in any row, and under the normalized weights $F_j$ of Table 2 (so $K=K^{\mathrm{raw}}/Q(0)^2$ and $\det K=\det K^{\mathrm{raw}}/Q(0)^4$) the numbers in Table 3 lie in the intervals given there.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-cert
label: PROVED
certificate: code/run_all.txt
-->

Table 2 lists the sectors to be checked and the zero bounds of the proposition above.

```{=latex}
\Needspace{14\baselineskip}
```

| operator, $\ell$ | conditions | normalized weights $F_j$ | zeros of $\varphi$ | needed |
|:--------------|:-------------------|:-------------------|:--------------:|:-----------------------------|
| $L_1$, 0 | $Q$, $\Lambda Q$ | $\widetilde Q$, $\Lambda\widetilde Q$ | 2 | $K$ negative definite |
| $L_1$, 1 | $yQ$ | $\widetilde Q$ | 1 | $K<0$ |
| $L_1$, 2 | (6) | $\widetilde Q$ | 1 | $K<0$ |
| $L_1$, 3 | none | none | 0 | nothing |
| $L_2$, 0 | $\Lambda Q$, $\Lambda^2Q$ | $\Lambda\widetilde Q$, $\Lambda^2\widetilde Q$ | 1 | $K<0$ in one direction |
| $L_2$, 1 | $\nabla Q$ | $\widetilde Q'/r$ | 1 | $K<0$ |
| $L_2$, 2 | none | none | 0 | nothing |

: The sectors to be checked. The radial weights $F_j$ use $\widetilde Q=Q/Q(0)$ ($\widetilde Q(0)=1$), matching `repair_cert.c` and `crosscheck_mpmath.py`. The bounds for the zeros are the same in both dimensions. In this table $y$ is again a point of $\mathbb R^d$.

Table 3 gives the certified interval enclosures for the entries and determinants of $K$ (that is, $K^{\mathrm{raw}}/Q(0)^2$ and $\det K^{\mathrm{raw}}/Q(0)^4$ under the normalized weights $F_j$ of Table 2) in each constrained sector, with all printed decimal end points rounded outward.

```{=latex}
\Needspace{13\baselineskip}
```

| quantity | $d=11$, $\delta=1/100$ | $d=12$, $\delta=1/500$ |
|:---|:---|:---|
| $L_1$, $\ell=0$: $K_{11}$ | $[-1.1322012,\,-1.132198]$ | $[-2.0422687,\,-2.0422601]$ |
| $L_1$, $\ell=0$: $\det K$ | $[3.7047797,\,3.7048931]$ | $[7.3609766,\,7.3615376]$ |
| $L_1$, $\ell=1$: $K$ | $[-14.052921,\,-14.052902]$ | $[-24.878312,\,-24.878241]$ |
| $L_1$, $\ell=2$: $K$ | $[-2153.3739,\,-2153.363]$ | $[-3530.6496,\,-3530.6316]$ |
| $L_2$, $\ell=0$: $K(\alpha,1)$ | $[-155.54397,\,-155.53052]$ | $[-377.00068,\,-376.96599]$ |
| $L_2$, $\ell=1$: $K$ | $[-223.66389,\,-223.66314]$ | $[-302.24839,\,-302.24745]$ |

: Certified enclosures under the normalized weights $\widetilde Q=Q/Q(0)$ of Table 2 (enclosing $K^{\mathrm{raw}}/Q(0)^2$ and $\det K^{\mathrm{raw}}/Q(0)^4$, where $Q(0)^2=u(0)^{d/2}$). $K(\alpha,1)$ is the value of $K$ on $\alpha W_1+W_2$, with $\alpha\approx7.721$ for $d=11$ and $\alpha\approx8.573$ for $d=12$. The end points are rounded outward.

*Proof of Proposition \ref{prop:cert}.* The program `repair_cert.c` encloses all these quantities in interval arithmetic and decides every inequality, as described below. Its output is the certificate. $\square$

*Proof of Theorem \ref{thm:repair}.* A $2\times2$ matrix with $K_{11}<0$ and $\det K>0$ is negative definite. So in each of the first three rows of Table 2 and in the two rows with conditions for $L_2$, Lemma \ref{lem:index} applies by Table 3. In the rows $L_1$, $\ell=3$ and $L_2$, $\ell=2$ the form is nonnegative without conditions, and by Section [2](#sec.reduction) the same holds for all higher degrees. All sectors satisfy (5) with the same $\delta$. The lower bound for the number of conditions was shown in Section [2](#sec.reduction). $\square$

*Proof of Corollary \ref{cor:range}.* For $d\le10$, (4) alone implies (5) [YRZ18, Ano26, Per26]. For $d=11,12$ use Theorem \ref{thm:repair}. For $d\ge13$ there are radial functions that satisfy (4) and violate (5) for every given $\delta>0$ [Per26], and radial functions satisfy (6). $\square$

The matrix $K$ for $L_2$, $\ell=0$ is indefinite. Only one negative direction is needed there, since $\varphi$ has at most one zero. The constants $\delta$ are not optimal. The program also certified $\delta=10^{-6}$ in both dimensions. It refused $\delta=\frac12$ for $d=11$, and we did not search for the largest value.

**How the numbers are obtained.** The program encloses $Q$ by bisection on $u(0)$ and Taylor expansion with interval coefficients, up to a radius $R$ close to $45$. The result is $u(0)\approx22.36733887$ for $d=11$ and $24.34467019$ for $d=12$. The solutions $\varphi$ and $W_j$ and the integrals are enclosed in the same way on $[0,R]$. Zeros of $\varphi$ are counted on cells on which either $\varphi$ or $\varphi'$ has a fixed sign. For $r>R$ the program uses the explicit bounds on the decay of $Q$, $\Lambda Q$, $\Lambda^2Q$ and on the solutions of (20) proved in [Per26]. Only one weight is new, $Q'/r$. For it $|rp|\le d-1+r$ gives $|Q'/r|\le\big(\frac{d-1}{r^2}+\frac1r\big)Q$. The bounds show that $\varphi$ has no zero beyond $R$ and tends to a nonzero limit.

**Computer arithmetic.** All computations use IEEE double precision with rounding upwards; lower bounds are obtained by negation. Only sums, products and quotients enter the bounds, no library function and no square root. The number $\delta=p/q$ enters as an interval that contains it, and the printed decimal end points are rounded outward. The program prints a certificate only after it has decided every inequality in Tables 2 and 3. Before and after each computation it reads the rounding mode and evaluates six test operations whose upward-rounded values are known.

**Controls.** The program was compiled without optimisation and with it, and the outputs agree in every byte. As a negative control it was run for $d=13$ with $\delta=10^{-6}$, where the statement is false, and gave no certificate. Eight damaged versions of the program or of its input were tested, among them a wrong rounding mode, a missing quadrupole condition, a missing gradient condition, a rounding mode reset during the run and a value of $\delta$ that is too large. All were refused or produced output that the test detected. Finally, an independent program in multiple precision (75 digits, another integration scheme, without interval arithmetic) recomputed 18 quantities for each dimension. All of them lie inside the certified intervals.

One type of error is not visible to the certificate itself: if a wrong weight were entered consistently, the result would be a correct certificate for another condition. The multiple-precision program, which builds the weights separately, protects against this.

# What the proofs rely on {#sec.trust}

Theorem \ref{thm:asym} relies on the existence, uniqueness and monotonicity of $Q$ [Kwo89] and on its decay [BL83], and on no computation beyond a pocket calculator. Theorem \ref{thm:repair} relies in addition on the lemmas of [Per26], on the processor and the compiler, and on the programs. Its lower bound uses the failure in degree two proved in [Ano26] and again in [Per26]. The programs have been checked with only one compiler and not by a proof assistant. The proofs of this paper have not been formalised or refereed. Floating-point values in Table 1 and in the figures serve only as illustration.

# Concluding remarks {#sec.remarks}

The picture is now as follows. Up to dimension 10 the classical conditions (4) suffice. In dimensions 11 and 12 the quadrupole conditions (6) are also needed, and they are enough. From dimension 13 on already the radial conditions in (4) are too few, and in high dimension the missing conditions number $e^{(h+o(1))d}$ and are spread over about $\lambda_*d$ degrees.

# Code and data {#sec.code .unnumbered}

The programs, their outputs and the figures are in the folders `code`, `results` and `figures` that accompany this paper:

- `code/ivtm.h`: interval arithmetic and Taylor models, unchanged from [Per26];
- `code/repair_cert.c`: the certificate for Proposition \ref{prop:cert};
- `code/run_all.sh`: builds, inspects and runs the certificate (about two minutes);
- `code/sabotage.sh`: the damaged versions;
- `code/crosscheck_mpmath.py`: the multiple-precision check;
- `code/crosscheck.sh`: runs it for both dimensions;
- `code/check_numbers.py`: the hand constants, $u(0)$ and $K(\alpha,1)$ recomputed at 60 digits or more, and the tables compared with the outputs;
- `code/boundary_scan.py`: a floating-point scan at the edges of the hypotheses;
- `code/landscape_float.py`, `code/sectors_float.py`: the floating-point values.

The compiler was gcc 13.3.0 with the options

```text
-std=c99 -msse2 -mfpmath=sse -mno-fma
-ffp-contract=off -frounding-math -fno-fast-math
-fno-builtin -fexcess-precision=standard
```

A disassembly shows no fused multiplication, no hardware square root and no x87 instruction, and no mathematical library function is linked. The SHA-256 sums of the programs and outputs are in `results/build_record.txt`. The code and data are archived at https://github.com/mik-tf/nonradial-merle-raphael-nls (DOI: 10.5281/zenodo.25643735). To repeat the computations, run

```bash
bash code/run_all.sh BUILD_DIR
bash code/sabotage.sh BUILD_DIR
bash code/crosscheck.sh BUILD_DIR
python3 code/check_numbers.py full
python3 code/boundary_scan.py
```

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[Ano26]** Anonymous, *The Merle-Raphaël spectral property for mass-critical NLS holds exactly in dimensions $d\le10$*, preprint, version 0.1.0-candidate, Zenodo (23 December 2026), doi:10.5281/zenodo.25575538.

**[BL83]** H. Berestycki, P.-L. Lions, *Nonlinear scalar field equations, I existence of a ground state*, Arch. Rational Mech. Anal. **82** (1983), 313-345, doi:10.1007/BF00250555.

**[FMR06]** G. Fibich, F. Merle, P. Raphaël, *Proof of a Spectral Property related to the singularity formation for the $L^2$ critical nonlinear Schrödinger equation*, Physica D **220** (2006), 1-13, doi:10.1016/j.physd.2006.06.010.

**[Kwo89]** M. K. Kwong, *Uniqueness of positive solutions of $\Delta u-u+u^p=0$ in $\mathbb R^n$*, Arch. Rational Mech. Anal. **105** (1989), 243-266, doi:10.1007/BF00251502.

**[Li25]** Z. Li, *Mode stability for self-similar blowup of slightly supercritical NLS: II. high-energy spectrum*, preprint (2025), arXiv:2507.11259.

**[MR03]** F. Merle, P. Raphaël, *Sharp upper bound on the blow-up rate for the critical nonlinear Schrödinger equation*, Geom. Funct. Anal. **13** (2003), 591-642, doi:10.1007/s00039-003-0424-9.

**[MR04]** F. Merle, P. Raphaël, *On universality of blow-up profile for $L^2$ critical nonlinear Schrödinger equation*, Invent. Math. **156** (2004), 565-672, doi:10.1007/s00222-003-0346-z.

**[MR05]** F. Merle, P. Raphaël, *The blow-up dynamic and upper bound on the blow-up rate for critical nonlinear Schrödinger equation*, Ann. of Math. **161** (2005), 157-222, doi:10.4007/annals.2005.161.157.

**[MR06]** F. Merle, P. Raphaël, *On a sharp lower bound on the blow-up rate for the $L^2$ critical nonlinear Schrödinger equation*, J. Amer. Math. Soc. **19** (2006), 37-90, doi:10.1090/S0894-0347-05-00499-6.

**[Per26]** M. Perreault, *The radial Merle-Raphaël Spectral Property holds exactly up to dimension 12*, version 1.0.1, Zenodo (2026), doi:10.5281/zenodo.25619397.

**[Rap05]** P. Raphaël, *Stability of the log-log bound for blow up solutions to the critical non linear Schrödinger equation*, Math. Ann. **331** (2005), 577-609, doi:10.1007/s00208-004-0596-0.

**[Wei83]** M. I. Weinstein, *Nonlinear Schrödinger equations and sharp interpolation estimates*, Comm. Math. Phys. **87** (1983), 567-576, doi:10.1007/BF01208265.

**[YRZ18]** K. Yang, S. Roudenko, Y. Zhao, *Blow-up dynamics and spectral property in the $L^2$-critical nonlinear Schrödinger equation in high dimensions*, Nonlinearity **31** (2018), 4354-4392, doi:10.1088/1361-6544/aacc41, arXiv:1712.07647.
