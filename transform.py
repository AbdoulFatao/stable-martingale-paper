"""Turn the hand-revised EJP source into the AAP (Applied Probability Trust) version."""
import re, sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src, encoding="utf-8").read()

def rep(old, new, count=1):
    global s
    assert s.count(old) >= 1, "NOT FOUND: " + old[:80]
    s = s.replace(old, new, count)

# ---------------------------------------------------------------- preamble / front matter
pre_end = s.index("\\begin{document}")
body = s[pre_end:]
macros = s[s.index("\\newcommand{\\E}"):s.index("\\makeatletter")]
s = r"""%% ==========================================================================
%%  Submission version for Advances in Applied Probability (Applied Probability Trust).
%%  The APT class aptpub.cls and the style apt.bst are recommended but not required
%%  for submission. With the APT files at hand, replace the block "ARTICLE CLASS"
%%  by the block "APTPUB CLASS" below and use \bibliographystyle{apt}.
%% --------------------------------------------------------------------------
%%  APTPUB CLASS (to activate when aptpub.cls is available):
%%  \documentclass{aptpub}
%%  \authornames{S. M. MANOU-ABI AND A. F. OUEDRAOGO}
%%  \shorttitle{Stable approximation of heavy-tailed martingale differences}
%%  \title{Stein's method and the Lindeberg principle for stable approximation
%%         of heavy-tailed martingale differences and Markov chains}
%%  \authorone[University of Poitiers]{Solym M. Manou-Abi}
%%  \addressone{LMA, University of Poitiers, France} \emailone{solym.manou.abi@univ-poitiers.fr}
%%  \authortwo[University of Poitiers]{Abdoul F. Ouedraogo}
%%  \addresstwo{LMA, University of Poitiers, France} \emailtwo{ouedraogoabdoulfataoa@gmail.com}
%%  \keywords{...} \ams{60F05}{60E07; 60G42; 60G52; 60J05}
%% ==========================================================================
%% ARTICLE CLASS
\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb,amsthm,mathtools}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{enumitem}
\usepackage[margin=2.6cm]{geometry}
\usepackage{xcolor}
\usepackage[colorlinks=true,linkcolor=blue!50!black,citecolor=green!35!black,urlcolor=blue!50!black]{hyperref}
\graphicspath{{figures/}}

%% ---------------------------------------------------------------------
%% Notation (harmonised throughout the paper)
%%   Levy measure  nu_alpha(du) = (c_+ 1{u>0} + c_- 1{u<0}) |u|^{-1-alpha} du,
%%   symmetric case c_+ = c_- = c;  stable laws S(alpha,beta,gamma,delta;k) (Nolan).
%% ---------------------------------------------------------------------
""" + macros + r"""
\theoremstyle{plain}
\newtheorem{theorem}{Theorem}[section]
\newtheorem{proposition}[theorem]{Proposition}
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{corollary}[theorem]{Corollary}
\theoremstyle{definition}
\newtheorem{definition}[theorem]{Definition}
\newtheorem{assumption}[theorem]{Assumption}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
\newtheorem{example}[theorem]{Example}
\numberwithin{equation}{section}
\setlength{\emergencystretch}{2em}
\hyphenation{self-de-com-pos-able self-de-com-pos-abil-ity}

\title{Stein's method and the Lindeberg principle for stable approximation of heavy-tailed martingale differences and Markov chains}
\author{Solym M.~Manou-Abi\thanks{Laboratoire de Math\'ematiques et Applications (LMA), University of Poitiers, France. \texttt{solym.manou.abi@univ-poitiers.fr}}
\and Abdoul F.~Ouedraogo\thanks{Laboratoire de Math\'ematiques et Applications (LMA), University of Poitiers, France. \texttt{ouedraogoabdoulfataoa@gmail.com}}}
\date{}

""" + body

rep(r"""\maketitle

\tableofcontents""", r"""\maketitle

\begin{abstract}
Sums of heavy-tailed random variables are approximated by stable laws, but the quality of this approximation for a given sample size is known almost exclusively for independent summands. We obtain explicit, non-asymptotic error bounds for normalised sums of heavy-tailed martingale differences, a class that contains linear processes and additive functionals of Markov chains. The main bound only requires that, given the past, each increment has the tail of the limiting law up to a small correction; no mixing condition is needed, and the rate is the one known for independent summands. A second bound holds for every integrable martingale difference sequence and isolates the cost of dependence. We show that the rate cannot be improved and that the condition on conditional tails cannot be dropped, and we illustrate the results on linear processes, Markov chains, a model with predictable modulation and numerical experiments. The argument extends to several dimensions.
\end{abstract}

\noindent\textbf{Keywords:} Stein's method; Lindeberg principle; $\alpha$-stable approximation; martingale differences; Markov chains; normal domain of attraction; conditional tails; smooth Wasserstein distance; rate of convergence; optimality.

\noindent\textbf{2020 Mathematics Subject Classification:} Primary 60F05. Secondary 60E07; 60G42; 60G52; 60J05.

\tableofcontents""")

# ---------------------------------------------------------------- typos / undefined macros
rep(r"For $h\in\Hc_2$ (Section~\ref{sec3.4}) we have ", r"For $h\in\Hcal_2$ (Section~\ref{sec3.4}) the stable Ornstein--Uhlenbeck semigroup is given by the stable counterpart of Mehler's formula,")
rep(r"""For $h\in\Hcal_2$ (Section~\ref{sec3.4}) we set
""", r"""and we set
""")
rep("in general ang using the R packages", "in general, and are implemented in the R packages")
rep(r"""fixes the constants used throughout.\\""", r"""fixes the constants used throughout.""")
rep(r"lineage recalled in Section~\ref{sec2}", r"lineage recalled in Section~\ref{sec1}")

# ---------------------------------------------------------------- sectioning
rep(r"""%% ==========================================================================
\subsubsection{Dependence assumptions}
\label{sec4}
%% ==========================================================================
\subsubsubsection{The conditional decorrelation assumption}
\label{sec4.1}""", r"""\subsection{Dependence and tail assumptions}
\label{sec4}

\subsubsection{The conditional decorrelation assumption}
\label{sec4.1}""")
rep(r"""\subsubsection{Interpretation of the results}
\label{sec7}

\subsubsubsection{Dependence and the resulting bounds}
\label{sec7.1}""", r"""\subsection{Interpretation of the results}
\label{sec7}

\subsubsection{Dependence and the resulting bounds}
\label{sec7.1}""")
rep(r"""These results also complement the classical theory of stable""", r"""\subsubsection{Identification of the target}
\label{sec7.2}

These results also complement the classical theory of stable""")
rep(r"""\subsection{Causal linear processes and Additive functionals of Markov chains with heavy-tailed}""",
    r"""\subsection{Causal linear processes and additive functionals of Markov chains}""")

# ---------------------------------------------------------------- organisation paragraph
rep(r"""Section~\ref{sec3} fixes the parameterisation of stable laws and recalls the Stein tools. Section~\ref{sec4} states the dependence and tail assumptions and discusses their scope. Section~\ref{sec5} contains the main results. Section~\ref{sec6} treats the applications, the optimality of the rate and the numerical illustrations. Section~\ref{sec7} discusses the results. All proofs are collected in Section~\ref{sec8} and Appendix~\ref{app}.""",
    r"""Section~\ref{sec3} fixes the parameterisation of stable laws, recalls the Stein tools and states the dependence and tail assumptions (Section~\ref{sec4}). Section~\ref{sec5} contains the main results, the applications to linear processes, Markov chains and a modulated model (Sections~\ref{sec6}--\ref{sec6.4}), the optimality of the rate and the numerical illustrations (Section~\ref{sec6.5}), and a discussion (Sections~\ref{sec7}--\ref{sec7.3}). All proofs are collected in Section~\ref{sec8} and Appendix~\ref{app}.""")

# ---------------------------------------------------------------- remark A1 realism (single item list)
rep(r"""It fails for instance in the following situation.
\begin{enumerate}[label=(\alph*)]
\item \emph{Random scale.} If""", r"""It fails, for instance, under a \emph{random scale}: if""")
rep(r"""which no fixed stable target can approximate (Proposition~\ref{prop:obstruction}).
%\item \emph{Unbounded predictable shift.}""", r"""which no fixed stable target can approximate (Proposition~\ref{prop:obstruction}). It also fails for nearest-neighbour Markov chains, whose one-step conditional laws are bounded (Example~\ref{ex:BD}), and it holds only on average when the conditional tail constant depends on the state (Example~\ref{ex:oscillators}).
%\item \emph{Unbounded predictable shift.}""")
rep(r"""no uniform threshold $x_0$ can exist.
\end{enumerate}
Compared with""", r"""no uniform threshold $x_0$ can exist.
Compared with""")

# ---------------------------------------------------------------- contributions
rep(r"""We treat linear processes, additive functionals of Markov chains, and a genuinely dependent model with bounded predictable modulation. In the latter, dependence contributes at exactly the leading order, with an explicit constant (Proposition~\ref{prop:exactdep}).""",
    r"""We treat linear processes, additive functionals of Markov chains, and a genuinely dependent model with bounded predictable modulation. In the latter, dependence contributes at exactly the leading order, with an explicit constant (Proposition~\ref{prop:exactdep}). Two Markov chain examples, birth and death chains and a chain arising from a system of harmonic oscillators, delimit the scope of the conditional tail assumption (Examples~\ref{ex:BD} and~\ref{ex:oscillators}).""")

# ---------------------------------------------------------------- new examples in 3.4.3
EXAMPLES = r"""
\begin{example}[Birth and death chains: one-step conditional laws are bounded]\label{ex:BD}
Let the state space be $\N$ and let the transition matrix be given by
\[
P(x,x+1)=p_x,\qquad P(x,x-1)=q_x,\qquad P(x,x)=r_x:=1-p_x-q_x,\qquad x\in\N,
\]
with $q_0=0$, $p_x>0$ and $q_{x+1}>0$ for all $x$. The chain is positive recurrent if and only if
\[
\sum_{x\ge1}\lambda_x<\infty,\qquad \lambda_x:=\frac{p_0p_1\cdots p_{x-1}}{q_1\cdots q_x},
\]
in which case the invariant distribution is reversible and given by $\mu(x)=\mu(0)\lambda_x$, with $\lambda_0:=1$. The Poincar\'e inequality $\operatorname{Var}_\mu(u)\le C\langle(I-P)u,u\rangle_{\mu}$ holds if and only if
\[
\sup_{x\ge1}\ \mu\big([x,\infty)\big)\sum_{y\le x-1}\frac{1}{\mu(y)p_y}<\infty ;
\]
see \cite{Chen2005} and \cite[Section~4.2]{cattiaux2014limit}. For an observable $f\in L^1(\mu)$ with $\mu(f)=0$, a solution $g$ of the Poisson equation satisfies
\[
(I-P)g(x)=p_x\big[g(x)-g(x+1)\big]+q_x\big[g(x)-g(x-1)\big]=f(x),\qquad x\in\N,
\]
and the martingale increments of Proposition~\ref{prop:markov} are $D_k=g(Z_k)-Pg(Z_{k-1})$. Since the chain moves by at most one unit, given $Z_{k-1}=z$ the increment $D_k$ takes at most the three values $g(z+j)-Pg(z)$, $j\in\{-1,0,1\}$: the conditional laws of the increments are compactly supported, and $\PP(D_k>x\mid\FF_{k-1})=0$ as soon as $x>\max_{|y-z|\le1}|g(y)|+|Pg(z)|$. If $f$ is unbounded, so is $g$, and $(A_1)$ fails for every $c>0$. The heavy tail of $f(Z_0)$ under $\mu$, which can only come from the invariant measure, is transmitted to the sum through long sojourns of the chain in regions where $|g|$ is large, and not through the one-step conditional laws. Accordingly, Cattiaux and Manou-Abi \cite[Section~4.2]{cattiaux2014limit} show that their condition~(3.8), of anti-clustering type, cannot hold when $r_x\ge r>0$ for all large $x$, and that it is generically not satisfied for the reflected random walk ($p_0=1$, $p_x=p$ and $q_x=q$ for $x\ge1$, $q>p$), although this chain has a spectral gap. Such chains lie outside the scope of conditions on one-step conditional laws: their analysis requires a decomposition over blocks or excursions, and neither Theorem~\ref{thm:exchange} nor Corollary~\ref{cor:rate} applies.
\end{example}

\begin{example}[A chain arising from a system of harmonic oscillators: state-dependent tail constant]\label{ex:oscillators}
Let $E=\mathbb T=[-\frac12,\frac12)$ be the one-dimensional torus and consider the kernel $Pu(y)=\int_{\mathbb T}p(y,z)u(z)\,dz$ with
\[
p(y,z)=\frac{4\sin^2(\pi z)\big(\sin^2[\pi(y+z)]+\sin^2[\pi(y-z)]\big)}{1+2\cos^2(\pi y)},\qquad y,z\in\mathbb T,
\]
which appears in the study of the long time, large scale limit of a system of linear oscillators with a noise conserving energy and momentum \cite{JaraKomorowskiOlla2009,KomorowskiStepien2012}. A direct computation shows that $p(y,\cdot)$ is a probability density, and that $p(y,z)=k(y,z)\,\mu(z)$ with
\[
\mu(dz)=\tfrac43\big[1+2\cos^2(\pi z)\big]\sin^2(\pi z)\,dz,\qquad
k(y,z)=\frac{3\big(\sin^2[\pi(y+z)]+\sin^2[\pi(y-z)]\big)}{[1+2\cos^2(\pi y)][1+2\cos^2(\pi z)]}.
\]
Since $k$ is symmetric, the chain is reversible with respect to the probability measure $\mu$; it satisfies the spectral gap condition \cite{JaraKomorowskiOlla2009}. Moreover $k\le6$, so that $P$ maps $L^1(\mu)$ continuously into the space of bounded functions.

The observables of interest are of the form $f=HG$ with
\[
G(y)=\big(2[1+2\cos^2(\pi y)]\sin^2(\pi y)\big)^{-1},\qquad H(y)=\sign(y)\big[a+O(y^2)\big]^{1/2}\quad(y\to0),
\]
$H$ being bounded, odd and $a>0$; then $\mu(f)=0$. Since $G(y)\sim(6\pi^2y^2)^{-1}$ and the density of $\mu$ is equivalent to $4\pi^2y^2$ at the origin, the law of $f$ under $\mu$ has regularly varying tails of index $\alpha=\frac32$: one obtains
\[
\Big|\mu(f>x)-\frac{c^*}{x^{3/2}}\Big|\le\frac{C}{x^{3/2+\vp}},\qquad x\ge1,\qquad c^*=\frac{4\pi^2}{3}\Big(\frac{\sqrt a}{6\pi^2}\Big)^{3/2},
\]
and similarly for $\mu(f<-x)$, with $\vp=1$ for $H$ as above and $\vp=\frac12$ when the correction in $H$ is of order $|y|$. In the notation of Section~\ref{sec3.1}, this corresponds to the L\'evy weight $c=\alpha c^*=\frac32c^*$. Since $2-\alpha=\frac12$, the value $\vp=1$ lies in the regime of Theorem~\ref{thm:exchange}, whereas $\vp=\frac12$ is the critical case of Remark~\ref{rem:A1realism}. Because $Pg$ is bounded, the solution $g=f+Pg$ of the Poisson equation has the same tails as $f$, and $D_k=g(Z_k)-Pg(Z_{k-1})=f(Z_k)+O(1)$.

Under $\PP_z$, the variable $Z_1$ has density $k(z,\cdot)$ with respect to $\mu$, and $k(z,0)=2\sin^2(\pi z)/(1+2\cos^2(\pi z))$. As $\{f>x\}$ shrinks to a neighbourhood of $0$ and $k(z,\cdot)$ is continuous,
\[
\PP\big(D_k>x\mid Z_{k-1}=z\big)\sim c(z)\,x^{-3/2},\qquad c(z):=k(z,0)\,c^*,\qquad x\to\infty .
\]
The conditional laws of the increments therefore have stable tails of index $\frac32$, but with a \emph{state-dependent} constant, which vanishes at $z=0$: Assumption~$(A_1)$ fails. By symmetry of $k$, the $\mu$-average of this constant is
\[
\int_{\mathbb T}c(z)\,\mu(dz)=c^*\int_{\mathbb T}k(0,z)\,\mu(dz)=c^*\int_{\mathbb T}p(0,z)\,dz=c^*,
\]
which is the tail constant of the marginal law. This example is thus the opposite of Example~\ref{ex:mixture}: there the conditional scale is frozen and the limit is a scale mixture, whereas here it fluctuates ergodically and averages out to the correct constant, and the stable limit theorem holds \cite{JaraKomorowskiOlla2009}. Theorems~\ref{thm:main} and~\ref{thm:exchange} do not capture this averaging, since they bound the per-step discrepancy in absolute value; Section~\ref{sec7.3} describes how the exchange argument should be modified.
\end{example}
"""
rep(r"""As soon as $V$ or the recursion are nonlinear, $(D_k)$ is a genuinely dependent martingale difference sequence.
\end{example}""", r"""As soon as $V$ or the recursion are nonlinear, $(D_k)$ is a genuinely dependent martingale difference sequence.
\end{example}

The two following examples, borrowed from \cite{cattiaux2014limit,JaraKomorowskiOlla2009}, show that $(A_1)$ is a genuine restriction for Markov chains, and in which direction it should be relaxed. In both, $(Z_k)$ denotes the chain and $D_k=g(Z_k)-Pg(Z_{k-1})$ the martingale increments of Proposition~\ref{prop:markov}.
""" + EXAMPLES)

# ---------------------------------------------------------------- limitations: new paragraph
rep(r"""Finally, a functional extension would be of considerable interest.""",
    r"""A further extension concerns conditional tail constants that fluctuate with the past, as in Example~\ref{ex:oscillators}, where $\PP(X_k>x\mid\FF_{k-1})=\frac{c(Z_{k-1})}{\alpha}x^{-\alpha}+r_k^+(x)$ with $\mu(c)=c$. This is the stable counterpart of a fluctuating conditional variance in the martingale central limit theorem, whose effect on the rate is governed by the law of large numbers for the predictable quadratic variation \cite{bolthausen1982,mourrat2013}. In the proof of Theorem~\ref{thm:exchange}, the mismatch of the Pareto parts then contributes, at step $k$, a term $n^{-1}(c(Z_{k-1})-c)\,\phi_k(W_{k-1})$ with an $\FF_{k-1}$-measurable factor $\phi_k(W_{k-1})$ that is H\"older continuous of order $2-\alpha$ in $W_{k-1}$, by the argument of \eqref{eq:holder}. Bounding it in absolute value loses the averaging. If instead $c(\cdot)-c=u-Pu$ for a bounded $u$, which holds in Example~\ref{ex:oscillators} thanks to the spectral gap and the bound $k\le6$, a summation by parts turns the sum of these terms into a martingale, which has zero mean, plus increments of $\phi_k(W_{k-1})$ of order $n^{-1}|Y_k|^{2-\alpha}$. This suggests that the rate $n^{-(2-\alpha)/\alpha}$ persists, with an additional constant proportional to $\|u\|_\infty\mu_{2-\alpha}$; making this argument rigorous is left for future work. Finally, a functional extension would be of considerable interest.""")

# ---------------------------------------------------------------- remove proof of commented example
start = s.index(r"\begin{proof}[Proof of Example~\ref{ex:unbounded}]")
end = s.index(r"\end{proof}", start) + len(r"\end{proof}")
s = s[:start] + s[end:].lstrip("\n")

# ---------------------------------------------------------------- bibliography
rep(r"""\bibliographystyle{amsplain}
\bibliography{references2}""", r"""%% With the APT files: \bibliographystyle{apt}
\bibliographystyle{amsplain}
\bibliography{references2}""")

open(dst, "w", encoding="utf-8").write(s)
print("ok", len(s))
