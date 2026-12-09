"""Restructure the article (v2): Stein decomposition as logical starting point,
exchange as its consequence; uncovered motivations removed; multivariate
extension and secondary simulations moved to appendices."""
import sys, re

src, dst = sys.argv[1], sys.argv[2]
T = open(src, encoding="utf8").read()


def cut(text, start, end, incl_end=True):
    """Return (block, text_without_block) for the unique block start..end."""
    i = text.find(start)
    assert i >= 0 and text.find(start, i + 1) < 0, ("start not unique", start[:60])
    j = text.find(end, i)
    assert j >= 0, ("end not found", end[:60])
    j = j + len(end) if incl_end else j
    return text[i:j], text[:i] + text[j:]


def rep(text, old, new, count=1):
    assert text.count(old) == count, ("count", text.count(old), old[:70])
    return text.replace(old, new)


# ---------------------------------------------------------------- abstract
abs_old, _ = cut(T, r"\begin{abstract}", r"\end{abstract}")
abs_new = r"""\begin{abstract}
Sums of heavy-tailed random variables are approximated by stable laws, but explicit error bounds for a given sample size are known almost exclusively for independent summands. We study normalised sums of heavy-tailed martingale differences, a class that contains the martingale parts of causal linear processes and of additive functionals of Markov chains, as well as heavy-tailed noises modulated by the past or by a Markovian environment. Stein's method yields a bound valid for every integrable martingale difference sequence, in which dependence enters through a single coefficient. The same decomposition shows that this coefficient is produced by the point around which the expansion is made: expanding around the past instead, as in the Lindeberg principle, removes it, and the rate known for independent summands then follows from a condition on conditional tails alone. The rate persists when the tail constant fluctuates with the state of an ergodic Markov chain, which covers a chain arising from a system of harmonic oscillators. We show that the rate cannot be improved and that the condition on conditional tails cannot be dropped.
\end{abstract}"""
T = T.replace(abs_old, abs_new)

# ---------------------------------------------------------------- introduction
intro_old, _ = cut(T, r"\section{Introduction}\label{sec1}", r"\subsection{Organisation and notation}\label{sec1.2}", incl_end=False)
lit_start = intro_old.find("Stein's method \\cite{stein1972,chen1975}")
lit_end = intro_old.find("\\subsection{Main contributions}")
lit = intro_old[lit_start:lit_end].strip()

# split the long literature paragraph and remove duplicates / uncovered motivations
a = lit.find("For dependent sequences, the classical stable limit theorems")
b = lit.find("Davydov and Nagaev")
p_stein, p_dep, p_multi = lit[:a].strip(), lit[a:b].strip(), lit[b:].strip()

drop = [
    r"Many stationary sequences reduce to martingale differences up to a telescoping term: this is the method of Gordin \cite{gordin1969}, the Beveridge--Nelson decomposition of linear processes \cite{phillips1992}, and the Poisson equation for additive functionals of Markov chains \cite{meyn2009,glynn1996}. ",
    r"Heavy-tailed martingale differences occur in linear processes with heavy-tailed innovations \cite{davis1985,kokoszka1995}, in stochastic recursions, and in stochastic approximation, where the gradient noise of stochastic gradient descent is a martingale difference sequence for which there is empirical evidence of heavy tails \cite{simsekli2019,gurbuzbalaban2021}. ",
    r"In the Gaussian case, rates in the martingale central limit theorem are expressed through the discrepancy between the predictable quadratic variation and its limit \cite{bolthausen1982,haeusler1988,mourrat2013}, and a Stein-type Wasserstein bound for martingales was given by R\"ollin \cite{rollin2018}. ",
]
for d in drop:
    p_dep = rep(p_dep, d, "")
p_dep = rep(p_dep, r"\cite{bolthausen1982,haeusler1988,mourrat2013,rollin2018}.",
            r"\cite{bolthausen1982,haeusler1988,mourrat2013}; a Stein-type Wasserstein bound for martingales was given by R\"ollin \cite{rollin2018}.")
p_dep = rep(p_dep, "Our Assumption~\\ref{ass:A1} plays this role in the stable case.",
            "Our conditional tail assumption, Assumption~\\ref{ass:A1}, plays this role in the stable case.")

intro_new = r"""\section{Introduction}\label{sec1}
%% ==========================================================================

The central limit theorem establishes the Gaussian distribution as the universal asymptotic limit of suitably normalised sums of independent random variables with finite variance. When the summands have heavy tails, the stable distributions take its place: they are the only possible non-degenerate limits of suitably normalised sums of independent and identically distributed random variables \cite{gnedenko1954,feller1971}. Quantitative versions of this generalised central limit theorem, which bound the distance between a normalised sum and its stable limit for a given sample size, are now well understood for independent summands.

Many heavy-tailed sequences of interest are, however, dependent. A causal linear process driven by heavy-tailed innovations \cite{davis1985,kokoszka1995} and an additive functional of a Markov chain with heavy-tailed observables \cite{cattiaux2014limit} are not sums of independent variables, but each of them is a sum of martingale differences up to a telescoping remainder that is negligible after normalisation: this is the Beveridge--Nelson decomposition \cite{phillips1992} in the first case, and the method of Gordin \cite{gordin1969}, based on the Poisson equation \cite{meyn2009,glynn1996}, in the second. Martingale differences also arise directly when a heavy-tailed noise is modulated by the past of the sequence or by an exogenous Markovian environment. This paper gives explicit, non-asymptotic rates of stable approximation for heavy-tailed martingale differences, and applies them to these three classes of models (Section~\ref{sec6}). Models in which the conditional scale of the increments is itself random, such as stochastic volatility models, are not covered; we explain why in Section~\ref{sec6.5}.

""" + p_stein + "\n\n" + p_dep + "\n\n" + p_multi + "\n\n"

contrib = r"""\subsection{Main contributions}\label{sec1.1}
Let $\alpha\in(1,2)$ and let $(X_k,\FF_k)_{k=1}^n$ be a martingale difference sequence. We set
\begin{equation}\label{eq:intro-Mn}
Y_k:=n^{-1/\alpha}X_k,\qquad M_n:=\sum_{k=1}^nY_k,
\end{equation}
and we look for explicit, non-asymptotic bounds on the distance between $M_n$ and a symmetric $\alpha$-stable law $X$. The paper is built around one decomposition and one observation about it.

\paragraph{A bound by Stein's method.} For an arbitrary integrable martingale difference array, the leave-one-out decomposition of Stein's method bounds $\dW{2}(M_n,X)$ by five terms (Theorem~\ref{thm:main}). Four of them are already present for independent summands. The fifth is the only place where dependence enters, through the coefficient
\begin{equation}\label{eq:intro-decorr}
\Dfrak_k^{(n)}:=\Wass_1\Bigl(\Lcal\bigl(S_k^{(n)}\mid\FF_k\bigr),\;\Lcal\bigl(S_k^{(n)}\mid\FF_{k-1}\bigr)\Bigr),\qquad S_k^{(n)}:=\sum_{j=k+1}^nY_j ,
\end{equation}
which measures how much the conditional law of the future sum is affected by the information carried by one increment. Under a uniform condition on the conditional tails of the increments (Assumption~\ref{ass:A1}) and an averaged decorrelation condition $(H_\theta)$, this gives the rate $n^{-\min(2-\alpha,1+\theta-\alpha)/\alpha}$ (Corollary~\ref{cor:rate}).

\paragraph{From Stein's method to sequential exchange.} The decomposition also shows where its dependence term comes from. The expansion is made around $M_n-Y_k$, which contains the future increments and is therefore not $\FF_{k-1}$-measurable. Around the past sum $M_{k-1}$, the corresponding remainders vanish identically, whatever the dependence structure (Lemma~\ref{lem:artifact}). The Lindeberg principle, used for independent stable approximation by Chen and Xu \cite{chenxu2019}, makes this observation usable: the future increments are replaced by independent stable copies, and the test function is smoothed by their law, which is the stable smoothing of Mehler's formula for the Stein solution taken at a fixed time. The resulting sequential exchange bound (Theorem~\ref{thm:exchange}) gives $\dZ(M_n,X)\le\Gamma^{\dagger}n^{-(2-\alpha)/\alpha}$ under Assumption~\ref{ass:A1} alone, with an explicit constant, in a smooth Wasserstein distance that dominates $\dW{2}$, and with no decorrelation condition. The two results are therefore not competing: Theorem~\ref{thm:exchange} is the conclusion to which the structure of Theorem~\ref{thm:main} points. Theorem~\ref{thm:main} keeps its own role: the bound itself requires no tail condition, and it locates the cost of dependence. In the modulated models of Section~\ref{sec6.4}, we show that dependence changes $\E[h(M_n)]$ at exactly the order $n^{-(2-\alpha)/\alpha}$ of this dependence term, and we compute the constant (Proposition~\ref{prop:exactdep}); for a birth and death environment, the Poincar\'e inequality makes this expansion quantitative (Proposition~\ref{prop:BDenv}). Theorem~\ref{thm:exchange} shows that this contribution, although of leading order, does not deteriorate the rate.

\paragraph{Fluctuating conditional tails.} When the conditional tail constant is a function $c(Z_{k-1})$ of an ergodic Markov chain, the rate $n^{-(2-\alpha)/\alpha}$ persists, with an additional constant proportional to the sup norm of the solution of the Poisson equation for $c$ (Theorem~\ref{thm:fluct}). This is the stable counterpart of a fluctuating conditional variance in the martingale central limit theorem. It applies to a chain arising from a system of harmonic oscillators \cite{JaraKomorowskiOlla2009}, for which we obtain the explicit rate $n^{-1/3}$ (Corollary~\ref{cor:osc}).

\paragraph{Optimality and identification.} For symmetric Pareto increments the rate $n^{-(2-\alpha)/\alpha}$ is attained, with an explicit constant, and the lower bound also holds in Wasserstein-$1$ distance (Proposition~\ref{prop:optimality}). The conditional tail condition cannot simply be dropped: a frozen random scale leads to a scale mixture in every metric that metrises weak convergence, even when the decorrelation coefficient is negligible (Proposition~\ref{prop:obstruction} and Example~\ref{ex:mixture}).

\paragraph{Applications.} We obtain explicit rates for causal linear processes and ARMA models (Proposition~\ref{prop:linear}), for additive functionals of Markov chains whose Poisson solution is asymptotically linear, such as non-linear autoregressions (Proposition~\ref{prop:markov} and Corollary~\ref{cor:nonlinearAR}), for the oscillator chain, and for heavy-tailed noises modulated by the past or by a birth and death environment (Section~\ref{sec6.4}). Additive functionals of birth and death chains themselves escape the conditional tail condition (Remark~\ref{rem:BD}).

The exchange argument extends to $\R^d$ (Appendix~\ref{sec5.3}), and secondary numerical illustrations are collected in Appendix~\ref{app:num}.

"""
T = T.replace(intro_old, intro_new + contrib)

org_old, _ = cut(T, r"Section~\ref{sec3} fixes the parameterisation", r"Appendix~\ref{app}.")
org_new = (r"Section~\ref{sec3} fixes the parameterisation of stable laws, recalls the Stein tools and states the dependence and tail assumptions (Section~\ref{sec4}). "
           r"Section~\ref{sec5} contains the main results: the bound by Stein's method, the sequential exchange bound derived from it, its extension to fluctuating tail constants, and the optimality and identification results. "
           r"Section~\ref{sec6} is devoted to the applications, Section~\ref{sec7} discusses limitations and extensions, and the proofs are collected in Section~\ref{sec8}. "
           r"Appendix~\ref{sec5.3} contains the multivariate extension, Appendix~\ref{app:num} additional numerical illustrations, and Appendix~\ref{app} auxiliary lemmas.")
T = T.replace(org_old, org_new)

# ---------------------------------------------------------------- preliminaries: figures out, R^d class out
fig_stable, T = cut(T, "\\begin{figure}[!htbp]\n\\centering\n\\includegraphics[width=\\textwidth]{fig_stable_densities}", "\\end{figure}\n")
fig_pareto, T = cut(T, "\\begin{figure}[!htbp]\n\\centering\n\\includegraphics[width=\\textwidth]{fig_pareto_gclt}", "\\end{figure}\n")
T = rep(T, r"Figure~\ref{fig:pareto} shows", r"Figure~\ref{fig:pareto} in Appendix~\ref{app:num} shows")
zd, T = cut(T, r" In dimension $d\ge1$, we introduce the class", r"for the distance induced by $\Zcal_2^d$.")

# ---------------------------------------------------------------- main results
T = rep(T, r"""This section presents the main results of the paper. We begin by establishing the following non-asymptotic bound for martingale differences, which provides the basis for our subsequent analysis of dependent sequences through a leave-one-out decomposition.""",
        r"""We first derive, by Stein's method, a bound for an arbitrary martingale difference sequence (Section~\ref{sec5.1}). Its structure shows how to remove its dependence term, which leads to the sequential exchange bound (Section~\ref{sec5.2}) and to its extension to fluctuating tail constants (Section~\ref{sec5.25}). Section~\ref{sec6.5} shows that the rate is optimal and that the conditional tail condition cannot be dropped.""")
T = rep(T, r"\subsection{Leave-one-out analysis: a non-asymptotic Wasserstein bound for martingale differences}",
        r"\subsection{A bound by Stein's method: leave-one-out decomposition}")
T = rep(T, r"\subsection{Bound by sequential exchange}\label{sec5.2}",
        r"\subsection{From the leave-one-out decomposition to sequential exchange}\label{sec5.2}")
T = rep(T, r"The Lindeberg principle makes this observation usable: one expands around $M_{k-1}$ after replacing the future by independent stable increments.",
        r"The Lindeberg principle makes this observation usable: one expands around $M_{k-1}$ after replacing the future by independent stable increments $\zeta_j=n^{-1/\alpha}\xi_j$, $j>k$, with $\xi_j$ i.i.d.\ copies of $X$. The test function $h$ is then smoothed by the law of $\sum_{j>k}\zeta_j\stackrel{d}{=}((n-k)/n)^{1/\alpha}X$, that is, it is replaced by $H_k(w):=\E[h(w+\sum_{j>k}\zeta_j)]=P_th(e^tw)$, where $(P_t)$ is the stable Ornstein--Uhlenbeck semigroup \eqref{eq:mehler} and $1-e^{-\alpha t}=(n-k)/n$. The Stein solution \eqref{eq:solution} integrates the same smoothing over $t\in(0,\infty)$; the exchange argument uses it at a single time for each $k$.")

tworoles_old, _ = cut(T, r"\begin{remark}[Two architectures, two roles]\label{rem:tworoles}", r"\end{remark}")
table_summary, T = cut(T, "\\begin{table}[!htbp]\n\\centering\n\\caption{Comparison of the two approximation approaches.}", "\\end{table}\n")
table_summary = table_summary.replace("\\caption{Comparison of the two approximation approaches.}",
                                      "\\caption{The leave-one-out bound and the sequential exchange bound.}")
table_summary = table_summary.replace("& not directly & yes (Thm.~\\ref{thm:multi})", "& not directly & yes (Appendix~\\ref{sec5.3})")
tworoles_new = r"""\begin{remark}[How Theorems~\ref{thm:main} and~\ref{thm:exchange} fit together]\label{rem:tworoles}
\begin{enumerate}[label=(\arabic*)]
\item \emph{One decomposition, two expansion points.} Both proofs compare, increment by increment, the conditional law of $Y_k$ given $\FF_{k-1}$ with the stable target. They differ only by the point around which the expansion is made: $M_n^{(k)}=M_{k-1}+S_k^{(n)}$ in Theorem~\ref{thm:main}, and $M_{k-1}$, after the future has been replaced by independent stable increments, in Theorem~\ref{thm:exchange}. By Lemma~\ref{lem:artifact}, the dependence term of \eqref{eq:mainbound} is entirely due to the first choice.
\item \emph{Rates.} The bound \eqref{eq:mainbound} holds for every integrable MDS. When $(A_1)$ holds, Theorem~\ref{thm:exchange} gives the rate $n^{-(2-\alpha)/\alpha}$ without $(H_\theta)$, in the stronger distance $\dZ$. As far as the rate is concerned, Theorem~\ref{thm:exchange} is thus the sharper statement, and $(H_\theta)$ should be read as the condition under which the leave-one-out decomposition loses nothing, not as a condition for the stable approximation of martingale differences.
\item \emph{Cost of dependence.} The dependence term of \eqref{eq:mainbound} is nevertheless not a mere artefact as a measure of dependence. In the modulated model of Section~\ref{sec6.4}, dependence changes $\E[h(M_n)]$ by an amount of exact order $n^{-(2-\alpha)/\alpha}$, which is the order of this term under $(H_1)$ (Proposition~\ref{prop:exactdep}). In Theorem~\ref{thm:exchange} this contribution is absorbed into the constant $\Gamma^\dagger$, through the conditional tail remainder: for that model $K_r$ is proportional to $B^2$, as is the constant of Proposition~\ref{prop:exactdep}(iii).
\end{enumerate}
Table~\ref{tab:summary} summarises the comparison.
\end{remark}

""" + table_summary
T = T.replace(tworoles_old, tworoles_new)

# multivariate subsection -> appendix A
multi, T = cut(T, r"\subsection{Multivariate extension}\label{sec5.3}", "%% ==========================================================================\n", incl_end=False)
multi_proofs, T = cut(T, r"\subsection{Proof of Theorem~\ref{thm:multi} and its corollaries}\label{sec8.7}", r"\subsection{Proofs of Section~\ref{sec4}}\label{sec8.8}", incl_end=False)

# ---------------------------------------------------------------- optimality + identification into main results
optim, T = cut(T, "\\subsection{Optimality of some rates and numerical illustration}\n\\label{sec6.5}", "\\paragraph{Contribution of dependence.}", incl_end=False)
depsim, T = cut(T, "\\paragraph{Contribution of dependence.}", "\\subsection{Interpretation of the results}", incl_end=False)
interp, T = cut(T, "\\subsection{Interpretation of the results}", "\\subsection{Limitations and extensions}", incl_end=False)
limits, T = cut(T, "\\subsection{Limitations and extensions}", "%% ==========================================================================\n\\section{Proofs}", incl_end=False)

optim = optim.replace("\\subsection{Optimality of some rates and numerical illustration}\n\\label{sec6.5}",
                      "\\subsection{Optimality and identification of the target}\n\\label{sec6.5}")
optim = optim.replace(r"All values are reproduced by the accompanying notebook.",
                      r"All values are reproduced by the accompanying notebook. Simulations for the dependent models are reported in Section~\ref{sec6.35} and Appendix~\ref{app:num}.")

ident_start = interp.find(r"Assumption $(A_1)$ provides a sufficient condition")
ident_par0_start = interp.find(r"These results also complement")
ident_par0 = interp[ident_par0_start:ident_start].strip()
ident = interp[ident_start:].strip()
ident = ident.replace("Consistently with Theorem~\\ref{thm:main}, it is the first,",
                      "Consistently with Theorem~\\ref{thm:main}, it is the first,")
optim = optim.rstrip() + "\n\n\\paragraph{Identification of the target.}\\label{sec7.2}\n" + ident + "\n\n"

# ---------------------------------------------------------------- applications become a section
appl_start = r"""\subsection{Causal linear processes and additive functionals of Markov chains}
\label{sec6}
In the following, we illustrate how Assumptions~$(H_\theta)$ and~$(A_1)$ are verified on two canonical classes of dependent heavy-tailed sequences: causal linear processes and additive functionals of Markov chains."""
appl_new = r"""%% ==========================================================================
\section{Applications}
\label{sec6}
This section applies the results of Section~\ref{sec5} to the models described in the introduction: causal linear processes (Section~\ref{sec6.2}), additive functionals of Markov chains (Sections~\ref{sec6.3} and~\ref{sec6.35}), and heavy-tailed noises modulated by the past or by a Markovian environment (Section~\ref{sec6.4}). In each case we verify Assumption~$(A_1)$, or its fluctuating version $(A_1^Z)$, and, where relevant, Assumption~$(H_\theta)$."""
T = rep(T, appl_start, appl_new)
# insert optimality/identification before Applications section
T = rep(T, appl_new, optim + appl_new)
# promote subsubsections inside the applications section
i0 = T.find(appl_new)
i1 = T.find(r"\section{Proofs}")
block = T[i0:i1].replace(r"\subsubsection{", r"\subsection{")
T = T[:i0] + block + T[i1:]

# oscillator: figure to appendix
fig_osc, T = cut(T, "\\begin{figure}[!htbp]\n\\centering\n\\includegraphics[width=\\textwidth]{fig_oscillator}", "\\end{figure}\n")
T = rep(T, r"Table~\ref{tab:osc} and Figure~\ref{fig:osc} show that both decay",
        r"Table~\ref{tab:osc} (and Figure~\ref{fig:osc} in Appendix~\ref{app:num}) shows that both decay")

# birth-death simulation numbers to appendix
bdsim_old = r"""For symmetric Pareto innovations ($c=\alpha/2$), $B=1$, $p=0.3$ and $q=0.5$, the limit equals $0.0336$ for $\alpha=1.4$ and $0.0245$ for $\alpha=1.5$. A simulation with the protocol of Section~\ref{sec6.5}, with $Z_0\sim\mu$, gives $0.0385$, $0.0352$ and $0.0321$ for $\alpha=1.4$, and $0.0309$, $0.0270$ and $0.0282$ for $\alpha=1.5$, at $n=10^2,10^3,10^4$. The Monte Carlo standard error is about $0.0008$ at $n\le10^3$ and $0.0018$ at $n=10^4$. The values approach the limit at the slow relative rate $n^{-(2-\alpha)/(2\alpha)}$ predicted by (iv)."""
T = rep(T, bdsim_old, r"A simulation is reported in Appendix~\ref{app:num}.")

# ---------------------------------------------------------------- discussion section
limits_body = limits.replace("\\subsection{Limitations and extensions}\n\\label{sec7.3}\n", "")
lb = limits_body.strip()
splits = ["Another natural direction is", "A further question concerns", "Stochastic volatility models provide", "Theorem~\\ref{thm:fluct} requires a bounded", "Finally, a functional extension"]
for s in splits:
    lb = rep(lb, s, "\n\n" + s)
lb = rep(lb, "Finally, a functional extension would be of considerable interest. Corollary~\\ref{cor:rankone} provides",
         "Finally, a functional extension would be of considerable interest. Corollary~\\ref{cor:rankone} in Appendix~\\ref{sec5.3} provides")
discussion = (r"""%% ==========================================================================
\section{Discussion}
\label{sec7}

""" + ident_par0 + "\n\n\\subsection{Limitations and extensions}\n\\label{sec7.3}\n" + lb + "\n\n")
T = rep(T, "%% ==========================================================================\n\\section{Proofs}", discussion + "%% ==========================================================================\n\\section{Proofs}")

# ---------------------------------------------------------------- exchange proof: self-contained R^d lemma
T = rep(T, r"This subsection uses neither the leave-one-out decomposition, nor the kernels $K_k$ and $V_k$, nor the Stein equation. We first prove the exchange identity in $\R^d$, since Theorems~\ref{thm:exchange} and~\ref{thm:multi} share it.",
        r"""This subsection uses neither the leave-one-out decomposition, nor the kernels $K_k$ and $V_k$, nor the Stein equation itself; it uses the smoothing $H_k$ described in Section~\ref{sec5.2}. We first prove the exchange identity in $\R^d$, since the multivariate extension of Appendix~\ref{sec5.3} relies on it. For $d\ge1$, let""" + "\n" +
        zd.strip().replace("In dimension $d\\ge1$, we introduce the class", "").strip() + "\n" +
        r"""Let $\Pcal_1(\R^d)$ be the set of probability measures on $\R^d$ with finite first moment, and define
\[
\Psi_d:=\big\{\psi\in C^1(\R^d):\ \psi(0)=0,\ |\nabla\psi(z)|\le\min(2,|z|)\ \text{for all }z\big\},\qquad
\mathfrak z(\mu,\rho):=\sup_{\psi\in\Psi_d}\Big|\int\psi\,d(\mu-\rho)\Big| .
\]
The functional $\mathfrak z$ is lower semicontinuous on $(\Pcal_1,\Wass_1)$, as a supremum of continuous maps, and is therefore Borel.""")
T = rep(T, r"In the setting of Theorem~\ref{thm:multi}, enlarge the probability space so that $(\zeta_k)$ is independent of $\FF_n$.",
        r"Let $(V_k,\FF_k)_{k=1}^n$ be an $\R^d$-valued MDS and let $\zeta_1,\dots,\zeta_n$ be independent, centred, integrable random vectors with laws $\rho_k$; set $\mu_k:=\Lcal(V_k\mid\FF_{k-1})$. Enlarge the probability space so that $(\zeta_k)$ is independent of $\FF_n$.")

# ---------------------------------------------------------------- appendices
multi = multi.replace(r"\subsection{Multivariate extension}\label{sec5.3}", r"\section{Multivariate extension}\label{sec5.3}")
md_old, _ = cut(multi, r"The exchange argument uses neither the Stein equation", r"is therefore Borel.")
multi = multi.replace(md_old, r"""The exchange argument uses no one-dimensional structure and therefore extends to $\R^d$. We use the class $\Zcal_2^d$, the distance $\dZ$ on $\R^d$, the set $\Psi_d$ and the functional $\mathfrak z$ defined at the beginning of Section~\ref{sec8.6}.""")
multi_proofs = multi_proofs.replace(r"\subsection{Proof of Theorem~\ref{thm:multi} and its corollaries}\label{sec8.7}",
                                    r"\subsection{Proofs}\label{sec8.7}")
appA = multi.rstrip() + "\n\n" + multi_proofs.rstrip() + "\n\n"

depsim = depsim.replace(r"\paragraph{Contribution of dependence.}", r"\subsection{Contribution of dependence in the modulated model}")
appB = (r"""\section{Additional numerical illustrations}\label{app:num}

\subsection{Stable laws and the generalised central limit theorem}
Figure~\ref{fig:stable} shows symmetric stable densities and their power-law tails, and Figure~\ref{fig:pareto} illustrates the generalised central limit theorem for symmetric Pareto data (Example~\ref{ex:pareto}).

""" + fig_stable + "\n" + fig_pareto + "\n" + depsim.rstrip() + r"""

\subsection{Birth and death environment}
For the reflected random walk environment of Example~\ref{ex:reflected}, with symmetric Pareto innovations ($c=\alpha/2$), $B=1$, $p=0.3$ and $q=0.5$, the limit predicted by Proposition~\ref{prop:BDenv}(iii) equals $0.0336$ for $\alpha=1.4$ and $0.0245$ for $\alpha=1.5$. A simulation with the protocol of Section~\ref{sec6.5}, with $Z_0\sim\mu$, gives $0.0385$, $0.0352$ and $0.0321$ for $\alpha=1.4$, and $0.0309$, $0.0270$ and $0.0282$ for $\alpha=1.5$, at $n=10^2,10^3,10^4$. The Monte Carlo standard error is about $0.0008$ at $n\le10^3$ and $0.0018$ at $n=10^4$. The values approach the limit at the slow relative rate $n^{-(2-\alpha)/(2\alpha)}$ predicted by Proposition~\ref{prop:BDenv}(iv).

\subsection{Oscillator chain}
Figure~\ref{fig:osc} complements Table~\ref{tab:osc}.

""" + fig_osc + "\n")

T = rep(T, "\\appendix\n\\section{Auxiliary lemmas}\\label{app}", "\\appendix\n" + appA + appB + "\\section{Auxiliary lemmas}\\label{app}")

# ---------------------------------------------------------------- declarations
decl = r"""\section*{Declarations}
\paragraph{Use of generative AI.} [To be completed by the authors: state precisely how generative AI tools were used in preparing this manuscript, for instance language editing, drafting of parts of the text, or code for the numerical experiments, and confirm that the authors have checked all mathematical content and take full responsibility for it.]

\paragraph{Code availability.} [Repository or supplementary material reproducing all figures and tables.]

\paragraph{Competing interests.} The authors declare no competing interests.

"""
T = rep(T, "%% With the APT files: \\bibliographystyle{apt}", decl + "%% With the APT files: \\bibliographystyle{apt}")

open(dst, "w", encoding="utf8").write(T)
print("ok", len(T))
