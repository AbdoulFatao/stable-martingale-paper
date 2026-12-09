"""Remove the oscillator example and add (1) a remark on birth-death chains and
(2) the birth-death environment model with its proposition."""
import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src, encoding="utf-8").read()

def rep(old, new):
    global s
    assert s.count(old) == 1, ("count=%d: " % s.count(old)) + old[:90]
    s = s.replace(old, new)

def cut(start_marker, end_marker, new):
    global s
    i = s.index(start_marker); j = s.index(end_marker, i) + len(end_marker)
    s = s[:i] + new + s[j:]

# ---------------------------------------------------------------- contributions
rep(r"""Two Markov chain examples, birth and death chains and a chain arising from a system of harmonic oscillators, delimit the scope of the conditional tail assumption (Examples~\ref{ex:BD} and~\ref{ex:oscillators}).""",
    r"""Birth and death chains play two roles: their additive functionals escape the conditional tail assumption (Remark~\ref{rem:BD}), whereas, used as a Markovian environment modulating a heavy-tailed noise, they yield a model in which the Poincar\'e inequality makes the contribution of dependence quantitative (Proposition~\ref{prop:BDenv}).""")

# ---------------------------------------------------------------- remark A1 realism
rep(r"""It also fails for nearest-neighbour Markov chains, whose one-step conditional laws are bounded (Example~\ref{ex:BD}), and it holds only on average when the conditional tail constant depends on the state (Example~\ref{ex:oscillators}).""",
    r"""It also fails for additive functionals of nearest-neighbour Markov chains, whose one-step conditional laws are bounded (Remark~\ref{rem:BD}).""")

# ---------------------------------------------------------------- 3.4.3: replace intro + both examples by a remark
REMARK = r"""
\begin{remark}[Additive functionals of birth and death chains escape $(A_1)$]\label{rem:BD}
Let $(Z_k)$ be a birth and death chain on $\N$, with transitions
\[
P(x,x+1)=p_x,\qquad P(x,x-1)=q_x,\qquad P(x,x)=r_x:=1-p_x-q_x,\qquad x\in\N,
\]
where $q_0=0$, $p_x>0$ and $q_{x+1}>0$ for all $x$. For an observable $f\in L^1(\mu)$ with $\mu(f)=0$, the martingale increments of Proposition~\ref{prop:markov} are $D_k=g(Z_k)-Pg(Z_{k-1})$, where $(I-P)g=f$. Since the chain moves by at most one unit, given $Z_{k-1}=z$ the increment $D_k$ takes at most the three values $g(z+j)-Pg(z)$, $j\in\{-1,0,1\}$: the conditional laws of the increments are compactly supported, and $\PP(D_k>x\mid\FF_{k-1})=0$ as soon as $x>\max_{|y-z|\le1}|g(y)|+|Pg(z)|$. If $f$ is bounded, so is $g$ and there is no heavy tail; if $f$ is unbounded, so is $g$, and $(A_1)$ fails for every $c>0$, \emph{whatever} the observable. The heavy tail of $f(Z_0)$ under $\mu$ is transmitted to the sum through long sojourns of the chain in regions where $|g|$ is large, that is, through clustering, and not through the one-step conditional laws. Accordingly, Cattiaux and Manou-Abi \cite[Section~4.2]{cattiaux2014limit} show that their condition~(3.8), of anti-clustering type, cannot hold when $r_x\ge r>0$ for all large $x$, and that it is generically not satisfied for the reflected random walk. Such functionals require a decomposition over excursions. Note also that for a geometric invariant law $\mu(x)\propto\rho^x$, an observable such as $f(x)=\rho^{-x/\alpha}$ has log-periodic tails: $y^\alpha\mu(f>y)$ does not converge, and $f$ is not in the normal domain of attraction of a stable law. Birth and death chains are nevertheless well suited to our framework when they act as an \emph{environment}; see Proposition~\ref{prop:BDenv}.
\end{remark}
"""
cut(r"""

The two following examples, borrowed from""", r"""\label{ex:oscillators}""", "\n" + REMARK + "%%OSC_END%%")
# remove the remainder of the oscillator example (up to its \end{example})
i = s.index("%%OSC_END%%"); j = s.index(r"\end{example}", i) + len(r"\end{example}")
s = s[:i] + s[j:]

# ---------------------------------------------------------------- limitations paragraph (no example refs)
rep(r"""A further extension concerns conditional tail constants that fluctuate with the past, as in Example~\ref{ex:oscillators}, where $\PP(X_k>x\mid\FF_{k-1})=\frac{c(Z_{k-1})}{\alpha}x^{-\alpha}+r_k^+(x)$ with $\mu(c)=c$.""",
    r"""A further extension concerns conditional tail constants that fluctuate with the past, $\PP(X_k>x\mid\FF_{k-1})=\frac{c(Z_{k-1})}{\alpha}x^{-\alpha}+r_k^+(x)$ for a Markov chain $(Z_k)$ with invariant law $\mu$ and $\mu(c)=c$, a situation met for additive functionals of some Markov chains with heavy-tailed observables \cite{JaraKomorowskiOlla2009}.""")
rep(r"""If instead $c(\cdot)-c=u-Pu$ for a bounded $u$, which holds in Example~\ref{ex:oscillators} thanks to the spectral gap and the bound $k\le6$, a summation by parts""",
    r"""If instead $c(\cdot)-c=u-Pu$ for a bounded $u$, a summation by parts""")

# ---------------------------------------------------------------- birth-death environment, after Remark readdep
ENV = r"""

\paragraph{A birth and death environment.}
In the model \eqref{eq:model}, the amplitude of the perturbation is driven by the past of the sequence itself. In many applications it is driven instead by an exogenous Markovian environment, for instance a queue length or a population size. Birth and death chains, which escape $(A_1)$ as observables (Remark~\ref{rem:BD}), are natural environments, and their ergodic properties are explicit. Let $(Z_k)_{k\ge0}$ be the birth and death chain of Remark~\ref{rem:BD}. It is positive recurrent if and only if
\[
\sum_{x\ge1}\lambda_x<\infty,\qquad \lambda_x:=\frac{p_0p_1\cdots p_{x-1}}{q_1\cdots q_x},\qquad \lambda_0:=1,
\]
in which case its unique invariant law is reversible and given by $\mu(x)=\mu(0)\lambda_x$. The Poincar\'e inequality
\begin{equation}\label{eq:poincare}
\operatorname{Var}_\mu(u)\le C_P\,\langle(I-P)u,u\rangle_\mu,\qquad u\in L^2(\mu),
\end{equation}
holds for some $C_P<\infty$ if and only if
\begin{equation}\label{eq:hardy}
\sup_{x\ge1}\ \mu\big([x,\infty)\big)\sum_{y\le x-1}\frac{1}{\mu(y)p_y}<\infty,
\end{equation}
and $C_P$ is then comparable to this supremum up to a universal factor; see \cite{Chen2005} and \cite[Section~4.2]{cattiaux2014limit}. Let $(\eps_k)$ and $(\zeta_k)$ be as in Definition~\ref{def:model}, the three sequences $(Z_k)$, $(\eps_k)$ and $(\zeta_k)$ being independent, let $b:\N\to[0,B]$, and set
\begin{equation}\label{eq:BDmodel}
X_k=\eps_k+b(Z_{k-1})\,\zeta_k,\qquad \FF_k=\sigma\big(Z_0,\dots,Z_k;\ \eps_j,\zeta_j,\ j\le k\big),\qquad k\ge1 .
\end{equation}
As before, $M_n=n^{-1/\alpha}\sum_{k\le n}X_k$, $A_n=n^{-1/\alpha}\sum_{k\le n}\eps_k$, $B_n=M_n-A_n$ and $X\sim S(\alpha,0,\gc,0;0)$ with $c=c_\eps$. We write $\Zcal_4$ for the set of $h\in C^4(\R)$ with $\|h^{(j)}\|_\infty\le1$, $j=1,\dots,4$, and $\Gamma^\dagger_\eps:=x_\eps^2+4\pi_\alpha$ for the constant of Theorem~\ref{thm:exchange} applied to the i.i.d.\ sequence $(\eps_k)$, for which $x_0=x_\eps$ and $\Lambda_1=0$.

\begin{proposition}[Birth and death environment]\label{prop:BDenv}
Consider the model \eqref{eq:BDmodel}, with an arbitrary initial law for $Z_0$.
\begin{enumerate}[label=(\roman*)]
\item $(X_k,\FF_k)$ is a conditionally symmetric MDS satisfying $(A_1)$ with $c=c_\eps$, $\vp=2$, $x_0=\max(x_\eps+B,2B,1)$ and $K_r=K_B$. Consequently, for every $n\ge(x_0/2)^\alpha$, $\dZ(M_n,X)\le\Gamma^{\dagger}n^{-(2-\alpha)/\alpha}$, whatever the birth and death chain, recurrent or not.
\item For every $h\in\Zcal_2$,
\[
|\E[h(M_n)]-\E[h(A_n)]|\le\tfrac12\overline{b_n^2}\,n^{-(2-\alpha)/\alpha},\qquad \overline{b_n^2}:=\frac1n\sum_{k\le n}\E[b(Z_{k-1})^2]\le B^2.
\]
\item If the chain is positive recurrent and $\mu(b^2)>0$, then for every $h\in\Zcal_2$,
\[
\E[h(M_n)]-\E[h(A_n)]=\tfrac12\Big(\E[h''(X)]\,\mu(b^2)+o(1)\Big)\,n^{-\frac{2-\alpha}{\alpha}} .
\]
\item If $Z_0\sim\mu$ and the Poincar\'e inequality \eqref{eq:poincare} holds, then for every $h\in\Zcal_4$ and $n\ge(x_\eps/2)^\alpha$,
\[
\Big|\E[h(M_n)]-\E[h(A_n)]-\tfrac12\E[h''(X)]\,\mu(b^2)\,n^{-\frac{2-\alpha}{\alpha}}\Big|\le\mathcal E_n\,n^{-\frac{2-\alpha}{\alpha}},
\]
where
\[
\mathcal E_n:=\frac12\Big(\frac{2C_P}{n}+\frac{4}{n^2}\Big)^{1/2}\operatorname{Var}_\mu(b^2)^{1/2}+\frac{B^2}{2}\,\Gamma^\dagger_\eps\,n^{-\frac{2-\alpha}{\alpha}}+\frac{3^{3/4}B^3}{6}\,n^{\frac12-\frac1\alpha}.
\]
\end{enumerate}
\end{proposition}

Point~(i) requires no mixing at all: the rate is uniform over all birth and death environments, transient ones included. The ergodic properties of the environment enter only through the \emph{constant} of the dependence contribution, (iii), and its quantitative version, (iv), where the Poincar\'e inequality controls the fluctuations of the predictable quadratic variation $Q_n:=\frac1n\sum_{k\le n}b(Z_{k-1})^2$. The three terms of $\mathcal E_n$ come respectively from these fluctuations, from the stable approximation of $A_n$, and from the third-order Taylor remainder; since $\frac1\alpha-\frac12=\frac{2-\alpha}{2\alpha}$, the last one dominates, and the relative error is of order $n^{-(2-\alpha)/(2\alpha)}$.

\begin{example}[Reflected random walk environment]\label{ex:reflected}
Let $p_x=p$ for $x\ge0$ and $q_x=q$ for $x\ge1$, with $0<p<q$ and $p+q\le1$, and set $\rho:=p/q<1$. Then $\lambda_x=\rho^x$ and $\mu(x)=(1-\rho)\rho^x$. Moreover $\mu([x,\infty))=\rho^x$ and $\sum_{y\le x-1}(\mu(y)p)^{-1}\le\rho^{1-x}/((1-\rho)^2p)$, so that the supremum in \eqref{eq:hardy} is at most $\rho/((1-\rho)^2p)$ and the Poincar\'e inequality holds. With $b=B\one_{\{z\ge1\}}$, one has $\mu(b^2)=B^2\rho$ and $\operatorname{Var}_\mu(b^2)=B^4\rho(1-\rho)$. For $h=\cos$, Proposition~\ref{prop:BDenv}(iii) predicts
\[
\frac{|\E[\cos M_n]-\E[\cos A_n]|}{n^{-(2-\alpha)/\alpha}}\longrightarrow\tfrac12e^{-d_\alpha}B^2\rho .
\]
For symmetric Pareto innovations ($c=\alpha/2$), $B=1$, $p=0.3$ and $q=0.5$, the limit equals $0.0336$ for $\alpha=1.4$ and $0.0245$ for $\alpha=1.5$. A simulation with the protocol of Section~\ref{sec6.5}, with $Z_0\sim\mu$, gives $0.0385$, $0.0352$ and $0.0321$ for $\alpha=1.4$, and $0.0309$, $0.0270$ and $0.0282$ for $\alpha=1.5$, at $n=10^2,10^3,10^4$. The Monte Carlo standard error is about $0.0008$ at $n\le10^3$ and $0.0018$ at $n=10^4$. The values approach the limit at the slow relative rate $n^{-(2-\alpha)/(2\alpha)}$ predicted by (iv).
\end{example}
"""
rep(r"""As in Lemma~\ref{lem:artifact}, an exact cancellation due to conditioning, and not an upper bound, carries the result.
\end{remark}""", r"""As in Lemma~\ref{lem:artifact}, an exact cancellation due to conditioning, and not an upper bound, carries the result.
\end{remark}""" + ENV)

# ---------------------------------------------------------------- proof, in Section 8.8
PROOF = r"""
\begin{proof}[Proof of Proposition~\ref{prop:BDenv}]
(i) Since $(\eps_k,\zeta_k)$ is independent of $\FF_{k-1}$ and $b(Z_{k-1})$ is $\FF_{k-1}$-measurable and bounded by $B$, the proofs of Lemma~\ref{lem:verification}(i)--(ii) apply verbatim, $b(X_{k-1})$ being replaced by $b(Z_{k-1})$. Theorem~\ref{thm:exchange} gives the bound.

(ii) The proof of Proposition~\ref{prop:exactdep}(i)--(ii) applies verbatim: $\zeta_k$ is independent of $\sigma(\eps_1,\dots,\eps_n)\vee\FF_{k-1}$, and $\E[B_n^2]=n^{-(2-\alpha)/\alpha}\,\overline{b_n^2}$.

(iii) Since $(\zeta_k)$ is independent of $(\eps_k)$ and $(Z_k)$, the cross terms in $B_n^2$ vanish after multiplication by any function of $(\eps_k,Z_k)$, and $\E[h''(A_n)B_n^2]=n^{-(2-\alpha)/\alpha}\E[h''(A_n)Q_n]$. The ergodic theorem for positive recurrent chains, valid for every initial law, gives $Q_n\to\mu(b^2)$ almost surely, hence in $L^1$ since $Q_n\le B^2$; in particular $\overline{b_n^2}=\E[Q_n]\to\mu(b^2)>0$. Moreover, expanding the fourth power of $\sum_kb(Z_{k-1})\zeta_k$ and using that every monomial containing some $\zeta_j$ with an odd exponent has zero expectation, one gets
\begin{equation}\label{eq:fourth}
\E\Big[\Big(\sum_{k\le n}b(Z_{k-1})\zeta_k\Big)^4\Big]=\sum_k\E[b(Z_{k-1})^4]+3\sum_{j\ne k}\E[b(Z_{j-1})^2b(Z_{k-1})^2]\le3B^4n^2,
\end{equation}
that is $\E[B_n^4]\le3B^4n^{2-4/\alpha}$. The rest of the proof of Proposition~\ref{prop:exactdep}(iii) applies, with \eqref{eq:fourth} in place of Burkholder's inequality.

(iv) Taylor's formula with integral remainder gives
\[
\Big|h(M_n)-h(A_n)-h'(A_n)B_n-\tfrac12h''(A_n)B_n^2\Big|\le\tfrac16|B_n|^3 .
\]
By (ii), $\E[h'(A_n)B_n]=0$, and by \eqref{eq:fourth} and H\"older's inequality, $\frac16\E|B_n|^3\le\frac16(3B^4)^{3/4}n^{\frac32-\frac3\alpha}=\frac{3^{3/4}B^3}{6}n^{\frac12-\frac1\alpha}\,n^{-\frac{2-\alpha}{\alpha}}$. Next, as in (iii),
\[
\begin{aligned}
&\E\big[h''(A_n)B_n^2\big]-\E[h''(X)]\,\mu(b^2)\,n^{-\frac{2-\alpha}{\alpha}}\\
&\qquad=n^{-\frac{2-\alpha}{\alpha}}\Big(\E\big[h''(A_n)(Q_n-\mu(b^2))\big]+\mu(b^2)\big(\E[h''(A_n)]-\E[h''(X)]\big)\Big).
\end{aligned}
\]
Since $h''\in\Zcal_2$ and $\mu(b^2)\le B^2$, Theorem~\ref{thm:exchange} applied to $(\eps_k)$ bounds the second term by $B^2\Gamma^\dagger_\eps n^{-(2-\alpha)/\alpha}$. For the first, $|h''|\le1$ and $\E|Q_n-\mu(b^2)|\le\operatorname{Var}(Q_n)^{1/2}$, since $\E[Q_n]=\mu(b^2)$ under stationarity. Let $v:=b^2-\mu(b^2)$. The chain is reversible, and \eqref{eq:poincare} means that the spectral measure $\sigma_v$ of $P$ associated with $v$ is carried by $[-1,1-1/C_P]$. Hence
\[
\operatorname{Var}\Big(\sum_{k=0}^{n-1}v(Z_k)\Big)=\int_{[-1,1-1/C_P]}\Big(n\frac{1+\lambda}{1-\lambda}-\frac{2\lambda(1-\lambda^n)}{(1-\lambda)^2}\Big)\sigma_v(d\lambda)\le(2nC_P+4)\operatorname{Var}_\mu(b^2),
\]
because the first term in the integrand is at most $2nC_P$, and the second is non-positive for $\lambda\ge0$ and at most $4$ for $\lambda\in[-1,0)$. Dividing by $n^2$ gives $\operatorname{Var}(Q_n)\le(2C_P/n+4/n^2)\operatorname{Var}_\mu(b^2)$. Collecting the three bounds, with the factor $\frac12$ in front of $h''$, gives the claim.
\end{proof}
"""
rep(r"""\begin{proof}[Proof of Lemma~\ref{lem:moments}]""", PROOF.lstrip("\n") + "\n" + r"""\begin{proof}[Proof of Lemma~\ref{lem:moments}]""")

assert "oscillator" not in s.lower().replace("oscillators with a noise", ""), "oscillator leftovers"
open(dst, "w", encoding="utf-8").write(s)
print("ok")
