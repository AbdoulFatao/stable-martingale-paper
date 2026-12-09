"""Insert the fluctuating-tail-constant theorem and the oscillator application
into the user's version of the AAP article."""
import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src, encoding="utf-8").read()

def rep(old, new):
    global s
    assert s.count(old) == 1, ("count=%d: " % s.count(old)) + old[:90]
    s = s.replace(old, new)

# ---------------------------------------------------------------- abstract
rep(r"""We show that the rate cannot be improved and that the condition on conditional tails cannot be dropped, and we illustrate the results on linear processes, Markov chains, a model with predictable modulation and numerical experiments.""",
    r"""The condition may be relaxed when the conditional tail fluctuates with the state of an ergodic Markov chain, which covers a chain arising from a system of harmonic oscillators. We show that the rate cannot be improved and that the condition on conditional tails cannot be dropped, and we illustrate the results on linear processes, Markov chains, a model with predictable modulation and numerical experiments.""")

# ---------------------------------------------------------------- contributions
rep(r"""\item \textbf{Multivariate extension (Section~\ref{sec5.3}).}""",
    r"""\item \textbf{Fluctuating conditional tails (Theorem~\ref{thm:fluct}).} When the conditional tail constant is a function $c(Z_{k-1})$ of an ergodic Markov chain, the rate $n^{-(2-\alpha)/\alpha}$ persists, with an extra constant proportional to the sup norm of the solution of the Poisson equation for $c$. This is the stable counterpart of a fluctuating conditional variance in the martingale central limit theorem. It applies to a chain arising from a system of harmonic oscillators \cite{JaraKomorowskiOlla2009}, for which we obtain the explicit rate $n^{-1/3}$ (Corollary~\ref{cor:osc}).
\item \textbf{Multivariate extension (Section~\ref{sec5.3}).}""")

# ---------------------------------------------------------------- remark A1 realism
rep(r"""It also fails for additive functionals of nearest-neighbour Markov chains, whose one-step conditional laws are bounded (Remark~\ref{rem:BD}).""",
    r"""It also fails for additive functionals of nearest-neighbour Markov chains, whose one-step conditional laws are bounded (Remark~\ref{rem:BD}). On the other hand, a conditional tail constant that depends on the state of an ergodic Markov chain is allowed, provided it averages out (Assumption~\ref{ass:A1Z} and Theorem~\ref{thm:fluct}).""")

# ---------------------------------------------------------------- new subsection after rem:asym
FLUCT = r"""

\subsection{Conditional tail constants driven by a Markov chain}\label{sec5.25}

Theorem~\ref{thm:exchange} requires the same tail constant for every conditional law. We now allow this constant to depend on the state of an ergodic Markov chain, as happens for additive functionals of Markov chains whose transition kernel has a density (Section~\ref{sec6.35}).

\begin{assumption}[$(A_1^Z)$: conditional tail driven by a Markov chain]\label{ass:A1Z}
There exist a Markov chain $(Z_k)_{k\ge0}$ on a Polish space $E$, adapted to $(\FF_k)$ and with transition kernel $P$ with respect to this filtration, that is $\E[\varphi(Z_k)\mid\FF_{k-1}]=P\varphi(Z_{k-1})$ for every bounded measurable $\varphi$, a measurable function $c:E\to[0,c_{\max}]$ and constants $x_0\ge1$, $K_r\ge0$, $\vp>2-\alpha$ such that, for every $k$ and every $x\ge x_0$, almost surely,
\[
\PP(X_k>x\mid\FF_{k-1})=\frac{c(Z_{k-1})}{\alpha\,x^{\alpha}}+r_k^{+}(x),\qquad
\PP(X_k<-x\mid\FF_{k-1})=\frac{c(Z_{k-1})}{\alpha\,x^{\alpha}}+r_k^{-}(x),
\]
with $|r_k^{\pm}(x)|\le K_rx^{-\alpha-\vp}$.
Moreover, there exist $\bar c>0$ and a bounded measurable function $u:E\to\R$ such that
\begin{equation}\label{eq:poissonc}
c-\bar c=u-Pu .
\end{equation}
\end{assumption}

If $c$ is constant, one may take $u=0$, and $(A_1^Z)$ reduces to $(A_1)$. Under $(A_1^Z)$, Lemma~\ref{lem:moments} holds with $c$ replaced by $c_{\max}$; in particular $\mu_{2-\alpha}=\sup_k\E|X_k|^{2-\alpha}<\infty$, and $\Lambda_1$ is defined by \eqref{eq:Lambda1}.

\begin{remark}[A sufficient condition for \eqref{eq:poissonc}]\label{rem:poissonbound}
Let $(Z_k)$ be reversible with respect to a probability measure $\mu$, satisfy the Poincar\'e inequality \eqref{eq:poincare} with constant $C_P$, and assume that $P$ maps $L^1(\mu)$ into bounded functions, with $\|P\varphi\|_\infty\le K_P\|\varphi\|_{L^1(\mu)}$. Then \eqref{eq:poissonc} holds with $\bar c=\mu(c)$ and
\[
\|u\|_\infty\le\|c-\bar c\|_\infty+K_PC_P\,\|c-\bar c\|_{L^2(\mu)} .
\]
Indeed, $P$ is self-adjoint on $L^2(\mu)$ and \eqref{eq:poincare} means that $I-P\ge C_P^{-1}$ on the space $L^2_0(\mu)$ of centred functions, so that $u:=(I-P)^{-1}(c-\bar c)\in L^2_0(\mu)$ with $\|u\|_{L^2(\mu)}\le C_P\|c-\bar c\|_{L^2(\mu)}$. Since $u=(c-\bar c)+Pu$ and $\|Pu\|_\infty\le K_P\|u\|_{L^1(\mu)}\le K_P\|u\|_{L^2(\mu)}$, the function $u$ is bounded. Note that $\bar c=\mu(c)$ is forced, since $\mu(u-Pu)=0$.
\end{remark}

\begin{theorem}[Sequential exchange with a fluctuating tail constant]\label{thm:fluct}
Let $\alpha\in(1,2)$ and let $(X_k,\FF_k)_{k=1}^n$ be an MDS satisfying $(A_1^Z)$. Let $X\sim S(\alpha,0,\gamma_{\bar c},0;0)$, with L\'evy measure $\bar c\,|u|^{-1-\alpha}du$, and let $\Gamma^\dagger=x_0^2+4\Lambda_1+4\pi_\alpha$, where $\pi_\alpha$ is defined by \eqref{eq:pialpha} with $c=\bar c$. Then, for every $n\ge(x_0/2)^\alpha$,
\[
\dZ(M_n,X)\le\Big(\Gamma^\dagger+\|u\|_\infty\,C^{u}_\alpha\Big)\,n^{-\frac{2-\alpha}{\alpha}},\qquad
C^u_\alpha:=\kappa_1\big(3\mu_{2-\alpha}+\E|X|^{2-\alpha}\big)+4\kappa_0,
\]
where
\[
\kappa_0:=\frac2\alpha\Big(\frac{1}{2-\alpha}+\frac{2}{\alpha-1}\Big),\qquad
\kappa_1:=\frac4\alpha\Big(\frac{1}{2-\alpha}+\frac{1}{\alpha-1}\Big).
\]
\end{theorem}

\begin{remark}[Reading of Theorem~\ref{thm:fluct}]\label{rem:fluct}
The fluctuations of the conditional tail constant do not degrade the rate; they only add a constant proportional to $\|u\|_\infty$, that is, to the size of the corrector of $c$. This is the stable counterpart of the role of the predictable quadratic variation in the martingale central limit theorem \cite{bolthausen1982,mourrat2013}: there, the rate depends on how fast $\frac1n\sum_k\E[X_k^2\mid\FF_{k-1}]$ approaches its limit; here, the relevant quantity is the ergodic average of $c(Z_{k-1})$, and the Poisson equation \eqref{eq:poissonc} quantifies its convergence. Without averaging, that is when $c(Z_{k-1})$ is frozen, the limit is a scale mixture and no rate can hold (Proposition~\ref{prop:obstruction} and Example~\ref{ex:mixture}). The proof, given in Section~\ref{sec8.65}, follows that of Theorem~\ref{thm:exchange}; the only new term is controlled by a summation by parts based on \eqref{eq:poissonc}.
\end{remark}
"""
rep(r"""\subsection{Multivariate extension}\label{sec5.3}""", FLUCT.lstrip("\n") + "\n" + r"""\subsection{Multivariate extension}\label{sec5.3}""")

# ---------------------------------------------------------------- oscillator subsubsection, before 3.x Bounded predictable modulation
OSC = r"""
\subsubsection{A chain arising from a system of harmonic oscillators}\label{sec6.35}

Let $E=\mathbb T=[-\frac12,\frac12)$ be the one-dimensional torus and consider the kernel $Pu(y)=\int_{\mathbb T}p(y,z)u(z)\,dz$ with
\[
p(y,z)=\frac{4\sin^2(\pi z)\big(\sin^2[\pi(y+z)]+\sin^2[\pi(y-z)]\big)}{1+2\cos^2(\pi y)},\qquad y,z\in\mathbb T,
\]
which appears in the study of the long time, large scale limit of a system of linear oscillators with a noise conserving energy and momentum \cite{JaraKomorowskiOlla2009,KomorowskiStepien2012}. A direct computation shows that $p(y,\cdot)$ is a probability density and that $p(y,z)=k(y,z)\,\mu(z)$, with
\[
\mu(dz)=\tfrac43\big[1+2\cos^2(\pi z)\big]\sin^2(\pi z)\,dz,\qquad
k(y,z)=\frac{3\big(\sin^2[\pi(y+z)]+\sin^2[\pi(y-z)]\big)}{[1+2\cos^2(\pi y)][1+2\cos^2(\pi z)]} .
\]
The function $k$ is symmetric, so that the chain is reversible with respect to the probability measure $\mu$, and it satisfies the spectral gap condition, that is, the Poincar\'e inequality \eqref{eq:poincare} for some $C_P<\infty$ \cite{JaraKomorowskiOlla2009}. Moreover $0\le k\le6$, hence $p(y,z)\le6\mu(z)$ and $\|P\varphi\|_\infty\le6\|\varphi\|_{L^1(\mu)}$. The observables of interest are of the form $f=HG$, with
\[
G(y)=\big(2[1+2\cos^2(\pi y)]\sin^2(\pi y)\big)^{-1},\qquad H(y)=\sign(y)\big[a+O(y^2)\big]^{1/2}\quad(y\to0),
\]
where $a>0$ and $H$ is odd and bounded; in particular $\mu(f)=0$. Since $G(y)=(6\pi^2y^2)^{-1}(1+O(y^2))$ and the density of $\mu$ equals $4\pi^2y^2(1+O(y^2))$ at the origin, the law of $f$ under $\mu$ has regularly varying tails of index $\alpha=\frac32$, with
\begin{equation}\label{eq:osctail}
\Big|\mu(f>x)-\frac{c^*}{x^{3/2}}\Big|+\Big|\mu(f<-x)-\frac{c^*}{x^{3/2}}\Big|\le\frac{C_f}{x^{5/2}},\qquad x\ge1,\qquad c^*:=\frac{4\pi^2}{3}\Big(\frac{\sqrt a}{6\pi^2}\Big)^{3/2}.
\end{equation}
Indeed, for $x$ large, $\{f>x\}$ is an interval $(0,y)$ with $y=y_x(1+O(x^{-1}))$, where $y_x^2=\sqrt a/(6\pi^2x)$, and $\mu((0,y))=\frac{4\pi^2}{3}y^3(1+O(y^2))$. When the correction in $H$ is of order $|y|$ instead of $y^2$, the exponent $\frac52$ becomes $2$, the critical case $\vp=2-\alpha$.

Under $\PP_z$, the variable $Z_1$ has density $k(z,\cdot)$ with respect to $\mu$, and $k(z,0)=2\sin^2(\pi z)/(1+2\cos^2(\pi z))\in[0,2]$. The conditional laws of the increments therefore have stable tails with the state-dependent constant $c^*k(z,0)$, which vanishes at $z=0$: Assumption $(A_1)$ fails. However, by symmetry of $k$,
\begin{equation}\label{eq:oscaverage}
\int_{\mathbb T}k(z,0)\,\mu(dz)=\int_{\mathbb T}k(0,z)\,\mu(dz)=\int_{\mathbb T}p(0,z)\,dz=1,
\end{equation}
so that the conditional tail constant averages out to the tail constant $c^*$ of the marginal law. This is exactly the situation of Theorem~\ref{thm:fluct}.

\begin{corollary}[Rate for the oscillator chain]\label{cor:osc}
Let $(Z_k)_{k\ge0}$ be the chain with kernel $p$ and an arbitrary initial law, and let $f$ be as above. Let $X\sim S(\frac32,0,\gamma_{\bar c},0;0)$ with L\'evy weight $\bar c:=\frac32c^*$, that is $\E[e^{itX}]=\exp(-3c^*I_{3/2}|t|^{3/2})$. There exist constants $C,n_0$, depending only on $a$, $H$ and $C_P$, such that, for every $n\ge n_0$,
\[
\dZ\Big(n^{-2/3}\sum_{k=1}^nf(Z_k),\ X\Big)\le C\,n^{-1/3} .
\]
\end{corollary}

\begin{proof}
\emph{Step 1: Poisson equation for $f$.} Since $f\notin L^2(\mu)$, the spectral gap cannot be applied to $f$ directly. As $\alpha>1$, $f\in L^1(\mu)$, so $Pf$ is bounded and centred. Let $v:=(I-P)^{-1}Pf\in L^2_0(\mu)$. Then $v=Pf+Pv$ is bounded, with $\|v\|_\infty\le6\|f\|_{L^1(\mu)}(1+6C_P)$. The function $g:=f+v$ satisfies $g-Pg=f+v-Pf-Pv=f$ and $Pg=v$. Hence, with $\FF_k=\sigma(Z_0,\dots,Z_k)$, the variables $D_k:=g(Z_k)-Pg(Z_{k-1})=f(Z_k)+v(Z_k)-v(Z_{k-1})$ form an MDS; they are integrable because the law of $Z_k$, $k\ge1$, has density at most $6$ with respect to $\mu$. Moreover $\sum_{k\le n}f(Z_k)=\sum_{k\le n}D_k+v(Z_0)-v(Z_n)$.

\emph{Step 2: uniform conditional tails.} Since $\sin(\pi|y|)\ge2|y|$ on $\mathbb T$, $G(y)\le(8y^2)^{-1}$, so that $\{f>x\}\subset\{0<y<y'_x\}$ with $y_x'^2:=\|H\|_\infty/(8x)$. The function $k(z,\cdot)$ is even and smooth, with $K_2:=\sup_{z,y}|\partial_y^2k(z,y)|<\infty$, so $|k(z,y)-k(z,0)|\le\frac12K_2y^2$. Therefore
\[
\big|\PP_z(f(Z_1)>x)-k(z,0)\,\mu(f>x)\big|\le\tfrac12K_2\,y_x'^2\,\mu(f>x),
\]
and, by \eqref{eq:osctail}, $\PP_z(f(Z_1)>x)=c^*k(z,0)x^{-3/2}+\rho_z(x)$ with $|\rho_z(x)|\le K'x^{-5/2}$ uniformly in $z$, for $x\ge1$; the left tail is identical, since $f$ is odd and $k(z,\cdot)$ and $\mu$ are even. Now $D_k=f(Z_k)+W_k$ with $|W_k|\le w:=2\|v\|_\infty$, and $\{f(Z_k)>x+w\}\subset\{D_k>x\}\subset\{f(Z_k)>x-w\}$. The proof of Proposition~\ref{prop:boundedpert}, carried out uniformly in $z=Z_{k-1}$, shows that $(D_k)$ satisfies the tail part of $(A_1^Z)$ with
\[
c(z):=\tfrac32c^*k(z,0)\in[0,3c^*],\qquad \vp=1>\tfrac12=2-\alpha,\qquad x_0=\max(2w,1+w),
\]
and $K_r=2^{\alpha+1}(3c^*w+K')$.

\emph{Step 3: Poisson equation for $c$.} By \eqref{eq:oscaverage}, $\mu(c)=\frac32c^*=\bar c$. Remark~\ref{rem:poissonbound}, with $K_P=6$, gives a bounded solution $u$ of \eqref{eq:poissonc}, with $\|u\|_\infty\le\frac32c^*\big(1+6C_P\|k(\cdot,0)-1\|_{L^2(\mu)}\big)$, since $0\le k(\cdot,0)\le2$.

\emph{Step 4.} Theorem~\ref{thm:fluct} gives $\dZ(n^{-2/3}\sum_{k\le n}D_k,X)\le(\Gamma^\dagger+\|u\|_\infty C^u_{3/2})n^{-1/3}$ for $n\ge(x_0/2)^{3/2}$, since $(2-\alpha)/\alpha=\frac13$. Lemma~\ref{lem:transfer}, applied to the bounded coboundary $n^{-2/3}(v(Z_0)-v(Z_n))$, adds at most $2\|v\|_\infty n^{-2/3}\le2\|v\|_\infty n^{-1/3}$.
\end{proof}

\paragraph{Simulation.}
The chain is simulated by two nested rejection steps. The invariant law $\mu$ is sampled by rejection under the uniform law on $\mathbb T$, since the density of $\mu$ is bounded by $\frac32$ (its maximum, attained where $\cos^2(\pi y)=\frac14$). A transition from $z$ is sampled by rejection under $\mu$: a proposal $Y\sim\mu$ is accepted with probability $k(z,Y)/6$, which is legitimate since $k\le6$. We take $a=1$ and $H=\sign$, so that $c^*=0.028878$, $\bar c=0.043316$ and $\E[\cos X]=e^{-3c^*I_{3/2}}=0.865220$. We start from $Z_0\sim\mu$ and estimate $\Delta_n:=\E[\cos M_n]-\E[\cos X]$, with $M_n=n^{-2/3}\sum_{k\le n}f(Z_k)$. As a benchmark, the i.i.d.\ sum of $n$ copies of $f(Z_0)$, $Z_0\sim\mu$, is computed exactly by quadrature, as in Table~\ref{tab:iid}. Table~\ref{tab:osc} and Figure~\ref{fig:osc} show that both decay at the rate $n^{-1/3}$ of Corollary~\ref{cor:osc}, which is attained in the i.i.d.\ case, and that the dependence of the chain changes the error only marginally.

\begin{table}[!htbp]
\centering
\caption{Oscillator chain, $a=1$, $H=\sign$. $\Delta_n=\E[\cos M_n]-\E[\cos X]$ for the chain (Monte Carlo, $Z_0\sim\mu$; standard errors in parentheses; $2\cdot10^5$, $10^5$ and $2\cdot10^4$ paths) and for i.i.d.\ copies of $f(Z_0)$, $Z_0\sim\mu$ (exact quadrature), together with the ratios $\Delta_n/n^{-1/3}$. For the i.i.d.\ sum, the ratio equals $-0.0554$ at $n=10^6$.}
\label{tab:osc}
\begin{tabular}{rcccc}
\toprule
$n$ & $\Delta_n$, chain & $\Delta_n$, i.i.d. & ratio, chain & ratio, i.i.d.\\
\midrule
$10^2$ & $-0.01044\ (0.00065)$ & $-0.01141$ & $-0.048\ (0.003)$ & $-0.0529$\\
$10^3$ & $-0.00553\ (0.00091)$ & $-0.00542$ & $-0.055\ (0.009)$ & $-0.0542$\\
$10^4$ & $-0.00290\ (0.00205)$ & $-0.00255$ & $-0.063\ (0.044)$ & $-0.0549$\\
\bottomrule
\end{tabular}
\end{table}

\begin{figure}[!htbp]
\centering
\includegraphics[width=\textwidth]{fig_oscillator}
\caption{Oscillator chain. Left: histogram of $10^5$ realisations of $n^{-2/3}\sum_{k\le n}f(Z_k)$, $n=1000$, $Z_0\sim\mu$, against the density of the limit $S(\frac32,0,\gamma_{\bar c},0;0)$, $\gamma_{\bar c}=0.2757$. Right: $|\Delta_n|$ for the chain (Monte Carlo, $\pm2$ standard errors) and for the i.i.d.\ benchmark (exact); the dotted line has slope $-\frac13$.}
\label{fig:osc}
\end{figure}

"""
rep(r"""\subsection{Bounded predictable modulation}\label{sec6.4}""", OSC.lstrip("\n") + r"""\subsection{Bounded predictable modulation}\label{sec6.4}""")

# ---------------------------------------------------------------- limitations: replace the "future work" paragraph
i = s.index(r"A further extension concerns conditional tail constants that fluctuate with the past,")
j = s.index(r"Finally, a functional extension would be of considerable interest.")
s = s[:i] + r"""Theorem~\ref{thm:fluct} requires a bounded solution of the Poisson equation \eqref{eq:poissonc} for the conditional tail constant. Without a spectral gap, or when $P$ does not regularise, this solution may be unbounded, and the ergodic averaging of $c(Z_{k-1})$ is then slower; quantifying the resulting loss in the rate is an open question, analogous to the treatment of slowly converging quadratic variations in the martingale central limit theorem. """ + s[j:]

# ---------------------------------------------------------------- proof of Theorem thm:fluct, before proof of thm:multi
PROOF = r"""
\subsection{Proof of Theorem~\ref{thm:fluct}}\label{sec8.65}

We use the notation of Lemmas~\ref{lem:exchangeid} and~\ref{lem:perstep}, with $d=1$, $V_k=Y_k$ and $\zeta_k=n^{-1/\alpha}\xi_k$, the $\xi_k$ being i.i.d.\ copies of $X$, so that $W_{k-1}=M_{k-1}$. Let $h\in\Zcal_2$. By Lemma~\ref{lem:exchangeid}, $\E[h(M_n)]-\E[h(X)]=\sum_{k=1}^n\E\big[\int\psi_k\,d(\mu_k-\lambda_n)\big]$.

\emph{Step 1: splitting the tails.} Let $\delta_k^\pm$ be as in the proof of Lemma~\ref{lem:perstep}, and let $e_k:=(c(Z_{k-1})-\bar c)/\alpha$. Write
\[
\delta_k^\pm(x)=e_k\,x^{-\alpha}\one_{\{x\ge x_0\}}+\tilde\delta_k^\pm(x).
\]
By $(A_1^Z)$, $|\tilde\delta_k^\pm|\le1$ on $[0,x_0)$, and $|\tilde\delta_k^\pm(x)|\le|r_k^\pm(x)|+|\PP(X>x)-\frac{\bar c}{\alpha}x^{-\alpha}|$ for $x\ge x_0$. Lemma~\ref{lem:tailrep} and the change of variables $x=n^{1/\alpha}|y|$ split $\int\psi_k\,d(\mu_k-\lambda_n)$ into two parts. The part involving $\tilde\delta_k^\pm$ is bounded exactly as in the proof of Lemma~\ref{lem:perstep}: its expectation is at most $\Gamma^\dagger n^{-2/\alpha}$. Summing over $k$ gives the term $\Gamma^\dagger n^{-(2-\alpha)/\alpha}$. Since $(n^{1/\alpha}|y|)^{-\alpha}=n^{-1}|y|^{-\alpha}$, the part involving $e_k$ equals $n^{-1}(c(Z_{k-1})-\bar c)\,\phi_k(M_{k-1})$, where, with $a:=x_0n^{-1/\alpha}$,
\[
\phi_k(w):=\frac1\alpha\Big[\int_a^\infty\big(H_k'(w+y)-H_k'(w)\big)y^{-\alpha}dy-\int_{-\infty}^{-a}\big(H_k'(w+y)-H_k'(w)\big)|y|^{-\alpha}dy\Big].
\]
It therefore remains to show that
\begin{equation}\label{eq:Sfluct}
\mathcal S:=\frac1n\sum_{k=1}^n\E\big[(c(Z_{k-1})-\bar c)\,a_k\big],\qquad a_k:=\phi_k(M_{k-1}),
\end{equation}
satisfies $|\mathcal S|\le\|u\|_\infty C^u_\alpha n^{-(2-\alpha)/\alpha}$.

\emph{Step 2: properties of $\phi_k$.} Since $\|H_k'\|_\infty\le1$ and $\|H_k''\|_\infty\le1$, one has $|H_k'(w+y)-H_k'(w)|\le\min(2,|y|)$. This gives:
\begin{enumerate}[label=(\alph*)]
\item $|\phi_k(w)|\le\frac2\alpha\big(\int_0^1y^{1-\alpha}dy+\int_1^\infty2y^{-\alpha}dy\big)=\kappa_0$;
\item $|\phi_k(w)-\phi_k(w')|\le\kappa_1|w-w'|^{2-\alpha}$, by the argument of Appendix~\ref{app:regularity}. With $\rho=|w-w'|$, the second difference of $H_k'$ is at most $2\rho$ for $|y|>\rho$ and at most $2|y|$ for $|y|\le\rho$, and $\frac1\alpha\big(2\rho\cdot\frac{2\rho^{1-\alpha}}{\alpha-1}+\frac{4\rho^{2-\alpha}}{2-\alpha}\big)=\kappa_1\rho^{2-\alpha}$;
\item $H_{k-1}(w)=\E[H_k(w+\zeta_k)]$ by independence of the $\zeta_j$. Hence, by linearity and Fubini's theorem, $\phi_{k-1}(w)=\E[\phi_k(w+\zeta_k)]$, and by (b), $\|\phi_{k-1}-\phi_k\|_\infty\le\kappa_1\E|\zeta_k|^{2-\alpha}=\kappa_1\E|X|^{2-\alpha}\,n^{-(2-\alpha)/\alpha}$.
\end{enumerate}
Note that $a_k$ is $\FF_{k-1}$-measurable and $|a_k|\le\kappa_0$.

\emph{Step 3: summation by parts.} Set $m_j:=u(Z_j)-Pu(Z_{j-1})$ and $v_j:=Pu(Z_j)$. By the Markov property, $(m_j)$ is a martingale difference sequence, with $|m_j|\le2\|u\|_\infty$ and $|v_j|\le\|u\|_\infty$. By \eqref{eq:poissonc}, for $k\ge2$,
\[
c(Z_{k-1})-\bar c=u(Z_{k-1})-Pu(Z_{k-1})=m_{k-1}+v_{k-2}-v_{k-1}.
\]
We bound the corresponding contributions to $n\mathcal S$.
\begin{enumerate}[label=(\roman*)]
\item For $k=1$: $|\E[(c(Z_0)-\bar c)a_1]|\le2\|u\|_\infty\kappa_0$.
\item Martingale part. Since $\phi_k(M_{k-2})$ is $\FF_{k-2}$-measurable, $\E[m_{k-1}\phi_k(M_{k-2})]=0$. Hence, by (b),
\[
\begin{aligned}
|\E[m_{k-1}a_k]|&=\big|\E\big[m_{k-1}\big(\phi_k(M_{k-1})-\phi_k(M_{k-2})\big)\big]\big|\\
&\le2\|u\|_\infty\kappa_1\E|Y_{k-1}|^{2-\alpha}\le2\|u\|_\infty\kappa_1\mu_{2-\alpha}n^{-\frac{2-\alpha}{\alpha}} .
\end{aligned}
\]
\item Telescoping part. Abel's summation gives
\[
\sum_{k=2}^n(v_{k-2}-v_{k-1})a_k=v_0a_2-v_{n-1}a_n+\sum_{j=1}^{n-2}v_j\,(a_{j+2}-a_{j+1}).
\]
By (b) and (c), $|a_{j+2}-a_{j+1}|\le|\phi_{j+2}(M_{j+1})-\phi_{j+2}(M_j)|+\|\phi_{j+2}-\phi_{j+1}\|_\infty\le\kappa_1|Y_{j+1}|^{2-\alpha}+\kappa_1\E|X|^{2-\alpha}n^{-(2-\alpha)/\alpha}$. Hence the expectation of this sum is at most $2\|u\|_\infty\kappa_0+n\|u\|_\infty\kappa_1(\mu_{2-\alpha}+\E|X|^{2-\alpha})n^{-(2-\alpha)/\alpha}$.
\end{enumerate}
Adding (i), the $n-1$ terms of (ii) and (iii), and dividing by $n$,
\[
|\mathcal S|\le\|u\|_\infty\Big(4\kappa_0\,n^{-1}+\kappa_1\big(3\mu_{2-\alpha}+\E|X|^{2-\alpha}\big)n^{-\frac{2-\alpha}{\alpha}}\Big)\le\|u\|_\infty C^u_\alpha\,n^{-\frac{2-\alpha}{\alpha}},
\]
since $n^{-1}\le n^{-(2-\alpha)/\alpha}$ for $\alpha>1$. The bound is uniform in $h\in\Zcal_2$, which proves the theorem. \qed

"""
rep(r"""\subsection{Proof of Theorem~\ref{thm:multi} and its corollaries}\label{sec8.7}""", PROOF.lstrip("\n") + r"""\subsection{Proof of Theorem~\ref{thm:multi} and its corollaries}\label{sec8.7}""")

rep(r"\bibliography{references3}", r"\bibliography{references3}")
open(dst, "w", encoding="utf-8").write(s)
print("ok")
