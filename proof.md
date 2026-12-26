# Mathematical Proofs and Forensic Audit for PC-012131

## Scope and Problem Context

Problem **PC-012131** (*Thermal critical behavior of massless two-flavor QCD*) asks whether the chiral phase transition of continuum infinite-volume $\mathrm{SU}(3)$ QCD with two exactly massless fundamental quark flavors (strange quark decoupled, zero chemical potentials) is first order or continuous, and if continuous, asks for its static universality class and critical exponents. Primary sources opened directly—including `arXiv:1612.01908` (Tomiya et al., Phys. Rev. D **96**, 034509 (2017)), `arXiv:2107.12739v2` (Cuteri, Philipsen, Sciarra, 2021), `arXiv:2309.06737v3` (Bernhardt & Fischer, Phys. Rev. D **108**, 114018 (2023)), `arXiv:2501.19251v2` (Klinger, Kaiser, Philipsen, PoS LATTICE2024), `arXiv:2603.09977v3` (Chen, Cherman, Pisarski, Phys. Rev. Lett. **137**, 061903 (2026)), and `arXiv:2603.20099` (Klinger, Kaiser, Philipsen, Schaible, PoS LATTICE2025, 518)—establish that the continuum chiral limit remains open.

The archived computation (`archive/solve.cpp`, `archive/results_0..3.json.gz`) studies a dimensionless single-mode (0D) radial-control toy integral with **no** QCD gauge fields, fermion determinant, spatial correlation length, or physical quark-mass matching:
$$Z_{\mathrm{proxy}}(a,h,V) = \int_{-L}^{L} |z|^{3}\,\exp\!\bigl(-V[U(z)-hz]\bigr)\,dz, \qquad U(z) = \frac{a}{2}z^{2} + \frac{b}{4}z^{4} + \frac{1}{6}z^{6},$$
with fixed $b = 1$, $c = 0$, $L = 5/2$, volumes $V = 32\cdot 2^t \in \{32,64,128,256\}$ ($t=0,1,2,3$), and $512\times 512$ midpoint parameter grids
$$x_p = \frac{p+1/2}{512},\quad y_q = \frac{q+1/2}{512}\quad(p,q\in\{0,\dots,511\}),\qquad a = 1.2(x-0.5)\in(-0.6,0.6),\quad h = 0.04y^{2}\in(0,0.04).$$
Thus this package is strictly a **partial result**: it rigorously audits and repairs the 1,048,576-row archive, proves exact analytical properties of the control model, proves an exact structural separation from the true 4-component zero-mode $O(4)$ model, and programmatically audits the ancillary data and published fits of `arXiv:2107.12739v2`.

---

## Theorem 1: Midpoint-Rule Kink Error Law, Domain-Truncation Bound, and Archive Defects

Let $M_{2n}(f) = \Delta z \sum_{j=0}^{2n-1} f(z_j)$ be the composite midpoint rule on $[-L, L]$ with $L = 5/2$, $2n = 2048$, $\Delta z = 2L/(2n) = 5/2048$, and $z_j = (j+1/2)\Delta z - L$. Define the integrand for $k=0$ as
$$f_0(z) = |z|^{3}\exp\!\bigl(-V[U(z)-hz]\bigr),$$
and denote the exact integral on $[-L,L]$ by $I_0 = \int_{-L}^{L} f_0(z)\,dz$ and the tail moments by $T_k = \int_{|z|>L} |z|^{3+k} e^{-V[U(z)-hz]}\,dz$ ($k=0,1,2,3,4$).

**Statement.**
1. **Exact $O(\Delta z^4)$ kink error.** Because $f_0$ is even in its symmetric part $g(z) = |z|^3 e^{-V U(z)} \cosh(V h z)$, $g \in C^2(\mathbb{R})$ has a jump discontinuity in its third derivative at $z=0$ of $\Delta g^{(3)}(0) = g^{(3)}(0^+) - g^{(3)}(0^-) = 12$ (with $g'(0^+)=0$, $g^{(3)}(0^+)=6$). Since $z=0$ sits identically between midpoints $z_{n-1}=-\Delta z/2$ and $z_n=+\Delta z/2$, the Euler-Maclaurin expansion applied separately on $[-L,0]$ and $[0,L]$ yields
   $$M_{2n}(f_0) - I_0 = -\frac{7}{480}\,\Delta z^{4} + O(\Delta z^{6}),$$
   and at $(a,h)=(0,0)$ the fifth derivative $g^{(5)}(0^+) = 60V(Vh^2-a)$ vanishes identically, improving the remainder to $O(\Delta z^{8})$.
2. **Uniform domain-truncation tail bound.** Across the entire parameter box $(a,h,V) \in [-3/5, 3/5] \times [0, 1/25] \times [32, 256]$, for all $k \in \{0,1,2,3,4\}$,
   $$\frac{T_k}{\inf_{(a,h,V)} Z_{\mathrm{proxy}}(a,h,V)} < 10^{-670}.$$
3. **Implementation defects in `archive/solve.cpp`.** (i) Non-portable `<bits/stdc++.h>` and OpenMP requirement; (ii) unguarded `argv` indexing; (iii) dead problem branches and unused `extra=0` column; (iv) `maxl` omits $3\ln|z|$ (benign for $L=5/2$ since $|z|^3\le 125/8$, unsafe for large $L$); (v) `setprecision(11)` output truncation (`max_dM = 5.000e-12`, `max_dU4 = 5.002e-12`, `max_dchi = 5.000e-09`, `max_dk4_vs_bug = 5.002e-12`); (vi) uncentered expansion `k4 = M4 - 4*M3*M + 6*M2*M^2 - 3*M^4 - 3*(M2-M^2)^2` (bounded by `max_rel_k4 = 2.751e-09` relative difference versus factored legacy replay inside the archived $V\le 256, h\le 0.04$ box, but catastrophically loses accuracy at large $Vh$: at $(a,h,V)=(-0.6, 0.5, 4096)$ legacy `k4` has relative error `7.842e-05` versus `2.012e-11` for our repaired solver—a `3.9e6` improvement); (vii) reports raw $\kappa_4$ rather than dimensionless kurtosis $B_4 = \mu_4/\mu_2^2$ or $V^3\kappa_4$, and reports uncentered Binder parameter $U_4 = 1 - M_4/(3M_2^2)$ rather than centered kurtosis $B_4$.

**Proof.**
1. By parity, $M_{2n}(f_0) - I_0 = 2\bigl(M_n(g) - \int_0^L g(z)\,dz\bigr)$, where $g(z) = z^3 e^{-V U(z)}\cosh(V h z)$ is $C^\infty$ on $[0,L]$. The midpoint Euler-Maclaurin formula on $[0,L]$ is
   $$M_n(g) - \int_0^L g(z)\,dz = \sum_{r=1}^{R} \frac{B_{2r}(1/2)}{(2r)!}\,\Delta z^{2r}\bigl(g^{(2r-1)}(L) - g^{(2r-1)}(0^+)\bigr) + R_{2R},$$
   with Bernoulli polynomials $B_2(1/2) = -1/12$ and $B_4(1/2) = (2^{-3}-1)B_4 = (-7/8)(-1/30) = 7/240$. (Sign check: for $g(z)=z^2$ on $[0,1]$ with $n=1$, $M_1 - I = 1/4 - 1/3 = -1/12 = \frac{-1/12}{2!}(2-0)$; for $g(z)=z^4$ on $[0,1]$ with $n=1$, $M_1 - I = 1/16 - 1/5 = -11/80 = -\frac{1}{24}(4) + \frac{7}{5760}(24)$.) Since $g(z) = z^3\bigl[1 + \frac{1}{2}V(Vh^2 - a)z^2 + O(z^4)\bigr]$ near $z=0^+$, we have $g'(0^+)=0$, $g^{(3)}(0^+)=6$, and $g^{(5)}(0^+)=60V(Vh^2-a)$. Boundary terms at $z=L=5/2$ are suppressed by $e^{-32 U(5/2)} < 10^{-670}$. Thus
   $$M_{2n}(f_0) - I_0 = 2\cdot\frac{7/240}{24}\,\Delta z^4\,(-6) + O(\Delta z^6) = -\frac{7}{480}\,\Delta z^4 + O(\Delta z^6),$$
   and at $(a,h)=(0,0)$ the $O(\Delta z^6)$ term vanishes identically. For $\Delta z = 5/2048$, $-\frac{7}{480}\Delta z^4 \approx -5.18104\times 10^{-13}$. Verified in 80-dps `python-flint` Arb (`err/pred = -1.0000000 ± 1.62e-10` at $V=32$ and `-1.0000000 ± 1.29e-9` at $V=256$; relative error $-3.254\times 10^{-9}$ at $a=0.6, h=0, V=256$, and `k4` relative error reaches `~1.7e-5` on near-nodal archived rows, exceeding `setprecision(11)` by four orders of magnitude).
2. On $z \ge L = 5/2$, $U(z) - h z \ge U_-(z) := \frac{1}{6}z^6 + \frac{1}{4}z^4 - \frac{3}{10}z^2 - \frac{1}{25}z$. Since $U_-''(z) = 5z^4 + 3z^2 - 3/5 > 0$ for $z \ge 5/2$, $U_-$ is strictly convex on $[L,\infty)$ and therefore satisfies $U_-(z) \ge U_-(L) + U_-'(L)(z-L)$ with $U_-(5/2) = 48.48072917\ldots$ and $U_-'(5/2) = 111.74125 > 90$. Using $|z|^{3+k} \le |z|^7$ for $|z|\ge 5/2$ and $k \le 4$, and symmetrizing both tails by a factor of $2$,
   $$T_k \le 2 e^{-32 U_-(L)} \int_L^\infty z^7 e^{-\lambda(z-L)}\,dz = 2 e^{-32 U_-(L)} \cdot 7! \sum_{m=0}^{7} \frac{L^m}{m!\,\lambda^{8-m}}, \qquad \lambda = 32\cdot 90 = 2880.$$
   Evaluating in 80-dps Arb gives $T_k \le 7.42026\times 10^{-675}$. On the other hand, $Z_{\mathrm{proxy}}(a,h,V) \ge Z_{\mathrm{proxy}}(3/5, 0, 256) = 1.59263\ldots\times 10^{-4}$ (since $a z^2/2$ is maximized at $a=3/5$, $\cosh(Vhz)\ge 1$, and $V\le 256$ gives the sharpest damping). Dividing yields $T_k / Z_{\min} \le 4.65911\times 10^{-671} < 10^{-670}$ (`log10_ub = -670.33`).
3. Verified directly across all $4\times 262{,}144 = 1{,}048{,}576$ archived rows against `solve_fixed.cpp` (portable ISO C++17, split strictly at $z=0$ with $\pm 5,\pm 10,\pm 16\,\sigma$ peak-clustered composite 16-point Gauss-Legendre panels, log-weight including $3\ln|z|$, and two-pass centered moments), achieving `max_cpp_audit_rel_err = 2.867e-15` vs. 80-dps Arb across 8 spot points up to $V=4096$. On the worst archived `k4` discrepancy row $(V=32, a=-0.073828125, h=0.0394549942)$, `k4_arch = 6.4719244489e-08` versus `k4_arb = 6.4718404772e-08` (`rel_err_vs_arb = 1.297e-05`), confirming that the $O(\Delta z^4)$ midpoint kink error—not legacy formula rounding—dominates inside the archived box. $\square$

---

## Theorem 2: Phase Structure, Absence of Tricriticality, Coexistence Rounding, and Critical Sextic Expansion

Consider $U(z) = \frac{a}{2}z^2 + \frac{b}{4}z^4 + \frac{1}{6}z^6$ and the control integral $Z_{\mathrm{proxy}}(a,h,V)$.

**Statement.**
1. **Thermodynamic structure ($b=1$).** For $a \ge 0$, $U$ is strictly convex ($U''(z) = a + 3z^2 + 5z^4 > 0$ for $z\ne 0$) with unique global minimum $z=0$. For $a < 0$, $U$ is a symmetric double well with exact minima at $z = \pm r_*(a)$,
   $$r_*(a) = \sqrt{\frac{-1 + \sqrt{1-4a}}{2}}, \qquad \Delta U(a) = U(0) - U(r_*(a)) = \frac{(1-4a)^{3/2} - 1 + 6a}{24} > 0,$$
   and spinodal points $z_{\mathrm{sp}}^2 = \frac{-3 + \sqrt{9-20a}}{10}$ where $|h_{\mathrm{sp}}(a)| = z_{\mathrm{sp}}|a + z_{\mathrm{sp}}^2 + z_{\mathrm{sp}}^4|$. The critical point $(a,h)=(0,0)$ has mean-field exponents $(\beta,\delta,\gamma,\alpha)=(1/2,3,1,0)$.
2. **Exact Landau tricritical wing line ($b < 0$) and absence of tricriticality at $b=1$.** The $\mathbb{Z}_2$ critical endpoints ($U''=U'''=0$) of the general sextic potential satisfy
   $$b = -\frac{10}{3}z^2, \qquad a = 5z^4, \qquad h = \frac{8}{3}z^5 \implies b_c(h) = -\frac{10}{3}\!\left(\frac{3|h|}{8}\right)^{2/5}, \quad a_c(h) = 5\!\left(\frac{3|h|}{8}\right)^{4/5}.$$
   This reproduces the exact $2/5$ tricritical wing-line exponent used in `arXiv:2107.12739v2` and `arXiv:2501.19251v2`. Because `PC-12131` sets $b=1>0$, it lies strictly outside the tricritical regime $b \le 0$ and exhibits no tricritical point or $m^{2/5}$ scaling.
3. **Exact finite-volume coexistence rounding ($a<0$, $s = V h r_*(a) = O(1)$).** As $V\to\infty$ at fixed $a<0$ and $s = V h r_*$,
   $$M = r_*\tanh s + O(V^{-1},h), \qquad \chi = V r_*^2 \operatorname{sech}^2 s + O(1),$$
   $$B_4 = 2\cosh(2s) - 1 + O(V^{-1},h), \qquad B_3 = -2\sinh s + O(V^{-1},h), \qquad U_4 = \frac{2}{3} + O(V^{-1}).$$
   In particular, $B_4$ rises non-monotonically from $1$ at $s=0$ past the crossover value $3$ (at $s = \frac{1}{2}\operatorname{arccosh} 2 \approx 0.65848$, where exact $V=4096, a=-0.6$ gives $B_4 = 3.00177$) before quadratic well fluctuations restore $B_4 \to 3$ at large $s$ (with finite-volume $O(e^{2s}/V)$ Gaussian-well variance softening at $s=3.0, V=4096$: $B_4 = 374.93$ vs. asymptotic $402.43$), explaining the sharp kurtosis spikes observed in the archive (`B4_max` = `4.765, 23.143, 103.692, 188.085` for $V=32,64,128,256$). Moreover, $B_3 < 0$ on all $1{,}048{,}576 / 1{,}048{,}576$ archived rows ($h>0$), and $\lim_{V\to\infty} U_4(a,h,V) = 2/3$ for every fixed $h>0$ regardless of the sign of $a$.
4. **Exact critical-point scaling expansion at $(a,h)=(0,0)$.** Rescaling $u = V^{1/4}z$ with $\varepsilon = V^{-1/2}$ gives $I_m := \int_{-\infty}^\infty |u|^{3+m} e^{-u^4/4}\,du = 2^{1+m/2}\Gamma(1+m/4)$, hence
   $$V^{1/2}\langle z^2\rangle = \sqrt{\pi} + \left(\pi - \frac{16}{3}\right)\varepsilon + \sqrt{\pi}(1+\pi)\varepsilon^2 + O(\varepsilon^3),$$
   $$B_4^{\mathrm{proxy}}(0,0,V) = \frac{4}{\pi} + \frac{2(64-21\pi)}{3\pi^{3/2}}\varepsilon + \left(10 - \frac{136}{\pi} + \frac{1024}{3\pi^2}\right)\varepsilon^2 + O(\varepsilon^3),$$
   $$U_4^{\mathrm{proxy}}(0,0,V) = 1 - \frac{4}{3\pi} + \frac{2(21\pi-64)}{9\pi^{3/2}}\varepsilon + \frac{2(204\pi - 512 - 15\pi^2)}{9\pi^2}\varepsilon^2 + O(\varepsilon^3).$$
   Thus the leading $V\to\infty$ critical value $B_4^{\mathrm{proxy}} = 4/\pi \approx 1.27324$ ($U_4^{\mathrm{proxy}} \approx 0.57559$) differs from first-order ($1$), 3D Ising ($1.6044(10)$), and Gaussian crossover ($3$), with an $O(V^{-1/2})$ irrelevant sextic correction.

**Proof.**
1. $U'(z) = z(a + z^2 + z^4)$; for $a<0$ the unique positive root is $r_*^2 = (-1+\sqrt{1-4a})/2$. Substituting $r_*^2$ into $-U(r_*)$ reduces algebraically to $\bigl((1-4a)^{3/2}-1+6a\bigr)/24$ (verified symbolically to identically zero in SymPy). Setting $U''(z) = a + 3z^2 + 5z^4 = 0$ yields $z_{\mathrm{sp}}^2 = (-3+\sqrt{9-20a})/10$.
2. $U'''(z) = 6bz + 20z^3 = 0$ for $z\ne 0$ gives $b = -\frac{10}{3}z^2$; inserting into $U''(z)=0$ gives $a = 5z^4$; inserting both into $h = U'(z) = az + bz^3 + z^5$ gives $h = \frac{8}{3}z^5$. Inverting yields $b_c(h)$ and $a_c(h)$ with exact exponents $2/5$ and $4/5$.
3. Laplace expansion of $Z_{\mathrm{proxy}}$ around the two degenerate minima $z=\pm r_*$ (equal curvature $U''(\pm r_*)$, equal Jacobian $r_*^3$) concentrates the measure on a two-point Bernoulli distribution $\mathbb{P}(z=+r_*) = p = \frac{e^s}{e^s+e^{-s}} = \frac{1+\tanh s}{2}$, $\mathbb{P}(z=-r_*) = 1-p$, with $p(1-p) = \frac{1}{4}\operatorname{sech}^2 s$. Then $\mathbb{E}[z] = r_*(2p-1) = r_*\tanh s$, $\mathrm{Var}(z) = 4r_*^2 p(1-p) = r_*^2\operatorname{sech}^2 s$, $\mu_3/\mu_2^{3/2} = \frac{1-2p}{\sqrt{p(1-p)}} = -2\sinh s$, and $\mu_4/\mu_2^2 = \frac{1-3p(1-p)}{p(1-p)} = 4\cosh^2 s - 3 = 2\cosh(2s)-1$. For any fixed $h>0$, as $V\to\infty$ the measure concentrates at the unique global minimum $z_+(a,h)\ne 0$, so $M_4/M_2^2 \to z_+^4/z_+^4 = 1$ and $U_4 = 1 - M_4/(3M_2^2) \to 2/3$.
4. With $u=V^{1/4}z$ and $V U(z) = u^4/4 + \varepsilon u^6/6$, expanding $e^{-\varepsilon u^6/6} = 1 - \frac{\varepsilon}{6}u^6 + \frac{\varepsilon^2}{72}u^{12} + O(\varepsilon^3)$ (valid asymptotically as $\varepsilon\to 0^+$ by Watson's lemma / dominated convergence with the exact $e^{-u^4/4}$ envelope) gives $Z \propto I_0 - \frac{\varepsilon}{6}I_6 + \frac{\varepsilon^2}{72}I_{12}$ and analogously for $\langle u^2\rangle$, $\langle u^4\rangle$. Evaluating $I_0=2$, $I_2=2\sqrt{\pi}$, $I_4=8$, $I_6=12\sqrt{\pi}$, $I_8=64$, $I_{10}=120\sqrt{\pi}$, etc. and forming the power series of $M_4/M_2^2$ and $1 - B_4/3$ yields the stated closed-form coefficients. $\square$

---

## Theorem 3: Exact Structural Separation Between Signed-Radius Proxy and True Zero-Mode $O(4)$ Model

Compare the archived signed-radius proxy against the true 4-component zero-mode $O(4)$ vector model with longitudinal field $h$ along $\hat{e}_1$:
$$Z_{O(4)}(a,h,V) = \int_{\mathbb{R}^4} d^4\vec{\phi}\,\exp\!\bigl(-V[U(\|\vec{\phi}\|) - h\phi_1]\bigr) = 2\pi^2 \int_0^\infty r^3 e^{-V U(r)}\,\frac{2I_1(Vhr)}{Vhr}\,dr,$$
versus
$$Z_{\mathrm{proxy}}(a,h,V) = 2\int_0^\infty r^3 e^{-V U(r)}\cosh(Vhr)\,dr,$$
where we used the hyperspherical identity $\int_{S^3} e^{u\cos\theta}\,d\Omega_3 = 4\pi \int_0^\pi e^{u\cos\theta}\sin^2\theta\,d\theta = 4\pi^2 I_1(u)/u$.

**Statement.**
1. **Exact Catalan-moment identity.** For every integer $k \ge 0$, the uniform $S^3$ angular moments satisfy
   $$\langle \cos^{2k}\theta \rangle_{S^3} = \frac{2}{\pi}\int_0^\pi \cos^{2k}\theta\sin^2\theta\,d\theta = \frac{C_k}{4^k}, \qquad C_k = \frac{1}{k+1}\binom{2k}{k},$$
   so the Taylor coefficients of $\frac{2I_1(u)}{u}$ equal $C_k/4^k$ times those of $\cosh(u)$.
2. **Exact $h=0$ identities (all $a\in\mathbb{R}$, all $V>0$, any radial potential $U$).**
   $$\frac{\chi_{O(4)}(a,0,V)}{\chi_{\mathrm{proxy}}(a,0,V)} = \frac{1}{4}, \qquad \frac{B_4^{O(4)}(a,0,V)}{B_4^{\mathrm{proxy}}(a,0,V)} = 2,$$
   and in the coexistence limit ($a<0, V\to\infty$), $\kappa_{4,O(4)}/\kappa_{4,\mathrm{proxy}} \to 1/32$. Consequently, the thermodynamic limits at $h=0$ separate across every phase:

   | Regime ($h=0, V\to\infty$) | $B_4^{\mathrm{proxy}}$ | $B_4^{O(4)}$ | $U_4^{\mathrm{proxy}}$ | $U_4^{O(4)}$ |
   |---|---:|---:|---:|---:|
   | Coexistence ($a<0$) | $1$ | $2$ | $2/3$ | $1/3$ |
   | Critical ($a=0$, pure quartic) | $4/\pi \approx 1.27324$ | $8/\pi \approx 2.54648$ | $1-4/(3\pi) \approx 0.57559$ | $1-8/(3\pi) \approx 0.15117$ |
   | Symmetric ($a>0$, Gaussian) | $3/2$ | $3$ | $1/2$ | $0$ |

   In particular, the signed-radius proxy **fails even to recover the Gaussian crossover kurtosis $B_4=3$ ($U_4=0$)** in the symmetric phase $a>0$ because $|z|^3 e^{-aVz^2/2}$ is bimodal at $z=\pm\sqrt{3/(aV)}$.
3. **Exact Goldstone vs. gapped coexistence rounding ($a<0$, $s=Vhr_*=O(1)$).**
   $$M_{O(4)} = r_*\frac{I_2(s)}{I_1(s)} + O(V^{-1},h) \quad\text{vs.}\quad M_{\mathrm{proxy}} = r_*\tanh s + O(V^{-1},h).$$
   As $s\to\infty$, the true $O(4)$ model approaches saturation **algebraically** as $1 - I_2(s)/I_1(s) = \frac{3}{2s} - \frac{3}{8s^2} + O(s^{-3})$ (reflecting 3 massless Goldstone modes on $S^3$), whereas the proxy saturates **exponentially** as $1-\tanh s \sim 2e^{-2s}$ (gapped $\mathbb{Z}_2$ domain flip).
4. **Exact imaginary-$h$ Lee-Yang zeros ($a<0$, $V\to\infty$).** The partition-function zeros lie at $s = i(n - 1/2)\pi$ ($n=1,2,\dots$) for the proxy ($\cosh s = 0$) versus $s = i j_{1,n}$ for $O(4)$ ($J_1(j_{1,n})=0$, first zero $j_{1,1} \approx 3.831706$ vs. $\pi/2 \approx 1.570796$).

**Proof.**
1. Expanding $\frac{2I_1(u)}{u} = \sum_{k=0}^\infty \frac{(u/2)^{2k}}{k!(k+1)!}$ and $\cosh u = \sum_{k=0}^\infty \frac{u^{2k}}{(2k)!}$, the ratio of the $u^{2k}$ coefficients is $\frac{(2k)!}{4^k k!(k+1)!} = \frac{1}{k+1}\binom{2k}{k} 4^{-k} = C_k/4^k$. Comparing with the power-series expansion of $\frac{2}{\pi}\int_0^\pi e^{u\cos\theta}\sin^2\theta\,d\theta$ equates $\langle\cos^{2k}\theta\rangle_{S^3} = C_k/4^k$.
2. At $h=0$, $\phi_1 = r\cos\theta$ decouples radially and angularly: $\langle\phi_1^2\rangle = \langle\cos^2\theta\rangle_{S^3}\langle r^2\rangle = \frac{1}{4}\langle z^2\rangle$ and $\langle\phi_1^4\rangle = \langle\cos^4\theta\rangle_{S^3}\langle r^4\rangle = \frac{1}{8}\langle z^4\rangle$, since $C_1/4=1/4$ and $C_2/16=1/8$. Hence $\chi_{O(4)}/\chi_{\mathrm{proxy}} = 1/4$ and $B_4^{O(4)}/B_4^{\mathrm{proxy}} = (1/8)/(1/4)^2 = 2$ identically. For $a>0$, $r^2 \sim \chi^2_4/(aV)$, giving $\langle r^4\rangle/\langle r^2\rangle^2 = (4\cdot 6)/4^2 = 3/2$, so $B_4^{\mathrm{proxy}} = 3/2$ and $B_4^{O(4)} = 3$. For $a<0$, $\langle r^4\rangle/\langle r^2\rangle^2 \to 1$, giving $\kappa_{4,O(4)} = (\frac{1}{8}-\frac{3}{16})r_*^4 = -\frac{1}{16}r_*^4$ vs. $\kappa_{4,\mathrm{proxy}} = (1-3)r_*^4 = -2r_*^4$, ratio $1/32$.
3. At $a<0$, radial Laplace localization at $r=r_*$ yields $\langle\phi_1\rangle = r_* \frac{d}{ds}\ln\bigl(\frac{2I_1(s)}{s}\bigr) = r_*\frac{I_2(s)}{I_1(s)}$ using $\frac{d}{ds}[s^{-1}I_1(s)] = s^{-1}I_2(s)$. From the Hankel expansion $I_\nu(s) = \frac{e^s}{\sqrt{2\pi s}}\bigl(1 - \frac{4\nu^2-1}{8s} + \frac{(4\nu^2-1)(4\nu^2-9)}{128s^2} + O(s^{-3})\bigr)$, expanding the quotient gives
   $$\frac{I_2(s)}{I_1(s)} = \left(1 - \frac{15}{8s} + \frac{105}{128s^2}\right)\left(1 + \frac{3}{8s} + \frac{33}{128s^2}\right) + O(s^{-3}) = 1 - \frac{3}{2s} + \frac{3}{8s^2} + O(s^{-3}).$$
4. Setting $s = iy$ turns $\cosh(iy) = \cos y$ (zeros $(n-1/2)\pi$) and $\frac{2I_1(iy)}{iy} = \frac{2J_1(y)}{y}$ (zeros $j_{1,n}$). $\square$

---

## Theorem 4: Primary-Source Quantitative Audit and Convention Reconciliation

Directly from the downloaded arXiv LaTeX sources:
1. **Ancillary fit reproduction for `arXiv:2107.12739v2`.** `verify.py` programmatically re-fits `anc/staggered.dat` (21 rows) and `anc/wilson.dat` (5 rows) extracted into `data/lit_2107_12739.json` and cross-checks the published macros of `fit_outcome.tex`:
   - Wilson $N_f=3$ tricritical scaling (`tab:wilson_fits`): `aT_tric` matches to `0.0` (6 decimals) across `[8,12]` LO (`0.040710`, $\chi^2/\mathrm{dof}$ diff `0.000206`), `[6,12]` NLO (`0.046910`), and `[4,12]` NLO (`0.050696`).
   - Staggered first-order exclusion (`tab:1st`): quadratic-in-$aT$ $\chi^2/\mathrm{dof}$ matches identically for $N_f=5$ (`53.541`), $N_f=6$ (`5.101`), and $N_f=7$ (`16.395`), with `F1_diff = 0.0` on all three.
   - Staggered $\beta_c$ vs. $(am)^{2/5}$ (`tab:beta_fit`): `N_tau=4` (6 rows) gives `5.25731` vs. published `5.25747` ($\chi^2/\mathrm{dof}=0.403$ vs. `0.402`); `N_tau=6` (5 rows) gives `5.25694` vs. `5.25728` ($\chi^2/\mathrm{dof}=0.964$ vs. `0.964`).
2. **Conformal bootstrap 3D $O(4)$ exponent translation from `arXiv:2603.09977v3`.** From the $N_f=2$ bootstrap island quoted directly in `arXiv:2603.09977v3` (`Kos et al. 2015`: $1.64 \le \Delta_E \le 1.68$, $0.517 \le \Delta_U \le 0.521$), exact 3D CFT scaling relations $\nu = 1/(3-\Delta_E)$, $\beta = \Delta_U/(3-\Delta_E)$, $\delta = (3-\Delta_U)/\Delta_U$, $\gamma = (3-2\Delta_U)/(3-\Delta_E)$ yield:
   $$\nu \in [0.7353, 0.7576], \quad \beta \in [0.3801, 0.3947], \quad \delta \in [4.7582, 4.8027], \quad \gamma \in [1.4397, 1.4894],$$
   contrasted starkly with the mean-field exponents $(1/2, 1/2, 3, 1)$ of the single-mode model in `archive/solve.cpp`.
3. **Observable convention mismatch.** `arXiv:2107.12739v2`, `2501.19251v2`, and `2603.20099` locate transitions by vanishing skewness $B_3=0$ and determine order from centered kurtosis $B_4 = \mu_4/\mu_2^2$ ($1$ first-order, $1.6044(10)$ 3D Ising $\Leftrightarrow U_4 = 1 - B_4/3 = 0.46520$, $3$ crossover). By contrast, `archive/solve.cpp` prints uncentered Binder $U_4 = 1 - M_4/(3M_2^2)$ and unnormalized raw $\kappa_4$, with zero skewness output and $B_3 < 0$ on all $1{,}048{,}576$ archived rows.
4. **Seven verbatim active LaTeX notational/typographical catches** verified directly in the opened sources (excluding `\begin{comment}` blocks):
   1. `arXiv:2501.19251v2`, `Sections/2_Strategy.tex` L30: writes $N_\sigma^{1/v}$ (ASCII `v` for $\nu$).
   2. `arXiv:2501.19251v2`, `Sections/2_Strategy.tex` L32: writes $y_t = 1/v = 1.5870(10)$ (ASCII `v` for $\nu$; cf. $1/0.6301 = 1.58705$ in `2107.12739v2`).
   3. `arXiv:2501.19251v2`, `Sections/4_Conclusion.tex` L16: writes $N_\tau^{\text{tric}^{-1}}$ (ambiguous superscript precedence for $(N_\tau^{\mathrm{tric}})^{-1}$).
   4. `arXiv:2501.19251v2`, `Sections/4_Conclusion.tex` L29: writes `N_t` instead of `N_\tau` (inconsistent temporal-extent symbol).
   5. `arXiv:2107.12739v2`, `sec4.tex` L260: writes `at truncated at next-to-leading order` (duplicated word `at`).
   6. `arXiv:2107.12739v2`, `sec5.tex` L74: writes `positve` for `positive`.
   7. `arXiv:2107.12739v2`, `sec5.tex` L125 / `sec6.tex` L45: writes `mild shifts` (for `mildly shifts`) and `'tHooft` (missing space).
